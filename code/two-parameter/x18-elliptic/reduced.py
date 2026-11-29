"""
Reduced partition-function recursion for X_18: the two-parameter version of code/one-parameter/reduced-recursion/reduced.py
(notes/one-parameter/reduced-recursion).

Partition function.  Z(s) = exp(sum_{g>=2} s^(g-1) F^(g)) = sum_n s^n Z_n, Z_0 = 1, F^(g) = P^(g) + f^(g).
Z_m has weight -2m; on it D_k = theta_k - 2m K_k, and D_j acts on covectors with the Christoffel symbols of ring.py.
Summing the equations of bcov.py,  d_v F^(g) = L_v[R_jk],  R_jk = 1/2 [D_j F^(g-1)_k + sum_{h=1}^{g-1} F^(h)_j F^(g-h)_k],
over g with weight s^(g-1) and multiplying by Z makes them linear:
    d_v Z_n = 1/2 L_v[ calD_jk Z_m ],    m = n - 1,
    calD_jk = D_j D_k + F1_j D_k + F1_k D_j + F1_j F1_k + D_j F1_k,
where F1_k = D_k F^(1) = beta K_k + 1/2 C_kmn S^mn + f1_k, beta = 1 - chi/24 (= 47/2), and L_v are the K-extractions of
bcov.py: L_{S^jk} = [K^0] R_jk (x 2 for S^12), L_{S^j} = -[K_j] R_jj, L_S = 2 [K_1^2] R_11.
The S-equation is algebraic, [K_1^2] calD_11 Z_m = K(m) Z_m with K(m) = (2m - beta)(2m - beta + 1), so
    d_S Z_n = K(n-1) Z_{n-1},     Z_n = sum_j S^j / j! K(n-1) ... K(n-j) Zbar_{n-j},     Zbar_n = Z_n|_{S=0}.
Since theta_i S contains no S and theta_i S^j is linear in S, (theta_i theta_j f)|_{S=0} depends on f only mod S^3.
The five other equations at S = 0 therefore close on the reduced coefficients:
    d_v Zbar_n = 1/2 L_v[ calD_jk Ztr_m ]|_{S=0},   Ztr_m = Zbar_m + S K(m-1) Zbar_{m-1} + S^2/2 K(m-1) K(m-2) Zbar_{m-2},
for v in {S^11, S^12, S^22, S^1, S^2}: polynomials in five generators instead of six.  The S-equation at S = 0 and the
redundant K-components of calD are checks, as is integrability.  The integration constant is fixed by the pure-z part
of Z_n, [s^n] exp(sum_h s^(h-1) f^(h)) (P^(h) has no pure-z term), so
    Zbar_n = (integral) + E_n + f^(n+1),     E_n = [s^n] exp(sum_{h=2}^{n} s^(h-1) f^(h)),
and P^(g) = Phat_{g-1} - f^(g) with Phat_n = Z_n - sum_{k<n} k/n Phat_k Z_{n-k}  (Phat_n = F^(n+1)).
At the boundary points only local series are needed: the series of the complete Zbar_k are cached per point, the series
of the S-dependence and of Phat are assembled from them, and per genus only the new Zbar_n is evaluated.
"""
import time
from flint import fmpq
from ratfun import RF
from ring import RP, NAMES, integrate
from fasteval import FastEval
import model


def s0(P, d=0):
    """truncation mod S^(d+1) (d = 0: restriction to S = 0)."""
    return RP({k: v for k, v in P.t.items() if k[5] <= d})


class Reduced:
    def __init__(self, X, verbose=True, fast=True):
        """X: bcov.X18 (ring, genus-one data, LCS frame).  Replaces X.recursion / X.set_ambiguity / X.P_value.
        fast: evaluate at the points with fasteval.FastEval (else with the points' ring_value)."""
        self.X = X
        self.R = X.ring
        self.verbose = verbose
        self.fast = fast
        self.beta = 1 - fmpq(model.CHI, 24)
        self.F1 = X.F1k          # no S: F1_k, D_j F1_k involve S^jk, S^j, K only
        DF1 = self.R.cov2(X.F1k, 0)
        self.G1 = {jk: (self.F1[jk[0]] * self.F1[jk[1]] + DF1[jk]).reduce() for jk in DF1}
        self.Zbar = {0: RP.const(1)}     # complete reduced coefficients
        self.Zpart = {}                  # n -> Zbar_n without f^(n+1)
        self.f = {}
        self._pts = {}                   # id(point) -> {"pt", "Z": {k: series}, "part": (n, series)}
        self.times = {}
        # make X use the reduced data
        X.recursion = self.recursion
        X.set_ambiguity = self.set_ambiguity
        X.P_value = self.P_value
        X.P = _PDict(self)

    def say(self, *a):
        if self.verbose:
            print(*a, flush=True)

    def K(self, m):
        return (2 * m - self.beta) * (2 * m - self.beta + 1)

    def Ztr(self, m):
        S = RP.var(5)
        Z = self.Zbar[m]
        if m >= 1:
            Z = Z + (S * self.Zbar[m - 1]).scale(self.K(m - 1))
        if m >= 2:
            Z = Z + (S * S * self.Zbar[m - 2]).scale(self.K(m - 1) * self.K(m - 2) / 2)
        return Z

    def E(self, n):
        """[s^n] exp(sum_{h=2}^{n} s^(h-1) f^(h)) (pure-z part of Z_n without f^(n+1))."""
        a = {i: self.f[i + 1] for i in range(1, n)}
        Ek = {0: RF(1)}
        for k in range(1, n + 1):
            acc = RF(0)
            for i in range(1, k + 1):
                if i in a:
                    acc = acc + a[i] * Ek[k - i] * fmpq(i, k)
            Ek[k] = acc.reduce()
        return Ek[n]

    # ------------------------------------------------------------ recursion
    def recursion(self, g):
        t0 = time.time()
        R = self.R
        n = g - 1
        m = n - 1
        Z = self.Ztr(m)                                  # Z_m mod S^3
        w = -2 * m
        V = [s0(x, 1) for x in R.cov1(Z, w)]             # D_k Z_m mod S^2
        D2 = R.cov2(V, w)                                # D_j D_k Z_m, correct at S = 0
        V0 = [s0(x) for x in V]
        Rjk = {}
        for (j, k) in [(0, 0), (0, 1), (1, 1)]:
            r = s0(D2[(j, k)]) + self.F1[j] * V0[k] + self.F1[k] * V0[j] + self.G1[(j, k)] * self.Zbar[m]
            Rjk[(j, k)] = r.scale(fmpq(1, 2))
        t1 = time.time()
        d = [Rjk[(0, 0)].kdeg_part(0, 0), Rjk[(0, 1)].kdeg_part(0, 0).scale(2), Rjk[(1, 1)].kdeg_part(0, 0),
             -Rjk[(0, 0)].kdeg_part(1, 0), -Rjk[(1, 1)].kdeg_part(0, 1)]
        dS = Rjk[(0, 0)].kdeg_part(2, 0).scale(2)
        checks = [
            Rjk[(0, 0)].kdeg_part(0, 1), Rjk[(1, 1)].kdeg_part(1, 0),
            Rjk[(0, 1)].kdeg_part(1, 0).scale(2) + d[4], Rjk[(0, 1)].kdeg_part(0, 1).scale(2) + d[3],
            Rjk[(1, 1)].kdeg_part(0, 2).scale(2) - dS, Rjk[(0, 1)].kdeg_part(1, 1).scale(2) - dS,
            Rjk[(0, 0)].kdeg_part(1, 1), Rjk[(1, 1)].kdeg_part(1, 1),
            dS - self.Zbar[m].scale(self.K(m)),
        ]
        bad = [i for i, c in enumerate(checks) if c.reduce().t]
        if bad or max(Rjk[jk].max_kdeg() for jk in Rjk) > 2:
            raise RuntimeError("K-structure / S-equation check failed at genus %d: %s" % (g, bad))
        d = [x.reduce() for x in d]
        Zi = integrate(d + [RP()]).reduce()
        for v in range(5):
            if (Zi.deriv(v) - d[v]).reduce().t:
                raise RuntimeError("integrability failed at genus %d, variable %s" % (g, NAMES[v]))
        En = self.E(n)
        self.Zpart[n] = Zi + RP.const(En) if not En.is_zero() else Zi
        self.times[g] = time.time() - t0
        self.say("  g=%d (reduced): Zbar_%d has %d terms (sources %.1fs), %.1fs" % (g, n, self.Zpart[n].nterms(), t1 - t0, time.time() - t0))
        return self.Zpart[n]

    def set_ambiguity(self, g, f):
        n = g - 1
        self.f[g] = f
        self.X.f[g] = f
        self.Zbar[n] = (self.Zpart[n] + RP.const(f)).reduce()
        for c in self._pts.values():
            if c.get("part") and c["part"][0] == n:
                c["Z"][n] = c["part"][1] + self._val(c, RP.const(f))
                c["part"] = None

    # ------------------------------------------------------------ symbolic reconstruction (checks only)
    def full(self, g):
        """P^(g) as a polynomial in the six generators (for checks against bcov.X18.recursion)."""
        n = g - 1
        S = RP.var(5)
        Zf = {}
        for k in range(n + 1):
            tot = self.Zbar[k] if k < n else self.Zpart[n]
            Sp = RP.const(1)
            coef = fmpq(1)
            for j in range(1, k + 1):
                coef = coef * self.K(k - j) / j
                Sp = Sp * S
                Zk = self.Zbar[k - j]
                tot = tot + (Sp * Zk).scale(coef)
            Zf[k] = tot
        Ph = {}
        for k in range(1, n + 1):
            tot = Zf[k]
            for i in range(1, k):
                tot = tot - (Ph[i] * Zf[k - i]).scale(fmpq(i, k))
            Ph[k] = tot.reduce()
        return Ph[n]

    # ------------------------------------------------------------ local series
    def _cache(self, pt):
        c = self._pts.get(id(pt))
        if c is None:
            c = self._pts[id(pt)] = {"pt": pt, "fe": FastEval(pt) if self.fast else None, "Z": {}, "part": None}
        return c

    def _val(self, c, P):
        return c["fe"].kval(P) if self.fast else c["pt"].ring_value(P)

    def P_value(self, pt, g):
        """Local series of P^(g) at pt (anything with ring_value(RP), ev(RF) and gvals).  With fast=True the series
        are kept Kronecker-packed (fasteval.KSer) and evaluated by fasteval.FastEval."""
        n = g - 1
        c = self._cache(pt)
        Zs = c["Z"]
        for k in range(n):
            if k not in Zs:
                Zs[k] = self._val(c, self.Zbar[k])
        if c["part"] is None or c["part"][0] != n:
            c["part"] = (n, self._val(c, self.Zpart[n]))
        ser = [Zs[k] for k in range(n)] + [c["part"][1]]
        S = c["fe"].g[5] if self.fast else pt.gvals[5]
        Sp = [None, S]
        for j in range(2, n + 1):
            Sp.append(Sp[-1] * S)
        Zf = []
        for k in range(n + 1):
            tot = ser[k]
            coef = fmpq(1)
            for j in range(1, k + 1):
                coef = coef * self.K(k - j) / j
                tot = tot + (ser[k - j] * Sp[j]).scale(coef)
            Zf.append(tot)
        Ph = {}
        for k in range(1, n + 1):
            tot = Zf[k]
            for i in range(1, k):
                tot = tot - (Ph[i] * Zf[k - i]).scale(fmpq(i, k))
            Ph[k] = tot
        return Ph[n].to_ser() if self.fast else Ph[n]


class _PDict(dict):
    """X.P[g] for code that still asks for the full polynomial (reconstructed on demand, cached)."""

    def __init__(self, red):
        super().__init__()
        self.red = red

    def __missing__(self, g):
        if g - 1 not in self.red.Zpart:
            raise KeyError(g)
        P = self.red.full(g)
        self[g] = P
        return P
