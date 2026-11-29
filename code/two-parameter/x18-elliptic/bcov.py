"""
Direct integration of the BCOV holomorphic anomaly equations for X_18(1,1,1,6,9) in the special
polynomial ring (gauge of ASYZ arXiv:1205.1784), exact arithmetic.

  F^(1)_k = 1/2 C_kmn S^mn + (1 - chi/24) K_k + f^(1)_k
  F^(g)   = P^(g)(S^ij, S^i, S) + f^(g)(z),   g >= 2,  K-independent (tilded generators)
with P^(g) obtained from
  R_jk = 1/2 [ D_j F^(g-1)_k + sum_{h=1}^{g-1} F^(h)_j F^(g-h)_k ],  F^(h)_k = D_k F^(h),
  dF/dS^11 = R_11|_{K=0}, dF/dS^22 = R_22|_{K=0}, dF/dS^12 = 2 R_12|_{K=0},
  dF/dS^1 = -[K_1] R_11, dF/dS^2 = -[K_2] R_22, dF/dS = 2 [K_1^2] R_11
(the remaining K-components of R are consistency checks).
"""
import time
from math import factorial
import sympy as sp
from flint import fmpq, fmpq_poly
from series2 import Ser2
from ratfun import RF, lcs_evaluator
from ring import Ring, RP, integrate, NAMES
from holo import Frame
from lcs import LCS
import model
from asyz_data import data_asyz, D1, D2, z1 as Z1s, z2 as Z2s


def bernoulli(n):
    b = sp.bernoulli(n)
    return fmpq(int(b.p), int(b.q))


def const_map(g, chi=model.CHI):
    return fmpq((-1) ** g * chi, 2) * abs(bernoulli(2 * g)) * abs(bernoulli(2 * g - 2)) / (
        2 * g * (2 * g - 2) * factorial(2 * g - 2))


def gap_coeff(g):
    """(-1)^(g-1) B_2g / (2g (2g-2)) = |B_2g| / (2g (2g-2))"""
    return abs(bernoulli(2 * g)) / (2 * g * (2 * g - 2))


_GVC = {}


def gv_coeff(h, g):
    """coefficient of lambda^(2g-2) in (2 sin(lambda/2))^(2h-2)."""
    key = (h, g)
    if key in _GVC:
        return _GVC[key]
    n = g + 2
    T = fmpq_poly([fmpq((-1) ** m, 4 ** m * factorial(2 * m + 1)) for m in range(n)])   # sin(l/2)/(l/2)
    if h == 0:
        T2 = T.mul_low(T, n)
        inv = fmpq_poly([1])
        prec = 1
        while prec < n:
            prec = min(2 * prec, n)
            inv = inv.mul_low(fmpq_poly([2]) - T2.mul_low(inv, prec), prec)
        val = inv[g] if g < inv.length() else fmpq(0)
    else:
        P = T.pow_trunc(2 * h - 2, n) if h > 1 else fmpq_poly([1])
        idx = g - h
        val = P[idx] if 0 <= idx < P.length() else fmpq(0)
    _GVC[key] = val
    return val


class TS:
    """marker for the flat coordinate t~^a = x^a + sigma_a at LCS (theta_i t~^a = delta + theta_i sigma_a)."""

    def __init__(self, a):
        self.a = a


class LocalPoint:
    """A point where ring elements can be evaluated: ring_value(RP), ev(RF), gvals (8 generator series)."""

    def __init__(self, ring_value, ev, gvals):
        self.ring_value, self.ev, self.gvals = ring_value, ev, gvals


class X18:
    def __init__(self, N1=9, N2=9, verbose=True):
        self.verbose = verbose
        self.N1, self.N2 = N1, N2
        self.data = data_asyz()
        self.ring = Ring(self.data["C"], self.data["s"], self.data["h2"], self.data["h1"], self.data["h0"],
                         self.data["hK"])
        self.lcs = LCS(N1, N2)
        self.ev = lcs_evaluator(N1, N2)
        L = self.lcs

        def th(f, i):
            if isinstance(f, TS):
                return (f.a == i) + (L.sigma[f.a].theta_a() if i == 0 else L.sigma[f.a].theta_b())
            return f.theta_a() if i == 0 else f.theta_b()

        self.frame = Frame(th, L.w0, [TS(0), TS(1)], self.ev, self.data)
        self.gvals = self.frame.gens()
        self.lcs_pt = LocalPoint(self.lcs_value, self.ev, self.gvals)
        self._genus1()
        self.P = {}       # P^(g) (ring polynomial part)
        self.f = {}       # f^(g) (RF ambiguity)
        self.Fk = {}      # F^(g)_k  (ring elements, including ambiguity)
        self.gv = {0: self.lcs.gv0(N1 - 1, N2 - 1)}

    def say(self, *a):
        if self.verbose:
            print(*a, flush=True)

    # ------------------------------------------------------------ genus 1
    def _genus1(self):
        s = self.data["s"]
        C = self.data["C"]
        sk = [fmpq(-model.C2J[k], 24) for k in range(2)]
        ra = [fmpq(-1, 12), fmpq(-1, 12)]
        self.f1_exps = (sk, ra)
        f1 = []
        for k in range(2):
            v = RF(sk[k])
            for m in range(2):
                v = v - s[m][k][m] * fmpq(1, 2)
            v = v + RF.from_sympy(sp.cancel((Z1s if k == 0 else Z2s) * sp.diff(D1, Z1s if k == 0 else Z2s) / D1)) * ra[0]
            v = v + RF.from_sympy(sp.cancel((Z1s if k == 0 else Z2s) * sp.diff(D2, Z1s if k == 0 else Z2s) / D2)) * ra[1]
            f1.append(v.reduce())
        self.f1 = f1
        F1k = []
        for k in range(2):
            r = RP.var(6 + k).scale(1 - fmpq(model.CHI, 24)) + RP.const(f1[k])
            for m in range(2):
                for n in range(2):
                    r = r + RP.var({(0, 0): 0, (0, 1): 1, (1, 0): 1, (1, 1): 2}[(m, n)]).scale(C[(k, m, n)] * fmpq(1, 2))
            F1k.append(r)
        self.F1k = F1k

    def genus1_gv(self):
        """GV invariants at genus 1 from the holomorphic limit of F^(1) at LCS."""
        L = self.lcs
        N1, N2 = self.N1, self.N2
        sk, ra = self.f1_exps
        c = fmpq(3 + model.H11, 2) - fmpq(model.CHI, 24)
        J = L.jacobian()
        detJ = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        z1 = Ser2.a_var(N1, N2)
        z2 = Ser2.b_var(N1, N2)
        d1 = (Ser2.const(1, N1, N2) - z1.scale(432)) ** 3 - (z1.scale(432)) ** 3 * z2.scale(27)
        d2 = Ser2.const(1, N1, N2) + z2.scale(27)
        inst = (L.w0.log1()).scale(-c) - detJ.log1().scale(fmpq(1, 2)) + d1.log1().scale(ra[0]) + d2.log1().scale(ra[1])
        inst = inst - L.sigma[0].scale(sk[0]) - L.sigma[1].scale(sk[1])
        Fq = L.to_q(inst)
        n0 = self.gv[0]
        n1 = {}
        for tot in range(1, N1 + N2 - 1):
            for d1_ in range(0, N1):
                d2_ = tot - d1_
                if d2_ < 0 or d2_ >= N2:
                    continue
                val = Fq.coef(d1_, d2_)
                for m in range(1, tot + 1):
                    if d1_ % m == 0 and d2_ % m == 0:
                        b = (d1_ // m, d2_ // m)
                        if m > 1:
                            val -= n1[b] / m
                        val -= n0[b] / (12 * m)
                n1[(d1_, d2_)] = val
        self.gv[1] = n1
        return n1

    # ------------------------------------------------------------ recursion
    def Fk_of(self, h):
        if h == 1:
            return self.F1k
        return self.Fk[h]

    def recursion(self, g):
        t0 = time.time()
        R = self.ring
        n = 2 - 2 * (g - 1)
        D = R.cov2(self.Fk_of(g - 1), n if g - 1 >= 2 else 0)
        Rjk = {}
        for (j, k) in [(0, 0), (0, 1), (1, 1)]:
            r = D[(j, k)]
            for h in range(1, g):
                r = r + self.Fk_of(h)[j] * self.Fk_of(g - h)[k]
            Rjk[(j, k)] = r.scale(fmpq(1, 2))
        self.say("  g=%d: R_jk built (%d, %d, %d terms) %.1fs" % (g, Rjk[(0, 0)].nterms(), Rjk[(0, 1)].nterms(),
                                                                Rjk[(1, 1)].nterms(), time.time() - t0))
        dS11 = Rjk[(0, 0)].kdeg_part(0, 0)
        dS22 = Rjk[(1, 1)].kdeg_part(0, 0)
        dS12 = Rjk[(0, 1)].kdeg_part(0, 0).scale(2)
        dS1 = -Rjk[(0, 0)].kdeg_part(1, 0)
        dS2 = -Rjk[(1, 1)].kdeg_part(0, 1)
        dS = Rjk[(0, 0)].kdeg_part(2, 0).scale(2)
        # consistency of the K-structure
        checks = [
            Rjk[(0, 0)].kdeg_part(0, 1), Rjk[(1, 1)].kdeg_part(1, 0),
            Rjk[(0, 1)].kdeg_part(1, 0).scale(2) + dS2, Rjk[(0, 1)].kdeg_part(0, 1).scale(2) + dS1,
            Rjk[(1, 1)].kdeg_part(0, 2).scale(2) - dS, Rjk[(0, 1)].kdeg_part(1, 1).scale(2) - dS,
            Rjk[(0, 0)].kdeg_part(1, 1), Rjk[(1, 1)].kdeg_part(1, 1),
        ]
        bad = [i for i, c in enumerate(checks) if c.reduce().t]
        if bad or max(Rjk[jk].max_kdeg() for jk in Rjk) > 2:
            raise RuntimeError("K-structure check failed at genus %d: %s" % (g, bad))
        P = integrate([dS11, dS12, dS22, dS1, dS2, dS]).reduce()
        # integrability: dP/dvar must reproduce the given derivatives
        for v, dv in enumerate([dS11, dS12, dS22, dS1, dS2, dS]):
            if (P.deriv(v) - dv).reduce().t:
                raise RuntimeError("integrability failed at genus %d, variable %s" % (g, NAMES[v]))
        self.P[g] = P
        self.say("  g=%d: P^(g) has %d terms, %.1fs" % (g, P.nterms(), time.time() - t0))
        return P

    def set_ambiguity(self, g, f):
        self.f[g] = f
        F = self.P[g] + RP.const(f)
        self.Fk[g] = self.ring.cov1(F, 2 - 2 * g)

    def P_value(self, pt, g):
        """local series of P^(g) at pt (a LocalPoint, ConifoldPoint, RegularPoint); reduced.py overrides this."""
        return pt.ring_value(self.P[g])

    # ------------------------------------------------------------ evaluation at LCS
    def lcs_value(self, P):
        acc = Ser2.zero(self.N1, self.N2)
        gv = self.gvals
        for k, c in P.t.items():
            term = self.ev(c)
            for v, e in enumerate(k):
                for _ in range(e):
                    term = term * gv[v]
            acc = acc + term
        return acc

    def gv_from_Fq(self, g, Fq):
        """GV invariants of genus g from F^(g)_A(q) (series in q1, q2), lower genera known."""
        ng = {}
        N1, N2 = self.N1, self.N2
        for tot in range(1, N1 + N2 - 1):
            for d1 in range(0, N1):
                d2 = tot - d1
                if d2 < 0 or d2 >= N2:
                    continue
                val = Fq.coef(d1, d2)
                for m in range(1, tot + 1):
                    if d1 % m or d2 % m:
                        continue
                    b = (d1 // m, d2 // m)
                    for h in range(0, g + 1):
                        if m == 1 and h == g:
                            continue
                        nh = ng[b] if h == g else self.gv[h][b]
                        if nh:
                            val -= nh * gv_coeff(h, g) * fmpq(m) ** (2 * g - 3)
                ng[(d1, d2)] = val / gv_coeff(g, g)
        return ng

    def Fq(self, g, extra=None, particular=True):
        """F^(g)_A(q) = w0^(2g-2) (P^(g) + f^(g)) at LCS, as a series in q (particular=False: only `extra`)."""
        val = self.P_value(self.lcs_pt, g) if particular else Ser2.zero(self.N1, self.N2)
        if particular and g in self.f:
            val = val + self.ev(self.f[g])
        if extra is not None:
            val = val + extra
        w = self.lcs.w0 ** (2 * g - 2)
        return self.lcs.to_q(val * w)
