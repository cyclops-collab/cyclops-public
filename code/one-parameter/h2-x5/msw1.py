"""Rank-one MSW invariants from GV invariants via Theorem 1 (and Theorem 4) of AFKPS, arXiv:2301.08066.

Model-independent: Picard rank one, data kappa = H^3, c2 = c2.H, chi, and GV[g][d-1].
PT(d,m) for d < 2*DLO is PT = (-1)^m [x^m] ( Z_low^{(d)} + sum_{DLO<=d'<=d} Z_low^{(d-d')} f_{d'} ), x = -q,
with Z_low the plethystic exponential of the GV invariants of degree < DLO (all known), and f_{d'} the
single-particle generating function of degree d' >= DLO, whose GV invariants are kept in the dict `hv`.
"""
import math, re, json
from fractions import Fraction as Fr
from functools import lru_cache
import sympy as sp

class Model:
    def __init__(self, GV, kappa, c2, chi, DLO, DZ=None, AMAX=220):
        self.GV, self.K, self.c2, self.chi = GV, kappa, c2, chi
        self.CHID = Fr(kappa, 6) + Fr(c2, 12)
        self.CHIDIV = Fr(kappa + c2, 24)
        self.DLO = DLO                      # degrees < DLO: all GV invariants known
        self.DZ = DZ or 2 * DLO - 1
        self.AMAX = AMAX
        self.hv = {}                        # GV invariants of degree >= DLO, (d,g) -> int
        self.DPT = DLO - 1                  # PT known numerically up to this degree
        self._pe()
        self.Ob = lru_cache(None)(self._Ob)

    # ---------- Castelnuovo ----------
    def Cw(self, d): return math.floor(Fr(d * d, 2 * self.K) + Fr(d, 2))
    def Cb(self, d):
        return math.floor(Fr(2 * d * d, 3 * self.K) + Fr(d, 3)) if d < self.K else self.Cw(d)
    def gC(self, d): return 1 + self.Cb(d)

    # ---------- plethystic exponential of low degrees ----------
    def _pe(self):
        GV, A, DLO = self.GV, self.AMAX, self.DLO
        def fpiece(Q, l):
            out = {}
            for g in range(len(GV)):
                n = GV[g][Q - 1]
                if n == 0: continue
                s = (-1) ** (g + 1) * n
                if g == 0:
                    k = 1
                    while k * l <= A:
                        out[k * l] = out.get(k * l, 0) + s * k; k += 1
                else:
                    for t in range(2 * g - 1):
                        e = (1 - g + t) * l
                        out[e] = out.get(e, 0) + s * math.comb(2 * g - 2, t) * (-1) ** t
            return out
        jL = {}
        for j in range(1, self.DZ + 1):
            acc = {}
            for l in range(1, j + 1):
                if j % l == 0 and j // l < DLO:
                    for k, v in fpiece(j // l, l).items():
                        acc[k] = acc.get(k, 0) + (j // l) * v
            jL[j] = acc
        Z, REL = {0: {0: 1}}, {0: 10 ** 9}
        for Q in range(1, self.DZ + 1):
            acc = {}
            for j in range(1, Q + 1):
                for i, u in jL[j].items():
                    for jj, v in Z[Q - j].items():
                        k = i + jj
                        if k <= A: acc[k] = acc.get(k, 0) + u * v
            bad = [k for k, v in acc.items() if v % Q]
            Z[Q] = {k: v // Q for k, v in acc.items() if v and v % Q == 0}
            REL[Q] = min(min(bad) - 1 if bad else A, A - 110)
        self.Z, self.REL = Z, REL

    def Zc(self, e, k):
        if e == 0: return 1 if k == 0 else 0
        assert k <= self.REL[e], (e, k)
        return self.Z[e].get(k, 0)

    @staticmethod
    def phi(g, a):
        if g == 0: return -a if a >= 1 else 0
        if abs(a) > g - 1: return 0
        return (-1) ** (g + 1) * math.comb(2 * g - 2, a + g - 1) * (-1) ** (a + g - 1)

    def n_hi(self, d, g):
        if g > self.gC(d): return 0
        return self.hv[(d, g)]                     # KeyError = unknown

    def PT_GV(self, d, m):
        if d < self.DLO: return (-1) ** (m % 2) * self.Zc(d, m)
        tot = self.Zc(d, m)
        for dp in range(self.DLO, d + 1):
            e = d - dp
            kmin = min(self.Z[e]) if e else 0
            for k in range(kmin, m + self.gC(dp) + 1):
                z = self.Zc(e, k)
                if z == 0: continue
                a = m - k
                s = sum(self.n_hi(dp, g) * self.phi(g, a)
                        for g in range(max(abs(a) + 1, 1), self.gC(dp) + 1) if self.phi(g, a))
                if a >= 1: s += self.n_hi(dp, 0) * self.phi(0, a)
                tot += z * s
        return (-1) ** (m % 2) * tot

    def PT(self, Q, m):
        if Q == 0: return 1 if m == 0 else 0
        if m < -self.Cb(Q): return 0
        if Q <= self.DPT: return self.PT_GV(Q, m)
        return sp.Symbol(f"PT({Q},{m})")

    # ---------- Theorem 1 ----------
    def f(self, x):
        x = sp.Rational(x.numerator, x.denominator)
        if x < 1: return x + sp.Rational(1, 2)
        if x < sp.Rational(15, 8): return sp.sqrt(2 * x + sp.Rational(1, 4))
        if x < sp.Rational(9, 4): return sp.Rational(2, 3) * x + sp.Rational(3, 4)
        if x < 3: return x / 3 + sp.Rational(3, 2)
        return x / 2 + 1
    def admissible(self, Q, m):
        return Q > 0 and bool(self.f(Fr(Q, self.K)) < sp.Rational(-3 * m, 2 * Q))
    def Delta(self, mu):
        t = Fr(mu * mu, self.K) / 2 + Fr(mu, 2)
        return self.CHIDIV - (t - math.floor(t))
    def norm(self, mu):
        mu %= self.K
        return min(mu, self.K - mu)
    def m_of(self, Q, q0):
        m = self.CHIDIV - q0 - Fr(Q * Q, 2 * self.K) - Fr(Q, 2)
        assert m.denominator == 1
        return int(m)

    def thm1(self, Q, m, inner):
        """eq. (4.19): the index Omega_{1,Q}(qhat0) from PT(Q,m)."""
        K = self.K
        alpha = Fr(-3 * m, 2 * Q)
        chi00 = int(m + Q - self.CHID)
        corr = 0
        for Qp in range(0, math.floor(Q + K * (Fr(1, 2) - alpha)) + 1):
            for mp in range(-self.Cb(Qp), math.floor(m + Fr((Q - Qp) ** 2, 2 * K) + Fr(Q + Qp, 2)) + 1):
                if (Qp, mp) == (0, 0): continue
                pt = self.PT(Qp, mp)
                if pt == 0: continue
                chi = int(m - mp + Q + Qp - self.CHID)
                q0p = Fr(mp - m) - Fr((Qp - Q) ** 2, 2 * K) - Fr(Q + Qp, 2) + self.CHIDIV
                om = inner(Q - Qp, q0p)
                if om == 0: continue
                corr += (-1) ** (chi % 2) * chi * pt * om
        return sp.expand(sp.Rational((-1) ** (chi00 % 2), chi00) * (self.PT(Q, m) - corr))

    def kmin(self, rep, q0):
        for k in range(0, 60):
            Q = rep + self.K * k
            if Q > 0 and self.admissible(Q, self.m_of(Q, q0)): return k

    def _Ob(self, mu, q0):
        mu = self.norm(mu)
        if q0 > self.CHIDIV: return 0
        n = self.Delta(mu) - q0
        assert n.denominator == 1
        if n < 0: return 0
        vals = []
        for rep in sorted({mu, self.K - mu} - {0}) or [self.K]:
            Q = rep + self.K * self.kmin(rep, q0)
            vals.append(self.thm1(Q, self.m_of(Q, q0), self.Ob))
        num = [v for v in vals if not v.free_symbols]
        if num:
            if len(set(num)) != 1: raise ValueError(("inconsistent", mu, q0, vals))
            return num[0]
        return vals[0]

    def c(self, mu, n):
        return self.Ob(mu, self.Delta(mu) - n)

    def all_evaluations(self, mu, n, Qmax):
        """every admissible (sign, k) with Q <= Qmax: list of (Q, value)."""
        q0 = self.Delta(mu) - n
        out = []
        for rep in sorted({mu, self.K - mu} - {0}) or [self.K]:
            for k in range(0, 10):
                Q = rep + self.K * k
                if Q <= 0 or Q > Qmax: continue
                m = self.m_of(Q, q0)
                if self.admissible(Q, m):
                    out.append((Q, self.thm1(Q, m, self.Ob)))
        return out

    # ---------- inverse use: PT(d,m) from c's, and GV near Castelnuovo ----------
    def PT_from_c(self, d, m):
        """PT(d,m) from eq. (4.12); None unless admissible and numeric."""
        if not self.admissible(d, m): return None
        K = self.K
        alpha = Fr(-3 * m, 2 * d)
        tot = 0
        for Qp in range(0, math.floor(d + K * (Fr(1, 2) - alpha)) + 1):
            for mp in range(-self.Cb(Qp), math.floor(m + Fr((d - Qp) ** 2, 2 * K) + Fr(d + Qp, 2)) + 1):
                pt = 1 if (Qp, mp) == (0, 0) else (0 if Qp == 0 else self.PT(Qp, mp))
                if pt == 0: continue
                if isinstance(pt, sp.Basic) and pt.free_symbols: return None
                chi = int(m - mp + d + Qp - self.CHID)
                q0p = Fr(mp - m) - Fr((Qp - d) ** 2, 2 * K) - Fr(d + Qp, 2) + self.CHIDIV
                om = self.Ob(d - Qp, q0p)
                if isinstance(om, sp.Basic) and om.free_symbols: return None
                if om: tot += (-1) ** (chi % 2) * chi * pt * om
        return int(tot)

    def solve_top(self, d, gmin=None):
        """fill hv[(d,g)] from the Castelnuovo genus down, as far as Theorem 1 gives PT(d,m)."""
        got = []
        for m in range(-self.Cw(d), -self.Cw(d) + 60):
            g = 1 - m
            if gmin is not None and g < gmin: break
            pt = self.PT_from_c(d, m)
            if pt is None: break
            old = self.hv.get((d, g))
            self.hv[(d, g)] = 0
            try:
                rest = self.PT_GV(d, m)
            except KeyError:
                if old is None: del self.hv[(d, g)]
                else: self.hv[(d, g)] = old
                break
            ph = (-1) ** (m % 2) * self.phi(g, m)
            assert (pt - rest) % ph == 0
            val = (pt - rest) // ph
            got.append((g, val, old))
            self.hv[(d, g)] = val if old is None else old
        return got

    def set_DPT(self, v):
        self.DPT = v; self.Ob.cache_clear()

def load_mathematica_list(path, name):
    src = re.sub(r"\(\*.*?\*\)", "", open(path).read(), flags=re.S)
    i = src.index(name + " = {")
    j = src.index("};", i)
    return json.loads(src[i + len(name) + 3:j + 1].replace("{", "[").replace("}", "]"))
