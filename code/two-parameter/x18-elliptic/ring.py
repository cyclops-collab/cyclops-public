"""
Special polynomial ring of Alim-Laenge / Alim-Scheidegger-Yau-Zhou (arXiv:0708.2886, 1205.1784 sec. 3)
in the log-coordinates x_i = log z_i (theta_i = z_i d/dz_i; all tensors are taken in these coordinates,
which turns the z_i z_j / z_k rescaled quantities of ASYZ into honest tensors).

Generators (tilded, ASYZ (3.11)):  S^{11}, S^{12}, S^{22}, S^1, S^2, S, K_1, K_2.
Derivative rules (ASYZ (3.13), checked here against the holomorphic limits):
  th_i S^{jk} = C_imn S^mj S^nk + d^j_i S^k + d^k_i S^j - s^j_im S^mk - s^k_im S^mj + h^jk_i
  th_i S^j    = C_imn S^mj S^n + 2 d^j_i S - s^j_im S^m - h_ik S^kj + h^j_i
  th_i S      = 1/2 C_imn S^m S^n - h_ij S^j + h_i
  th_i K_j    = K_i K_j - C_ijn S^mn K_m + s^m_ij K_m - C_ijk S^k + h_ij
Christoffel symbols: Gamma^l_ij = d^l_i K_j + d^l_j K_i - C_ijk S^kl + s^l_ij.
"""
from ratfun import RF

NV = 8
S2IDX = {(0, 0): 0, (0, 1): 1, (1, 0): 1, (1, 1): 2}
NAMES = ["S11", "S12", "S22", "S1", "S2", "S", "K1", "K2"]


def ev(i):
    e = [0] * NV
    e[i] = 1
    return tuple(e)


ONE = tuple([0] * NV)


def eadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


class RP:
    """Polynomial in the 8 generators with RF coefficients."""
    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {} if t is None else t

    @staticmethod
    def const(c):
        if not isinstance(c, RF):
            c = RF(c)
        return RP({ONE: c}) if not c.is_zero() else RP()

    @staticmethod
    def var(i, c=None):
        return RP({ev(i): RF(1) if c is None else c})

    def copy(self):
        return RP(dict(self.t))

    def __add__(self, o):
        if not isinstance(o, RP):
            o = RP.const(o)
        r = dict(self.t)
        for k, v in o.t.items():
            if k in r:
                s = r[k] + v
                if s.is_zero():
                    del r[k]
                else:
                    r[k] = s
            else:
                r[k] = v
        return RP(r)

    __radd__ = __add__

    def __neg__(self):
        return RP({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        if not isinstance(o, RP):
            o = RP.const(o)
        return self + (-o)

    def scale(self, c):
        if not isinstance(c, RF):
            c = RF(c)
        if c.is_zero():
            return RP()
        return RP({k: v * c for k, v in self.t.items()})

    def __mul__(self, o):
        if not isinstance(o, RP):
            return self.scale(o)
        r = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = eadd(k1, k2)
                p = v1 * v2
                if k in r:
                    r[k] = r[k] + p
                else:
                    r[k] = p
        return RP({k: v for k, v in r.items() if not v.is_zero()})

    __rmul__ = __mul__

    def reduce(self):
        out = {}
        for k, v in self.t.items():
            v = v.reduce()
            if not v.is_zero():
                out[k] = v
        return RP(out)

    def deriv(self, i):
        r = {}
        for k, v in self.t.items():
            if k[i] > 0:
                kk = list(k)
                kk[i] -= 1
                r[tuple(kk)] = v * k[i]
        return RP(r)

    def kdeg_part(self, a1, a2):
        """part with K1^a1 K2^a2, with the K's stripped."""
        r = {}
        for k, v in self.t.items():
            if k[6] == a1 and k[7] == a2:
                r[k[:6] + (0, 0)] = v
        return RP(r)

    def max_kdeg(self):
        return max((k[6] + k[7] for k in self.t), default=0)

    def nterms(self):
        return len(self.t)


def integrate(derivs):
    """Given dF/dS^{11}, dF/dS^{12}, dF/dS^{22}, dF/dS^1, dF/dS^2, dF/dS (RPs without K), return F
    (without constant term).  Each monomial is integrated w.r.t. its first variable present."""
    F = {}
    for v in range(6):
        for k, c in derivs[v].t.items():
            assert k[6] == 0 and k[7] == 0
            kk = list(k)
            kk[v] += 1
            # only take the monomial from the first variable it contains
            first = next(i for i in range(6) if kk[i] > 0)
            if first != v:
                continue
            key = tuple(kk)
            F[key] = c * RF(1) * (1 / __import__("flint").fmpq(kk[v]))
    return RP(F)


class Ring:
    """Holds the holomorphic data (C, s, h) and implements theta-derivatives of ring elements."""

    def __init__(self, C, s, h2, h1, h0, hK):
        # C[(i,j,k)] RF; s[l][i][j] RF (x-coordinates); h2[i][(j,k)] = h^{jk}_i ; h1[i][j] = h^j_i ;
        # h0[i] = h_i ; hK[i][j] = h_ij
        self.C, self.s, self.h2, self.h1, self.h0, self.hK = C, s, h2, h1, h0, hK
        self._build_rules()

    def _c(self, x):
        return x if isinstance(x, RF) else RF(x)

    def S2(self, j, k):
        return RP.var(S2IDX[(j, k)])

    def _build_rules(self):
        C, s = self.C, self.s
        S2 = lambda j, k: RP.var(S2IDX[(j, k)])
        S1 = lambda j: RP.var(3 + j)
        S0 = RP.var(5)
        K = lambda j: RP.var(6 + j)
        self.rules = [[None] * NV for _ in range(2)]
        for i in range(2):
            # S^{jk}
            for (j, k), v in ((( 0, 0), 0), ((0, 1), 1), ((1, 1), 2)):
                r = RP.const(self.h2[i][(j, k)])
                for m in range(2):
                    for n in range(2):
                        r = r + (S2(m, j) * S2(n, k)).scale(C[(i, m, n)])
                if i == j:
                    r = r + S1(k)
                if i == k:
                    r = r + S1(j)
                for m in range(2):
                    r = r - S2(m, k).scale(s[j][i][m]) - S2(m, j).scale(s[k][i][m])
                self.rules[i][v] = r
            # S^j
            for j in range(2):
                r = RP.const(self.h1[i][j])
                for m in range(2):
                    for n in range(2):
                        r = r + (S2(m, j) * S1(n)).scale(C[(i, m, n)])
                if i == j:
                    r = r + S0.scale(2)
                for m in range(2):
                    r = r - S1(m).scale(s[j][i][m])
                for k in range(2):
                    r = r - S2(k, j).scale(self.hK[i][k])
                self.rules[i][3 + j] = r
            # S
            r = RP.const(self.h0[i])
            for m in range(2):
                for n in range(2):
                    r = r + (S1(m) * S1(n)).scale(C[(i, m, n)] * RF(1) * __import__("flint").fmpq(1, 2))
            for j in range(2):
                r = r - S1(j).scale(self.hK[i][j])
            self.rules[i][5] = r
            # K_j
            for j in range(2):
                r = K(i) * K(j) + RP.const(self.hK[i][j])
                for m in range(2):
                    for n in range(2):
                        r = r - (S2(m, n) * K(m)).scale(C[(i, j, n)])
                    r = r + K(m).scale(s[m][i][j])
                for k in range(2):
                    r = r - S1(k).scale(C[(i, j, k)])
                self.rules[i][6 + j] = r

    def theta(self, P, i):
        out = RP({k: v.theta(i) for k, v in P.t.items()})
        out = RP({k: v for k, v in out.t.items() if not v.is_zero()})
        for var in range(NV):
            d = P.deriv(var)
            if d.t:
                out = out + d * self.rules[i][var]
        return out

    def gamma(self, l, i, j):
        """Gamma^l_ij as ring element."""
        r = RP.const(self.s[l][i][j])
        if l == i:
            r = r + RP.var(6 + j)
        if l == j:
            r = r + RP.var(6 + i)
        for k in range(2):
            r = r - RP.var(S2IDX[(k, l)]).scale(self.C[(i, j, k)])
        return r

    def cov1(self, F, n):
        """D_k F for F in L^n (scalar): list over k."""
        return [self.theta(F, k) + (RP.var(6 + k) * F).scale(n) for k in range(2)]

    def cov2(self, Fk, n):
        """D_j F_k for F_k in L^n (x) T*: dict (j, k) (j <= k)."""
        out = {}
        for j in range(2):
            for k in range(j, 2):
                r = self.theta(Fk[k], j) + (RP.var(6 + j) * Fk[k]).scale(n)
                for m in range(2):
                    r = r - self.gamma(m, j, k) * Fk[m]
                out[(j, k)] = r
        return out
