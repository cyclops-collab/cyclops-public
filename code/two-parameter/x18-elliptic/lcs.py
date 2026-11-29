"""
Periods at the large complex structure point z1 = z2 = 0 (Frobenius method), mirror map and
genus-0 Gopakumar-Vafa invariants.

varpi(rho; z) = z^rho sum_n c(n + rho)/c(rho) z^n = exp(rho.L) sum_alpha rho^alpha S_alpha(z),
L_a = log z_a.  t~_a = log q_a = L_a + S_{e_a}/S_0 (no 2 pi i).
"""
from math import factorial
from flint import fmpq, fmpq_poly
from series2 import Ser2, compose2
import model

DMAX = 3


# ------------------------------------------------------------ truncated polynomials in rho
def pmul(p, q, D=DMAX):
    r = {}
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            if i + j + k + l <= D:
                key = (i + k, j + l)
                r[key] = r.get(key, fmpq(0)) + a * b
    return {k: v for k, v in r.items() if v != 0}


def plin(c0, u, D=DMAX):
    """c0 + u1 rho1 + u2 rho2"""
    p = {}
    if c0 != 0:
        p[(0, 0)] = fmpq(c0)
    if u[0]:
        p[(1, 0)] = fmpq(u[0])
    if u[1]:
        p[(0, 1)] = fmpq(u[1])
    return p


def pinv(p, D=DMAX):
    c0 = p[(0, 0)]
    x = {k: -v / c0 for k, v in p.items() if k != (0, 0)}
    r = {(0, 0): fmpq(1)}
    term = {(0, 0): fmpq(1)}
    for _ in range(D):
        term = pmul(term, x, D)
        for k, v in term.items():
            r[k] = r.get(k, fmpq(0)) + v
    return {k: v / c0 for k, v in r.items() if v != 0}


def gamma_ratio(m, u, sign, D=DMAX):
    """[Gamma(1 + m + y)/Gamma(1 + y)]^sign with y = u.rho, as truncated polynomial."""
    if m == 0:
        return {(0, 0): fmpq(1)}
    if m > 0:
        P = {(0, 0): fmpq(1)}
        for k in range(1, m + 1):
            P = pmul(P, plin(k, u), D)
        return P if sign > 0 else pinv(P, D)
    # m < 0: Gamma(1+y+m)/Gamma(1+y) = 1/[y (y-1) ... (y+m+1)]
    Q = {(0, 0): fmpq(1)}
    for k in range(m + 1, 1):
        Q = pmul(Q, plin(k, u), D)
    if sign < 0:
        return Q
    raise ValueError("pole in numerator")


def frobenius_coeffs(N1, N2, D=DMAX):
    """S[alpha] : Ser2 in (z1, z2), box N1 x N2, alpha = (i, j) with i + j <= D."""
    rows = {}
    for n1 in range(N1):
        for n2 in range(N2):
            p = {(0, 0): fmpq(1)}
            for (m, u, s) in model.frob_factors(n1, n2):
                p = pmul(p, gamma_ratio(m, u, s, D), D)
            rows[(n1, n2)] = p
    S = {}
    for i in range(D + 1):
        for j in range(D + 1 - i):
            S[(i, j)] = Ser2.from_dict({(n1, n2): rows[(n1, n2)].get((i, j), 0)
                                        for n1 in range(N1) for n2 in range(N2)}, N1, N2)
    return S


class LCS:
    """Periods, mirror map and genus-0 data at the LCS point, box truncation z1^N1 z2^N2."""

    def __init__(self, N1=9, N2=9):
        self.N1, self.N2 = N1, N2
        self.S = frobenius_coeffs(N1, N2)
        S = self.S
        self.w0 = S[(0, 0)]
        self.inv_w0 = self.w0.inv()
        # sigma_a = S_{e_a}/S_0  (t~_a = L_a + sigma_a)
        self.sigma = [S[(1, 0)] * self.inv_w0, S[(0, 1)] * self.inv_w0]
        self._mirror()

    def _mirror(self):
        N1, N2 = self.N1, self.N2
        z1 = Ser2.from_dict({(1, 0): 1}, N1, N2)
        z2 = Ser2.from_dict({(0, 1): 1}, N1, N2)
        # q_a = z_a exp(sigma_a(z)) ; invert: z_a = q_a exp(-sigma_a(z(q)))
        self.q_of_z = [z1 * self.sigma[0].exp0(), z2 * self.sigma[1].exp0()]
        Z1, Z2 = z1, z2
        for _ in range(N1 + N2 + 2):
            s1 = compose2(self.sigma[0], Z1, Z2)
            s2 = compose2(self.sigma[1], Z1, Z2)
            nZ1 = z1 * (-s1).exp0()
            nZ2 = z2 * (-s2).exp0()
            if all(nZ1.coef(i, j) == Z1.coef(i, j) and nZ2.coef(i, j) == Z2.coef(i, j)
                   for i in range(N1) for j in range(N2)):
                break
            Z1, Z2 = nZ1, nZ2
        self.z_of_q = [Z1, Z2]   # as series in (q1, q2)

    def to_q(self, f):
        """series in z -> series in q."""
        return compose2(f, self.z_of_q[0], self.z_of_q[1])

    def theta(self, f, i):
        return f.theta_a() if i == 0 else f.theta_b()

    def jacobian(self):
        """J[a][i] = theta_i t~^a = delta + theta_i sigma_a."""
        J = [[None, None], [None, None]]
        for a in range(2):
            for i in range(2):
                J[a][i] = self.theta(self.sigma[a], i) + (1 if a == i else 0)
        return J

    def genus0_inst(self):
        """I_a(q) = (1/2) kappa_abc [(1+delta_bc) S_bc/S_0 - sigma_b sigma_c] (as series in q)."""
        S = self.S
        idx = {(0, 0): (2, 0), (1, 1): (0, 2), (0, 1): (1, 1), (1, 0): (1, 1)}
        out = []
        for a in range(2):
            acc = Ser2.zero(self.N1, self.N2)
            for b in range(2):
                for c in range(2):
                    k = model.kappa(a, b, c)
                    if k == 0:
                        continue
                    sbc = S[idx[(b, c)]] * self.inv_w0
                    term = sbc.scale(1 + (1 if b == c else 0)) - self.sigma[b] * self.sigma[c]
                    acc = acc + term.scale(fmpq(k, 2))
            out.append(self.to_q(acc))
        return out

    def gv0(self, dmax1=None, dmax2=None):
        """n^0_{(d1,d2)} from I_a = sum_beta n_beta beta_a Li_2(q^beta)."""
        I = self.genus0_inst()
        dmax1 = self.N1 - 1 if dmax1 is None else dmax1
        dmax2 = self.N2 - 1 if dmax2 is None else dmax2
        n = {}
        for tot in range(1, dmax1 + dmax2 + 1):
            for d1 in range(0, dmax1 + 1):
                d2 = tot - d1
                if d2 < 0 or d2 > dmax2:
                    continue
                a = 0 if d1 > 0 else 1
                da = d1 if a == 0 else d2
                val = I[a].coef(d1, d2)
                # subtract multicovers m > 1: n_{beta/m} (beta_a/m) / m^2
                for m in range(2, tot + 1):
                    if d1 % m == 0 and d2 % m == 0:
                        val -= n[(d1 // m, d2 // m)] * fmpq(da // m) / (m * m)
                n[(d1, d2)] = val / da
        return n
