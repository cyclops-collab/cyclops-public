"""Enumerative input data for X_10 (degree-10 hypersurface in P(1,1,1,2,5)): H^3 = 1, c2.H = 34, chi = -288.

* PT(Q,m) = P_{m,beta}, beta.H = Q, from the GV invariants (plethystic formula of msw1.py via cydata.py).
  GV table: data/x10_gvfull_g105.json, the GV invariants of data/one-parameter/GVTables_X10.m (genus <= 105) in the
  JSON form read by cydata.py: complete through degree 16, degree 17 lacks g = 106, 107, 108.
* DT(Q,m) = I_{m,beta} from Z_DT = M(-q)^chi Z_PT.
* Omega_1(n): coefficients of h_1 = (203 E4^4 + 445 E4 E6^2)/(216 eta^35) = q^{-35/24} sum_n Omega_1(n) q^n
  (AFKPS, arXiv:2301.08066, eq. (5.11)).
* Omega_2bar(mu, qhat0): rational rank-2 D4-D2-D0 invariants of AFKP, arXiv:2312.12629 (closed form for X_10, mock.py).
"""
import math, os, sys
from fractions import Fraction as Fr
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cydata

# GV invariants complete for degrees < DLO; degrees DLO..DHI partially known, used when possible
# genus <= 105: degree 16 complete, degree 17 lacks g = 106..108
cydata.CYData(1, 34, -288, os.path.join(HERE, "data", "x10_gvfull_g105.json"), 17, 19, amax=420).export(globals())
NAME = "X10"
CHID = Fr(KAPPA, 6) + Fr(C2, 12)          # chi(O_D) = 3
E1 = (Fr(35, 24),)                         # largest qhat0 of h_1 (one sector)
E2 = (Fr(19, 6), Fr(35, 12))               # largest qhat0 of h_{2,mu}, mu = 0, 1


# ---------------- rank-1 D4-D2-D0 invariants (h_1)
NH1 = 200
@lru_cache(None)
def h1_coeffs():
    def sigma(k, n): return sum(d ** k for d in range(1, n + 1) if n % d == 0)
    N = NH1
    E4 = [1] + [240 * sigma(3, n) for n in range(1, N)]
    E6 = [1] + [-504 * sigma(5, n) for n in range(1, N)]
    def mul(a, b):
        c = [0] * N
        for i, x in enumerate(a):
            if x:
                for j in range(N - i): c[i + j] += x * b[j]
        return c
    E44 = mul(mul(E4, E4), mul(E4, E4)); E466 = mul(E4, mul(E6, E6))
    num = [Fr(203 * a + 445 * b, 216) for a, b in zip(E44, E466)]
    e = 35
    inv = [Fr(0)] * N; inv[0] = Fr(1)
    for n in range(1, N):
        inv[n] = Fr(sum(e * sigma(1, k) * inv[n - k] for k in range(1, n + 1)), n)
    out = [sum(num[i] * inv[n - i] for i in range(n + 1)) for n in range(N)]
    assert all(x.denominator == 1 for x in out)
    return tuple(int(x) for x in out)


def Omega1(mu, qhat0):
    """Omega_{1,mu}(qhat0) = coefficient of q^{-qhat0} in h_1 = q^{-35/24} sum_n h1_coeffs()[n] q^n (kappa = 1: mu = 0)."""
    n = Fr(35, 24) - qhat0
    assert n.denominator == 1 and mu == 0
    n = int(n)
    if n < 0: return 0
    if n >= NH1: raise Unknown(("Omega1", n))
    return h1_coeffs()[n]


# ---------------- rank-2 D4-D2-D0 invariants (h_2 of AFKP, mock modular)
@lru_cache(None)
def h2_series():
    import types
    path = os.path.join(HERE, "mock.py")               # mock.py with 80 terms instead of 40
    mock = types.ModuleType("mock")
    exec(compile(open(path).read().replace("\nN = 40 ", "\nN = 80 "), path, "exec"), mock.__dict__)
    assert mock.N == 80
    sys.modules["mock"] = mock
    from mock import scal, mul, power, E4, E6, add, eta_power, theta, serre, addany, anomaly, h1_series
    def P(*terms):
        out = None
        for c, a, b in terms:
            t = scal(Fr(c), mul(power(E4, a), power(E6, b)))
            out = t if out is None else add(out, t)
        return out
    h1 = h1_series(scal(Fr(1, 216), add(scal(203, power(E4, 4)), scal(445, mul(E4, power(E6, 2))))), 35)
    A = scal(Fr(1, 46438023168), P((5397523, 12, 0), (70149738, 9, 2), (-12112656, 6, 4), (-61127530, 3, 6), (-2307075, 0, 8)))
    B = scal(Fr(1, 1934917632), P((-10826123, 10, 1), (-14574207, 7, 3), (20196255, 4, 5), (5204075, 1, 7)))
    eta = eta_power(-100)
    an = anomaly(h1)
    out = {}
    for mu in (0, 1):
        th = theta(mu); dth = serre(th, Fr(1, 2))
        f = add(mul(mul(A, th), eta), mul(mul(B, dth), eta))
        out[mu] = addany(f, an[mu])
    return out


def Omega2bar(mu, qhat0):
    """rational index of AFKP: h_{2,mu} = sum Omega2bar(mu,qhat0) q^{-qhat0}."""
    off, coeffs = h2_series()[mu % 2]
    k = -qhat0 - off
    assert Fr(k).denominator == 1, (mu, qhat0, off)
    k = int(k)
    if k < 0: return 0
    if k >= len(coeffs) - 2: raise Unknown(("Omega2bar", mu, qhat0))
    return coeffs[k]


if __name__ == "__main__":
    print("h1:", h1_coeffs()[:6])
    print("PT(1,m):", [PT(1, m) for m in range(-1, 4)], " DT(1,m):", [DT(1, m) for m in range(-1, 4)])
    print("PT(2,m):", [PT(2, m) for m in range(-3, 3)], " DT(0,m):", [DT(0, m) for m in range(0, 4)])
    print("Omega2bar mu=0:", [Omega2bar(0, Fr(19, 6) - k) for k in range(4)])
    print("Omega2bar mu=1:", [Omega2bar(1, Fr(35, 12) - k) for k in range(4)])
