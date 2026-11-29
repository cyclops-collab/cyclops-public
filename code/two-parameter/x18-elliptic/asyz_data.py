"""
Holomorphic data of the special polynomial ring in the gauge of Alim-Scheidegger-Yau-Zhou,
arXiv:1205.1784 sec. 4.1 (their "multiply lower indices by z_i, divide by upper" convention = tensors in
x_i = log z_i, except that s^k_ij picks up the inhomogeneous term d^k_i d^k_j of the connection).
Index 0 = their 1 (fiber), index 1 = their 2 (base).
"""
import sympy as sp
from flint import fmpq
from ratfun import RF

z1, z2 = sp.symbols("z1 z2")
D1 = (1 - 432 * z1) ** 3 - (432 * z1) ** 3 * 27 * z2
D2 = 1 + 27 * z2
D3 = 1 - 432 * z1

# Yukawa couplings hat C_ijk = z_i z_j z_k C_ijk (verified against the periods, see checks.py)
C_SYM = {(0, 0, 0): 9 / D1, (0, 0, 1): 3 * D3 / D1, (0, 1, 1): D3 ** 2 / D1,
         (1, 1, 1): 9 * z2 * (D3 ** 3 + (432 * z1) ** 3) / (D1 * D2)}

# ASYZ (4.1): hat s^1_11 = -2, hat s^1_12 = -1/3, hat s^1_22 = 0, hat s^2_11 = hat s^2_12 = 0, hat s^2_22 = -4/3
S_HAT = {(0, 0, 0): sp.Rational(-2), (0, 0, 1): sp.Rational(-1, 3), (0, 1, 1): 0,
         (1, 0, 0): 0, (1, 0, 1): 0, (1, 1, 1): sp.Rational(-4, 3)}      # key (l, i, j), symmetric in i, j

# ASYZ (4.2)-(4.5)
H2_SYM = {(0, (0, 0)): sp.Rational(1, 9) - 48 * z1 + sp.Rational(5, 6) * z2 - 540 * z1 * z2,
          (0, (0, 1)): -sp.Rational(5, 108) - sp.Rational(5, 4) * z2 + 20 * z1 + 540 * z1 * z2,
          (0, (1, 1)): -60 * z1 * (1 + 27 * z2),   # ASYZ print (1 - 27 z2): sign typo
          (1, (0, 0)): -60 * z1 * z2,
          (1, (0, 1)): sp.Rational(1, 9) + sp.Rational(5, 12) * z2 - 48 * z1,
          (1, (1, 1)): -sp.Rational(23, 54) + 40 * z1 - sp.Rational(5, 2) * z2 - 540 * z1 * z2}
H1_SYM = {(0, 0): sp.Rational(155, 27) * z1 - sp.Rational(25, 1296) * z2 + 50 * z1 * z2,
          (0, 1): 0,
          (1, 0): -sp.Rational(5, 18) * z2 + 120 * z1 * z2,
          (1, 1): sp.Rational(155, 27) * z1 + sp.Rational(1055, 1296) * z2 + 50 * z1 * z2}
H0_SYM = {0: sp.Rational(25, 23328), 1: -sp.Rational(50, 3) * z1 * z2}
HK_SYM = {(0, 0): sp.Rational(5, 36), (0, 1): sp.Rational(5, 108), (1, 0): sp.Rational(5, 108), (1, 1): 0}


def rf(e):
    return RF.from_sympy(e)


def s_x():
    """s^l_ij in x-coordinates: hat s + delta^l_i delta^l_j.  s[l][i][j]."""
    s = [[[None] * 2 for _ in range(2)] for _ in range(2)]
    for l in range(2):
        for i in range(2):
            for j in range(2):
                key = (l, min(i, j), max(i, j))
                v = S_HAT[key] + (1 if (i == l and j == l) else 0)
                s[l][i][j] = rf(v)
    return s


def data_asyz():
    C = {}
    for (i, j, k) in [(a, b, c) for a in range(2) for b in range(2) for c in range(2)]:
        C[(i, j, k)] = rf(C_SYM[tuple(sorted((i, j, k)))])
    h2 = [{jk: rf(H2_SYM[(i, jk)]) for jk in [(0, 0), (0, 1), (1, 1)]} for i in range(2)]
    for i in range(2):
        h2[i][(1, 0)] = h2[i][(0, 1)]
    h1 = [[rf(H1_SYM[(i, j)]) for j in range(2)] for i in range(2)]
    h0 = [rf(H0_SYM[i]) for i in range(2)]
    hK = [[rf(HK_SYM[(i, j)]) for j in range(2)] for i in range(2)]
    return {"C": C, "s": s_x(), "h2": h2, "h1": h1, "h0": h0, "hK": hK}
