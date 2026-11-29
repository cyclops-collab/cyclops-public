"""
Model data for X_18(1,1,1,6,9): the elliptic fibration over P^2 (resolved degree-18 hypersurface).

Charge vectors (Hosono-Klemm-Theisen-Yau; Candelas-Font-Katz-Morrison hep-th/9403187;
Alim-Scheidegger-Yau-Zhou arXiv:1205.1784 eq. (2.2)):
        x0  x1 x2 x3 x4 x5 x6
  l1 = (-6;  3, 2, 1, 0, 0, 0)    (fiber class, dual to J1 = H = 3L + E)
  l2 = ( 0;  0, 0,-3, 1, 1, 1)    (line in the base P^2, dual to J2 = L)

Index 1 = fiber direction (z1, t1, d1), index 2 = base direction (z2, t2, d2).
"""
from flint import fmpq

# triple intersections kappa_{abc} = J_a J_b J_c (CFKM sec. 2: H^3=9, H^2 L=3, H L^2=1, L^3=0)
KAPPA = {}
for (a, b, c), v in {(0, 0, 0): 9, (0, 0, 1): 3, (0, 1, 1): 1, (1, 1, 1): 0}.items():
    for p in {(a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)}:
        KAPPA[p] = v


def kappa(a, b, c):
    return KAPPA[(a, b, c)]


C2J = (102, 36)       # c2.J1 = c2.H = 102, c2.J2 = c2.L = 36  (CFKM sec. 2.2)
CHI = -540            # Euler characteristic
H11 = 2


def frob_factors(n1, n2):
    """Gamma-function data of c(n) = (6n1)! / ((3n1)! (2n1)! (n1-3n2)! (n2!)^3):
    list of (m, (u1, u2), sign) meaning Gamma(1 + m + u.rho)^sign / Gamma(1 + u.rho)^sign."""
    return [(6 * n1, (6, 0), +1), (3 * n1, (3, 0), -1), (2 * n1, (2, 0), -1),
            (n1 - 3 * n2, (1, -3), -1), (n2, (0, 1), -1), (n2, (0, 1), -1), (n2, (0, 1), -1)]
