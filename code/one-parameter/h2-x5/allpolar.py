"""All 36 polar coefficients J_{d,j} of h_2 on the quintic from the closed formulas of S. Feyzbakhsh,
'The polar coefficients of divisor class 2H on the quintic' (quintic-2H-all-polar-terms.pdf, Section 1, eqs. (2), (3)).
J are the rational invariants (= our Omegabar); Omega = J - J(v/2)/4.  P = PT, R = DT, D_m = DT(0,m), L = PT(1,1).
Usage: python3 allpolar.py -> results/allpolar.json (compares with results/group12.json and Hecht's candidates)"""
import os, sys, json
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import x5data as X
P = lambda a, n: X.PT(a, n)
R = lambda a, n: X.DT(a, n) if a > 0 else D(n)
def D(m): return X.DT(0, m) if m >= 0 else 0
L = P(1, 1)
Dz = [D(m) for m in range(10)]
D2z = [sum(Dz[i] * Dz[k - i] for i in range(k + 1)) for k in range(10)]   # D(z)^2
F = Fr
J = {
 (0, 0): 15, (0, 1): -14 * D(1), (0, 2): 13 * D(2), (0, 3): -12 * D(3), (0, 4): 11 * D(4) + 9 * L ** 2 - 20 * D(1),
 (0, 5): 100 + 30 * D(1) ** 2 - 10 * D(5) - 8 * L * (P(1, 2) + R(1, 2)),
 (1, 0): 0, (1, 1): 0, (1, 2): -12 * R(1, 1), (1, 3): 11 * R(1, 2), (1, 4): -10 * R(1, 3),
 (1, 5): 9 * R(1, 4) + 7 * L * P(2, 1) + 10 * P(4, -1),
 (2, 0): 0, (2, 1): 0, (2, 2): 0, (2, 3): -10 * R(2, 1), (2, 4): 9 * R(2, 2),
 (2, 5): -8 * R(2, 3) - 6 * L * P(3, 0) + 10 * P(3, 1),
 (3, 0): 0, (3, 1): 0, (3, 2): 0, (3, 3): 9 * P(3, 0), (3, 4): -8 * R(3, 1) - F(15, 2) * P(2, 2) - F(21, 4) * L ** 2,
 (3, 5): 7 * R(3, 2) + 5 * R(7, -4) + F(10, 11) * P(13, -19) - 15 * D(1) * (R(2, 2) + P(3, 1)) - 25 * D(2) * R(2, 1)
         - 15 * R(2, 3) - 15 * L * R(1, 2),
 (4, 0): 0, (4, 1): 0, (4, 2): 9 * P(4, -2), (4, 3): -8 * R(4, -1) + 21 * L, (4, 4): 7 * R(4, 0) + 15 * (P(1, 3) + D(1) * P(1, 2)),
 (4, 5): -6 * R(4, 1) + 5 * R(6, -2) - F(5, 13) * P(14, -22) + 10 * D(1) * (P(4, 0) + R(1, 3)) + 30 * D(2) * R(1, 2)
         + 60 * D(3) * L + F(15, 2) * sum((p - 1) * P(1, p) * D2z[4 - p] for p in range(2, 5)),
 (5, -1): 0, (5, 0): F(-155, 4), (5, 1): 9 * P(5, -4), (5, 2): -8 * R(5, -3) + 66 * D(2) + 31 * D(1) ** 2,
 (5, 3): 7 * R(5, -2) - 49 * D(3) - 42 * D(1) * D(2),
 (5, 4): -6 * R(5, -1) + F(75, 2) * D(4) + F(57, 2) * D(1) * D(3) + F(51, 4) * D(2) ** 2 + 24 * D(1) - 18 * L ** 2,
}
HALF = {(3, 4): 3 * L, (5, 0): 5, (5, 2): -4 * D(1), (5, 4): 3 * D(2)}
# consistency of the stated identities
assert F(-31 * P(5, -5), 8) == F(-155, 4) and 9 * P(5, -4) == 54 * D(1)
HECHT = {(3, 4): F(-14310768375, 4), (3, 5): 548933500750, (4, 3): -18293625, (4, 4): 28015012000,
         (4, 5): -6018459251750, (5, 3): 460250, (5, 4): -439524971175}
ours = json.load(open(os.path.join(HERE, "results", "group12.json")))
out = {}
for (d, j), v in sorted(J.items()):
    v = F(v); qh = F(35, 6) - j - F(d * d, 20)
    om = v - F(HALF.get((d, j), 0), 4)
    k = f"Om2[qh={qh},mu={d}]"
    o = ours.get(k); h = HECHT.get((d, j))
    tag = ("= ours" if o is not None and F(o) == v else "DIFFERS from ours " + str(o) if o is not None else
           ("= Hecht" if h is not None and F(h) == v else "differs from Hecht " + str(h)))
    print(f"(d,j)=({d},{j}) qh={qh}: J = {v}   Omega = {om}   [{tag}]")
    out[k] = {"d": d, "j": j, "J": str(v), "Omega": str(om), "check": tag}
json.dump(out, open(os.path.join(HERE, "results", "allpolar.json"), "w"), indent=1)
