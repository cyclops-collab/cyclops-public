"""The 25 'direct' polar terms of h_2 on the quintic (Group I of the h2-X5 note by S. Feyzbakhsh, Table 2 there):
Omega(v_{D,j}) = P_{D,j} + B_{D,j}, v_{D,j} = (0, 2, D, 5/3 - j), mu = D, qhat0 = 35/6 - j - D^2/20,
evaluated with the DT/PT invariants of degree <= 4 and the three wall moduli terms.
The invariants are the rational ones (Omegabar): (5,0) contains the rational Kronecker invariant.
Usage: python3 group1.py  -> results/group1.json"""
import os, sys, json
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import x5data as X
DT, PT = X.DT, X.PT
chi = -200
a = 5                                        # h^0(O_X(H))
G = (-1) ** 12 * chi * 20                    # chi_top(X) chi_top(Gr(3,6))
OmK5_22 = Fr(-a ** 3, 2) + a ** 2 - Fr(a, 4)  # rational 5-Kronecker invariant (2,2): -155/4 (kronecker.py 5 2 2)
M = (-1) ** 15 * chi * 6 * 9                 # chi_top(X) chi_top(Gr(2,4)) chi_top(P^8)
def C00(j): return (-1) ** j * (15 - j) * DT(0, j)
V = {
 (0, 0): 15, (0, 1): C00(1), (0, 2): C00(2), (0, 3): C00(3), (0, 4): C00(4) + 9 * DT(1, 1) * PT(1, 1) + G,
 (1, 0): 0, (1, 1): 0, (1, 2): -12 * PT(1, 1), (1, 3): 11 * (PT(1, 2) + DT(0, 1) * PT(1, 1)),
 (1, 4): -10 * (PT(1, 3) + DT(0, 1) * PT(1, 2) + DT(0, 2) * PT(1, 1)),
 (2, 0): 0, (2, 1): 0, (2, 2): 0, (2, 3): -10 * PT(2, 1), (2, 4): 9 * (PT(2, 2) + DT(0, 1) * PT(2, 1)),
 (3, 0): 0, (3, 1): 0, (3, 2): 0, (3, 3): 9 * PT(3, 0),
 (4, 0): 0, (4, 1): 0, (4, 2): 9 * PT(4, -2),
 (5, -1): 0, (5, 0): OmK5_22, (5, 1): M,
}
assert C00(0) == 15
def label(D, j): return Fr(35, 6) - j - Fr(D * D, 20), D
out = {}
for (D, j), v in V.items():
    qh, mu = label(D, j)
    out[f"Om2[qh={qh},mu={mu}]"] = str(Fr(v))
if __name__ == "__main__":
    for (D, j), v in V.items():
        qh, mu = label(D, j); print(f"(D,j)=({D},{j})  mu={mu}  qhat0={qh}:  Omegabar = {Fr(v)}")
    print("inputs: DT(0,1..4) =", [DT(0, k) for k in range(1, 5)], " DT(1,1) =", DT(1, 1),
          " PT(1,1..3) =", [PT(1, k) for k in (1, 2, 3)], " PT(2,1), PT(2,2) =", PT(2, 1), PT(2, 2),
          " PT(3,0) =", PT(3, 0), " PT(4,-2) =", PT(4, -2))
    json.dump(out, open(os.path.join(HERE, "results", "group1.json"), "w"), indent=1)
