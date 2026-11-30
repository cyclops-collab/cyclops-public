"""Depth-one mock modular h_2 of the quintic from its 36 polar coefficients (results/allpolar.json).

h_{2,mu} = h^mock_{2,mu} + h^(0)_{2,mu},  mu in Z/10, h_{2,-mu} = h_{2,mu}  (AFKP, arXiv:2312.12629, (2.36)-(2.40); mockk.py):
  h^mock_{2,mu} = (-1)^{mu+1} sum_{mu1=0}^{4} G_{mu-2mu1+5} h_{1,mu1} h_{1,mu-mu1},  G = V_5[H]/2,
  h^(0)_{2,mu}  = eta^{-164} sum_{l=0}^{5} f_l(E4,E6) D^l theta_mu,  f_l in M_{80-2l},  theta_mu = sum_{n in Z+mu/10} q^{5 n^2},
with no term below the Bogomolov bound (exponent < -35/6).  The 36 polar coefficients then over-determine h^(0) by one
(dimension 35, Alexandrov-Gaddam-Manschot-Pioline arXiv:2204.02207).
Usage: python3 mock2.py [N]  -> results/h2_X5.json (rational invariants Omegabar_{2,mu}(qhat0), N terms per component)"""
import os, sys, json
from fractions import Fraction as Fr
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mockk
import x5data as X
N = int(sys.argv[1]) if len(sys.argv) > 1 else 30
S = mockk.Series(N + 10)
K = 5
def h1(mu):
    mu %= 5; m = min(mu, 5 - mu)
    return (-X.E1[m], [Fr(x) for x in X.H1[m][:S.N]])
def h2mock(mu):
    tot = None
    for mu1 in range(5):
        f = S.mul(mockk.G(S, K, mu - 2 * mu1 + K), S.mul(h1(mu1), h1(mu - mu1)))
        f = S.scal((-1) ** ((mu + 1) % 2), f)
        tot = f if tot is None else S.add(tot, f)
    return tot
def basis(w):
    return [(a, (w - 4 * a) // 6) for a in range(w // 4 + 1) if (w - 4 * a) % 6 == 0]
def coeff(s, e):
    k = e - s[0]
    if k.denominator != 1 or k < 0 or k >= len(s[1]): return Fr(0) if k < 0 else None
    return s[1][int(k)]
TOP = Fr(35, 6)
pol = json.load(open(os.path.join(HERE, "results", "allpolar.json")))
POLAR = {}
for k, v in pol.items():
    qh = Fr(k.split("qh=")[1].split(",")[0]); mu = int(k.split("mu=")[1].rstrip("]"))
    POLAR[(mu, qh)] = Fr(v["J"])
def solve(rows, rhs):
    """exact Gaussian elimination; returns (solution, rank, residuals of the extra equations)."""
    n = len(rows[0]); M = [list(r) + [b] for r, b in zip(rows, rhs)]
    piv, r = [], 0
    for c in range(n):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]; M[r] = [x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    incons = [M[i][-1] for i in range(r, len(M)) if M[i][-1] != 0]
    x = [Fr(0)] * n
    for i, c in enumerate(piv): x[c] = M[i][-1]
    return x, r, incons, n - r


def main():
    eta = S.eta_power(-164)
    labels, pieces = [], {mu: [] for mu in range(6)}
    for mu in range(6):
        th = [S.theta(2, K, mu)]
        for l in range(1, 6): th.append(S.serre(th[-1], Fr(1, 2) + 2 * (l - 1)))
        for l in range(6):
            for a, b in basis(80 - 2 * l):
                if mu == 0: labels.append((l, a, b))
                pieces[mu].append(S.mul(eta, S.mul(S.mul(S.power(S.E4, a), S.power(S.E6, b)), th[l])))
    mock = {mu: h2mock(mu) for mu in range(6)}
    P = len(labels)
    rows, rhs, kinds = [], [], []
    for mu in range(6):
        e = min([p[0] for p in pieces[mu]] + [mock[mu][0]])
        while e < 0:
            row = [coeff(p, e) or Fr(0) for p in pieces[mu]]
            m = coeff(mock[mu], e) or Fr(0)
            if -e > TOP: rows.append(row); rhs.append(-m); kinds.append(("bog", mu, -e))
            else: rows.append(row); rhs.append(POLAR[(mu, -e)] - m); kinds.append(("polar", mu, -e))
            e += 1
    nb = sum(1 for k in kinds if k[0] == "bog"); npol = sum(1 for k in kinds if k[0] == "polar")
    x, rank, incons, free = solve(rows, rhs)
    print(f"parameters {P}, Bogomolov conditions {nb}, polar conditions {npol}, rank {rank}, free {free}, "
          f"inconsistent equations {len(incons)}")
    assert not incons and free == 0
    out = {}
    for mu in range(6):
        e0 = min([p[0] for p in pieces[mu]] + [mock[mu][0]])
        ser = []
        for k in range(N):
            e = e0 + k
            v = (coeff(mock[mu], e) or 0) + sum(c * (coeff(p, e) or 0) for c, p in zip(x, pieces[mu]))
            if -e <= TOP: ser.append((str(-e), str(v)))
        out[mu] = ser
    json.dump({"note": "Omegabar_{2,mu}(qhat0) of the quintic: h2 = h2mock + h2^(0), h2^(0) fitted to the 36 polar terms",
               "h2": out, "params": {f"f{l}:E4^{a}E6^{b}": str(c) for (l, a, b), c in zip(labels, x)}},
              open(os.path.join(HERE, "results", "h2_X5.json"), "w"), indent=1)
    for mu in range(6):
        print(mu, out[mu][:10])


if __name__ == "__main__":
    main()
