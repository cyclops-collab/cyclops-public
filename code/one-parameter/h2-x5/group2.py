"""Group II polar terms of h_2 on the quintic (h2-X5 note by S. Feyzbakhsh, Sections 4-6): framed rank -1 class
O_X(-n) - v, Omega(v_{D,j}) = (-1)^{N+1}/N [PT(Q,m) + S1 + S11 + R2 (- Omega_K5(4,3) for (0,5))], Q = D + 10(n+1).

The index sets of S1 are recomputed from the general formulas of Section 4.2 and compared with the lists printed in
Section 5; the multiplicities of S11 and R2 are recomputed from the Euler form and compared with the printed ones.
PT(Q,m) for Q >= 30 needs GV invariants of genus > 83 in degree Q: these are completed by the rank -1 theorem with
r = 1 (genrank_x5.complete_degree; only h_1 and, where needed, the Group I terms enter).
Usage: python3 group2.py   -> results/group2.json
"""
import os, sys, json, math
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault("RANGE", "improved")
import genrank_x5 as GR
import x5data as X
PT = X.PT
G1 = {k: Fr(v) for k, v in json.load(open(os.path.join(HERE, "results", "group1.json"))).items()}
OmK5_43 = 3685                                  # (-1)^36 chi_top(M^st_K5(4,3)), kronecker.py 5 4 3

def eps(k): return (-1) ** (k % 2) * k
def H(T, chi):
    """H_T[chi] = Omega(0, 1, T, chi - 25/6): coefficient of h_1."""
    T = Fr(T); e = Fr(chi) - Fr(25, 6)
    v = GR.leaf(1, T, e)
    return v.get("", Fr(0))
def Om2(D, j):
    """Omega(v_{D,j}), v = (0,2,D,5/3-j), from the Group I values (zero above the top)."""
    qh = Fr(35, 6) - j - Fr(D * D, 20)
    mu = (-D) % 10; mu = min(mu, 10 - mu)
    if qh > Fr(35, 6): return Fr(0)
    k = f"Om2[qh={qh},mu={mu}]"
    if k in G1: return G1[k]
    raise KeyError(k)
def L(h): return max(-math.floor(Fr(h * h + 5 * h, 10)), Fr(h * (3 - h), 2))
def eta(T):
    t = Fr(T) % 5
    return {Fr(1, 2): Fr(12, 5), Fr(9, 2): Fr(12, 5), Fr(3, 2): Fr(8, 5), Fr(7, 2): Fr(8, 5), Fr(5, 2): Fr(0)}[t]

# printed data (Section 5): n, S1 index sets {h: (p-, p+)}, S11 terms (coefficient, T1, chi1, T2, chi2), R2 terms
CASES = {
 (5, 2): dict(n=1, S1={0: (0, 0), 1: (1, 16), 2: (1, 11), 3: (0, 7), 4: (-2, 4), 5: (-5, 2), 6: (-6, -3), 7: (-8, -7),
                       8: (-10, -10), 9: (-12, -12), 10: (-15, -13)},
              S11=[(80, Fr(5, 2), 3, Fr(5, 2), 5), (Fr(81, 2), Fr(5, 2), 4, Fr(5, 2), 4)], R2=[]),
 (0, 5): dict(n=2, S1={0: (0, 0), 1: (1, 28), 2: (1, 22), 3: (0, 17), 4: (-2, 13), 5: (-5, 10), 6: (-6, 4), 7: (-8, -1),
                       8: (-10, -5), 9: (-12, -8), 10: (-15, -10), 11: (-17, -15), 12: (-20, -19), 13: (-23, -22),
                       14: (-25, -24)},
              S11=[(96, Fr(-3, 2), 2, Fr(3, 2), 3), (105, Fr(-3, 2), 3, Fr(3, 2), 2)], R2=[(24, 1, 1, (1, 2))]),
 (1, 5): dict(n=2, S1={0: (0, 0), 1: (1, 32), 2: (1, 25), 3: (0, 19), 4: (-2, 14), 5: (-5, 10), 6: (-6, 7), 7: (-8, 1),
                       8: (-10, -4), 9: (-12, -8), 10: (-15, -11), 11: (-17, -13), 12: (-20, -18), 13: (-23, -22),
                       14: (-26, -25), 15: (-27, -27)},
              S11=[(-102, Fr(-3, 2), 3, Fr(5, 2), 2), (-144, Fr(-1, 2), 2, Fr(3, 2), 3)],
              R2=[(26, 1, 1, (0, 2)), (-27, 1, 2, (0, 1)), (28, 1, 3, (0, 0))]),
 (2, 5): dict(n=2, S1={0: (0, 0), 1: (1, 33), 2: (1, 29), 3: (0, 22), 4: (-2, 16), 5: (-5, 11), 6: (-6, 7), 7: (-8, 4),
                       8: (-10, -2), 9: (-12, -7), 10: (-15, -11), 11: (-17, -14), 12: (-20, -16), 13: (-23, -21),
                       14: (-26, -25), 15: (-29, -28)},
              S11=[(133, Fr(-1, 2), 1, Fr(5, 2), 4), (144, Fr(-1, 2), 2, Fr(5, 2), 3), (192, Fr(1, 2), 2, Fr(3, 2), 3)],
              R2=[(28, 1, 1, (1, 2)), (26, 2, 1, (0, 0))]),
}
# framing data of the other seven Group II classes (Section 5): (D,j) -> (n, Q, m)
OTHERS = {(3, 4): (2, 33, -83), (3, 5): (2, 33, -82), (4, 3): (2, 34, -88), (4, 4): (2, 34, -87), (4, 5): (2, 34, -86),
          (5, 3): (2, 35, -92), (5, 4): (2, 35, -91)}

def framing(D, j, n):
    delta = j + Fr(D * D, 20)
    Q = D + 10 * (n + 1)
    m = delta - Q - Fr(Q * Q, 20)
    assert m.denominator == 1
    N = 5 * n * n + n * D + 10 - j
    lam = Fr(3, 2) + Fr(3 * Q, 40) - Fr(3, 2) * delta / Q
    return Q, int(m), N, lam

def evaluate(D, j, c):
    n = c["n"]; Q, m, N, lam = framing(D, j, n)
    kap = 5 - m - Q
    # S1: index sets from the general formulas
    S1 = Fr(0); sets = {}
    h = 0
    while Fr(Q - h, 5) + Fr(1, 2) > lam:
        pm = 0 if h == 0 else max(L(h), math.ceil(Fr(2 * h * h - 2 * Q * h + 5 * h, 15)))
        pp = 0 if h == 0 else math.floor(m + Fr((Q - h) ** 2, 10) + Fr(Q + h, 2) - eta(Fr(Q) + Fr(5, 2) - h))
        if pm <= pp: sets[h] = (int(pm), int(pp))
        h += 1
    assert sets == c["S1"], ((D, j), sets)
    for h, (pm, pp) in sets.items():
        T = D + 5 * n + Fr(5, 2) - h
        for p in range(pm, pp + 1):
            chi = 5 - j + p + (n + 1) * h - Fr(5 * n * (n + 1), 2)
            S1 += eps(int(kap + p - h)) * H(T, chi) * PT(h, p)
    # S11: multiplicities from the Euler form
    S11 = Fr(0)
    for coef, T1, c1, T2, c2 in c["S11"]:
        C1 = c1 + n * T1 + Fr(5 * n * n, 2); C2 = c2 + n * T2 + Fr(5 * n * n, 2)
        k = eps(int(C1 + T1 - T2)) * eps(int(C2))
        if T1 == T2: k = Fr(k, 2) + Fr(eps(int(C2 + T2 - T1)) * eps(int(C1)), 2) if (c1 != c2) else Fr(k, 2)
        assert k == coef, ((D, j), coef, k, T1, c1, T2, c2)
        S11 += coef * H(T1, c1) * H(T2, c2)
    # R2
    R2 = Fr(0)
    for coef, d, p, (D2, j2) in c["R2"]:
        assert eps(N + p - 2 * d) == coef, ((D, j), coef)
        assert Om2(D - d, j - n * d - p) == Om2(D2, j2), ((D, j), d, p)
        R2 += coef * PT(d, p) * Om2(D2, j2)
    extra = -OmK5_43 if (D, j) == (0, 5) else 0
    pt = PT(Q, m)
    tot = pt + S1 + S11 + R2 + extra
    val = Fr((-1) ** ((N + 1) % 2), N) * tot
    return dict(Q=Q, m=m, N=N, PT=str(pt), S1=str(S1), S11=str(S11), R2=str(R2), extra=extra, Omegabar=str(val))

if __name__ == "__main__":
    vals = dict(G1)
    log = []
    for Q in range(30, 36):                        # top-genus GV invariants of degree Q from the theorem (r = 1)
        new = GR.complete_degree(Q, vals, log)
        print(f"degree {Q}: GV of genus {new[-1][0]}-{new[0][0]} from the theorem" if new else f"degree {Q}: none",
              "| r used:", sorted({x[2] for x in new}), "|", log[-1] if log else "")
    out = {}
    for (D, j), c in CASES.items():
        r = evaluate(D, j, c)
        qh = Fr(35, 6) - j - Fr(D * D, 20)
        r.update(qh=str(qh), mu=D)
        v = Fr(r["Omegabar"])
        if D == 5 and (Fr(55, 24) - qh / 2).denominator == 1: v -= Fr(X.Omega1(0, qh / 2), 4)
        r["Omega"] = str(v)
        out[f"({D},{j})"] = r
        print(f"(D,j)=({D},{j}) mu={D} qhat0={qh}: PT({r['Q']},{r['m']}) = {r['PT']}, N = {r['N']}  ->  Omegabar = {r['Omegabar']}")
    for (D, j), (n, Q, m) in OTHERS.items():
        try:
            out[f"({D},{j})"] = {"Q": Q, "m": m, "PT": str(PT(Q, m))}
            print(f"(D,j)=({D},{j}): PT({Q},{m}) = {PT(Q, m)} (formula not evaluated)")
        except X.Unknown:
            M = X.model(); miss = [g for g in range(1 - m, M.gC(Q) + 1) if (Q, g) not in M.hv and g > 83]
            out[f"({D},{j})"] = {"Q": Q, "m": m, "PT": None, "missing_GV_genus": miss}
            print(f"(D,j)=({D},{j}): PT({Q},{m}) needs GV of degree {Q}, genus {miss}")
    json.dump(out, open(os.path.join(HERE, "results", "group2.json"), "w"), indent=1)
