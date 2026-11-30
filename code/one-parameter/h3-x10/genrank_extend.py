"""X10, r = 3: verify that the formula of GenRank's Theorem 1 holds for relations PT(Q,m) that violate its hypotheses (A), (B) or (C),
by the refined arguments of the note h3-x10 (Lemma lem:refined, Proposition prop:extended, Table tab:extended):
  (A') walls with a rank-0 factor of rank r' >= 1 are excluded if there is no integer c with r' b_2 <= c <= (1+r') b_1
       (AFKP's Lemma 1 along a wall: b_+ r' <= c <= b_-(1+r'), with b_- <= b_1 and b_+ >= b_2 for walls above ell_f);
  (B') a wall ell_{c,y} with L_c < y <= Y_c (not reaching b = R) carries no jump if, for every lattice-compatible leaf
       composition allowed by the Chern-number bound, the twisted rank -1 factor F' = (-1,0,y,-m1) lies below its own BMT line
       along T_c(ell) (alpha'(m1) = -3 m1/(2y) > s - c), or violates the Castelnuovo bound;
  (C') a wall ell_{R,y} carries no jump if every allowed leaf composition is excluded as in (B'), or is a single leaf of
       D4 charge R whose index vanishes (AFKPS, arXiv:2301.08066, Theorem 4).
Prints, for each relation, the walls concerned and the reason why they carry no jump.
Usage: python3 genrank_extend.py [Q,m ...]     (default: the six relations of the paper besides PT(19,-83), and PT(19,-83))
"""
import sys, math, itertools
from fractions import Fraction as Fr

K, C2, r = 1, 34, 3
R = r + 1
# vanishing D4-charge-4 indices from AFKPS (arXiv:2301.08066) Theorem 4: (qhat0, mu) -> 0
OM4_ZERO = {(Fr(197, 24), 1), (Fr(47, 6), 2)}


def castelnuovo(Q): return math.floor(Fr(Q * Q, 2 * K) + Fr(Q, 2)) if Q >= K else math.floor(Fr(2 * Q * Q, 3 * K) + Fr(Q, 3))


def lattice_ok(cp, Qp): return (Qp - Fr(K * cp * cp, 2)).denominator == 1


def leaf_dmax(cp, Qp): return Qp * Qp / (2 * K * cp) + Fr(K * cp ** 3, 24)


def partitions(n, maxp=None):
    maxp = maxp or n
    if n == 0: yield (); return
    for p in range(min(n, maxp), 0, -1):
        for rest in partitions(n - p, p): yield (p,) + rest


def analyse(Q, m):
    x = Fr(Q, K); al = Fr(-3 * m, 2 * Q)
    disc = al * al - 2 * x
    if disc < 0: return False, [f"PT({Q},{m}): BMT line does not meet U (alpha^2 < 2x)"]
    b1 = float(al) - math.sqrt(disc); b2 = float(al) + math.sqrt(disc)
    out = [f"PT({Q},{m}): x={x}, alpha={float(al):.4f}, b1={b1:.4f}, b2={b2:.4f}"]
    ok = True
    # (A) / (A')
    if al > Fr(3, 2) * math.sqrt(x):
        out.append("  (A) holds")
    else:
        bad = []
        for rp in range(1, 50):
            lo, hi = rp * b2, (1 + rp) * b1
            if lo > hi: break
            if math.floor(hi) >= math.ceil(lo): bad.append(rp)
        out.append(f"  (A) fails; (A'): integers in [r' b2, (1+r') b1] for r' = {bad or 'none'}")
        ok &= not bad
    # (D)
    out.append(f"  (D) b1 < {R + 1}: {b1 < R + 1}"); ok &= b1 < R + 1
    # (B) / (C)
    for c in range(1, R + 1):
        Yc = x + Fr(c * c, 2) - c * al; Lc = (R - c) * (x / R - Fr(c, 2))
        y = 0
        while y <= Yc:
            if c < R and y <= Lc: y += 1; continue
            s = Fr(c, 2) + (x - y) / c
            tag = "(C)" if c == R else "(B)"
            reasons = []
            for comp in partitions(c):
                if not all(lattice_ok(cp, cp * K * s) for cp in comp): continue
                dmax = sum(leaf_dmax(cp, cp * K * s) for cp in comp)
                # sum d_i = -m + m1 - c y + kappa c^3/6
                m1max = math.floor(dmax + m + c * y - Fr(K * c ** 3, 6))
                if y == 0:
                    # F' = O[1]: m1 = 0
                    if m1max < 0:
                        reasons.append(f"{comp}: Chern bound excludes (needs m1<={m1max}<0)")
                    elif len(comp) == 1:
                        d = -m + Fr(K * c ** 3, 6); Qp = c * K * s
                        qh = d - Qp * Qp / (2 * K * c) + Fr(C2 * c, 24)
                        mu = int(-Qp - Fr(K * c * c, 2)) % (K * c); mu = min(mu, K * c - mu)
                        if qh > Fr(K * c ** 3 + C2 * c, 24): reasons.append(f"{comp}: qhat0={qh} above Bogomolov bound")
                        elif c == R and (qh, mu) in OM4_ZERO: reasons.append(f"{comp}: Omega_{c},{mu}({qh}) = 0 (AFKPS Thm 4)")
                        else: reasons.append(f"{comp}: NOT EXCLUDED (qhat0={qh}, mu={mu})"); ok = False
                    else:
                        reasons.append(f"{comp}: NOT EXCLUDED"); ok = False
                else:
                    # BMT for F' = (-1,0,y,-m1) along T_c(ell), a line through Pi(F') = (0,-y) of slope s - c: no semistable
                    # object if alpha'(m1) = -3 m1/(2y) > s - c (unconditional; Castelnuovo would need hypothesis (H3))
                    alp = Fr(-3 * m1max, 2 * y)
                    if m1max < 0 and alp > s - c:
                        reasons.append(f"{comp}: m1<={m1max}, F' below its BMT line (alpha'={float(alp):.3f} > {float(s - c):.3f})")
                    else:
                        reasons.append(f"{comp}: NOT EXCLUDED by BMT (m1max={m1max})"); ok = False
            out.append(f"  {tag} wall c={c}, y={y}, slope {s}: " + ("; ".join(reasons) if reasons else "no lattice leaves"))
            y += 1
    out.append(f"  => formula holds: {ok}")
    return ok, out


if __name__ == "__main__":
    cases = [tuple(map(int, a.split(","))) for a in sys.argv[1:]] or \
        [(19, -83), (18, -76), (20, -91), (21, -100), (21, -99), (21, -98), (21, -97)]
    for Q, m in cases:
        ok, lines = analyse(Q, m)
        print("\n".join(lines))
