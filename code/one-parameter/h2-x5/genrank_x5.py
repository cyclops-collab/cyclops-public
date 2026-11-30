"""Rank -1 wall-crossing for the quintic: PT(Q,m) in terms of rank-0 (D4-D2-D0) indices of D4 charge <= r, r = 1, 2.

Adapted from an earlier CYCLOPS code (Theorem 1 of App. A of AFKP, arXiv:2312.12629, for any maximal leaf rank r, with the
improved range of validity of the h3-x10 note, Theorem 1 and Proposition 1 there), adapted to X_5: the D4 charge 2 indices
are unknown symbols Om2[qh=..,mu=..] (rational invariants, mu in 0..5), D4 charge 1 indices from h1Tab (x5data.py).

Two ranges of validity:  RANGE=improved (default): hypotheses (A)-(D) of the h3-x10 theorem, without (H3);
                         RANGE=afkp: alpha > f_r(x), x > r^2 (Remark 3 of AFKP: f_r = 3/2 sqrt(x) for x < R^2, x/R + R/2 above).
Usage: python3 genrank_x5.py   -> results/genrank_<RANGE><TAG>.json
       OM2_INPUT=results/group1.json TAG=_g1 python3 genrank_x5.py   (with the 25 direct polar terms as input)
"""

import os, sys, json, math, time
from fractions import Fraction as Fr
from functools import lru_cache
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import x5data as src
NAME = "X5"
OUT = os.path.join(HERE, "results")
K, C2 = src.KAPPA, src.C2
RANGE = os.environ.get("RANGE", "improved")
H2FULL = None
if os.environ.get("H2"):
    H2FULL = {(int(mu), Fr(q)): Fr(v) for mu, ser in json.load(open(os.path.join(HERE, "results", "h2_X5.json")))["h2"].items()
              for q, v in ser}


class NA(Exception):
    """relation not available (unknown input, or a hypothesis of the theorem fails)."""


# ------------------------------------------------------------------ linear combinations of unknowns
class Lin(dict):
    """{name: Fraction}, '' = constant."""
    @staticmethod
    def const(a): return Lin({"": Fr(a)}) if a else Lin()
    def __add__(self, o):
        out = Lin(self)
        for k, v in o.items():
            out[k] = out.get(k, 0) + v
            if out[k] == 0: del out[k]
        return out
    def __sub__(self, o): return self + o.scale(-1)
    def scale(self, a):
        return Lin({k: v * a for k, v in self.items()}) if a else Lin()
    def __mul__(self, o):
        if len(self) == 0 or len(o) == 0: return Lin()
        if set(self) == {""}: return o.scale(self[""])
        if set(o) == {""}: return self.scale(o[""])
        raise NA("nonlinear")
    def subs(self, vals):
        out = Lin()
        for k, v in self.items():
            out = out + (Lin.const(v * vals[k]) if k in vals else Lin({k: v}))
        return out
    def unknowns(self): return sorted(k for k in self if k)
    def show(self):
        return " + ".join(f"({v})*{k or 1}" for k, v in sorted(self.items())) or "0"


# ------------------------------------------------------------------ invariants
def leaf_dmax(cp, Qp):
    """Chern-number bound (I4): d <= Q'^2/(2 kappa c') + kappa c'^3/24."""
    return Fr(Qp * Qp, 2 * K * cp) + Fr(K * cp ** 3, 24)


USED3 = set()
@lru_cache(None)
def leaf(cp, Qp, d):
    """rational large-volume invariant of the rank-0 class (0, c'H, Q', d)."""
    qh = d - Fr(Qp * Qp, 2 * K * cp) + Fr(C2 * cp, 24)
    if qh > Fr(K * cp ** 3 + C2 * cp, 24): return Lin()
    if cp == 2 and H2FULL is not None:                 # full h_2 (mock2.py) as input: H2=1
        mu2 = int(-Qp - Fr(K * cp * cp, 2)) % (K * cp); mu2 = min(mu2, K * cp - mu2)
        if (mu2, qh) in H2FULL: return Lin.const(H2FULL[(mu2, qh)])
        raise NA(f"Omega2({mu2},{qh}) beyond the stored series")
    mu = int(-Qp - Fr(K * cp * cp, 2)) % (K * cp)
    mu = min(mu, K * cp - mu)
    try:
        if cp == 1: return Lin.const(src.Omega1(mu, qh))
    except src.Unknown:
        raise NA(f"Omega{cp}({mu},{qh}) beyond the stored series")
    name = f"Om{cp}[qh={qh},mu={mu}]"
    USED3.add(name)
    return Lin({name: Fr(1)})


# PT invariants from the GV table only (direct-integration run to genus GMAX + previous table); the GV invariants of degree >= DLO above the table are added to DATA.model().hv by
# complete_degree() from the theorem itself
import types
DATA = types.SimpleNamespace(model=src.model, PT_EXTRA=src.PT_EXTRA)
GMAX = 99


def PT(Q, m):
    if Q == 0: return 1 if m == 0 else 0
    try:
        return src.PT(Q, m)
    except src.Unknown:
        raise NA(f"PT({Q},{m}) unknown")


def castelnuovo(Q): return src.castelnuovo(Q)


# ------------------------------------------------------------------ weights W^{F0}_c(Q1, m1)
def compositions(c):
    if c == 0: yield (); return
    for a in range(1, c + 1):
        for rest in compositions(c - a): yield (a,) + rest


def weight(Q0, c, s, D):
    """W of (eq:W): leaves of total ch1 = c on the wall of slope s (normalised: beta'.H = c' kappa s), with
    sum d_i = D; F0 = (-1,0,beta0,.), Q0 = beta0.H.  Returns a Lin."""
    tot = Lin()
    for comp in compositions(c):
        Qs = [cp * K * s for cp in comp]
        if any((Qp - Fr(K * cp * cp, 2)).denominator != 1 for cp, Qp in zip(comp, Qs)): continue
        dm = [leaf_dmax(cp, Qp) for cp, Qp in zip(comp, Qs)]
        k = len(comp)
        sign_k = Fr((-1) ** (k + 1), math.factorial(k))
        # d_i in d0_i + Z with d0 = kappa c'/6 (lattice), d_i <= dm_i, sum = D
        offs = [Fr(K * cp, 6) for cp in comp]
        tops = [o + math.floor(dmx - o) for o, dmx in zip(offs, dm)]

        def rec(i, rem, acc):
            nonlocal tot
            if i == k - 1:
                d = rem
                if (d - offs[i]).denominator != 1 or d > tops[i]: return
                ds = acc + [d]
                prod = Lin.const(sign_k)
                for cp, Qp, di in zip(comp, Qs, ds):
                    chi_i = cp * Q0 - di - Fr(cp * C2, 12)
                    assert chi_i.denominator == 1
                    chi_i = int(chi_i)
                    if chi_i == 0: return
                    prod = prod * leaf(cp, Qp, di).scale((-1) ** (chi_i % 2) * chi_i)
                    if not prod: return
                tot = tot + prod
                return
            lo = rem - sum(tops[i + 1:])
            d = tops[i]
            while d >= lo:
                rec(i + 1, rem - d, acc + [d])
                d -= 1
        rec(0, D, [])
    return tot


# ------------------------------------------------------------------ P^{(B,w)} (Proposition 2)
def bmt_bound(Q, B, w):
    """BMT at (B,w) for F = (-1,0,beta,-m): no semistable object if m < -(2Q/(3B))(w + Q/kappa)."""
    return -Fr(2 * Q, 3 * B) * (w + Fr(Q, K))


@lru_cache(None)
def Pw(B, w, Q, m):
    """P^{(B,w)}_{m,beta} (limit from above), beta.H = Q."""
    if Q == 0: return Lin.const(1 if m == 0 else 0)
    if m < -castelnuovo(Q): return Lin()
    if B == 1: return Lin.const(PT(Q, m))
    if m < bmt_bound(Q, B, w): return Lin()
    xp = Fr(Q, K)
    sig = (w + xp) / B
    if not (sig > 0 and sig * sig * 4 > 9 * xp):                 # hypothesis b'_+ - b'_- > b'_-
        raise NA(f"Prop 2 hypothesis fails for P^({B},{w})_({Q},{m})")
    out = Lin.const(PT(Q, m))
    for cp in range(1, B):
        ymax = xp + Fr(cp * cp, 2) - cp * sig                    # strict
        Q2 = 0
        while Fr(Q2, K) < ymax:
            y2 = Fr(Q2, K)
            s = Fr(cp, 2) + (xp - y2) / cp
            w2 = (B - cp) * ((xp - y2) / cp - Fr(cp, 2)) - y2
            out = out - wall_sum(Q, m, cp, Q2, s, B - cp, w2)
            Q2 += 1
    return out


def wall_sum(Q0, m0, c, Q1, s, B1, w1):
    """sum over m1 of W^{F0}_c(Q1,m1) P^{(B1,w1)}_{m1,beta1}, F0 = (-1,0,beta0,-m0)."""
    # sum d_i = -m0 + m1 - c Q1 + kappa c^3/6 <= Dmax
    Dmax = max(sum(leaf_dmax(cp, cp * K * s) for cp in comp) for comp in compositions(c))
    m1max = math.floor(Dmax + m0 + c * Q1 - Fr(K * c ** 3, 6))
    if Q1 == 0: m1min = 0
    elif B1 == 1: m1min = -castelnuovo(Q1)
    else: m1min = math.ceil(bmt_bound(Q1, B1, w1))
    tot = Lin()
    for m1 in range(m1min, m1max + 1):
        D = -m0 + m1 - c * Q1 + Fr(K * c ** 3, 6)
        W = weight(Q0, c, s, D)
        if not W: continue
        P = Pw(B1, w1, Q1, m1)
        if not P: continue
        tot = tot + W * P
    return tot


# ------------------------------------------------------------------ range of validity and Theorem 1
def conditions(Q, m, r):
    """hypotheses (A)-(D) of Theorem 1 and x > r^2; returns (ok, needs_H3, reason)."""
    x = Fr(Q, K); al = Fr(-3 * m, 2 * Q); R = r + 1
    if not x > r * r: return False, False, "x <= r^2"
    if not (al > 0 and 4 * al * al > 9 * x): return False, False, "(A)"
    for c in range(1, r + 1):
        Yc = x + Fr(c * c, 2) - c * al
        Lc = (R - c) * (x / R - Fr(c, 2))
        y = Fr(math.floor(K * Lc) + 1, K)                  # first lattice point above L_c
        if y < 0: y = Fr(0)
        if y <= Yc: return False, False, f"(B) c={c}"
    YR = x + Fr(R * R, 2) - R * al
    h3 = False
    if YR >= 0:
        A0 = Fr(3, 4 * R) * (x + R * R)
        if not al > A0: return False, False, "(C) A0"
        if YR >= Fr(1, K):
            h3 = True
            n = 1
            while Fr(n, K) <= YR:
                y = Fr(n, K)
                Ay = Fr(3, 4 * R) * x + Fr(3 * R, 4) - Fr(3, 2 * R) * y + Fr(3 * (R + 1), 4) / x * y * (1 + y / R)
                if not al > Ay: return False, True, "(C) A_y"
                n += 1
    # (D): b1 = alpha - sqrt(alpha^2 - 2x) < R + 1
    if al > R + 1 and not (al - R - 1) ** 2 < al * al - 2 * x: return False, h3, "(D)"
    return True, h3, ""


def theorem_rhs(Q, m, r):
    """RHS of (eq:main) for PT(Q,m) with maximal leaf rank r (assumes the conditions hold)."""
    x = Fr(Q, K); al = Fr(-3 * m, 2 * Q); R = r + 1
    tot = Lin(); terms = []
    for c in range(1, r + 1):
        Yc = x + Fr(c * c, 2) - c * al
        Q1 = 0
        while Fr(Q1, K) <= Yc:
            y = Fr(Q1, K)
            s = Fr(c, 2) + (x - y) / c
            w = (R - c) * ((x - y) / c - Fr(c, 2)) - y
            t = wall_sum(Q, m, c, Q1, s, R - c, w)
            if t: terms.append((c, Q1, t.show()))
            tot = tot + t
            Q1 += 1
    return tot, terms


def relation(Q, m, r):
    ok, h3, why = conditions(Q, m, r)
    if not ok: raise NA(why)
    rhs, terms = theorem_rhs(Q, m, r)
    return Lin.const(PT(Q, m)) - rhs, h3, terms


def iso_window(Q, r):
    """m with alpha <= x/r + r/2 (the rank-r leaf at y = 0 occurs) and the conditions of Theorem 1."""
    out = []
    lo = -castelnuovo(Q)
    for m in range(lo, 0):
        al = Fr(-3 * m, 2 * Q)
        if al > Fr(Q, K * r) + Fr(r, 2): continue
        ok, h3, why = conditions(Q, m, r)
        if ok: out.append((m, h3))
    return out


def iso_label(Q, m, r):
    """(qhat0, mu) of the rank-r leaf singled out in Corollary 4, and chi_*."""
    Qp = Q + Fr(K * r * r, 2); d = -m + Fr(K * r ** 3, 6)
    qh = d - Qp * Qp / (2 * K * r) + Fr(C2 * r, 24)
    mu = int(-Qp - Fr(K * r * r, 2)) % (K * r); mu = min(mu, K * r - mu)
    chis = m + r * Q - Fr(K * r ** 3, 6) - Fr(r * C2, 12)
    return qh, mu, int(chis)


def afkp_conditions(Q, m, r):
    """range of Remark 3 of AFKP: x > r^2 and alpha > f_r(x)."""
    x = Fr(Q, K); al = Fr(-3 * m, 2 * Q); R = r + 1
    if not x > r * r or al <= 0: return False
    if x < R * R: return 4 * al * al > 9 * x
    return al > x / R + Fr(R, 2)


def in_range(Q, m, r):
    if RANGE == "afkp": return afkp_conditions(Q, m, r)
    ok, h3, why = conditions(Q, m, r)
    return ok and not h3


def polar_terms():
    """polar terms of h_2: (qh, mu), mu = 0..5, 0 < qh <= qmax = (8 kappa + 2 c2)/24, lattice: Q' in Z, d in Z + 2/3."""
    qmax = Fr(8 * K + 2 * C2, 24)
    out = set()
    for Qp in range(0, 10):
        mu = (-Qp) % 10; mu = min(mu, 10 - mu)
        base = Fr(2, 3) - Fr(Qp * Qp, 20) + Fr(2 * C2, 24)          # qh at d = 2/3
        # qh = base + n, n integer
        n = math.floor(qmax - base)
        while base + n > 0:
            out.add((base + n, mu)); n -= 1
    return sorted(out, key=lambda t: (t[1], -t[0]))


def name2(qh, mu): return f"Om2[qh={qh},mu={mu}]"


RUSED = {}


def complete_degree(Q, vals, log):
    """GV invariants n_Q^g missing from the table (highest genus first): PT(Q,1-g) from Theorem 1 with the smallest
    admissible r (D4 charge 3 invariants from vals), then n_Q^g from the plethystic formula."""
    M = DATA.model()
    out = []
    for g in range(M.gC(Q), 0, -1):
        if (Q, g) in M.hv: continue
        m = 1 - g
        adm = [r for r in (1, 2) if in_range(Q, m, r)]
        r = adm[0] if adm else None
        if r is None:
            log.append(f"degree {Q}: n^{g} not reached (PT({Q},{m}) outside the range for r <= 2)"); break
        try:
            rhs = theorem_rhs(Q, m, r)[0].subs(vals)
        except NA as e:
            log.append(f"degree {Q}: n^{g} not reached ({e})"); break
        if rhs.unknowns():
            log.append(f"degree {Q}: n^{g} not reached (PT({Q},{m}) needs {rhs.unknowns()})"); break
        pt = rhs.get("", Fr(0))
        assert pt.denominator == 1, ("non-integer PT", Q, m, pt)
        DATA.PT_EXTRA[(Q, m)] = int(pt); RUSED[(Q, m)] = r
        M.hv[(Q, g)] = 0
        rest = M.PT_GV(Q, m)
        n = Fr(int(pt) - rest, (-1) ** (m % 2) * M.phi(g, m))
        assert n.denominator == 1, ("non-integer GV", Q, g, n)
        M.hv[(Q, g)] = int(n)
        out.append((g, int(n), r, False))
    return out


def main():
    import sympy as sp
    QMAX = int(os.environ.get("QMAX", 44))
    rows, vals, log, gvnew = [], {}, [], {}
    INPUT = os.environ.get("OM2_INPUT")                 # json file {name: value}: polar terms taken from elsewhere
    if INPUT:
        for k, v in json.load(open(INPUT)).items(): vals[k] = Fr(v); log.append(f"{k} = {v}   [input]")
    TAG = os.environ.get("TAG", "")
    t0 = time.time()

    def solve_single():
        changed = True
        while changed:
            changed = False
            for row in rows:
                if "rel" not in row or row.get("used"): continue
                if (row["Q"], row["m"]) in RUSED and RUSED[(row["Q"], row["m"])] == row["r"]: continue   # trivial
                e = row["rel"].subs(vals); u = e.unknowns()
                if len(u) == 1:
                    x = u[0]; vals[x] = -e.get("", Fr(0)) / e[x]; row["used"] = x; changed = True
                    log.append(f"{x} = {vals[x]}   [PT({row['Q']},{row['m']}), r = {row['r']}]"); print(log[-1], flush=True)

    for Q in range(1, QMAX + 1):
        if Q >= src.DLO:
            new = complete_degree(Q, vals, log)
            for g_, n, r, h3 in new: gvnew[f"{Q},{g_}"] = {"n": str(n), "r": r}
            print(f"degree {Q}: {len(new)} GV invariants from the theorem"
                  f"{' (genus %d-%d)' % (new[-1][0], new[0][0]) if new else ''}; {log[-1] if log and 'not reached' in log[-1] else ''}", flush=True)
        for m in range(-castelnuovo(Q), 0):
            for r in (1, 2):
                if not in_range(Q, m, r): continue
                row = {"Q": Q, "m": m, "r": r, "genus": 1 - m, "gv_table_only": Q < src.DLO or not any(
                    f"{Q},{g_}" in gvnew for g_ in range(1 - m, 200))}
                if Fr(-3 * m, 2 * Q) <= Fr(Q, K * r) + Fr(r, 2):
                    qh, mu, chis = iso_label(Q, m, r)
                    row.update({"iso": f"Om{r}[qh={qh},mu={mu}]", "polar": qh > 0, "chi*": chis})
                try:
                    row["rel"] = Lin.const(PT(Q, m)) - theorem_rhs(Q, m, r)[0]
                except NA as e:
                    row["NA"] = str(e)
                rows.append(row)
        solve_single()
        print(f"Q={Q}: {len(rows)} relations, {len(vals)} values ({round(time.time() - t0)} s)", flush=True)
    # remaining relations: joint linear solve
    rels = [r for r in rows if "rel" in r and not r.get("used")
            and not ((r["Q"], r["m"]) in RUSED and RUSED[(r["Q"], r["m"])] == r["r"])]
    exprs = [r["rel"].subs(vals) for r in rels]
    syms = sorted({u for e in exprs for u in e.unknowns()})
    viol = [(r["Q"], r["m"], r["r"], e.show()) for r, e in zip(rels, exprs) if not e.unknowns() and e]
    checks = [r for r, e in zip(rels, exprs) if not e.unknowns() and not e]
    rank = 0
    if syms:
        X = {u: sp.Symbol(f"x{i}") for i, u in enumerate(syms)}
        eqs = [sum(sp.Rational(v.numerator, v.denominator) * (X[k] if k else 1) for k, v in e.items()) for e in exprs if e.unknowns()]
        A, b = sp.linear_eq_to_matrix(eqs, [X[u] for u in syms])
        rank = A.rank()
        sol = sp.linsolve((A, b), [X[u] for u in syms])
        assert sol != sp.EmptySet, "inconsistent system"
        for u, v in zip(syms, list(sol)[0]):
            if not v.free_symbols: vals[u] = Fr(int(sp.numer(v)), int(sp.denom(v))); log.append(f"{u} = {vals[u]}   [joint solve]")
    polar = polar_terms()
    pol = []
    for qh, mu in polar:
        u = name2(qh, mu)
        v = vals.get(u)
        vi = v
        if v is not None and mu == 5:
            for k in range(3):
                if (src.E1[k] - qh / 2).denominator == 1 and qh / 2 <= src.E1[k]:
                    vi = v - Fr(src.Omega1(k, qh / 2), 4)
        sing = [(r["Q"], r["m"], r.get("NA", "ok")) for r in rows if r.get("iso") == u]
        pol.append({"qh": str(qh), "mu": mu, "Om2bar": None if v is None else str(v), "Om2": None if vi is None else str(vi),
                    "how": next((l.split("[")[-1].rstrip("]") for l in log if l.startswith(u + " =")), None),
                    "checked_by": [f"PT({r['Q']},{r['m']})" for r in rows if r.get("iso") == u and "rel" in r and not r["rel"].subs(vals).unknowns()],
                    "isolating_relations": sing})
    summ = {"range": RANGE, "QMAX": QMAX, "relations": len(rows), "NA": sum(1 for r in rows if "NA" in r),
            "used": sum(1 for r in rows if r.get("used")), "checks": len(checks),
            "checks_by_r": {r: sum(1 for c in checks if c["r"] == r) for r in (1, 2)}, "violated": len(viol),
            "open_unknowns": len(syms) - sum(1 for u in syms if u in vals), "rank_open": int(rank),
            "gv_from_theorem": len(gvnew), "polar_terms": len(polar),
            "polar_determined": sum(1 for p in pol if p["Om2bar"] is not None), "time": round(time.time() - t0)}
    print(summ)
    for v in viol: print("VIOLATED", v)
    for p in pol: print(p["mu"], p["qh"], p["Om2bar"], p["Om2"], p["how"], [x for x in p["isolating_relations"]][:3])
    na = {}
    for r in rows:
        if "NA" in r:
            k = r["NA"].split("(")[0].strip(); na[k] = na.get(k, 0) + 1
    print("NA reasons:", na)
    ser = lambda row: {k: (v.show() if isinstance(v, Lin) else v) for k, v in row.items()}
    json.dump({"summary": summ, "polar": pol, "values": {k: str(v) for k, v in vals.items()}, "log": log, "gv": gvnew,
               "violated": viol, "rows": [ser(r) for r in rows]},
              open(os.path.join(OUT, f"genrank_{RANGE}{TAG}.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
