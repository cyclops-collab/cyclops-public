"""Theorem 1 of Appendix A of AFKP (arXiv:2312.12629) for an arbitrary maximal rank r of the rank-0 factors, with the
improved range of validity, as stated in the note h3-x10 (Theorem thm:genrank, recursion eq:rec for
P^{(B,w)}, Corollary cor:iso = isolation of the rank-r index).  Independent of the tilt engine wc.py.

Conventions of the note: v = (-1,0,beta,-m), Q = beta.H, x = Q/kappa, alpha = -3m/(2Q), R = r+1.  Leaves are rank-0
classes (0, c'H, beta', d) with beta'.H = Q' and ch3 = d; their rational invariant is labelled as in wc.py:
qhat0 = d - Q'^2/(2 kappa c') + c2 c'/24, mu = -Q' - kappa c'^2/2 mod kappa c' (mu ~ -mu).
  c' = 1: h_1 (Omega1), c' = 2: AFKP's h_2 (Omega2bar), c' = 3: unknown symbols Om3[qh=..,mu=..] (rational).
Every PT(Q,m) inside the range of the theorem gives a relation PT(Q,m) - RHS = 0, linear in the D4 charge 3 invariants.

Usage: python3 genrank.py [X10]  -> results/genrank.json  (env QMAX, DHI; OM3_INPUT = JSON dict of
D4 charge 3 values taken from elsewhere, GENRANK_OUT = output file name)
"""
import os, sys, json, math, time
from fractions import Fraction as Fr
from functools import lru_cache
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cy
NAME, src, OUT = cy.load()
K, C2 = src.KAPPA, src.C2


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
    mu = int(-Qp - Fr(K * cp * cp, 2)) % (K * cp)
    mu = min(mu, K * cp - mu)
    try:
        if cp == 1: return Lin.const(src.Omega1(mu, qh))
        if cp == 2: return Lin.const(src.Omega2bar(mu, qh))
    except src.Unknown:
        raise NA(f"Omega{cp}({mu},{qh}) beyond the stored series")
    name = f"Om{cp}[qh={qh},mu={mu}]"
    USED3.add(name)
    return Lin({name: Fr(1)})


# PT invariants from the GV table only (direct-integration run to genus GMAX, without GV invariants predicted
# elsewhere); the GV invariants of degree >= DLO above the table are added to DATA.model().hv by
# complete_degree() from the theorem itself
import cydata
GVFILE, GMAX = {"X10": ("x10_gvfull_g105.json", 105)}[NAME]
DATA = cydata.CYData(K, C2, src.CHI, os.path.join(HERE, "data", GVFILE), src.DLO,
                     int(os.environ.get("DHI", src.DLO + 5)), amax=int(os.environ.get("AMAX", 420)))


def PT(Q, m):
    if Q == 0: return 1 if m == 0 else 0
    try:
        return DATA.PT(Q, m)
    except cydata.Unknown:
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


RUSED = {}


def complete_degree(Q, vals, log):
    """GV invariants n_Q^g missing from the table (highest genus first): PT(Q,1-g) from Theorem 1 with the smallest
    admissible r (D4 charge 3 invariants from vals), then n_Q^g from the plethystic formula."""
    M = DATA.model()
    out = []
    for g in range(M.gC(Q), 0, -1):
        if (Q, g) in M.hv: continue
        m = 1 - g
        adm = [r for r in (1, 2, 3) if conditions(Q, m, r)[0]]
        r = next((r for r in adm if not conditions(Q, m, r)[1]), adm[0] if adm else None)   # avoid (H3) if possible
        if r is None:
            log.append(f"degree {Q}: n^{g} not reached (PT({Q},{m}) outside the range for r <= 3)"); break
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
        out.append((g, int(n), r, conditions(Q, m, r)[1]))
    return out


def main():
    QMAX = int(os.environ.get("QMAX", src.DLO + 4))
    vals, log, rows, gv = {}, [], [], {}
    for k, v in json.loads(os.environ.get("OM3_INPUT", "{}")).items():       # values taken from elsewhere (logged)
        vals[k] = Fr(v); log.append(f"{k} = {v}   [input]")
    t0 = time.time()
    for Q in range(2, QMAX + 1):
        if Q >= src.DLO:
            new = complete_degree(Q, vals, log)
            for g, n, r, h3 in new: gv[f"{Q},{g}"] = {"n": str(n), "r": r, "H3": h3}
            print(f"degree {Q}: {len(new)} GV invariants from the theorem"
                  f"{' (genus %d-%d)' % (new[-1][0], new[0][0]) if new else ''}", flush=True)
        for m in range(-castelnuovo(Q), 0):
            al = Fr(-3 * m, 2 * Q)
            if 4 * al * al <= 9 * Fr(Q, K): break
            for r in (1, 2, 3):
                ok, h3, why = conditions(Q, m, r)
                if not ok: continue
                # PT(Q,m) is independent input iff it only needs GV invariants of the table (genus 1-m <= GMAX or Q < DLO)
                row = {"Q": Q, "m": m, "r": r, "H3": h3, "gv_input": Q < src.DLO or 1 - m <= GMAX}
                if al <= Fr(Q, K * r) + Fr(r, 2):
                    qh, mu, chis = iso_label(Q, m, r)
                    row.update({"iso": f"Om{r}[qh={qh},mu={mu}]", "polar": qh > 0, "chi*": chis})
                try:
                    row["rel"] = relation(Q, m, r)[0]
                except NA as e:
                    row["NA"] = str(e)
                rows.append(row)
        # solve the rank-3 relations obtained so far
        changed = True
        while changed:
            changed = False
            for row in rows:
                if "rel" not in row or row.get("used") or not row["gv_input"]: continue
                e = row["rel"].subs(vals)
                u = e.unknowns()
                if len(u) == 1:
                    x = u[0]; vals[x] = -e.get("", Fr(0)) / e[x]
                    row["used"] = x; changed = True
                    log.append(f"{x} = {vals[x]}   [PT({row['Q']},{row['m']}), r = {row['r']}]")
                    print(log[-1], flush=True)
    checks, violated, open_, trivial = [], [], [], 0
    for row in rows:
        if "rel" not in row or row.get("used"): continue
        e = row["rel"].subs(vals)
        if not row["gv_input"] and (row["Q"], row["m"]) in DATA.PT_EXTRA and row["r"] == RUSED.get((row["Q"], row["m"])):
            trivial += 1; continue                         # PT(Q,m) itself was obtained from this relation
        if e.unknowns(): open_.append((row["Q"], row["m"], row["r"], e.show()))
        elif e: violated.append((row["Q"], row["m"], row["r"], e.show()))
        else: checks.append(row)
    summ = {"relations": len(rows), "NA": sum(1 for r in rows if "NA" in r), "used": sum(1 for r in rows if r.get("used")),
            "checks": len(checks), "violated": len(violated), "open": len(open_), "trivial": trivial,
            "checks_by_r": {r: sum(1 for c in checks if c["r"] == r) for r in (1, 2, 3)},
            "checks_gv_input": sum(1 for c in checks if c["gv_input"]),
            "checks_H3": sum(1 for c in checks if c["H3"]),
            "iso_checks": {r: sum(1 for c in checks if c["r"] == r and "iso" in c and c["gv_input"]) for r in (1, 2, 3)},
            "time": round(time.time() - t0)}
    print(summ)
    for v in violated: print("VIOLATED", v)
    for o in open_[:20]: print("OPEN", o)
    ser = lambda row: {k: (v.show() if isinstance(v, Lin) else v) for k, v in row.items()}
    json.dump({"summary": summ, "values": {k: str(v) for k, v in vals.items()}, "log": log, "gv": gv,
               "violated": violated, "open": open_, "rows": [ser(r) for r in rows]},
              open(os.path.join(OUT, os.environ.get("GENRANK_OUT", "genrank.json")), "w"), indent=1)


if __name__ == "__main__":
    main()
