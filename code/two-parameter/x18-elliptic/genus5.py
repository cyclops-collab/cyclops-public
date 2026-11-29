"""
Genus 4 and 5 beyond arXiv:1205.1784: builds the boundary-condition blocks once and caches them.

Stage "build": fixes g = 2, 3 from gap + regularity + constant map (nu from the integral periods), g = 4 with in
addition the genus-4 vanishing invariants of genus4.py (rank 290), then builds for g = 5 the blocks
gap D1, gap D2, reg D(1,-3), reg D(-1,0), const map and the linear map  p -> n^(5)_beta  (all beta, d1, d2 <= 7)
and writes them to genus5_blocks.pkl (exact rationals as integer pairs), with f^(4) in genus5_f4.json.
Further blocks (e.g. from other boundary points) can be added to the cache by other scripts.
usage: python3 genus5.py [M=56] [NA13=24] [NB13=84] [NBG=22] [NBR=22]
"""
import sys, json, time, pickle
from flint import fmpq
from bcov import X18
from conifold import ConifoldPoint
from regular import RegularPoint
from ambiguity import Solver, box, monomial_rf
import run

VAN4 = [(d, 0) for d in range(1, 8)] + [(d, 1) for d in range(0, 4)] + [(d, 2) for d in range(0, 3)]


def q2t(x):
    return (int(x.p), int(x.q))


def t2q(t):
    return fmpq(t[0], t[1])


def ser_rows(rows):
    return [({k: q2t(v) for k, v in r.items()}, q2t(rhs)) for r, rhs in rows]


def deser_rows(rows):
    return [({k: t2q(v) for k, v in r.items()}, t2q(rhs)) for r, rhs in rows]


def gv_linear(X, g, mons):
    """n^(g)_beta = nP[beta] + sum_c lin[c][beta] p_c  (lower genera fixed)."""
    nP = X.gv_from_Fq(g, X.Fq(g))
    saved = X.gv
    X.gv = {h: {b: fmpq(0) for b in X.gv[h]} for h in X.gv}
    lin = []
    for (i, j) in mons:
        lin.append(X.gv_from_Fq(g, X.Fq(g, extra=X.ev(monomial_rf(i, j, g)), particular=False)))
    X.gv = saved
    return nP, lin


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    M = int(args.get("M", 56))
    NA13 = int(args.get("NA13", 24))
    NB13 = int(args.get("NB13", 84))
    NBG = int(args.get("NBG", 22))
    NBR = int(args.get("NBR", 22))
    T0 = time.time()
    X = X18(8, 8, verbose=True)
    X.genus1_gv()
    pts = [ConifoldPoint("D1", "1/2", M + 6, NBG, X.data), ConifoldPoint("D2", "1/2", M + 6, NBG, X.data),
           RegularPoint("R13", 2, NA13, NB13, X.data, safe=6), RegularPoint("Rinf", 3, run.NA_RINF, NBR, X.data)]
    print("points built %.1fs" % (time.time() - T0), flush=True)
    S = Solver(X, pts, nu=run.NU_INPUT)
    info_all = {}
    for g in (2, 3, 4):
        X.recursion(g)
        f, info = S.solve(g, M=M, gv_vanish=VAN4 if g == 4 else ())
        assert f is not None, (g, info)
        X.set_ambiguity(g, f)
        X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
        info_all[g] = {k: v for k, v in info.items() if k != "p"}
        if g == 4:
            json.dump({"numerator_zbar": {"%d,%d" % m: str(v) for m, v in info["p"].items() if v != 0}},
                      open("genus5_f4.json", "w"), indent=1)
        print("genus %d fixed, %.1fs" % (g, time.time() - T0), flush=True)
    for g in (2, 3):
        bad = [b for b in X.gv[g] if b[0] <= 7 and b[1] <= 7 and X.gv[g][b] != run.ASYZ[g][b[1]][b[0]]]
        print("genus %d vs ASYZ: %d mismatches" % (g, len(bad)), flush=True)
    g4ref = json.load(open("genus4_X18.json"))["gv4"]
    bad4 = [k for k, v in g4ref.items() if str(X.gv[4][tuple(int(x) for x in k.split(","))]) != v]
    print("genus 4 vs genus4_X18.json: %d mismatches" % len(bad4), flush=True)
    g = 5
    X.recursion(g)
    mons = box(g)
    print("genus 5: %d monomials" % len(mons), flush=True)
    blocks = {}
    for pidx in range(4):
        t0 = time.time()
        if pidx < 2:
            blocks["gap%d" % pidx] = S.gap_rows(g, mons, M, pidx)
        else:
            blocks["reg%d" % pidx] = S.reg_rows(g, mons, pidx)
        print("  block %d: %d rows, %.1fs" % (pidx, len(blocks[list(blocks)[-1]]), time.time() - t0), flush=True)
    blocks["const"] = S.const_row(g, mons)
    t0 = time.time()
    nP, lin = gv_linear(X, g, mons)
    print("  GV linear map %.1fs" % (time.time() - t0), flush=True)
    colkeys = list(range(len(mons)))
    ranks = {nm: Solver.rank_of(blocks, [nm], colkeys) for nm in blocks}
    order = ["gap0", "gap1", "const", "reg2", "reg3"]
    cum = [("+".join(order[:k]), Solver.rank_of(blocks, order[:k], colkeys)) for k in range(1, 6)]
    cons = Solver.rank_of(blocks, order, colkeys) == Solver.rank_of(blocks, order, colkeys, augmented=True)
    print("genus 5 ranks:", ranks, "cumulative:", cum, "consistent:", cons, flush=True)
    out = {"params": {"M": M, "NA13": NA13, "NB13": NB13, "NBG": NBG, "NBR": NBR}, "mons": mons,
           "blocks": {k: ser_rows(v) for k, v in blocks.items()},
           "nP": {b: q2t(v) for b, v in nP.items()}, "lin": [{b: q2t(v) for b, v in L.items() if v != 0} for L in lin],
           "gv_lower": {h: {b: q2t(v) for b, v in X.gv[h].items()} for h in X.gv},
           "info": info_all, "ranks5": ranks, "cum5": cum}
    pickle.dump(out, open("genus5_blocks.pkl", "wb"))
    print("written genus5_blocks.pkl, total %.1fs" % (time.time() - T0), flush=True)


if __name__ == "__main__":
    main()
