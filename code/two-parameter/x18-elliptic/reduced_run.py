"""
Genus 2..gmax of X_18 with the reduced recursion (reduced.py) and the fast local evaluation (fasteval.py), no
enumerative input: at every genus the ambiguity is fixed by the gap at D1, D2, regularity at D_(1,-3), D_(-1,0), the
constant map and the involution symmetry (involution.py), with the expansion orders of genus5.py / genus5_solve.py except
the b-order at D_(1,-3): NB13 = 10 + 6 gmax (40 at gmax = 5) leaves enough precision (the regularity rows need b^-1, and
Ser2.coef raises beyond the tracked precision; at NB13 = 84 the series are known to b^51 at g = 5); NB13=84 reproduces the
original orders, with the same result.  The b-order at the conifold points is NBG = max(22, 2 gmax + 12) (24 at gmax = 6:
conifold.polar_tau raises if the ambiguity columns do not reach b^-1).
Compares f^(g) and the GV invariants with the stored results (results_X18.json, genus4_inv.json, genus5_X18.json) and
records the time of every step in reduced_X18.json.  Genus 6 is compared with genus6_X18.json (genus6.py).
usage: python3 reduced_run.py [gmax=5] [mode=reduced|full] [fast=1] [M=56] [NA13=24] [NB13=10+6gmax] [NBG=max(22,2gmax+12)] [NBR=22]
                              [N=24] [pairs=1/3:1/5,1/4:2/7] [out=reduced_X18.json]
(mode=full, fast=0 is the original pipeline: full recursion and term-by-term evaluation.)
"""
import sys, json, time
from flint import fmpq, fmpq_mat
from bcov import X18
from conifold import ConifoldPoint
from regular import RegularPoint
from ambiguity import Solver, box, monomial_rf
from involution import InvolutionPair, inv_rows
from ratfun import RF, CTX
from reduced import Reduced
from fasteval import FastEval
from genus5_solve import expected_zero
from check_reduced import stored_f
import run


def solve(blocks, ncol):
    rows = [r for blk in blocks.values() for r in blk]
    A = fmpq_mat(len(rows), ncol + 1)
    for n, (row, rhs) in enumerate(rows):
        for c, v in row.items():
            A[n, c] = v
        A[n, ncol] = rhs
    R, rk_aug = A.rref()
    rk = Solver.rank_of(blocks, list(blocks), list(range(ncol)))
    if rk < ncol or rk != rk_aug:
        return None, rk, rk == rk_aug
    sol = {}
    for r in range(rk):
        c = next(c for c in range(ncol) if R[r, c] != 0)
        sol[c] = R[r, ncol] / R[r, c]
    return sol, rk, True


class FastPoint:
    """Original pipeline with fast evaluation: P_value through FastEval (no reduction)."""

    def __init__(self, X):
        self.X, self.fe = X, {}

    def __call__(self, pt, g):
        if id(pt) not in self.fe:
            self.fe[id(pt)] = (pt, FastEval(pt))
        return self.fe[id(pt)][1](self.X.P[g])


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    gmax = int(args.get("gmax", 5))
    mode = args.get("mode", "reduced")
    fast = args.get("fast", "1") == "1"
    M = int(args.get("M", 56))
    NA13, NB13 = int(args.get("NA13", 24)), int(args.get("NB13", 10 + 6 * gmax))
    NBG, NBR = int(args.get("NBG", max(22, 2 * gmax + 12))), int(args.get("NBR", 22))
    N = int(args.get("N", 24))
    pairs = [tuple(p.split(":")) for p in args.get("pairs", "1/3:1/5,1/4:2/7").split(",")]
    outf = args.get("out", "reduced_X18.json")
    T0 = time.time()
    X = X18(8, 8, verbose=False)
    X.genus1_gv()
    if mode == "reduced":
        red = Reduced(X, verbose=True, fast=fast)
    elif fast:
        X.P_value = FastPoint(X)
    out = {"mode": mode, "fast": fast, "params": {"M": M, "NA13": NA13, "NB13": NB13, "NBG": NBG, "NBR": NBR, "N": N,
                                                   "pairs": pairs}, "time": {}, "genus": {}}
    t0 = time.time()
    pts = [ConifoldPoint("D1", "1/2", M + 6, NBG, X.data), ConifoldPoint("D2", "1/2", M + 6, NBG, X.data),
           RegularPoint("R13", 2, NA13, NB13, X.data, safe=6), RegularPoint("Rinf", 3, run.NA_RINF, NBR, X.data)]
    out["time"]["points"] = time.time() - t0
    t0 = time.time()
    prs = [InvolutionPair(p1, p2, N, X.data) for p1, p2 in pairs]
    assert all(all(pr.pf_residual) for pr in prs)
    out["time"]["involution charts"] = time.time() - t0
    print("points %.1fs, involution charts %.1fs" % (out["time"]["points"], out["time"]["involution charts"]), flush=True)
    S = Solver(X, pts, nu=run.NU_INPUT, verbose=False)
    ref = {4: json.load(open("genus4_inv.json"))["gv4"], 5: json.load(open("genus5_X18.json"))["gv5"],
           6: json.load(open("genus6_X18.json"))["gv6"]}
    res = json.load(open("results_X18.json"))["gv"]
    for g in range(2, gmax + 1):
        tg = {}
        t0 = time.time()
        X.recursion(g)
        tg["recursion"] = time.time() - t0
        mons = box(g)
        blocks = {}
        for pidx in range(4):
            t0 = time.time()
            if pidx < 2:
                blocks["gap%d" % pidx] = S.gap_rows(g, mons, M, pidx)
            else:
                blocks["reg%d" % pidx] = S.reg_rows(g, mons, pidx)
            tg[list(blocks)[-1]] = time.time() - t0
        blocks["const"] = S.const_row(g, mons)
        for k, pr in enumerate(prs):
            t0 = time.time()
            blocks["inv%d" % k] = inv_rows(X, pr, g, mons)
            tg["inv%d" % k] = time.time() - t0
        t0 = time.time()
        sol, rk, cons = solve(blocks, len(mons))
        tg["solve"] = time.time() - t0
        info = {"unknowns": len(mons), "rank": rk, "consistent": cons,
                "rank gap+reg+const": Solver.rank_of(blocks, ["gap0", "gap1", "reg2", "reg3", "const"], list(range(len(mons))))}
        if sol is None:
            print("genus %d not determined:" % g, info, flush=True)
            out["genus"][g] = info
            break
        f = RF(CTX.from_dict({m: sol[c] * fmpq(432) ** m[0] * fmpq(-27) ** m[1] for c, m in enumerate(mons) if sol[c] != 0}),
               (2 * g - 2, 2 * g - 2))
        X.set_ambiguity(g, f)
        t0 = time.time()
        X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
        tg["gv"] = time.time() - t0
        num = {"%d,%d" % m: sol[c] for c, m in enumerate(mons) if sol[c] != 0}
        old = stored_f(g)
        info["f_equal_stored"] = set(num) == set(old) and all(str(v) == old[k] for k, v in num.items())
        stored = ref.get(g) or res.get(str(g))
        info["gv_mismatch_stored"] = [k for k, v in stored.items() if str(X.gv[g][tuple(int(x) for x in k.split(","))]) != v]
        info["nonintegral"] = [list(b) for b, v in X.gv[g].items() if v.q != 1]
        info["vanishing_violated"] = [list(b) for b, v in X.gv[g].items() if expected_zero(b, g) and v != 0]
        info["time"] = {k: round(v, 1) for k, v in tg.items()}
        info["time"]["total"] = round(sum(tg.values()), 1)
        out["genus"][g] = info
        print("genus %d:" % g, json.dumps(info), flush=True)
        json.dump(out, open(outf, "w"), indent=1)
    out["time"]["total"] = time.time() - T0
    print("total %.1fs" % out["time"]["total"], flush=True)
    json.dump(out, open(outf, "w"), indent=1)


if __name__ == "__main__":
    main()
