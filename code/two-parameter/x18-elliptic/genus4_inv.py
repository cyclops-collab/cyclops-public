"""
Genus 4 with the involution symmetry I (F^(g) -> (-1)^(g-1) F^(g)) added to gap + regularity + constant map,
without vanishing GV invariants.  usage: python3 genus4_inv.py [M=40] [NA13=20] [NB13=64] [N=24] [pairs=1/3:1/5,1/4:2/7]
"""
import sys, json, time
from bcov import X18
from conifold import ConifoldPoint
from regular import RegularPoint
from ambiguity import Solver, box
from involution import InvolutionPair, inv_rows
import run


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    M = int(args.get("M", 40)); NA13 = int(args.get("NA13", 20)); NB13 = int(args.get("NB13", 64)); N = int(args.get("N", 24))
    plist = [tuple(p.split(":")) for p in args.get("pairs", "1/3:1/5,1/4:2/7").split(",")]
    T0 = time.time()
    X = X18(8, 8, verbose=False)
    X.genus1_gv()
    pts = [ConifoldPoint("D1", "1/2", M + 6, 18, X.data), ConifoldPoint("D2", "1/2", M + 6, 18, X.data),
           RegularPoint("R13", 2, NA13, NB13, X.data, safe=6), RegularPoint("Rinf", 3, run.NA_RINF, 18, X.data)]
    pairs = [InvolutionPair(p1, p2, N, X.data) for p1, p2 in plist]
    print("points built %.1fs; PF invariance:" % (time.time() - T0), [all(p.pf_residual) for p in pairs], flush=True)
    S = Solver(X, pts, nu=run.NU_INPUT, verbose=False)
    out = {}
    for g in (2, 3, 4):
        X.recursion(g)
        mons, blocks, colkeys = S.system(g, M=M)
        for k, pr in enumerate(pairs):
            blocks["inv%d" % k] = inv_rows(X, pr, g, mons)
        r = {"unknowns": len(colkeys)}
        for nm in blocks:
            r["rank " + nm] = S.rank_of(blocks, [nm], colkeys)
        base = ["gap0", "gap1", "const", "reg2", "reg3"]
        r["rank gap+reg+const"] = S.rank_of(blocks, base, colkeys)
        invs = ["inv%d" % k for k in range(len(pairs))]
        r["rank inv (all pairs)"] = S.rank_of(blocks, invs, colkeys)
        r["rank gap+const+inv"] = S.rank_of(blocks, ["gap0", "gap1", "const"] + invs, colkeys)
        allb = base + invs
        r["rank all"] = S.rank_of(blocks, allb, colkeys)
        r["consistent"] = r["rank all"] == S.rank_of(blocks, allb, colkeys, augmented=True)
        print("genus %d:" % g, json.dumps(r), "%.1fs" % (time.time() - T0), flush=True)
        out[g] = r
        f, info = S.solve(g, M=M) if g < 4 else (None, None)
        if g == 4 and r["rank all"] == r["unknowns"] and r["consistent"]:
            # solve with all blocks
            from flint import fmpq_mat
            from ratfun import RF, CTX
            from flint import fmpq
            rows = [row for nm in allb for row in blocks[nm]]
            A = fmpq_mat(len(rows), len(colkeys) + 1)
            for n_, (row, rhs) in enumerate(rows):
                for k, v in row.items():
                    A[n_, k] = v
                A[n_, len(colkeys)] = rhs
            R, rank = A.rref()
            sol = {}
            for rr in range(rank):
                c = next(c for c in range(len(colkeys)) if R[rr, c] != 0)
                sol[c] = R[rr, len(colkeys)] / R[rr, c]
            num = CTX.from_dict({(i, j): sol[ci] * fmpq(432) ** i * fmpq(-27) ** j for ci, (i, j) in enumerate(mons) if sol[ci] != 0})
            f = RF(num, (2 * g - 2, 2 * g - 2))
        if f is None:
            break
        X.set_ambiguity(g, f)
        X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
    if 4 in X.gv:
        ref = json.load(open("genus4_X18.json"))["gv4"]
        bad = [k for k, v in ref.items() if str(X.gv[4][tuple(map(int, k.split(",")))]) != v]
        out["g4_vs_GVinput_solution_mismatches"] = len(bad)
        out["gv4"] = {"%d,%d" % b: str(v) for b, v in sorted(X.gv[4].items())}
        out["numerator_zbar"] = {"%d,%d" % mons[c]: str(sol[c]) for c in sol if sol[c] != 0}
        print("genus 4 without GV input vs genus4_X18.json: %d mismatches" % len(bad), flush=True)
    json.dump(out, open("genus4_inv.json", "w"), indent=1)


if __name__ == "__main__":
    main()
