"""
Counting of unknowns versus independent boundary conditions for f^(g), g = 2, 3 (writes counting_X18.json).

For each genus: rank of each block of conditions separately and cumulatively, as a function of the
expansion order M along the conifold divisors (the regularity blocks are saturated at the orders used),
and the same for an enlarged ansatz box (ext) to show that the extra monomials are excluded.
usage: python3 counting.py [Mlist=16,24,32,40] [ext=2,2,3]
"""
import sys, json, time
from bcov import X18
from conifold import ConifoldPoint
from regular import RegularPoint
from ambiguity import Solver
import run


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    Ms = [int(x) for x in args.get("Mlist", "16,24,32,40").split(",")]
    ext = tuple(int(x) for x in args.get("ext", "2,2,3").split(","))
    Mmax = max(Ms)
    X = X18(8, 8, verbose=False)
    X.genus1_gv()
    pts = [ConifoldPoint("D1", "1/2", Mmax + 6, run.NB_GAP, X.data), ConifoldPoint("D2", "1/2", Mmax + 6, run.NB_GAP, X.data),
           RegularPoint("R13", 2, run.NA_R13, run.NB_R13, X.data, safe=6), RegularPoint("Rinf", 3, run.NA_RINF, run.NB_RINF, X.data)]
    S = Solver(X, pts, verbose=False)
    names = {"gap0": "gap D1", "gap1": "gap D2", "reg2": "reg D(1,-3)", "reg3": "reg D(-1,0)", "const": "const map", "gv": "n^(2)_(0,1)=0"}
    out = {}
    for g in (2, 3):
        X.recursion(g)
        out[g] = {}
        for label, e in (("box", (0, 0, 0)), ("ext", ext)):
            for M in (Ms if label == "box" else [Mmax]):
                mons, blocks, colkeys = S.system(g, M=M, gv_vanish=run.GV_VANISH_ASYZ.get(g, ()), ext=e)
                r = {"unknowns": len(colkeys), "monomials": len(mons), "M": M}
                for nm in blocks:
                    r["rank " + names[nm]] = S.rank_of(blocks, [nm], colkeys)
                cum = []
                order = [n for n in ("gap0", "gap1", "const", "reg2", "reg3", "gv") if n in blocks]
                for k in range(1, len(order) + 1):
                    cum.append(("+".join(names[n] for n in order[:k]), S.rank_of(blocks, order[:k], colkeys)))
                r["cumulative"] = cum
                # what the regularity conditions add, and what the gap adds
                r["rank without regularity"] = S.rank_of(blocks, [n for n in order if not n.startswith("reg")], colkeys)
                r["rank without gap"] = S.rank_of(blocks, [n for n in order if not n.startswith("gap")], colkeys)
                r["consistent"] = S.rank_of(blocks, order, colkeys) == S.rank_of(blocks, order, colkeys, augmented=True)
                out[g]["%s_M%d" % (label, M)] = r
                print("g=%d %s M=%d:" % (g, label, M), json.dumps(r))
        # fix f^(g) to proceed to the next genus
        f, info = S.solve(g, M=Mmax, gv_vanish=run.GV_VANISH_ASYZ.get(g, ()))
        X.set_ambiguity(g, f)
        X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
    out["nu"] = {str(k): str(v) for k, v in S.nu.items()}
    # genus 2 with the conifold normalizations from the integral periods (normalization.py): no GV input
    Snu = Solver(X, pts, verbose=False, nu=run.NU_INPUT)
    mons, blocks, colkeys = Snu.system(2, M=Mmax)
    r = {"unknowns": len(colkeys), "M": Mmax}
    for nm in blocks:
        r["rank " + names[nm]] = Snu.rank_of(blocks, [nm], colkeys)
    order = [n for n in ("gap0", "gap1", "const", "reg2", "reg3") if n in blocks]
    r["cumulative"] = [("+".join(names[n] for n in order[:k]), Snu.rank_of(blocks, order[:k], colkeys)) for k in range(1, len(order) + 1)]
    r["consistent"] = Snu.rank_of(blocks, order, colkeys) == Snu.rank_of(blocks, order, colkeys, augmented=True)
    out["2_nu_input"] = r
    print("g=2 with nu from the periods:", json.dumps(r))
    json.dump(out, open("counting_X18.json", "w"), indent=1)


if __name__ == "__main__":
    main()
