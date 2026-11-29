"""
Exploratory: counting of unknowns versus conditions at genus 4 (beyond the tables of arXiv:1205.1784).
Fixes g = 2, 3 as in run.py, builds P^(4), and reports the ranks of the boundary conditions for the
ansatz box_4 (290 monomials); if the system is determined, extracts n^(4)_(d1,d2) for d1, d2 <= 7.
Rinf at genus 4 allows w^-1 (t_o^0), so only the w^-3, w^-2 coefficients are constrained.
usage: python3 genus4.py [M=40] [NA13=20] [NB13=64]
"""
import sys, json, time
from bcov import X18
from conifold import ConifoldPoint
from regular import RegularPoint
from ambiguity import Solver
import run


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    M = int(args.get("M", 40))
    NA13 = int(args.get("NA13", 20))
    NB13 = int(args.get("NB13", 64))
    T0 = time.time()
    X = X18(8, 8, verbose=True)
    X.genus1_gv()
    pts = [ConifoldPoint("D1", "1/2", M + 6, 18, X.data), ConifoldPoint("D2", "1/2", M + 6, 18, X.data),
           RegularPoint("R13", 2, NA13, NB13, X.data, safe=6), RegularPoint("Rinf", 3, run.NA_RINF, 18, X.data)]
    print("points built %.1fs" % (time.time() - T0), flush=True)
    S = Solver(X, pts)
    for g in (2, 3):
        X.recursion(g)
        f, info = S.solve(g, M=M, gv_vanish=run.GV_VANISH_ASYZ.get(g, ()))
        X.set_ambiguity(g, f)
        X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
    g = 4
    X.recursion(g)
    van = [(d, 0) for d in range(1, 8)] + [(d, 1) for d in range(0, 4)] + [(d, 2) for d in range(0, 3)]
    out = {}
    for label, gv in (("gap+reg+const", ()), ("gap+reg+const+GV(fiber, base deg 1,2)", van)):
        mons, blocks, colkeys = S.system(g, M=M, gv_vanish=gv)
        r = {"unknowns": len(colkeys)}
        for nm in blocks:
            r["rank " + nm] = S.rank_of(blocks, [nm], colkeys)
        order = list(blocks)
        r["rank total"] = S.rank_of(blocks, order, colkeys)
        r["consistent"] = r["rank total"] == S.rank_of(blocks, order, colkeys, augmented=True)
        out[label] = r
        print("genus 4,", label, json.dumps(r), "%.1fs" % (time.time() - T0), flush=True)
        if r["rank total"] == r["unknowns"] and r["consistent"]:
            f, info = S.solve(g, M=M, gv_vanish=gv)
            X.set_ambiguity(g, f)
            n4 = X.gv_from_Fq(g, X.Fq(g))
            out["gv4"] = {"%d,%d" % b: str(v) for b, v in n4.items()}
            for d2 in range(8):
                print("  d2=%d:" % d2, [str(n4.get((d1, d2), 0)) for d1 in range(8)])
            hkk = [0, 0, 0, 0, 15, -5256, 665745, 1026975768]     # hkk_check.py, base degree one
            out["hkk_base1_agree"] = all(n4[(d, 1)] == hkk[d] for d in range(8))
            out["fiber_zero"] = all(n4[(d, 0)] == 0 for d in range(1, 8))
            print("  base-degree-one row = HKK prediction:", out["hkk_base1_agree"], "; n4_(d,0) = 0:", out["fiber_zero"])
            break
    json.dump(out, open("genus4_X18.json", "w"), indent=1)


if __name__ == "__main__":
    main()
