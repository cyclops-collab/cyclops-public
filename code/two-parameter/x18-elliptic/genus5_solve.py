"""
Genus 5: solve for f^(5) from the cached blocks of genus5.py (gap D1, gap D2, reg D(1,-3), reg D(-1,0), const map)
plus the involution symmetry I (involution.py) at pairs of I-related regular points; no GV input unless gvin=1.
Compares n^(5) with HKK arXiv:1501.04891 Appendix A and checks integrality and the genus bounds (not imposed).
usage: python3 genus5_solve.py [N=24] [pairs=1/3:1/5,1/4:2/7,-1/3:1/7] [f4=genus5_f4.json] [gvin=0] [stage=all|inv]
(stage=inv only computes and caches the involution rows, which do not need genus5_blocks.pkl)
"""
import sys, json, time, pickle
from flint import fmpq, fmpq_mat
from bcov import X18
from ratfun import RF, CTX
from ambiguity import Solver
from involution import InvolutionPair, inv_rows
from genus5 import deser_rows, ser_rows, t2q
from ambiguity import box
from hkk_tables import HKK


def rf_from_zbar(num, g):
    d = {}
    for k, v in num.items():
        i, j = map(int, k.split(","))
        d[(i, j)] = fmpq(*map(int, v.split("/"))) if "/" in v else fmpq(int(v))
    return RF(CTX.from_dict({m: c * fmpq(432) ** m[0] * fmpq(-27) ** m[1] for m, c in d.items()}), (2 * g - 2, 2 * g - 2))


def expected_zero(b, g):
    """Genus bounds of the draft, subsection "Constant map and vanishing invariants" (curves of base degree <= 2, curves in E = P^2)."""
    d1, d2 = b
    if d2 == 0:
        return d1 >= 1 and g >= 2
    if d2 == 1:
        return d1 < g
    if d2 == 2:
        return 2 * d1 < min(2 * g, g + 4)
    if d1 == 0:
        return g > (d2 - 1) * (d2 - 2) // 2
    return False


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    N = int(args.get("N", 24))
    pairs = [tuple(p.split(":")) for p in args.get("pairs", "1/3:1/5,1/4:2/7,-1/3:1/7").split(",")]
    f4file = args.get("f4", "genus5_f4.json")
    gvin = args.get("gvin", "0") == "1"
    stage = args.get("stage", "all")
    T0 = time.time()
    X = X18(8, 8, verbose=False)
    X.genus1_gv()
    res = json.load(open("results_X18.json"))
    for g in (2, 3, 4):
        num = res["ambiguity"][str(g)]["numerator_zbar"] if g < 4 else json.load(open(f4file))["numerator_zbar"]
        X.recursion(g)
        X.set_ambiguity(g, rf_from_zbar(num, g))
        X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
    g = 5
    X.recursion(g)
    print("lower genera and P^(5) %.1fs" % (time.time() - T0), flush=True)
    # involution rows (cached in genus5_inv_rows.pkl, independent of the boundary blocks)
    mons = box(g)
    key = (N, tuple(pairs))
    try:
        IC = pickle.load(open("genus5_inv_rows.pkl", "rb"))
    except FileNotFoundError:
        IC = {}
    if key not in IC:
        IC[key] = {}
        for k, (p1, p2) in enumerate(pairs):
            t0 = time.time()
            pr = InvolutionPair(p1, p2, N, X.data)
            assert all(pr.pf_residual)
            IC[key]["inv%d" % k] = ser_rows(inv_rows(X, pr, g, mons))
            print("  involution rows at p = (%s, %s): %d rows, %.1fs" % (p1, p2, len(IC[key]["inv%d" % k]), time.time() - t0), flush=True)
        pickle.dump(IC, open("genus5_inv_rows.pkl", "wb"))
    if stage == "inv":
        return
    C = pickle.load(open("genus5_blocks.pkl", "rb"))
    assert [tuple(m) for m in C["mons"]] == mons
    blocks = {k: deser_rows(v) for k, v in C["blocks"].items()}
    blocks.update({k: deser_rows(v) for k, v in IC[key].items()})
    nP = {b: t2q(v) for b, v in C["nP"].items()}
    lin = [{b: t2q(v) for b, v in L.items()} for L in C["lin"]]
    colkeys = list(range(len(mons)))
    base = ["gap0", "gap1", "const", "reg2", "reg3"]
    invs = [k for k in blocks if k.startswith("inv")]
    out = {"unknowns": len(mons), "N": N, "pairs": pairs}
    rk = lambda names, aug=False: Solver.rank_of(blocks, names, colkeys, augmented=aug)
    for nm in blocks:
        out["rank " + nm] = rk([nm])
    out["rank gap+reg+const"] = rk(base)
    out["rank inv"] = rk(invs)
    out["rank gap+const+inv"] = rk(["gap0", "gap1", "const"] + invs)
    out["rank all"] = rk(base + invs)
    out["consistent"] = out["rank all"] == rk(base + invs, True)
    print(json.dumps(out), flush=True)
    names = base + invs
    if gvin:
        van = [b for b in nP if b[0] <= 7 and b[1] <= 7 and expected_zero(b, g)]
        blocks["gv"] = [({c: lin[c][b] for c in colkeys if lin[c].get(b, 0) != 0}, -nP[b]) for b in van]
        names.append("gv")
        out["rank with GV vanishing"] = rk(names)
        out["consistent with GV"] = out["rank with GV vanishing"] == rk(names, True)
        print("with %d vanishing GV conditions: rank %d, consistent %s" % (len(van), out["rank with GV vanishing"], out["consistent with GV"]), flush=True)
    rows = [r for nm in names for r in blocks[nm]]
    A = fmpq_mat(len(rows), len(colkeys) + 1)
    for n_, (row, rhs) in enumerate(rows):
        for c, v in row.items():
            A[n_, c] = v
        A[n_, len(colkeys)] = rhs
    R, rank = A.rref()
    if rank < len(colkeys):
        print("genus 5 not determined: rank %d of %d" % (rank, len(colkeys)), flush=True)
        json.dump(out, open("genus5_X18.json", "w"), indent=1)
        return
    sol = {}
    for r in range(rank):
        c = next(c for c in range(len(colkeys)) if R[r, c] != 0)
        sol[c] = R[r, len(colkeys)] / R[r, c]
    n5 = {}
    for b in nP:
        n5[b] = nP[b] + sum((lin[c].get(b, 0) * sol[c] for c in colkeys), fmpq(0))
    nonint = [b for b, v in n5.items() if v.q != 1]
    hk = [(b, v, n5[b]) for b, v in HKK[5].items() if b in n5 and n5[b] != v]
    zeros = [b for b in n5 if expected_zero(b, g) and n5[b] != 0]
    hkk1 = [0, 0, 0, 0, 0, -18, 6270, -785916]       # HKK Jacobi formula, base degree one (hkk_check.py gmax=5)
    out["hkk_base1_formula_agree"] = all(n5[(d, 1)] == hkk1[d] for d in range(8))
    out.update({"nonintegral": [list(b) for b in nonint], "hkk_compared": sum(1 for b in HKK[5] if b in n5),
                "hkk_mismatch": [[list(b), v, str(w)] for b, v, w in hk], "expected_zero_violations": [list(b) for b in zeros],
                "n_expected_zero": sum(1 for b in n5 if expected_zero(b, g)),
                "numerator_zbar": {"%d,%d" % mons[c]: str(sol[c]) for c in colkeys if sol[c] != 0},
                "gv5": {"%d,%d" % b: str(v) for b, v in sorted(n5.items())}})
    print("genus 5 determined; non-integral: %d; HKK mismatches: %d of %d; vanishing violated: %d of %d; "
          "base-degree-one row = HKK formula (d1 <= 7): %s" % (len(nonint), len(hk), out["hkk_compared"], len(zeros),
                                                               out["n_expected_zero"], out["hkk_base1_formula_agree"]), flush=True)
    for d2 in range(8):
        print("  d2=%d:" % d2, [str(n5.get((d1, d2), "-")) for d1 in range(8)], flush=True)
    json.dump(out, open("genus5_X18.json", "w"), indent=1)
    print("total %.1fs" % (time.time() - T0), flush=True)


if __name__ == "__main__":
    main()
