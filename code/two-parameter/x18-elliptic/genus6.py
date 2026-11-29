"""
Genus 6 of X_18 with the reduced recursion (reduced.py) and the fast local evaluation (fasteval.py), no enumerative
input.  Lower genera from the stored ambiguities f^(2..5) (check_reduced.stored_f); at g = 6 the blocks gap D1,
gap D2, reg D_(1,-3), reg D_(-1,0), const map and the involution symmetry at the pairs given (reduced_run.py).
Ranks are computed modulo the prime 2^61 - 1; the solution is then found exactly on a maximal set of independent rows,
and every row of every block is checked exactly.  The genus bounds of genus5_solve.expected_zero can be added
(gvin=1) but are not imposed by default.  Comparison with HKK arXiv:1501.04891 Appendix A (hkk_tables.py) and with the
base-degree-one Jacobi form (hkk_check.py).  Each block is cached in genus6_blocks.pkl with the orders it depends on.
NBG = 24 is the smallest b-order at the conifold points for which the polar part of the ambiguity columns reaches
tau^-1 at g = 6 (conifold.polar_tau raises otherwise; NBG = 22, enough at g <= 5, silently lost tau^-1, tau^-2).
usage: python3 genus6.py [M=56] [NA13=24] [NB13=46] [NBG=24] [NBR=22] [N=24] [pairs=1/3:1/5,1/4:2/7,-1/3:1/7]
                         [gvin=0] [cache=1] [out=genus6_X18.json]
"""
import sys, json, time, pickle
from flint import fmpq, fmpq_mat, nmod_mat
from bcov import X18
from conifold import ConifoldPoint
from regular import RegularPoint
from ambiguity import Solver, box
from involution import InvolutionPair, inv_rows
from ratfun import RF, CTX
from reduced import Reduced
from genus5 import gv_linear, ser_rows, deser_rows, q2t, t2q
from genus5_solve import rf_from_zbar, expected_zero
from check_reduced import stored_f
from hkk_tables import HKK
import run

P61 = 2 ** 61 - 1


def modp(v, p=P61):
    return int(v.p) % p * pow(int(v.q) % p, -1, p) % p


def modp_mat(rows, ncol, augmented=False, p=P61):
    L = []
    for row, rhs in rows:
        r = [0] * (ncol + (1 if augmented else 0))
        for c, v in row.items():
            r[c] = modp(v, p)
        if augmented:
            r[ncol] = modp(rhs, p)
        L.append(r)
    return nmod_mat(L, p) if L else nmod_mat(0, ncol + (1 if augmented else 0), p)


def rank_p(blocks, names, ncol, augmented=False):
    return modp_mat([r for nm in names for r in blocks[nm]], ncol, augmented).rank()


def solve_exact(rows, ncol):
    """Exact solution from a maximal set of independent rows (chosen mod p); None if the rank is < ncol."""
    T = modp_mat(rows, ncol).transpose()
    R, rk = T.rref()
    if rk < ncol:
        return None, rk
    piv = []
    for r in range(rk):
        piv.append(next(c for c in range(T.ncols()) if int(R[r, c]) != 0))
    A = fmpq_mat(ncol, ncol)
    b = fmpq_mat(ncol, 1)
    for n, k in enumerate(piv):
        row, rhs = rows[k]
        for c, v in row.items():
            A[n, c] = v
        b[n, 0] = rhs
    x = A.solve(b)
    return [x[c, 0] for c in range(ncol)], rk


def residual(rows, sol):
    return sum(1 for row, rhs in rows if sum((v * sol[c] for c, v in row.items()), fmpq(0)) != rhs)


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    g = 6
    M = int(args.get("M", 56))
    NA13, NB13 = int(args.get("NA13", 24)), int(args.get("NB13", 10 + 6 * g))
    NBG, NBR = int(args.get("NBG", 24)), int(args.get("NBR", 22))
    N = int(args.get("N", 24))
    pairs = [tuple(p.split(":")) for p in args.get("pairs", "1/3:1/5,1/4:2/7,-1/3:1/7").split(",")]
    gvin = args.get("gvin", "0") == "1"
    use_cache = args.get("cache", "1") == "1"
    outf = args.get("out", "genus6_X18.json")
    params = {"M": M, "NA13": NA13, "NB13": NB13, "NBG": NBG, "NBR": NBR, "N": N, "pairs": pairs}
    T0 = time.time()
    tm = {}
    X = X18(8, 8, verbose=False)
    X.genus1_gv()
    Reduced(X, verbose=True, fast=True)
    for h in range(2, g):
        X.recursion(h)
        X.set_ambiguity(h, rf_from_zbar(stored_f(h), h))
        X.gv[h] = X.gv_from_Fq(h, X.Fq(h))
    t0 = time.time()
    X.recursion(g)
    tm["lower genera"] = t0 - T0
    tm["recursion"] = time.time() - t0
    print("lower genera %.1fs, genus-6 recursion %.1fs" % (tm["lower genera"], tm["recursion"]), flush=True)
    mons = box(g)
    ncol = len(mons)
    # per-block cache: a block is reused when the orders it depends on are unchanged
    keys = {"gap0": ("gap", M, NBG), "gap1": ("gap", M, NBG), "reg2": ("reg", NA13, NB13), "reg3": ("reg", NBR),
            "const": ("const",)}
    keys.update({"inv%d" % k: ("inv", N, tuple(p)) for k, p in enumerate(pairs)})
    C = {"mons": mons, "blocks": {}}
    if use_cache:
        try:
            C = pickle.load(open("genus6_blocks.pkl", "rb"))
        except FileNotFoundError:
            pass
        if "params" in C:     # first format: one parameter set for all blocks
            p = C["params"]
            old = {"gap0": ("gap", p["M"], p["NBG"]), "gap1": ("gap", p["M"], p["NBG"]), "reg2": ("reg", p["NA13"], p["NB13"]),
                   "reg3": ("reg", p["NBR"]), "const": ("const",)}
            old.update({"inv%d" % k: ("inv", p["N"], tuple(q)) for k, q in enumerate(p["pairs"])})
            C = {"mons": C["mons"], "blocks": {nm: (old[nm], rows, C["time"].get(nm)) for nm, rows in C["blocks"].items()}}
        assert [tuple(m) for m in C["mons"]] == mons
    blocks = {}
    for nm, key in keys.items():
        if nm in C["blocks"] and C["blocks"][nm][0] == key:
            blocks[nm] = deser_rows(C["blocks"][nm][1])
            tm["cached " + nm] = C["blocks"][nm][2] or 0.0
    missing = [nm for nm in keys if nm not in blocks]
    print("cached blocks:", sorted(blocks), "to compute:", missing, flush=True)
    t0 = time.time()
    pts = [ConifoldPoint("D1", "1/2", M + 6, NBG, X.data) if "gap0" in missing else None,
           ConifoldPoint("D2", "1/2", M + 6, NBG, X.data) if "gap1" in missing else None,
           RegularPoint("R13", 2, NA13, NB13, X.data, safe=6) if "reg2" in missing else None,
           RegularPoint("Rinf", 3, run.NA_RINF, NBR, X.data) if "reg3" in missing else None]
    tm["points"] = time.time() - t0
    t0 = time.time()
    prs = {k: InvolutionPair(p1, p2, N, X.data) for k, (p1, p2) in enumerate(pairs) if "inv%d" % k in missing}
    assert all(all(pr.pf_residual) for pr in prs.values())
    tm["involution charts"] = time.time() - t0
    print("points %.1fs, involution charts %.1fs" % (tm["points"], tm["involution charts"]), flush=True)
    S = Solver(X, pts, nu=run.NU_INPUT, verbose=True)
    for nm in missing:
        t0 = time.time()
        if nm.startswith("gap"):
            blocks[nm] = S.gap_rows(g, mons, M, int(nm[3:]))
        elif nm.startswith("reg"):
            blocks[nm] = S.reg_rows(g, mons, int(nm[3:]))
        elif nm == "const":
            blocks[nm] = S.const_row(g, mons)
        else:
            blocks[nm] = inv_rows(X, prs[int(nm[3:])], g, mons)
        tm[nm] = time.time() - t0
        print("  %s: %d rows %.1fs" % (nm, len(blocks[nm]), tm[nm]), flush=True)
        C["blocks"][nm] = (keys[nm], ser_rows(blocks[nm]), tm[nm])
    if missing:
        pickle.dump(C, open("genus6_blocks.pkl", "wb"))
    t0 = time.time()
    nP, lin = gv_linear(X, g, mons)
    tm["GV linear map"] = time.time() - t0
    base = ["gap0", "gap1", "const", "reg2", "reg3"]
    invs = sorted(k for k in blocks if k.startswith("inv"))
    out = {"params": params, "unknowns": ncol, "rows": {k: len(v) for k, v in blocks.items()}}
    t0 = time.time()
    for nm in blocks:
        out["rank " + nm] = rank_p(blocks, [nm], ncol)
    out["rank gap+reg+const"] = rank_p(blocks, base, ncol)
    out["rank inv"] = rank_p(blocks, invs, ncol)
    for k in range(1, len(invs) + 1):
        out["rank gap+reg+const+" + "+".join(invs[:k])] = rank_p(blocks, base + invs[:k], ncol)
    names = base + invs
    out["rank all"] = rank_p(blocks, names, ncol)
    out["consistent mod p"] = out["rank all"] == rank_p(blocks, names, ncol, True)
    van = [b for b in nP if expected_zero(b, g)]
    blocks["gv"] = [({c: lin[c][b] for c in range(ncol) if lin[c].get(b, 0) != 0}, -nP[b]) for b in van]
    out["n_expected_zero"] = len(van)
    out["rank all + genus bounds"] = rank_p(blocks, names + ["gv"], ncol)
    out["consistent mod p with genus bounds"] = out["rank all + genus bounds"] == rank_p(blocks, names + ["gv"], ncol, True)
    if gvin:
        names = names + ["gv"]
    tm["ranks"] = time.time() - t0
    print(json.dumps(out), flush=True)
    t0 = time.time()
    rows = [r for nm in names for r in blocks[nm]]
    sol, rk = solve_exact(rows, ncol)
    if sol is None:
        A = modp_mat(rows, ncol)
        K, nul = A.nullspace()
        ker = [[int(K[c, k]) for c in range(ncol)] for k in range(nul)]
        out["kernel support"] = [[list(mons[c]) for c in range(ncol) if v[c]] for v in ker]
        print("genus 6 not determined: rank %d of %d; kernel supports:" % (rk, ncol), flush=True)
        for s in out["kernel support"]:
            print("  ", s, flush=True)
        out["time"] = {k: round(v, 1) for k, v in tm.items()}
        json.dump(out, open(outf, "w"), indent=1)
        return
    out["exact residual rows"] = {nm: residual(blocks[nm], sol) for nm in blocks}
    out["consistent"] = all(out["exact residual rows"][nm] == 0 for nm in names)
    tm["solve"] = time.time() - t0
    n6 = {b: nP[b] + sum((lin[c].get(b, 0) * sol[c] for c in range(ncol)), fmpq(0)) for b in nP}
    X.set_ambiguity(g, RF(CTX.from_dict({m: sol[c] * fmpq(432) ** m[0] * fmpq(-27) ** m[1]
                                         for c, m in enumerate(mons) if sol[c] != 0}), (2 * g - 2, 2 * g - 2)))
    t0 = time.time()
    X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
    tm["gv"] = time.time() - t0
    out["gv from f equals linear map"] = all(X.gv[g][b] == n6[b] for b in n6)
    nonint = [b for b, v in n6.items() if v.q != 1]
    hk = [(b, v, n6[b]) for b, v in HKK[g].items() if b in n6 and n6[b] != v]
    zeros = [b for b in van if n6[b] != 0]
    import hkk_check
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        hkk_check.main(gmax=g, dmax=8, path="/nonexistent")
    line = next(l for l in buf.getvalue().splitlines() if l.strip().startswith("g=%d:" % g))
    hk1 = [fmpq(int(x)) for x in line.split("[")[1].split("]")[0].replace("'", "").split(",")]
    out.update({"nonintegral": [list(b) for b in nonint], "hkk_compared": sum(1 for b in HKK[g] if b in n6),
                "hkk_mismatch": [[list(b), v, str(w)] for b, v, w in hk], "expected_zero_violations": [list(b) for b in zeros]})
    out["hkk_base1_formula"] = [str(x) for x in hk1]
    out["hkk_base1_formula_agree"] = all(n6[(d, 1)] == hk1[d] for d in range(9) if (d, 1) in n6)
    out["numerator_zbar"] = {"%d,%d" % mons[c]: str(sol[c]) for c in range(ncol) if sol[c] != 0}
    out["gv6"] = {"%d,%d" % b: str(v) for b, v in sorted(n6.items())}
    tm["total"] = time.time() - T0
    out["time"] = {k: round(v, 1) for k, v in tm.items()}
    print("genus 6 determined (rank %d); consistent %s; non-integral %d; HKK mismatches %d of %d; genus bounds violated "
          "%d of %d" % (rk, out["consistent"], len(nonint), len(hk), out["hkk_compared"], len(zeros), len(van)), flush=True)
    for d2 in range(9):
        print("  d2=%d:" % d2, [str(n6.get((d1, d2), "-")) for d1 in range(9)], flush=True)
    json.dump(out, open(outf, "w"), indent=1)
    print("total %.1fs" % tm["total"], flush=True)


if __name__ == "__main__":
    main()
