"""
Driver: GV invariants of X_18(1,1,1,6,9) from the BCOV holomorphic anomaly in the special polynomial ring,
with the holomorphic ambiguity fixed by boundary conditions, and comparison with
  * Candelas-Font-Katz-Morrison hep-th/9403187 (genus 0, Table 7.1; genus-one d_jk, Table 7.2),
  * Alim-Scheidegger-Yau-Zhou arXiv:1205.1784 Appendix C (genus 0..3) and Appendix B (f^(2), f^(3)).

usage:  python3 run.py [gmax=3] [dmax=7] [out=results_X18.json] [gvinput=0|1]
"""
import sys, json, time
from math import gcd
import sympy as sp
from flint import fmpq
from bcov import X18, const_map
from conifold import ConifoldPoint
from regular import RegularPoint
from ambiguity import Solver, box
from ratfun import RF, CTX
from asyz_tables import ASYZ
from asyz_ambiguity import P2 as ASYZ_P2, P3 as ASYZ_P3
from cfkm_table import CFKM, CFKM_D

# expansion orders of the local boundary conditions (ranks are saturated at these values, see README)
M_GAP = 24            # orders a^0..a^(M-1) along the conifold divisors
NB_GAP = 14
NA_R13, NB_R13 = 20, 44
NA_RINF, NB_RINF = 20, 16
POINTS = [("gap", "D1", "1/2"), ("gap", "D2", "1/2"), ("reg", "R13", 2), ("reg", "Rinf", 3)]
# Conifold normalizations nu = (2 pi i lambda)^-2 at the points of POINTS (index 0 = D1, 1 = D2), obtained by
# numerical analytic continuation of the integral periods (normalization.py, normalization_X18.json: 34 digits).
# With them no enumerative input is needed.  gvinput=1 instead treats nu as unknown at genus 2 and imposes
# n^(2)_(0,1) = 0 as in ASYZ.
NU_INPUT = {0: fmpq(3), 1: fmpq(-3)}
GV_VANISH_ASYZ = {2: [(0, 1)]}     # ASYZ: no genus-2 curves of degree one in the base
GV_VANISH = {}


def moebius_d(n):
    """BCOV/CFKM genus-one numbers d_beta = sum_{k | beta} mu(k) n^1_{beta/k}."""
    d = {}
    for b in n:
        g = gcd(*b)
        d[b] = sum(int(sp.mobius(k)) * n[(b[0] // k, b[1] // k)] for k in range(1, g + 1) if g % k == 0)
    return d


def asyz_f(g):
    if g == 2:
        return RF(CTX.from_dict({(i, j): fmpq(int(c)) * fmpq(432) ** i * fmpq(-27) ** j / 155520
                                 for (i, j), c in ASYZ_P2.items()}), (2, 2))
    if g == 3:
        return RF(CTX.from_dict({(i, j): -fmpq(int(c)) * fmpq(432) ** i * fmpq(-27) ** j / 38093690880
                                 for (i, j), c in ASYZ_P3.items()}), (4, 4))
    return None


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    gmax = int(args.get("gmax", 3))
    dmax = int(args.get("dmax", 7))
    out = args.get("out", "results_X18.json")
    T0 = time.time()
    X = X18(dmax + 1, dmax + 1)
    res = {"model": "X_18(1,1,1,6,9)", "dmax": dmax, "gv": {}, "checks": {}, "ambiguity": {}, "counting": {}}
    # ---------------- genus 0
    n0 = X.gv[0]
    bad_cfkm = [k for k, v in CFKM.items() if n0[k] != v]
    bad0 = [b for b in n0 if b[0] <= 7 and b[1] <= 7 and n0[b] != ASYZ[0][b[1]][b[0]]]
    print("genus 0: %d/%d CFKM entries agree; ASYZ table: %d mismatches of 63" % (len(CFKM) - len(bad_cfkm), len(CFKM), len(bad0)))
    res["checks"]["g0"] = {"cfkm_mismatch": [list(k) for k in bad_cfkm], "asyz_mismatch": [list(b) for b in bad0]}
    # ---------------- genus 1
    n1 = X.genus1_gv()
    d1 = moebius_d(n1)
    bad1_gv = [b for b in n1 if b[0] <= 7 and b[1] <= 7 and n1[b] != ASYZ[1][b[1]][b[0]]]
    bad1_d = [b for b in d1 if b[0] <= 7 and b[1] <= 7 and d1[b] != ASYZ[1][b[1]][b[0]]]
    bad_cfkm_d = [k for k, v in CFKM_D.items() if d1[k] != v]
    print("genus 1: ASYZ table vs GV n^1: %d mismatches; vs d_beta = sum mu(k) n^1_(beta/k): %d mismatches; "
          "CFKM d_jk: %d mismatches of %d" % (len(bad1_gv), len(bad1_d), len(bad_cfkm_d), len(CFKM_D)))
    res["checks"]["g1"] = {"asyz_vs_gv_mismatch": {"%d,%d" % b: [str(n1[b]), ASYZ[1][b[1]][b[0]]] for b in sorted(bad1_gv)},
                           "asyz_vs_d_mismatch": [list(b) for b in bad1_d], "cfkm_d_mismatch": [list(k) for k in bad_cfkm_d]}
    res["gv"]["1_d"] = {"%d,%d" % b: str(v) for b, v in d1.items()}
    # ---------------- boundary points
    t0 = time.time()
    pts = []
    for typ, kind, p0 in POINTS:
        if typ == "gap":
            pts.append(ConifoldPoint(kind, p0, M_GAP + 6, NB_GAP, X.data))
        elif kind == "R13":
            pts.append(RegularPoint(kind, p0, NA_R13, NB_R13, X.data, safe=6))
        else:
            pts.append(RegularPoint(kind, p0, NA_RINF, NB_RINF, X.data))
    print("local expansions at %s built in %.1fs" % ([(k, str(p)) for _, k, p in POINTS], time.time() - t0))
    gvinput = args.get("gvinput", "0") == "1"
    gv_vanish = GV_VANISH_ASYZ if gvinput else GV_VANISH
    S = Solver(X, pts, nu=None if gvinput else NU_INPUT)
    print("conifold normalizations: %s" % ("unknown at genus 2, n^(2)_(0,1) = 0 imposed (ASYZ)" if gvinput else
                                            "nu_D1 = 3, nu_D2 = -3 from the integral periods; no GV input"))
    # ---------------- higher genus
    for g in range(2, gmax + 1):
        t0 = time.time()
        X.recursion(g)
        f, info = S.solve(g, M=M_GAP, gv_vanish=gv_vanish.get(g, ()))
        if f is None:
            print("genus %d: ambiguity not determined (%s)" % (g, info))
            res["counting"][g] = {k: v for k, v in info.items() if k != "p"}
            break
        X.set_ambiguity(g, f)
        ng = X.gv_from_Fq(g, X.Fq(g))
        X.gv[g] = ng
        line = "genus %d: f^(g) fixed (%d unknowns, rank %d) in %.1fs" % (g, info["unknowns"], info["rank"], time.time() - t0)
        if g <= 3:
            badg = [b for b in ng if b[0] <= 7 and b[1] <= 7 and ng[b] != ASYZ[g][b[1]][b[0]]]
            dfa = (f - asyz_f(g)).reduce()
            line += "; ASYZ table: %d mismatches of 63; f - f_ASYZ(App. B) = %s" % (
                len(badg), dfa.n if dfa.e == (0, 0) and dfa.n.is_constant() else "non-constant!")
            res["checks"]["g%d" % g] = {"asyz_mismatch": [list(b) for b in badg],
                                        "f_minus_asyzB": str(dfa.n) if dfa.e == (0, 0) else "nonconstant"}
        print(line)
        res["counting"][g] = {k: v for k, v in info.items() if k != "p"}
        res["ambiguity"][g] = {"denominator": "(Delta_1 Delta_2)^%d" % (2 * g - 2),
                               "numerator_zbar": {"%d,%d" % m: str(v) for m, v in info["p"].items() if v != 0}}
    res["nu"] = {str(k): str(v) for k, v in S.nu.items()}
    res["nu_input"] = not gvinput
    for g in range(2, gmax + 1):
        if g in X.gv:
            res["checks"].setdefault("g%d" % g, {})["n_(0,1)"] = str(X.gv[g][(0, 1)])
    for g, ng in X.gv.items():
        res["gv"][str(g)] = {"%d,%d" % b: str(v) for b, v in ng.items()}
    json.dump(res, open(out, "w"), indent=1)
    print("results written to %s (total %.1fs)" % (out, time.time() - T0))
    return X, S, res


if __name__ == "__main__":
    main()
