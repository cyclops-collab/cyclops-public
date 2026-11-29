"""
Checks of the reduced recursion (reduced.py) against the full recursion (bcov.py), with the stored ambiguities
f^(2), f^(3) (results_X18.json), f^(4) (genus4_inv.json), f^(5) (genus5_X18.json):
  * P^(g) reconstructed from Zbar_0..Zbar_{g-1} equals the full P^(g) (exactly, as polynomials in six generators);
  * the local series of P^(g) at LCS assembled from the series of the Zbar_k equals lcs_value(P^(g));
  * the GV invariants agree with the stored tables.
usage: python3 check_reduced.py [gmax=5]
"""
import sys, json, time
from flint import fmpq
from bcov import X18
from reduced import Reduced
from genus5_solve import rf_from_zbar


def stored_f(g):
    if g <= 3:
        return json.load(open("results_X18.json"))["ambiguity"][str(g)]["numerator_zbar"]
    return json.load(open({4: "genus4_inv.json", 5: "genus5_X18.json", 6: "genus6_X18.json"}[g]))["numerator_zbar"]


def main():
    args = dict(a.split("=") for a in sys.argv[1:])
    gmax = int(args.get("gmax", 5))
    X = X18(8, 8, verbose=False)
    X.genus1_gv()
    Y = X18(8, 8, verbose=False)
    Y.genus1_gv()
    red = Reduced(Y)
    ref = {4: json.load(open("genus4_inv.json"))["gv4"], 5: json.load(open("genus5_X18.json"))["gv5"]}
    res = json.load(open("results_X18.json"))["gv"]
    out = {}
    for g in range(2, gmax + 1):
        f = rf_from_zbar(stored_f(g), g)
        t0 = time.time()
        X.recursion(g)
        t1 = time.time()
        Y.recursion(g)
        t2 = time.time()
        Pfull = red.full(g)
        same = not (Pfull - X.P[g]).reduce().t
        t3 = time.time()
        sl = (Y.P_value(Y.lcs_pt, g) - X.lcs_value(X.P[g]))
        lcs_same = all(sl.coef(i, j) == 0 for i in range(sl.na) for j in range(sl.nb))
        X.set_ambiguity(g, f)
        Y.set_ambiguity(g, f)
        X.gv[g] = X.gv_from_Fq(g, X.Fq(g))
        Y.gv[g] = Y.gv_from_Fq(g, Y.Fq(g))
        gv_same = X.gv[g] == Y.gv[g]
        stored = ref.get(g) or res.get(str(g))
        bad = [k for k, v in stored.items() if str(Y.gv[g][tuple(int(x) for x in k.split(","))]) != v]
        out[g] = {"P_terms": X.P[g].nterms(), "Zbar_terms": red.Zbar[g - 1].nterms(), "full_recursion_s": round(t1 - t0, 2),
                  "reduced_recursion_s": round(t2 - t1, 2), "P_reconstructed_equal": same, "lcs_series_equal": lcs_same,
                  "gv_equal": gv_same, "stored_gv_mismatch": len(bad)}
        print("g=%d:" % g, out[g], "(reconstruction %.1fs)" % (t3 - t2), flush=True)
    json.dump(out, open("check_reduced.json", "w"), indent=1)


if __name__ == "__main__":
    main()
