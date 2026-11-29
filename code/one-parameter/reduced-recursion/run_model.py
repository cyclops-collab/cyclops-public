"""
Generic runner.
usage: python3 run_model.py <model: HK|HT> <rule: hk|hodge> <gmax> <Dmax> <out.json> <GVTables.m>

rule = 'hk'    : vanishing n_g(d)=0 for d below the first degree with n_{g-1}(d) != 0 (HK/HKQ empirical rule)
rule = 'hodge' : vanishing n_g(d)=0 for g > 1 + d/2 + d^2/(2 H^3)   (Hodge index bound on hyperplane sections)
At genus 2 both rules are supplemented by the rigorous low-degree vanishing listed in GENUS2_EXTRA
(needed to fix the normalization constants k_U^2 of the conifold gap conditions).
After each genus the json results and the Mathematica tables are rewritten, and a checkpoint <out>.ckpt
(pickle with all P1^(r), the last P2, normalizations and invariants) is written; a later call with a larger
gmax resumes from it automatically (set NORESUME=1 to start from scratch).
"""
import sys, os, time, subprocess
from math import floor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from driver import Model
from models import MODELS

# rigorous extra vanishing used at genus 2 only (Castelnuovo-type: no genus-2 curves of these degrees)
GENUS2_EXTRA = {"HK": {"X": [1, 2, 3, 4], "Xp": [1, 2]},
                "HT": {"X": [1, 2, 3, 4], "Xp": [1]},
                "X322": {"X": [1, 2, 3, 4]},
                "X33": {"X": [1, 2, 3, 4]}, "X44": {"X": [1, 2]}, "X66": {"X": []}, "A289": {"X": []}, "X42": {"X": [1, 2, 3]}, "A63": {"X": []}, "A63C4": {"X": []}, "A63K": {"X": []}, "X5": {"X": [1, 2]}, "A51": {"X": [1, 2, 3]}, "A241": {"X": []}, "A109": {"X": []}, "A99": {"X": [1, 2, 3, 4]}, "A210": {"X": [1, 2]}, "A211": {"X": []}, "A239": {"X": []}, "A28": {"X": [1, 2, 3, 4, 5]},
                **{"A111m%d" % m: {"X": []} for m in (1, 2, 3, 4, 5, 8)}}
# known low-degree values used at genus 2 where no vanishing is available (from HKQ Table 15)
KNOWN = {"X66": {("X", 2): {1: 1}}}


def hodge_available(H3, g, Dmax):
    return [d for d in range(1, Dmax + 1) if floor(1 + d / 2 + d * d / (2 * H3)) < g]


def main():
    name = sys.argv[1]
    rule = sys.argv[2]
    gmax = int(sys.argv[3]); Dmax = int(sys.argv[4])
    out = sys.argv[5] if len(sys.argv) > 5 else os.path.join(HERE, "res_%s_%s.json" % (name, rule))
    mfile = sys.argv[6] if len(sys.argv) > 6 else os.path.join(HERE, "..", "..", "data", "oneparam", "GVTables_%s.m" % name)
    data = MODELS[name]
    m = Model(data=data, Dmax=Dmax, verbose=True)
    m.known_values = KNOWN.get(name, {})
    m.impose_kpoint = (os.environ.get("IMPOSE_KPOINT", "1") == "1")
    m.impose_kleading = (os.environ.get("IMPOSE_KLEADING", "1") == "1")
    m.impose_csub = int(os.environ.get("IMPOSE_CSUB", "9"))          # number of conjectured subleading C-point coefficients imposed
    ckpt = os.path.splitext(out)[0] + ".ckpt"
    gstart = 2
    if os.path.exists(ckpt) and os.environ.get("NORESUME", "0") != "1":
        gstart = m.resume(ckpt) + 1
        print("### resuming from checkpoint %s at genus %d" % (ckpt, gstart), flush=True)
    for g in range(gstart, gmax + 1):
        if rule == "hodge":
            van = {side: hodge_available(data.sides[side]["H3"], g, Dmax) for side in data.sides}
            if "Xnc" in van:
                # nc MUM point: Q = q_nc^2, degree k <-> beta = 2k; both Z_2 sectors vanish above the Hodge bound for beta
                van["Xnc"] = [k for k in range(1, Dmax + 1) if floor(1 + k + 2 * k * k / data.sides["Xnc"]["H3"]) < g]
        else:
            van = {}
            for side in data.sides:
                if side == "Xnc":      # no HK rule for the Z_2-refined invariants: Hodge-index bound for beta = 2k
                    van[side] = [k for k in range(1, Dmax + 1) if floor(1 + k + 2 * k * k / data.sides["Xnc"]["H3"]) < g]
                    continue
                prev = m.n[side][g - 1]
                dmin = min([d for d in sorted(prev) if prev[d] != 0] + [Dmax + 1])
                van[side] = list(range(1, min(dmin - 1, Dmax) + 1))
        if g == 2:
            for side in data.sides:
                van[side] = sorted(set(van[side]) | set(GENUS2_EXTRA[name].get(side, [])))
        t0 = time.time()
        m.run_genus(g, vanishing=van, skip_leading=getattr(data, "skip_leading", ()))
        m.save(out)
        m.checkpoint(ckpt)
        subprocess.run([sys.executable, os.path.join(HERE, "export_mathematica.py"), out, mfile, name], check=True)
        print("### genus %d done in %.0fs; %s updated" % (g, time.time() - t0, mfile), flush=True)


if __name__ == "__main__":
    main()
