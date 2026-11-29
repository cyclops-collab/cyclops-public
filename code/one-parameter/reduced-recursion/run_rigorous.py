"""
Re-run the genus recursion imposing ONLY the vanishing conditions n_g(d) = 0 that follow from a
Castelnuovo-type bound (castelnuovo | hodge), and report at which genus the linear system for the
holomorphic ambiguity stops being determined.  When it is underdetermined, the run continues with
the heuristic conditions (n_g(d)=0 for d below the first nonzero n_{g-1}(d)) so that the
comparison can proceed, and records the rank deficiency.

usage: python3 run_rigorous.py <gmax> <Dmax> <bound> <out.json>
"""
import sys, json, time
from driver import Model
from castelnuovo import available, needed

gmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
Dmax = int(sys.argv[2]) if len(sys.argv) > 2 else 20
bound = sys.argv[3] if len(sys.argv) > 3 else "castelnuovo"
out = sys.argv[4] if len(sys.argv) > 4 else "res_%s.json" % bound

m = Model(Dmax=Dmax, verbose=False)
summary = []
for g in range(2, gmax + 1):
    van = {side: [d for d in available(side, g, bound) if d <= Dmax] for side in ("X", "Xp")}
    nX, nXp = len(van["X"]), len(van["Xp"])
    t0 = time.time()
    try:
        m.run_genus(g, vanishing=van)
        status = "determined"
        # count how many of the imposed conditions are redundant: not needed here
    except RuntimeError as e:
        status = str(e)
        print("genus %d: %s" % (g, status))
        # fall back to heuristic conditions to be able to continue
        m.run_genus(g)
    line = "genus %2d: unknowns %3d, counted need %2d, %s-vanishing available X:%2d X':%2d  -> %s (%.1fs)" % (
        g, 10 * g - 9 + (3 if g == 2 else 0), needed(g), bound, nX, nXp, status, time.time() - t0)
    print(line, flush=True)
    summary.append(line)
    # also record first nonzero degrees
    for side in ("X", "Xp"):
        nz = [d for d in sorted(m.n[side][g]) if m.n[side][g][d] != 0]
        print("   first nonzero n_%d^%s at d = %s" % (g, side, nz[0] if nz else None), flush=True)
m.log = summary + m.log
m.save(out)
