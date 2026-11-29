"""Counting of vanishing conditions needed/available per genus for a model with two MUM points.
needed(g) = 2g-3  (10g-9 unknowns minus gap 3(2g-2), regularity 2g-2, constant maps 2);
            at g=2 add the number of k_U^2 components (3 for both models).
Hodge-index bound: n_g(d)=0 for g > 1 + d/2 + d^2/(2 H^3).
HK rule: uses the computed first non-vanishing degrees d_min(g) (from a results json).
usage: python3 counting.py <model HK|HT> [results.json]
"""
import sys, json
from math import floor
from models import MODELS

name = sys.argv[1] if len(sys.argv) > 1 else "HT"
data = MODELS[name]
H3 = {s: data.sides[s]["H3"] for s in data.sides}
SIDES = list(data.sides)
from math import ceil
if len(SIDES) == 2:
    NEED = lambda g: 2 * g - 3
    NKAPPA = 3
elif getattr(data, "kpoint", None) is not None:
    a1 = data.kpoint["a1"]
    kl = 0   # the leading K-point coefficient is a prediction, not an independent condition (see report)
    NEED = lambda g: 3 * g - 2 - (2 * g - 2) - 1 - ceil((1 - 2 * float(a1)) * (g - 1) - 1e-12) - kl
    NKAPPA = 1 + kl
else:
    NEED = lambda g: g - 2
    NKAPPA = 2


def hodge_avail(side, g):
    return sum(1 for d in range(1, 1000) if floor(1 + d / 2 + d * d / (2 * H3[side])) < g)


print("model %s: H^3 = %s" % (name, H3))
print("Hodge-index bound:")
fail = None
for g in range(2, 80):
    need = NEED(g) + (NKAPPA if g == 2 else 0)
    aX, aY = hodge_avail("X", g), (hodge_avail("Xp", g) if "Xp" in H3 else 0)
    ok = aX + aY >= need
    if g <= 12 or not ok:
        print("  g=%2d need=%3d  X=%3d X'=%3d total=%3d %s" % (g, need, aX, aY, aX + aY, "ok" if ok else "FAIL"))
    if not ok and g > 2:
        fail = g
        break
print("  -> Hodge-index count fails first at genus", fail, "(g_max = %d)" % (fail - 1))
if len(sys.argv) > 2:
    R = json.load(open(sys.argv[2]))
    print("HK rule with computed first non-vanishing degrees:")
    for side in SIDES:
        n = R["n"][side]
        dm = {int(g): next((int(d) for d in sorted(n[g], key=int) if n[g][d] != "0"), None) for g in n}
        print("  d_min %s:" % side, dm)
    nX = R["n"]["X"]; nY = R["n"].get("Xp", {})
    for g in sorted(int(k) for k in nX):
        if g < 3:
            continue
        prevX = nX[str(g - 1)]; prevY = nY.get(str(g - 1), {})
        dX = next((int(d) for d in sorted(prevX, key=int) if prevX[d] != "0"), None)
        dY = next((int(d) for d in sorted(prevY, key=int) if prevY[d] != "0"), 1) if nY else 1
        if dX is None or dY is None:
            print("  g=%2d: d_min(g-1) beyond computed range" % g)
            continue
        av = (dX - 1) + (dY - 1)
        print("  g=%2d need=%3d  HK-rule available X=%3d X'=%3d total=%3d %s" % (g, NEED(g), dX - 1, dY - 1, av, "ok" if av >= NEED(g) else "FAIL"))
