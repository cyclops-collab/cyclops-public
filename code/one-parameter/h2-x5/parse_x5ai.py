"""OPTIONAL: reads the Mathematica notebook X5-AI.m of an earlier project, which is not in this repository; not needed for the note.
Read the GV tables GVTab and GVTabExtFull of X5-AI.m (Mathematica GridBox, read only); path from the environment
variable X5AI (default: X5-AI.m in this folder).
Only purely numeric cells are kept (cells with Gv[..] or PT[..] symbols are unknown). Compares with data/x5_gv.json
and with the GV invariants completed by the rank -1 theorem (results/genrank_improved_g1.json); writes
data/x5ai_extfull.json = {"g,d": n} for the numeric cells of GVTabExtFull."""
import re, json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.environ.get("X5AI", os.path.join(HERE, "X5-AI.m"))
def cells(t, name):
    i = t.find(name); k = t.find("GridBox[{", i) + len("GridBox[")
    depth, rows, start = 0, [], None
    for p in range(k, len(t)):
        c = t[p]
        if c == '{':
            depth += 1
            if depth == 2: start = p + 1
        elif c == '}':
            if depth == 2: rows.append(t[start:p])
            depth -= 1
            if depth == 0: break
    out = []
    for r in rows:
        r = r.replace("\n", "")
        items, d, cur = [], 0, ""
        for ch in r:                                   # split at top-level commas
            if ch in "[{": d += 1
            elif ch in "]}": d -= 1
            if ch == "," and d == 0: items.append(cur.strip()); cur = ""
            else: cur += ch
        items.append(cur.strip())
        row = []
        for s in items:
            m1 = re.fullmatch(r'"(-?\d+)"', s); m2 = re.fullmatch(r'RowBox\[\{"-",\s*"(\d+)"\}\]', s)
            row.append(int(m1.group(1)) if m1 else -int(m2.group(1)) if m2 else None)
        out.append(row)
    return out
if __name__ == "__main__":
    t = open(SRC).read()
    T = json.load(open(os.path.join(HERE, "data", "x5_gv.json")))
    E = cells(t, "GVTabExtFull =")
    print("GVTabExtFull:", len(E), "genus rows, lengths", sorted({len(r) for r in E}))
    num = {(g, d): n for g, r in enumerate(E) for d, n in enumerate(r, 1) if n is not None}
    agree = sum(1 for (g, d), n in num.items() if g < len(T) and d <= 44 and T[g][d - 1] is not None and T[g][d - 1] == n)
    dis = [(g, d) for (g, d), n in num.items() if g < len(T) and d <= 44 and T[g][d - 1] is not None and T[g][d - 1] != n]
    def gC(d): return 1 + (math.floor(2 * d * d / 15 + d / 3) if d < 5 else math.floor(d * d / 10 + d / 2))
    new = {(g, d): n for (g, d), n in num.items() if not (g < len(T) and d <= 44 and T[g][d - 1] is not None) and g <= gC(d)}
    print("numeric cells:", len(num), "| agree with x5_gv.json:", agree, "| disagree:", dis)
    bydeg = {}
    for g, d in new: bydeg.setdefault(d, []).append(g)
    print("new cells below Castelnuovo (degree: lowest..highest genus, count):",
          {d: (min(v), max(v), len(v)) for d, v in sorted(bydeg.items())})
    gv = json.load(open(os.path.join(HERE, "results", "genrank_improved_g1.json")))["gv"]
    a = b = 0; bad = []
    for k, v in gv.items():
        Q, g = map(int, k.split(","))
        if (g, Q) in num:
            if num[(g, Q)] == int(v["n"]): a += 1
            else: b += 1; bad.append((Q, g))
    print("theorem-completed GV invariants also in GVTabExtFull: agree", a, "| differ", b, bad[:10])
    json.dump({f"{g},{d}": n for (g, d), n in num.items()}, open(os.path.join(HERE, "data", "x5ai_extfull.json"), "w"))
