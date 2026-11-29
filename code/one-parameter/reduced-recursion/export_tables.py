"""Export GV invariants from a results json to plain text and LaTeX tables.
usage: python3 export_tables.py results.json prefix [gmin] [dmax]
"""
import sys, json

fname = sys.argv[1]
prefix = sys.argv[2]
gmin = int(sys.argv[3]) if len(sys.argv) > 3 else 0
dmax_show = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
R = json.load(open(fname))
names = {"X": "first large-volume geometry (X)", "Xp": "second large-volume geometry (X')"}
for side in ("X", "Xp"):
    if side not in R["n"]:
        continue
    n = R["n"][side]
    gs = sorted(int(g) for g in n)
    ds = sorted(int(d) for d in n[str(gs[0])])
    with open("%s_gv_%s.txt" % (prefix, side), "w") as fh:
        fh.write("# Gopakumar-Vafa invariants n_g(d) of the %s\n" % names[side])
        fh.write("# columns: d, then g = %s\n" % gs)
        for d in ds:
            fh.write("%d " % d + " ".join(n[str(g)].get(str(d), "?") for g in gs) + "\n")
    # first nonzero degree per genus
    first = {}
    for g in gs:
        nz = [d for d in ds if n[str(g)].get(str(d), "0") != "0"]
        first[g] = nz[0] if nz else None
    print(side, "first nonzero degree per genus:", first)
    # LaTeX: one table per block of genera
    gsel = [g for g in gs if g >= gmin]
    with open("%s_gv_%s.tex" % (prefix, side), "w") as fh:
        blocks = [gsel[i:i + 3] for i in range(0, len(gsel), 3)]
        for blk in blocks:
            fh.write("\\begin{center}\\tiny\n\\begin{adjustbox}{max width=\\linewidth}\n\\begin{tabular}{r" + "r" * len(blk) + "}\n\\hline\n")
            fh.write("$d$ & " + " & ".join("$g=%d$" % g for g in blk) + "\\\\\n\\hline\n")
            for d in ds:
                if d > dmax_show:
                    break
                vals = [n[str(g)].get(str(d), "?") for g in blk]
                if all(v == "0" for v in vals) and d < min(first[g] or 10 ** 9 for g in blk):
                    continue
                fh.write("%d & " % d + " & ".join("$%s$" % v.replace("-", "-") for v in vals) + "\\\\\n")
            fh.write("\\hline\n\\end{tabular}\n\\end{adjustbox}\n\\end{center}\n\n")
print("written", prefix)
