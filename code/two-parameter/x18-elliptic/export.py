"""
Export the GV tables of results_X18.json:
  * tables_X18.tex : LaTeX tables for the report (rows d2 = base degree, columns d1 = fiber degree, as in
                     Appendix C of arXiv:1205.1784); entries that differ from the printed ASYZ table are marked;
  * GVTables_X18.m : Mathematica format, GVTab[[g+1, d1+1, d2+1]] = n^(g)_(d1,d2) (fiber degree d1, base degree d2),
                     plus GVTabD1 (genus-one numbers in the BCOV/CFKM convention d_beta).
usage: python3 export.py [results_X18.json]
"""
import sys, json
from asyz_tables import ASYZ


def val(res, g, d1, d2):
    if (d1, d2) == (0, 0):
        return None
    return res["gv"][str(g)]["%d,%d" % (d1, d2)]


def tex_tables(res, dmax=7, gmax=3):
    out = []
    for g in range(gmax + 1):
        rows = []
        nbad = 0
        for d2 in range(dmax + 1):
            cells = []
            for d1 in range(dmax + 1):
                v = val(res, g, d1, d2)
                if v is None:
                    cells.append("0" if g > 0 else "$\\ast$")
                    continue
                mark = ""
                if g <= 3 and d1 <= 7 and d2 <= 7 and int(v) != ASYZ[g][d2][d1]:
                    mark = "^{\\dagger}"
                    nbad += 1
                cells.append("$%s%s$" % (v, mark))
            rows.append("%d & %s \\\\" % (d2, " & ".join(cells)))
        cap = {0: "Genus 0. All 63 entries agree with Table C.1 of ASYZ (and the 35 entries with $d_1+d_2\\le 7$ with "
                  "CFKM Table 7.1).",
               1: "Genus 1, Gopakumar--Vafa invariants $\\GV^{(1)}_{(d_1,d_2)}$. Entries marked $\\dagger$ (21) differ from "
                  "Table C.2 of ASYZ, which lists the BCOV/CFKM numbers $d_\\beta=\\sum_{k|\\beta}\\mu(k)\\,\\GV^{(1)}_{\\beta/k}$; "
                  "with this conversion all 63 printed entries agree.",
               2: "Genus 2. All 63 entries agree with Table C.3 of ASYZ.",
               3: "Genus 3. All 63 entries agree with Table C.4 of ASYZ."}[g]
        out.append("\\begin{landscape}\n\\begin{table}[h]\n\\centering\\footnotesize\n\\begin{adjustbox}{max width=\\linewidth}\n"
                   "\\begin{tabular}{r|%s}\n\\toprule\n$d_2\\backslash d_1$ & %s \\\\\n\\midrule\n%s\n\\bottomrule\n"
                   "\\end{tabular}\n\\end{adjustbox}\n\\caption{%s}\\label{tab:g%d}\n\\end{table}\n\\end{landscape}\n"
                   % ("r" * (dmax + 1), " & ".join(str(d) for d in range(dmax + 1)), "\n".join(rows), cap, g))
    return "\n".join(out)


def mathematica(res, dmax=7):
    res1d = res["gv"]
    res = {"gv": dict(res["gv"])}
    for g, path, key in ((4, "genus4_inv.json", "gv4"), (5, "genus5_X18.json", "gv5"), (6, "genus6_X18.json", "gv6")):
        try:
            res["gv"][str(g)] = json.load(open(path))[key]
        except (FileNotFoundError, KeyError):
            pass
    gs = sorted(int(g) for g in res["gv"] if g.isdigit())
    lines = ["(* GV invariants of X_18(1,1,1,6,9) from direct integration (run.py for g <= 3,",
             "   genus4_inv.py and genus5.py + genus5_solve.py for g = 4, 5, genus6.py for g = 6).",
             "   GVTab[[g+1, d1+1, d2+1]] = n^(g)_(d1,d2): d1 = fiber degree (J1 = H), d2 = base degree (J2 = L);",
             "   the entry for (d1,d2) = (0,0) is set to 0.  GVTabD1: genus-one numbers in the BCOV/CFKM convention. *)",
             "chi = -540; kappa = {{{9, 3}, {3, 1}}, {{3, 1}, {1, 0}}}; c2J = {102, 36};"]
    tabs = []
    for g in gs:
        rows = []
        for d1 in range(dmax + 1):
            rows.append("{" + ", ".join("0" if (d1, d2) == (0, 0) else res["gv"][str(g)]["%d,%d" % (d1, d2)]
                                        for d2 in range(dmax + 1)) + "}")
        tabs.append("{" + ", ".join(rows) + "}")
    lines.append("GVTab = {\n" + ",\n".join(tabs) + "};")
    rows = []
    for d1 in range(dmax + 1):
        rows.append("{" + ", ".join("0" if (d1, d2) == (0, 0) else res1d["1_d"]["%d,%d" % (d1, d2)]
                                    for d2 in range(dmax + 1)) + "}")
    lines.append("GVTabD1 = {" + ", ".join(rows) + "};")
    return "\n".join(lines) + "\n"


def high_tex(g, path, key, cap, dmax=7):
    """Table for genus g >= 4 (beyond ASYZ) from genus4_inv.py / genus5_solve.py / genus6.py output."""
    try:
        d = json.load(open(path))[key]
    except (FileNotFoundError, KeyError):
        return "%% %s not available\n" % path
    rows = []
    for d2 in range(dmax + 1):
        cells = ["0" if (d1, d2) == (0, 0) else "$%s$" % d["%d,%d" % (d1, d2)] for d1 in range(dmax + 1)]
        rows.append("%d & %s \\\\" % (d2, " & ".join(cells)))
    return ("\\begin{landscape}\n\\begin{table}[h]\n\\centering\\footnotesize\n\\begin{adjustbox}{max width=\\linewidth}\n"
            "\\begin{tabular}{r|%s}\n\\toprule\n$d_2\\backslash d_1$ & %s \\\\\n\\midrule\n%s\n\\bottomrule\n"
            "\\end{tabular}\n\\end{adjustbox}\n\\caption{%s}\\label{tab:g%d}\n\\end{table}\n\\end{landscape}\n"
            % ("r" * (dmax + 1), " & ".join(str(k) for k in range(dmax + 1)), "\n".join(rows), cap, g))


CAP4 = ("Genus 4 (not in ASYZ), fixed by the conifold gap, regularity, the constant map and the involution symmetry, "
        "without enumerative input. The same table follows from the vanishing invariants instead of the involution. "
        "The 35 entries with $d_1\\le6$, $1\\le d_2\\le5$ agree with HKK (arXiv:1501.04891, Appendix A).")
CAP5 = ("Genus 5 (not in ASYZ), fixed by the conifold gap, regularity, the constant map and the involution symmetry, "
        "without enumerative input. The 35 entries with $d_1\\le6$, $1\\le d_2\\le5$ agree with HKK (arXiv:1501.04891, "
        "Appendix A); the vanishing predicted by the genus bounds is not imposed.")
CAP6 = ("Genus 6 (not in ASYZ), fixed by the conifold gap, regularity, the constant map and the involution symmetry, "
        "without enumerative input. The 40 entries with $d_1\\le7$, $1\\le d_2\\le5$ agree with HKK (arXiv:1501.04891, "
        "Appendix A), the row $d_2=1$ with their Jacobi formula, and the column $d_1=0$ with the local $\\PP^2$ invariants "
        "of HKR (arXiv:0809.1674); the vanishing predicted by the genus bounds is not imposed.")


def f2_tex(res):
    """155520 Delta_1^2 Delta_2^2 f^(2) as a polynomial in zbar (aligned LaTeX lines)."""
    from fractions import Fraction
    p = {tuple(int(x) for x in k.split(",")): Fraction(v) for k, v in res["ambiguity"]["2"]["numerator_zbar"].items()}
    terms = sorted(p.items(), key=lambda kv: (kv[0][0] + kv[0][1], kv[0][0]))
    out, line, n = [], "", 0
    for (i, j), c in terms:
        c = c * 155520
        assert c.denominator == 1
        c = c.numerator
        mono = ("\\zb_1" + ("^%d" % i if i > 1 else "") if i else "") + ("\\zb_2" + ("^%d" % j if j > 1 else "") if j else "")
        mono = mono.replace("\\\\", "\\")
        t = ("%+d" % c) + mono
        line += t
        n += 1
        if n % 5 == 0:
            out.append(line)
            line = ""
    if line:
        out.append(line)
    body = "\\\\\n&".join(out)
    if body.startswith("+"):
        body = body[1:]
    return "\\begin{equation}\\label{eq:f2}\n\\begin{aligned}\n155520\\,\\Delta_1^2\\Delta_2^2\\,f^{(2)}={}&" + body + "\n\\end{aligned}\n\\end{equation}\n"


def g1_tex(res):
    m = res["checks"]["g1"]["asyz_vs_gv_mismatch"]
    items = sorted(m.items(), key=lambda kv: tuple(int(x) for x in kv[0].split(",")))
    rows = ["$(%s)$ & $%s$ & $%s$ \\\\" % (k, v[0], v[1]) for k, v in items]
    half = (len(rows) + 1) // 2
    left, right = rows[:half], rows[half:]
    lines = []
    for k in range(half):
        l = left[k][:-2].strip()
        r = right[k][:-2].strip() if k < len(right) else "& &"
        lines.append(l + " & " + r + " \\\\")
    return ("\\begin{center}\\scriptsize\\begin{tabular}{crr|crr}\\toprule\n$(d_1,d_2)$ & $\\GV^{(1)}_\\beta$ (GV) & ASYZ C.2 & "
            "$(d_1,d_2)$ & $\\GV^{(1)}_\\beta$ (GV) & ASYZ C.2\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\\end{center}\n")


if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else "results_X18.json"
    res = json.load(open(path))
    open("tables_X18.tex", "w").write(tex_tables(res))
    open("GVTables_X18.m", "w").write(mathematica(res))
    open("f2_X18.tex", "w").write(f2_tex(res))
    open("g1diff_X18.tex", "w").write(g1_tex(res))
    open("table_g4_X18.tex", "w").write(high_tex(4, "genus4_inv.json", "gv4", CAP4))
    open("table_g5_X18.tex", "w").write(high_tex(5, "genus5_X18.json", "gv5", CAP5))
    open("table_g6_X18.tex", "w").write(high_tex(6, "genus6_X18.json", "gv6", CAP6))
    print("wrote tables_X18.tex, GVTables_X18.m, f2_X18.tex, g1diff_X18.tex, table_g4_X18.tex, table_g5_X18.tex, "
          "table_g6_X18.tex")
