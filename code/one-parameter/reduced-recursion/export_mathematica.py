"""Export GV invariants to Mathematica files, one file per geometry: GVTab[[g+1, d]] = n_g(d).
The table is always called GVTab (and the appended PT/DT tables PTTab, DTTab, with accessors PTwrap[d, m], DTwrap[d, m]),
preceded by the classical data "chi = ...; kappa = ...; c2 = ...;".
For a model with a single MUM point the file is out.m; for a model with two MUM points (HK, HT) the two geometries
are written to the two files named in FILES, in the directory of out.m.
usage: python3 export_mathematica.py results.json out.m model"""
import sys, os, json
R = json.load(open(sys.argv[1]))
out = sys.argv[2] if len(sys.argv) > 2 else "GVTables.m"
model = sys.argv[3] if len(sys.argv) > 3 else "HK"
DESC = {"HK": {"X": "the Grassmannian Calabi-Yau threefold X = Gr(2,7)_{1^7} (H^3=42, c2.H=84, chi=-98), the MUM point x=0 of the Rodland operator",
               "Xp": "the Pfaffian Calabi-Yau threefold X' (H^3=14, c2.H=56, chi=-98), the MUM point x=infinity of the Rodland operator"},
        "HT": {"X": "the Reye congruence X (H^3=35, c2.H=50, chi=-50), Hosono-Takagi",
               "Xp": "the double quintic symmetroid Y (H^3=10, c2.H=40, chi=-50), Hosono-Takagi"},
        "A289": "the Calabi-Yau with Picard-Fuchs operator AESZ #289 (cycluster 4.4.61; H^3=2, c2.H=20, chi=-16)",
        "X42": "the complete intersection X_{4,2} in P^5 (H^3=8)",
        "X5": "the quintic threefold (H^3=5)",
        "A51": "the double cover of the del Pezzo threefold B_5, Calabi-Yau operator AESZ #51 (cycluster 4.2.7; H^3=10, c2.H=64)",
        "A241": "the Calabi-Yau with Picard-Fuchs operator AESZ #241 (cycluster 4.4.48; H^3=4, c2.H=28, chi=-60)",
        "A109": "the Calabi-Yau with Picard-Fuchs operator AESZ #109 (cycluster 4.4.36; H^3=7, c2.H=46, chi=-120)",
        "A63": "the Calabi-Yau operator AESZ #63 (cycluster 4.2.8; H^3=5, c2.H=62, chi=-310)",
        "A63C4": "the Calabi-Yau operator AESZ #63 (cycluster 4.2.8; H^3=5, c2.H=62, chi=-310), class-4 bound O(s^(2-2g)) at infinity",
        "A63K": "the Calabi-Yau operator AESZ #63 (cycluster 4.2.8; H^3=5, c2.H=62, chi=-310), bound O(s^(1-g)) at infinity (conjectural)",
        "X322": "the complete intersection X_{3,2,2} in P^6 (H^3=12)",
        "X33": "the complete intersection X_{3,3} in P^5 (H^3=9)",
        "X44": "the complete intersection X_{4,4} in P^5(1,1,1,1,2,2) (H^3=4)",
        "X66": "the complete intersection X_{6,6} in P^5(1,1,2,2,3,3) (H^3=1)"}
DESC["A99"] = {"X": "the Pfaffian Calabi-Yau threefold Y in P^6 (AESZ #99; H^3=13, c2.H=58, chi=-120), the MUM point x=0",
               "Xnc": "the Z_2 nc-resolution of the 88-nodal octic double solid (AESZ #207; J^3=2, c2.J=44, chi=-120), the "
                      "non-commutative MUM point x=infinity of AESZ #99 (Katz-Klemm-Schimannek-Sharpe arXiv:2212.08655)"}
DESC["A210"] = "the Pfaffian Calabi-Yau threefold X_10 of Kanazawa (AESZ #210, cycluster 4.4.39; H^3=10, c2.H=52, chi=-116)"
DESC["A211"] = {"X": "the double cover Ytilde_S of a symmetric determinantal variety in P(1,1,2,2,2) (Hori-Knapp; AESZ #211, cycluster 4.4.40; H^3=2, c2.H=20, chi=-44), the MUM point x=0",
                "Xnc": "the Z_2 nc point x=infinity of AESZ #211 (fitted X_def, not exported)"}
FILES = {"A211": {"X": "GVTables_A211.m"}, "A99": {"X": "GVTables_A99.m", "Xnc": "GVTables_A207nc.m"},
         "HK": {"X": "GVTables_Grassmannian.m", "Xp": "GVTables_Pfaffian.m"},
         "HT": {"X": "GVTables_Reye.m", "Xp": "GVTables_Symmetroid.m"}}

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gv_to_pt
try:
    from models import MODELS
    md = MODELS[model]
except Exception as e:
    md = None
    print("WARNING: classical data not available: %s" % e)


def write_nc(path, desc):
    """Z_2-refined invariants: GVTab0[[g+1, beta]] = n_g^{beta,0}, GVTab1[[g+1, beta]] = n_g^{beta,1}."""
    nr = R["nc_refined"]
    gs = sorted(int(g) for g in nr)
    bs = sorted(set.intersection(*[set(int(b) for b in nr[str(g)]) for g in gs]))
    lines = ["(* Z_2-refined Gopakumar-Vafa invariants n_g^{beta,l} of %s." % desc,
             "   Rows: genus g = 0, ..., gmax; columns: beta = 1, ..., betamax.  GVTab0: l = 0, GVTab1: l = 1;",
             "   n^{beta,0} + n^{beta,1} = n_beta(X_8(1,1,1,1,4)).  Computed by integrating the BCOV holomorphic anomaly equation. *)",
             "chi = %d; kappa = 2; c2 = 44;" % md.chi]
    for l, name in ((0, "GVTab0"), (1, "GVTab1")):
        rows = ["{" + ", ".join(nr[str(g)][str(b)][l] for b in bs) + "}" for g in gs]
        lines.append(name + " = {\n  " + ",\n  ".join(rows) + "\n};")
    open(path, "w").write("\n".join(lines) + "\n")
    print("wrote", path)


def write_side(side, path, desc):
    if side == "Xnc":
        return write_nc(path, desc)
    n = R["n"][side]
    gs = sorted(int(g) for g in n)
    ds = sorted(int(d) for d in n[str(gs[0])])
    lines = ["(* Gopakumar-Vafa invariants of %s." % desc,
             "   Rows: genus g = 0, 1, ..., gmax  (row index g+1);  columns: degree d = 1, ..., dmax (column index d).",
             "   Computed by integrating the BCOV holomorphic anomaly equation (Hosono-Konishi method). *)"]
    if md is not None:
        lines.append(gv_to_pt.classical_line(md.chi, [("", md.sides[side]["H3"], md.sides[side]["c2H"])]))
    rows = ["{" + ", ".join(n[str(g)][str(d)] for d in ds) + "}" for g in gs]
    lines.append("GVTab = {\n  " + ",\n  ".join(rows) + "\n};")
    lines.append("(* GVTab: genus 0..%d, degree 1..%d *)" % (gs[-1], ds[-1]))
    open(path, "w").write("\n".join(lines) + "\n")
    print("wrote", path)
    # append the Pandharipande-Thomas and Donaldson-Thomas invariants obtained from the GV table (PTTab, DTTab)
    try:
        gv_to_pt.append_pt_tables(path)
    except Exception as e:
        print("WARNING: PT/DT tables not appended to %s: %s" % (path, e))


if model in FILES:
    for side, fname in FILES[model].items():
        if side in R["n"]:
            write_side(side, os.path.join(os.path.dirname(os.path.abspath(out)), fname), DESC[model][side])
else:
    write_side("X", out, DESC[model])
