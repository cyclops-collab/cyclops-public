"""Explicit form of the modular part h2^(0) of h_2 on the quintic, and its entry for GVTables_X5.m.

Reads results/h2_X5.json (from `python3 mock2.py 64`), and writes
  results/h2_X5_block.m      the rank-two MSW block (h2fun, h2Delta, h2RatTab, h2IntTab), in the format of
                             GVTables_X8.m / GVTables_X10.m, with all coefficients up to q^50 (n = 0..55);
  results/GVTables_X5.m      (only if the data file lacks the block) a copy of data/one-parameter/GVTables_X5.m with this block inserted after the rank-one block;
  results/h2_f_latex.tex     the f_l(E4,E6) for Section 5 of h2-quintic.tex.
Checks: integrality of all integer invariants; the stored polar terms; the four direct non-polar coefficients.
Usage: python3 h2table.py"""
import os, sys, json, math
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import x5data as X

NMAX = 55                                   # n = 0..55: all coefficients q^(n - Delta_mu) with exponent <= 50
d = json.load(open(os.path.join(HERE, "results", "h2_X5.json")))
H2 = {int(mu): [(F(a), F(b)) for a, b in v] for mu, v in d["h2"].items()}
P = {k: F(v) for k, v in d["params"].items()}
DELTA = {mu: H2[mu][0][0] for mu in range(6)}
assert all(DELTA[mu] == F(35, 6) - (F(mu * mu, 20) - math.floor(F(mu * mu, 20))) for mu in range(6))

# ---------------------------------------------------------------- tables
rat, integ = {}, {}
for mu in range(6):
    ser = H2[mu]; assert len(ser) > NMAX
    rat[mu] = []; integ[mu] = []
    for n in range(NMAX + 1):
        qh, v = ser[n]; assert qh == DELTA[mu] - n
        rat[mu].append(v)
        corr = F(0)
        if mu % 2 == 1:                     # gamma/2 a lattice charge when (Delta-n)/2 sits in h_{1,(mu+5)/2}
            m1 = ((mu + 5) // 2) % 5; m1 = min(m1, 5 - m1)
            k = X.E1[m1] - qh / 2
            if k.denominator == 1 and k >= 0: corr = F(X.H1[m1][int(k)], 4)
        w = v - corr
        assert w.denominator == 1, (mu, n, w)
        integ[mu].append(int(w))
print("all", 6 * (NMAX + 1), "integer invariants are integers")
# checks
pol = json.load(open(os.path.join(HERE, "results", "allpolar.json")))
for v in pol.values():
    mu, j = v["d"], v["j"]; n = int(DELTA[mu] - (F(35, 6) - j - F(mu * mu, 20)))
    assert rat[mu][n] == F(v["J"])
npj = json.load(open(os.path.join(HERE, "results", "nonpolar.json")))
for k, v in npj.items():
    dd, j = map(int, k.strip("()").split(",")); n = int(DELTA[dd] - F(v["qh"]))
    assert rat[dd][n] == F(v["formula"])
print("polar terms and direct non-polar coefficients reproduced")

# ---------------------------------------------------------------- f_l
def fl(l):
    it = sorted(((int(k.split("E4^")[1].split("E6")[0]), int(k.split("E6^")[1]), v)
                 for k, v in P.items() if k.startswith(f"f{l}:")), key=lambda t: -t[0])
    den = math.lcm(*[v.denominator for *_, v in it]); nums = [int(v * den) for *_, v in it]
    g = math.gcd(*nums)
    return F(g, den), [(a, b, n // g) for (a, b, _), n in zip(it, nums)]

def mma_poly(terms):
    out = ""
    for a, b, c in terms:
        mon = "*".join(x for x in ([f"e4^{a}" if a > 1 else ("e4" if a == 1 else "")] +
                                   [f"e6^{b}" if b > 1 else ("e6" if b == 1 else "")]) if x)
        out += ("+" if c > 0 and out else "") + str(c) + ("*" + mon if mon else "")
    return out
def mma_frac(x): return f"{x.numerator}/{x.denominator}" if x.denominator != 1 else str(x.numerator)
h2fun = " + ".join(f"({mma_frac(pre)})*({mma_poly(t)})*DTh[{l}]" for l, (pre, t) in ((l, fl(l)) for l in range(6)))
h2fun = f"h2fun = ({h2fun})/Eta^164;"

def tex_frac(x):
    def fac(n):
        import sympy as sp
        f = sp.factorint(n)
        return "\\cdot".join(f"{p}^{{{e}}}" if e > 1 else str(p) for p, e in sorted(f.items())) or "1"
    return f"\\frac{{{fac(x.numerator)}}}{{{fac(x.denominator)}}}"
def tex_poly(terms, per=3):
    parts = []
    for a, b, c in terms:
        mon = (f"E_4^{{{a}}}" if a > 1 else ("E_4" if a == 1 else "")) + (f"E_6^{{{b}}}" if b > 1 else ("E_6" if b == 1 else ""))
        parts.append(("+" if c > 0 and parts else ("-" if c < 0 else "")) + str(abs(c)) + mon)
    lines = ["".join(parts[:2])] + ["".join(parts[i:i + per]) for i in range(2, len(parts), per)]
    return lines
tex = ["\\begin{align}"]
rows = []
for l in range(6):
    pre, t = fl(l); ls = tex_poly(t)
    r = f"f_{l}&={tex_frac(pre)}\\big({ls[0]}"
    for x in ls[1:]: r += "\\nonumber\\\\\n&\\quad" + x
    r += "\\big)" + ("," if l < 5 else ".") + f"\\label{{eq:f{l}}}"
    rows.append(r)
tex.append("\\\\\n".join(rows)); tex.append("\\end{align}")
open(os.path.join(HERE, "results", "h2_f_latex.tex"), "w").write("\n".join(tex) + "\n")

# ---------------------------------------------------------------- Mathematica block
def mrow(xs): return "  {" + ", ".join(mma_frac(F(x)) for x in xs) + "}"
block = f"""(* ---- Rank-two MSW (D4-D2-D0) generating series ---- *)
(* From the CYCLOPS preliminary draft h2-x5 (notes/one-parameter/h2-x5; S. Feyzbakhsh, A. Klemm, B. Pioline, "Rank 2 MSW invariants
   for the quintic threefold"), with the mock modular ansatz of AGMP (arXiv:2204.02207, Section 5) and AFKP
   (arXiv:2312.12629): the 36 polar terms are those obtained there by wall-crossing; they satisfy the one linear
   constraint of mock modularity and fix h_2 uniquely. kappa = 5, c2.H = 50, D4 charge 2,
   chi(D_2) = 8 kappa + 2 c2.H = 140; components mu = 0..5 (h_{{2,-mu}} = h_{{2,mu}}, mu mod 2 kappa).
   The generating series is mock modular:
     h_{{2,mu}} = h2fun_mu + (-1)^(mu+kappa) Sum_{{mu1=0}}^{{kappa-1}} G_{{mu-2mu1+kappa}} h_{{1,mu1}} h_{{1,mu-mu1}},
     G_mu = (1/2) V_kappa[H]_mu = (1/2) Sum_{{N = -mu^2 mod 4 kappa}} H(N) q^(N/(4 kappa))
            + (kappa/2) [kappa | mu] Sum_{{N = -(mu/kappa)^2 mod 4}} H(N) q^(kappa N/4),
   with H(N) the Hurwitz class numbers (H(0) = -1/12) and h_1 the rank-one series above (h1fun).
   h2fun: its weakly holomorphic part, Eta^-164 Sum_l P_l(e4,e6) DTh[l], l = 0..5, P_l of weight 80 - 2l, with DTh[l]
   the l-th iterated Serre derivative D_w = q d/dq - w E2/12, starting from weight 1/2, of
   theta^(2)_mu = Sum_{{n in Z + mu/(2 kappa)}} q^(kappa n^2) (= Th[2,kappa,mu] of the AFKPS files).
   NB: here DTh[l] refers to theta^(2), not to the theta series of h1fun.
   h2Delta[[mu+1]] = Delta_mu = chi(D_2)/24 - Frac[mu^2/(4 kappa)], the largest qhat0 in the sector;
   h2RatTab[[mu+1, n+1]] = rational (Joyce) invariant Omegabar_{{2,mu}}(Delta_mu - n), coefficient of q^(n - Delta_mu)
   in h_{{2,mu}} (full mock series), n = 0..{NMAX} (all terms up to q^50);
   h2IntTab[[mu+1, n+1]] = integer invariant Omega_{{2,mu}} = Omegabar_{{2,mu}} - (1/4) Omega_{{1,(mu+kappa)/2}}((Delta_mu-n)/2),
   the correction applying when mu + kappa is even and gamma/2 is a lattice charge.
   Check: the 36 polar terms and the four non-polar coefficients computed directly by wall-crossing
   (Omegabar_{{2,0}}(-1/6), Omegabar_{{2,0}}(-7/6), Omegabar_{{2,1}}(-13/60), Omegabar_{{2,2}}(-11/30)) are reproduced;
   all {6 * (NMAX + 1)} integer coefficients are integers. *)
{h2fun}
h2Delta = {{{", ".join(mma_frac(DELTA[mu]) for mu in range(6))}}};
h2RatTab = {{
{("," + chr(10)).join(mrow(rat[mu]) for mu in range(6))}
}};
h2IntTab = {{
{("," + chr(10)).join(mrow(integ[mu]) for mu in range(6))}
}};
(* ---- end of rank-two MSW series ---- *)
"""
open(os.path.join(HERE, "results", "h2_X5_block.m"), "w").write(block)
src = open(os.path.join(HERE, "..", "..", "..", "data", "one-parameter", "GVTables_X5.m")).read()
anchor = "(* ---- end of MSW series ---- *)\n"
if "h2fun" in src:
    # the public GVTables_X5.m already contains the block: compare its data (everything after the header comment)
    i, j = src.index("(* ---- Rank-two MSW"), src.index("(* ---- end of rank-two MSW series ---- *)")
    body = lambda t: t[t.index("*)\nh2fun") + 3:]
    ok = body(src[i:j]) == body(block[:block.index("(* ---- end of rank-two MSW series ---- *)")])
    print("wrote results/h2_X5_block.m, results/h2_f_latex.tex; data/one-parameter/GVTables_X5.m already contains the block:",
          "h2fun, h2Delta, h2RatTab, h2IntTab agree" if ok else "MISMATCH")
    assert ok
else:
    assert src.count(anchor) == 1
    open(os.path.join(HERE, "results", "GVTables_X5.m"), "w").write(src.replace(anchor, anchor + block))
    print("wrote results/h2_X5_block.m, results/GVTables_X5.m, results/h2_f_latex.tex")
