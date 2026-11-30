"""Rank-three MSW block of GVTables_X10.m: explicit formula of h_{3,mu} of X_10 (kappa = 1) and its first 50 coefficients
per component, from the depth-two mock modular form of h3mock.py (note h3-x10, eq. (h3AB), first prescription of
Alexandrov-Bendriss, arXiv:2411.17699) at the value t = Omega_3(3/8) = 248116927923 of the last polar term.

Runs h3mock.main() with NH3 terms (output redirected to results/h3table/, so that the committed
results/h3mock.json with 14 terms is left alone), then writes
  results/h3table/h3_X10_block.m   the rank-three block (h3fun, h3modfun, h3modfunT, h3HurwitzH, h3G3Series,
                                       h3g3Off/h3g3Tab/h3g3Series, h3VtSeries, h3Rules, h3Delta, h3RatTab, h3IntTab);
  results/h3table/GVTables_X10.m       a copy of data/one-parameter/GVTables_X10.m with the rank-three block replaced by it;
  results/h3table/h3table.json, h3mock_run.log.
Checks (all asserted): Manschot's Table 1 for frak g_3; stability of the g_3 coefficients under a larger truncation;
the polar terms and the q-expansions printed in the note; the 14-term h3mock.json as polynomials in t; h3modfun = eq. (ABt)
of the note at t; integrality of Omega_3; the h3RatTab/h3IntTab rows of the committed file.
Usage: python3 h3table.py [path of GVTables_X10.m]   (default: ../../../data/one-parameter/GVTables_X10.m)"""
import os, sys, json, io, contextlib
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "..", "data", "one-parameter", "GVTables_X10.m")
NH3 = 64                                   # terms of h3mock (from the beyond-Bogomolov term), and of frak g_3
NTAB = 50                                  # coefficients per component in the tables
NG = 64                                    # coefficients of frak g_3 stored in the file
T = 248116927923                           # t = Omega_3(3/8), eq. (t) of the note
OUT = os.path.join(HERE, "results", "h3table")
os.makedirs(OUT, exist_ok=True)

sys.argv = [sys.argv[0], str(NH3)]
import h3mock as M
M.HERE = OUT                               # h3mock.main() writes OUT/results/h3mock.json
log = io.StringIO()
with contextlib.redirect_stdout(log): M.main()
open(os.path.join(OUT, "h3mock_run.log"), "w").write(log.getvalue())
assert "non-polar coefficients with non-integral Omega_3: none" in log.getvalue()
d = json.load(open(os.path.join(OUT, "results", "h3mock.json")))
t = sp.Symbol("t")
def at(v, tv=T): return F(str(sp.sympify(v).subs(t, tv)))

# ---------------------------------------------------------------- tables
DELTA = {0: F(43, 8), 1: F(113, 24)}
assert all(DELTA[mu] == F(129, 24) - (F(mu * mu, 6) + F(3 * mu, 2) - int(F(mu * mu, 6) + F(3 * mu, 2))) for mu in (0, 1))
rat, integ, poly = {}, {}, {}
for mu in (0, 1):
    ser = [(F(q), v) for q, v in d["h3"][str(mu)]]
    oms = [(F(q), v) for q, v in d["Omega3"][str(mu)]]
    while ser[0][0] > DELTA[mu]:           # terms beyond the Bogomolov bound (qhat0 = 137/24 for mu = 1) must vanish
        assert sp.sympify(ser[0][1]) == 0, ser[0]; ser, oms = ser[1:], oms[1:]
    assert ser[0][0] == DELTA[mu] and len(ser) >= NTAB
    assert all(ser[n][0] == DELTA[mu] - n for n in range(NTAB))
    poly[mu] = [sp.sympify(v) for _, v in ser[:NTAB]]
    rat[mu] = [at(v) for _, v in ser[:NTAB]]
    integ[mu] = [at(v) for _, v in oms[:NTAB]]
    assert all(x.denominator == 1 for x in integ[mu]), mu
print("Omega_3 integral for all", 2 * NTAB, "coefficients")
nonint_rat = {mu: [str(DELTA[mu] - n) for n in range(NTAB) if rat[mu][n].denominator != 1] for mu in (0, 1)}
print("qhat0 with non-integral Omegabar_3:", nonint_rat)
# multicover term exactly where gamma/3 is a lattice class (mu = 0, qhat0 in 35/8 + 3Z)
for mu in (0, 1):
    for n in range(NTAB):
        q0 = DELTA[mu] - n
        lattice = mu == 0 and (F(35, 8) - q0) % 3 == 0
        diff = rat[mu][n] - integ[mu][n]
        if lattice: assert diff == F(M.x10data.Omega1(0, q0 / 3), 9)
        else: assert diff == 0
print("Omega_3 = Omegabar_3 - Omega_1(qhat0/3)/9 exactly for mu = 0, qhat0 in 35/8 + 3Z, Omega_3 = Omegabar_3 otherwise")

# ---------------------------------------------------------------- checks against the note h3-x10
POLAR_RAT = {0: [13, F(-10313, 3), 441436, -31770938, F(5638620565, 9), T],                 # Table tab:polar, eq. (t)
             1: [33, -11500, 3922539, -706393619, 2725058408]}
POLAR_INT = {0: [13, -3438, 441436, -31770938, 626513460, T], 1: [33, -11500, 3922539, -706393619, 2725058408]}
for mu in (0, 1):
    assert rat[mu][:len(POLAR_RAT[mu])] == POLAR_RAT[mu] and integ[mu][:len(POLAR_INT[mu])] == POLAR_INT[mu]
TAB54 = {0: [13, -3438, 441436, -31770938, 626513460, 248116927923, -691524467182153, 175170240663489972,          # Sec. 4.4
             -4490404974457980000, 1486847837081950124095214, 2792040412670761848040079037,
             1678209698638444637494829716506, 530213739551335441893142633867858,
             106678653904766501025250055994814158],
         1: [33, -11500, 3922539, -706393619, 2725058408, 17303247371173, 2553852683969084, -18196030785547886491,
             38824302396648329565210, 229621681812656381318688674, 197414837404637101743226533869,
             77524787941903552333412605958573, 18212787302624118798148179965309287]}
for mu in (0, 1): assert integ[mu][:len(TAB54[mu])] == TAB54[mu], mu
LIN = {(1, 5): (27, 10604090317252), (0, 6): (81, -711621938343916), (1, 6): (459, 2439967014052427),       # eq. (linear)
       (0, 7): (972, 174929071009548816), (1, 7): (3861, -18196988765006597194), (0, 8): (7293, -4492214491213322439)}
for (mu, n), (a, b) in LIN.items():
    om = sp.expand(poly[mu][n] - (rat[mu][n] - integ[mu][n]))
    assert sp.expand(om - (a * t + b)) == 0, (mu, n, om)
APPB = {(0, 0): F(13), (0, 1): F(-10313, 3), (0, 7): F(1576532165971681703, 9),                 # App. B
        (1, 5): F(17303247371173), (1, 6): F(2553852683969084), (0, 6): F(-691524467182153)}
for (mu, n), v in APPB.items(): assert rat[mu][n] == v
H2NOTE = {0: [7, -1728, 203778, -13717632], 1: [F(-21, 4), 1430, F(-4344943, 4), 208065204]}               # Sec. 2.2
h2 = M.x10data.h2_series()
for mu in (0, 1): assert h2[mu][1][0] == 0 and [F(x) for x in h2[mu][1][1:5]] == H2NOTE[mu]
print("polar terms, Table of Sec. 4.4, eq. (linear), Appendix B values and h_2 of Sec. 2.2 reproduced")
old = json.load(open(os.path.join(HERE, "results", "h3mock.json")))
for key in ("h3", "Omega3"):
    for mu in ("0", "1"):
        new = d[key][mu][:len(old[key][mu])]
        assert [(a, sp.expand(sp.sympify(b))) for a, b in new] == [(a, sp.expand(sp.sympify(b))) for a, b in old[key][mu]]
print("committed results/h3mock.json (14 terms, polynomials in t) reproduced")

# ---------------------------------------------------------------- frak g_3: coefficients and stability
g3 = {mu: M.frak_g3(mu) for mu in (0, 1)}
MANSCHOT = {0: [F(1, 9), -1, 3, 17, 41, 78, 120, 193, 240, 359, 414, 579, 626, 856, 906],
            1: [0, 0, 3, 15, 36, 69, 114, 165, 246, 303, 432, 492, 669, 726, 975]}
for mu in (0, 1):
    assert g3[mu][1][:15] == MANSCHOT[mu] and len(g3[mu][1]) >= NG
VWNOTE = {0: [F(1, 9), 0, 0, F(55, 3), 216, 1512], 1: [0, 0, 3, 42, 333, 1968]}                       # Sec. 2.3
for mu in (0, 1):
    vw = M.mul(g3[mu], M.eta_power(-9)); assert vw[1][:6] == VWNOTE[mu] and vw[0] == g3[mu][0] - F(3, 8)
assert g3[1][1][2:6] == [3, 15, 36, 69]                                                              # footnote
M.NX = NG + 30                             # recompute with a larger internal truncation: the first NG terms are stable
M.E2 = M.S(0, [1] + [-24 * M.sigma(1, n) for n in range(1, M.NX)])
M.E4 = M.S(0, [1] + [240 * M.sigma(3, n) for n in range(1, M.NX)])
for mu in (0, 1):
    big = M.frak_g3(mu); assert big[0] == g3[mu][0] and big[1][:NG] == g3[mu][1][:NG], mu
print(f"frak g_3: Manschot's Table 1, the eta^-9 g_3 of Sec. 2.3, and stability of {NG} terms checked")

# ---------------------------------------------------------------- h3modfun of the committed file = eq. (ABt) at t
src = open(SRC).read()
B0, B1 = "(* ---- Rank-three MSW (D4-D2-D0) generating series ---- *)\n", "(* ---- end of rank-three MSW series ---- *)\n"
assert src.count(B0) == 1 and src.count(B1) == 1
i0, i1 = src.index(B0), src.index(B1) + len(B1)
oldblock = src[i0:i1]
modline = [l for l in oldblock.split("\n") if l.startswith("h3modfun = ")][0]
e4, e6, D0, D1, Eta = sp.symbols("e4 e6 D0 D1 Eta")
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, implicit_multiplication
expr = parse_expr(modline[len("h3modfun = "):].rstrip(";").replace("DTh[0]", "D0").replace("DTh[1]", "D1").replace("^", "**"),
                  local_dict={"e4": e4, "e6": e6, "Eta": Eta, "D0": D0, "D1": D1},
                  transformations=standard_transformations + (implicit_multiplication,))
expr = sp.expand(expr * Eta ** 138)
Afile, Bfile = expr.coeff(D0), expr.coeff(D1)
Dl = (e4 ** 3 - e6 ** 2) / 1728
R = sp.Rational
Anote = (R(149485099346969, 184884258895036416) * e6 ** 11 + R(18617866489013635, 184884258895036416) * e4 ** 3 * e6 ** 9
         + R(8983389114974677, 10271347716390912) * e4 ** 6 * e6 ** 7 + R(144462899853984131, 92442129447518208) * e4 ** 9 * e6 ** 5
         + R(122326823644161149, 184884258895036416) * e4 ** 12 * e6 ** 3 + R(3050954132944717, 61628086298345472) * e4 ** 15 * e6
         + t / 4 * e6 * Dl ** 5)
Bnote = (R(957954417204569, 15407021574586368) * e4 * e6 ** 10 + R(44902642226051395, 15407021574586368) * e4 ** 4 * e6 ** 8
         + R(12998596860895765, 855945643032576) * e4 ** 7 * e6 ** 6 + R(129375469446064451, 7703510787293184) * e4 ** 10 * e6 ** 4
         + R(60816913321931453, 15407021574586368) * e4 ** 13 * e6 ** 2 + R(490216351809421, 5135673858195456) * e4 ** 16
         + 3 * t * e4 * Dl ** 5)
assert sp.expand(Anote.subs(t, T) - Afile) == 0 and sp.expand(Bnote.subs(t, T) - Bfile) == 0
print("h3modfun of the committed file = (A, B) of eq. (ABt) at t = %d" % T)

# ---------------------------------------------------------------- Mathematica block
def mf(x):
    x = F(x); return f"{x.numerator}/{x.denominator}" if x.denominator != 1 else str(x.numerator)
def mrow(xs): return "  {" + ", ".join(mf(x) for x in xs) + "}"
oldrows = oldblock.split("\n")
def oldtab(name):
    k = oldrows.index(f"{name} = {{"); return oldrows[k + 1:k + 3]
for name, tab in (("h3RatTab", rat), ("h3IntTab", integ)):
    new = [mrow(tab[0]) + ",", mrow(tab[1])]
    assert new == oldtab(name), name
print("h3RatTab and h3IntTab rows of the committed file reproduced byte for byte")
assert "h3Delta = {43/8, 113/24};" in oldrows

block = f"""(* ---- Rank-three MSW (D4-D2-D0) generating series ---- *)
(* From the CYCLOPS note h3-x10 (notes/one-parameter/h3-x10, version of 29 November 2026: eq. (h3AB) of
   Section 2.1, eq. (h0) of Section 4.3, Section 5.4), following Alexandrov-Bendriss (AB, arXiv:2411.17699, Theorem 3.1,
   first prescription). kappa = 1, c2.H = 34, D4 charge 3, chi(D_3) = 27 kappa + 3 c2.H = 129; components mu = 0, 1
   (mu mod 3, h_{{3,-1}} = h_{{3,1}}).
   Normalisation: h_{{3,mu}} = Sum_{{qhat0 <= Delta_mu}} Omegabar_{{3,mu}}(qhat0) q^(-qhat0), the generating series of the
   rational (Joyce-Song) invariants, qhat0 in Delta_mu - Z_(>=0), as for h_1 and h_2 above.
   The series is depth-two mock modular (eq. (h3AB) of the note):
     h_{{3,mu}} = h3mod_mu + 2 h_1 Sum_{{nu=0,1}} G3_{{2mu-3nu}} ht0_{{2,nu}} + (1/9) g3_mu h_1^3,
   with ht0_{{2,nu}} = ht_{{2,nu}} - H_nu h_1^2 the modular part of ht_{{2,0}} = h_{{2,1}}, ht_{{2,1}} = -h_{{2,0}},
   H_nu = Sum_{{N = -nu^2 mod 4}} H(N) q^(N/4). By the rank-two block above, ht0_{{2,0}} = h2fun_1 and ht0_{{2,1}} = -h2fun_0, so
     h_{{3,mu}} = h3mod_mu + 2 h_1 (G3_{{2mu}} h2fun_1 - G3_{{2mu-3}} h2fun_0) + (1/9) g3_mu h_1^3       (= h3fun[mu]).
   Ingredients:
   - h_1 = h1fun; h2fun_nu = h2fun with DTh[l] -> D^l theta^(2)_nu (rank-one and rank-two blocks above).
   - H(N): Hurwitz class numbers, H(0) = -1/12 (h3HurwitzH[N]).
   - G3_x = (1/2) T_3[H]_x = (1/2) Sum_{{N = -x^2 mod 12}} H(N) q^(N/12) + (3/2) [3|x] Sum_{{N = -(x/3)^2 mod 4}} H(N) q^(3N/4)
     (depends on x mod 6, G3_{{-x}} = G3_x; AB (4.2), (4.10), (D.24)). h3G3Series[x, n]: all terms up to q^n.
   - g3_mu = eta^9 h^VW_{{3,mu}}, the generating series of SU(3) Vafa-Witten invariants of P^2 (Manschot, arXiv:1709.10098,
     (A.2)-(A.4), reproduced in AB (H.6)-(H.7), where the third term of S_2(A,B;q) must read 4/((1-q^A)^2 (1-q^B)^2)).
     Its closed form is a double sum of Appell-Lerch type divided by the A_2 theta series; it is given here only as a
     q-series: g3_mu = q^h3g3Off[[mu+1]] Sum_n h3g3Tab[[mu+1, n+1]] q^n, n = 0..{NG - 1} (enough for {NTAB} coefficients of h_3),
     computed by frak_g3 of h3mock.py (code/one-parameter/h3-x10); h3g3Series[mu, n]: all terms up to q^n.
     Its first 15 coefficients are those of Table 1 of Manschot.
   - h3mod_mu = h3modfun with DTh[l] -> D^l vt_mu, the weakly holomorphic part Eta^-138 (A(e4,e6) DTh[0] + B(e4,e6) DTh[1]),
     NB: here DTh[l] refers to vt, not to theta^(2) of h2fun: D^l is the iterated Serre derivative D_w = q d/dq - w E2/12
     starting from weight 3/2 (D vt = q d/dq vt - E2 vt/8), of vt_mu = Sum_{{n in Z + 3/2 + mu/3}} (-I) Exp[9 Pi I n] n q^(3 n^2/2)
     (vt_0 = eta(3 tau)^3; h3VtSeries[mu, n]). A, B (weights 66, 64) are eq. (ABt) of the note at the value
     t = Omega_3(3/8) = {T} of the last polar term (eq. (t), from wall-crossing outside the original range of
     validity, Section 5.3 of the note); the ten other polar terms are from wall-crossing within it (Section 5.1). For general t,
     A = A(t_0) + ((t - t_0)/4) e6 Delta^5, B = B(t_0) + 3 (t - t_0) e4 Delta^5, Delta = (e4^3 - e6^2)/1728: h3modfunT[t].
   h3fun[mu] (mu = 0, 1) is the full formula, in e4, e6, Eta, h3DVt[l, mu] = D^l vt_mu, h3DTh2[l, nu] = D^l theta^(2)_nu
   (weight 1/2 start), h3G3[x] = G3_x and h3g3[mu] = g3_mu. h3Rules[n] replaces all of them by their q-series up to q^n,
   e.g. Series[h3fun[0] /. h3Rules[60], {{q, 0, 44}}] gives the first {NTAB} coefficients of h_{{3,0}}.
   h3Delta[[mu+1]] = Delta_mu = 129/24 - Frac[mu^2/6 + 3 mu/2], the largest qhat0 in the sector;
   h3RatTab[[mu+1, n+1]] = rational invariant Omegabar_{{3,mu}}(Delta_mu - n), coefficient of q^(n - Delta_mu) in h_{{3,mu}},
   n = 0..{NTAB - 1};
   h3IntTab[[mu+1, n+1]] = integer invariant Omega_{{3,mu}} = Omegabar_{{3,mu}} - (1/9) Omega_1((Delta_mu - n)/3), the correction
   applying for mu = 0 when gamma/3 is a lattice charge (qhat0 in 35/8 + 3 Z).
   Checks: the eleven polar terms and the coefficients printed in the note are reproduced; all {2 * NTAB} integer coefficients
   are integers (the fractional parts of Omegabar_3 are exactly those of the multicover term); h3RatTab is reproduced by the
   series of h3fun. Generated by h3table.py (code/one-parameter/h3-x10) (exact rational arithmetic), 29 November 2026. *)
{modline}
h3modfunT[t_] := h3modfun + (t - {T}) (e6 DTh[0]/4 + 3 e4 DTh[1]) ((e4^3 - e6^2)/1728)^5/Eta^138;
h3fun[mu_Integer] := (h3modfun /. DTh[l_] :> h3DVt[l, mu]) + 2 h1fun (h3G3[2 mu] (h2fun /. DTh[l_] :> h3DTh2[l, 1]) -
    h3G3[2 mu - 3] (h2fun /. DTh[l_] :> h3DTh2[l, 0])) + h3g3[mu] h1fun^3/9;
h3HurwitzH[n_Integer] := h3HurwitzH[n] = Which[n == 0, -1/12, n < 0 || Mod[n, 4] == 1 || Mod[n, 4] == 2, 0, True,
    Sum[If[Mod[b^2 + n, 4 a] == 0, With[{{c = (b^2 + n)/(4 a)}}, Which[c < a || (c == a && b < 0), 0, b == 0 && c == a, 1/2,
      b == a && c == a, 1/3, True, 1]], 0], {{a, 1, Floor[Sqrt[n/3]]}}, {{b, -a + 1, a}}]];
h3G3Series[x_Integer, n_] := (1/2) Sum[If[Mod[k + x^2, 12] == 0, h3HurwitzH[k] q^(k/12), 0], {{k, 0, 12 n}}] +
    If[Mod[x, 3] == 0, (3/2) Sum[If[Mod[k + (x/3)^2, 4] == 0, h3HurwitzH[k] q^(3 k/4), 0], {{k, 0, Floor[4 n/3]}}], 0];
h3g3Off = {{{mf(g3[0][0])}, {mf(g3[1][0])}}};
h3g3Tab = {{
{mrow(g3[0][1][:NG])},
{mrow(g3[1][1][:NG])}
}};
h3g3Series[mu_Integer, n_] := With[{{m = Abs[mu]}}, Sum[h3g3Tab[[m + 1, k + 1]] q^(k + h3g3Off[[m + 1]]),
    {{k, 0, Min[{NG - 1}, Floor[n - h3g3Off[[m + 1]]]]}}]];
h3VtSeries[mu_Integer, n_] := Sum[With[{{v = j/6}}, If[IntegerQ[v - 3/2 - mu/3] && 3 v^2/2 <= n,
    -I Exp[9 Pi I v] v q^(3 v^2/2), 0]], {{j, -Ceiling[6 Sqrt[2 n/3]] - 6, Ceiling[6 Sqrt[2 n/3]] + 6}}];
h3Rules[n_] := Module[{{E2s, th2}},
   E2s = 1 - 24 Sum[DivisorSigma[1, k] q^k, {{k, 1, n}}];
   th2[nu_] := Sum[If[(k + nu/2)^2 <= n, q^((k + nu/2)^2), 0], {{k, -Ceiling[Sqrt[n]] - 1, Ceiling[Sqrt[n]] + 1}}];
   {{e4 -> 1 + 240 Sum[DivisorSigma[3, k] q^k, {{k, 1, n}}], e6 -> 1 - 504 Sum[DivisorSigma[5, k] q^k, {{k, 1, n}}],
    Eta -> q^(1/24) QPochhammer[q, q], h3DVt[0, mu_] :> h3VtSeries[mu, n],
    h3DVt[1, mu_] :> q D[h3VtSeries[mu, n], q] - E2s h3VtSeries[mu, n]/8, h3DTh2[0, nu_] :> th2[nu],
    h3DTh2[1, nu_] :> q D[th2[nu], q] - E2s th2[nu]/24, h3G3[x_] :> h3G3Series[x, n], h3g3[mu_] :> h3g3Series[mu, n]}}];
h3Delta = {{43/8, 113/24}};
h3RatTab = {{
{mrow(rat[0])},
{mrow(rat[1])}
}};
h3IntTab = {{
{mrow(integ[0])},
{mrow(integ[1])}
}};
(* ---- end of rank-three MSW series ---- *)
"""
open(os.path.join(OUT, "h3_X10_block.m"), "w").write(block)
newsrc = src[:i0] + block + src[i1:]
open(os.path.join(OUT, "GVTables_X10.m"), "w").write(newsrc)
json.dump({"t": T, "Delta": {mu: str(DELTA[mu]) for mu in (0, 1)},
           "h3RatTab": {mu: [str(x) for x in rat[mu]] for mu in (0, 1)},
           "h3IntTab": {mu: [str(x) for x in integ[mu]] for mu in (0, 1)},
           "g3": {mu: [str(g3[mu][0]), [str(x) for x in g3[mu][1][:NG]]] for mu in (0, 1)}},
          open(os.path.join(OUT, "h3table.json"), "w"), indent=1)
print("wrote", os.path.join(OUT, "h3_X10_block.m"), "and", os.path.join(OUT, "GVTables_X10.m"))
