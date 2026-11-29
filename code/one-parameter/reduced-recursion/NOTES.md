# BCOV recursion for one-parameter Calabi-Yau threefolds with two large-volume points

Exact-arithmetic implementation of the Yamaguchi-Yau / Hosono-Konishi polynomial form of the
BCOV holomorphic anomaly equation for one-parameter mirror families with two MUM points, applied to
* `HK`: X = Gr(2,7)_{1^7} (x=0) and the Pfaffian X' (x=infinity), Hosono-Konishi arXiv:0704.2928;
* `HT`: the Reye congruence X (H^3=35) and the double quintic symmetroid Y (H^3=10),
  Hosono-Takagi arXiv:1101.2746 (Appendix A).
Model data (Picard-Fuchs operator, Yukawa coupling, singular points, genus-one exponents) are in `models.py`.

Requirements: Python 3, `python-flint` (>= 0.9), `sympy` (only for Bernoulli numbers).

Files
- `models.py`       model data (HK, HT).
- `picardfuchs.py`  Frobenius solver (with log) over Q or a number field, local periods at all special points.
- `kseries.py`      number-field arithmetic and truncated Laurent series (FLINT-backed).
- `engine.py`       generators u, v1, v2, v3, theta-derivative rules (derived from the PF operator),
                    recursion P^{(g)}, local evaluation.
- `driver.py`       genus-by-genus integration: gap at the conifolds (and half-conifolds, model key `hconifolds`),
                    regularity at apparent singularities,
                    constant maps, vanishing GV invariants; exact linear solve; GV transform; json output.
- `run_model.py`    generic runner: `python3 run_model.py <model> <hk|hodge> <gmax> <Dmax> [out.json] [tables.m]`
                    (models: HK, HT, X322, X33, X44, X66, X42, X5, A289, A63, A63C4, A63K, A51, A241, A109, A99, A239, A28, A111m1..A111m8, A210, A211;
                    A239 (K-point at infinity, non-integral monodromy), A28 (quarter conifold) and A111m<m> (half-conifold
                    and K-point (1/2,1/2,3/2,3/2), formal invariants (4m,4m,24m)) are run from kpoint_ad/; A99 (Pfaffian Y in P^6, H^3=13) has at
                    infinity the non-commutative MUM point of the Z_2 nc-resolution of an 88-nodal octic double solid
                    (AESZ 207, Katz-Klemm-Schimannek-Sharpe): side Xnc, point type ncinf, expansion in Q = q_nc^2,
                    Z_2-refined GV inversion with the even multicovers taken from gv_X8.json (GVTab of X8.m); the
                    results json then contains nc_refined = {g: {beta: [n^{beta,0}, n^{beta,1}]}}, and the export writes
                    GVTables_A99.m and GVTables_A207nc.m (GVTab0, GVTab1); A63 has no boundary
                    condition at infinity and is obstructed at genus 2; A63C4 imposes the HKQ class-4 bound
                    w0^(2g-2) F = O(s^(2-2g)) in the frame (z^(1/6), z^(5/6)), which fixes genus 2 (n_2(2) = 163) and leaves
                    genus 3 one condition short; A63K imposes the K-point-type bound O(s^(1-g)) (key spow=1 of the orbifold
                    entry, spow=2 for class 4), which determines genus 3 and 4 with integral invariants but gives
                    non-integral ones at genus 5, A51 (double cover of B_5) is regular there and runs to high genus;
                    X322 imposes the conjectured subleading coefficients at the C-point at infinity, (g-3)/768 (9/4)^(g-1)
                    for s^(8-2g) from genus 5 and the two-exponential formula of the report for s^(14-2g) from genus 8,
                    which raise g_max from 15 to 20; A241 (sporadic operator, cycluster 4.4.48, same Z_6 C-point) has a
                    gap there instead: all singular subleading coefficients vanish (`gap=True` in the model entry), which
                    raises g_max from 7 to 12; A109 (cycluster 4.4.36, same Z_6 C-point, conifold transition of the
                    genus-one fibered threefold 5.8_b of arXiv:2510.23722) has a partial gap: e_1 = e_2 = 0 and
                    e_3 = (-1)^g 3(g-7)/256 kappa^(g-1), raising g_max from 10 to 16. `IMPOSE_CSUB=n` imposes only the
                    first n subleading coefficients (conjectured values or gap), `IMPOSE_CSUB=0` none: for A241, 0
                    reproduces the leading-only run to genus 7, 1 the run to genus 9, the default the run to genus 12).
                    Other switches: `IMPOSE_KPOINT=0`, `IMPOSE_KLEADING=0` (K-point models), `NORESUME=1`.
                    After every genus it writes the json results,
                    the Mathematica tables and a checkpoint `<out>.ckpt` (all P1^(r), the last P2, normalizations,
                    invariants); calling it again with a larger gmax resumes from the checkpoint instead of starting
                    from genus 2 (set `NORESUME=1` to start from scratch; a different Dmax is refused).
- `reduced.py`      reduced partition-function recursion (generalization of the two-generator algorithm of the
                    Oct 2026 working note to any one-parameter model): stores only Zbar_n = Z_n|_{v3=0} in Q(x)[v1,v2],
                    restores v3 and the amplitude as local series where the boundary conditions are imposed.
- `run_reduced.py`  same interface, options and outputs as `run_model.py`, using `reduced.py`; checkpoint `<out>.rckpt`
                    (not interchangeable with the `.ckpt` of `run_model.py`). Results agree exactly with `run_model.py`
                    on all models; much faster and smaller at high genus.
- `continuation.py` numerical analytic continuation of the integral periods (Gamma-class basis) to the conifolds and
                    to infinity: integral vanishing periods, kappa = 1/(2 pi i A)^2 (also as number-field elements),
                    monodromy matrices and their content; `python3 continuation.py <model> [digits]`
- `predict_gmax.py` predicts g_max from the singularity structure of a cycluster operator:
                    `python3 predict_gmax.py <nn> [--h3 H3[,H3']] [--json saved_entry.json] [--resonant regular|class4] [--csub]`
                    (`--csub [n]`: count the first n conjectured subleading C-point coefficients, one more condition for g >= 5 and one for g >= 8; default n = 2;
                    `--gap`: pseudo-hybrid gap at the C-point as for AESZ 241, ceil((2g-2)/n) - 1 conditions)
                    (rule hk = empirical HK/HKQ rule, hodge = Hodge-index bound), rewrites the Mathematica
                    tables after each genus.
- `counting.py`     counts of needed/available vanishing conditions (Hodge bound; HK rule from a results file).
- `run_rigorous.py` same, imposing only vanishing conditions implied by a Castelnuovo-type bound.
- `castelnuovo.py`  genus bounds g_max(d) for curves in X and X' and the condition counting.
- `export_tables.py` text/LaTeX tables of GV invariants from a results json.
- `gv_to_pt.py`     Pandharipande-Thomas and rank-one Donaldson-Thomas invariants from the GV tables of a
                    `GVTables_*.m` file, via the plethystic PT/GV relation and the DT/PT relation Z_DT = M(-q)^chi Z_PT
                    (eqs. (3.6) and (2.68) of Alexandrov-Feyzbakhsh-Klemm-Pioline-Schimannek, arXiv:2301.08066):
                    `python3 gv_to_pt.py ../GVTables_X322.m [--classical chi:kappa,c2] [--cols J] [--no-append] [--check]`
                    appends `PTTab[[i, j]]` and `DTTab[[i, j]]`: row i = d + 1 (degree d = 0, 1, ...), first
                    column the Castelnuovo bound C(d) = Floor[d^2/(2 kappa) + d/2], then PT(d, m) resp. DT(d, m) with
                    m = j - 2 - C(d) (the second column is the value at the bound), and the accessors `PTwrap[d, m]`,
                    `DTwrap[d, m]`, to the same file; only degrees with 1 + C(d) <= gmax are included, for which every
                    entry is exact. The classical data are read from the definitions `chi = -144; kappa = 12; c2 = 60;`
                    preceding `GVTab`, which
                    `export_mathematica.py` writes from `models.py` and `--classical` inserts into older files.
                    `--check` compares with the product form (3.5); `export_mathematica.py` calls it automatically.
- `gauge_test.py`   independence of the conifold gap under w0^c -> w0^c (1 + lambda U).
- `derive_rules.py`, `check_r.py`  symbolic derivation/check of the theta rules and of r(x).

Usage
```
python3 run_model.py HT hk 20 26 res_HT_hk.json ../GVTables_Reye.m   # Reye congruence, HK rule (writes GVTables_Reye.m and GVTables_Symmetroid.m)
python3 run_model.py HK hodge 26 36 res_hodge.json ../GVTables_Grassmannian.m   # Hodge bound (writes GVTables_Grassmannian.m and GVTables_Pfaffian.m)
python3 run_reduced.py A51 hodge 60 30 res_A51_red.json ../GVTables_A51.m   # same with the reduced recursion, to the predicted g_max=60
python3 run_model.py A241 hodge 16 20 res_A241_hodge.json ../GVTables_A241.m   # AESZ 241 with the C-point gap (stops at 13)
python3 continuation.py A241                      # vanishing periods, normalizations and monodromy contents of AESZ 241
python3 run_reduced.py A109 hodge 19 20 res_A109_hodge.json ../GVTables_A109.m   # AESZ 109 with e1=e2=0 and the e3 formula (stops at 17)
python3 driver.py HK 14 26 res_heur.json       # genus <= 14, degrees <= 26, HK's vanishing rule
python3 run_rigorous.py 15 20 castelnuovo res_castelnuovo.json
python3 castelnuovo.py                          # counting table
python3 export_tables.py res_heur.json heur 6 24
python3 gv_to_pt.py ../GVTables_X322.m --check          # append the PT and DT invariants PTTab, DTTab to the GV table
pdflatex one-param-integrate.tex
```
Timings (laptop): g=5 0.4 s, g=10 10 s, g=14 80 s (about x1.5 per genus).
With `run_reduced.py`: HK g=14 15 s; A51 (Dmax 30) g=16 10 s (93 s with run_model.py), g=20 20 s (379 s), checkpoint 142 MB (2 GB). A51 continued with run_reduced.py to g=40: 1.8 h for g=2..40 in total (g=30 2 min, g=40 9 min), checkpoint res_A51_red.rckpt 4 GB; all 780 invariants to g=25 agree with the run_model.py run. Resumed from the genus-40 checkpoint to the predicted g_max=60: 18 h for g=41..60 (g=50 19 min of computation, g=60 40 min, plus up to 1.8 h per genus for writing the checkpoint, 29 GB at g=60, with about 100 GB of memory during the write). The count fails at g=61 (30 conditions needed, 29 available with Dmax=30), so 60 is final.

* AESZ #211 (cycluster 4.4.40; Hori-Knapp's double cover Ytilde_S, H^3=2, c2.H=20, chi=-44) and #210 (4.4.39; Kanazawa's
  Pfaffian X_10, H^3=10, c2.H=52, chi=-116): #211 at infinity is #210 at 0 (z = 1/(4096 x), periods times x^(1/2)), but the
  topological string of Ytilde_S is not that of X_10 there.  A211 reads x=infinity as a Z_2 nc point with an UNKNOWN smooth
  deformation (ncpoint key sdef_fit=True, kappa_def=20, c2.H=44, chi(Xhat)=-44, m_s=10; m_s from the genus-2 constant term,
  measured with the opt-in Model.measure_const = {"Xnc"}): the invariants s_h(gamma) of X_def are fitted from the data
  (driver.nc_fit_k / nc_fit_predict; only combinations in the row space are predicted, since double covers of genus h >= 1
  are combinations of single covers of genus h..2h-1).  `python3 run_reduced.py A211 hodge 16 22 res_A211_hodge.json
  ../../data/oneparam/GVTables_A211.m` (2 min) stops at genus 16: g_max = 15; fitted s_0(gamma) = 80, 780, 7280, ... integral.
  A210 (`run_reduced.py A210 hodge 13 24`, g_max = 10, no condition at infinity) and `make_x10k_table.py` (X_10 table
  gv_X10K.json) were used to test and exclude the reading X_def = X_10 (fails at genus 1).
  On the nc side, n_g is extracted only where X_def data exist; N_g is always stored.
* `class4/`: HKQ class-4 models X_{6,4}, X_{4,3} (models X64, X43, X64R, X43R) and the comparison with AESZ #63; see class4/README.md.
