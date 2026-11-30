# Two-parameter direct integration: X_18(1,1,1,6,9)

Exact-arithmetic direct integration of the BCOV holomorphic anomaly equations for the two-parameter elliptic
fibration X_18(1,1,1,6,9) -> P^2, in the special polynomial ring of Alim-Laenge / Alim-Scheidegger-Yau-Zhou,
with the holomorphic ambiguity fixed from boundary conditions. Warm-up for two-parameter models, and a sibling
of `code/one-parameter/reduced-recursion` (one parameter). Report: the preliminary draft `notes/two-parameter/x18-elliptic/elliptic-fibration-x18.pdf`.

References: CFKM = Candelas, Font, Katz, Morrison, hep-th/9403187; ASYZ = Alim, Scheidegger, Yau, Zhou,
arXiv:1205.1784; HKK = Huang, Katz, Klemm, arXiv:1501.04891.

Requirements: Python 3, `python-flint` (>= 0.9, uses `fmpq_mpoly`), `sympy`.

## Result
`python3 run.py` (about 35 s) reproduces Appendix C of ASYZ:
* g = 0: 63/63 entries; also the 35 genus-0 numbers of CFKM Table 7.1.
* g = 1: 63/63 entries, once one notes that ASYZ (like CFKM Table 7.2) print the BCOV-convention numbers
  d_beta = sum_{k | beta} mu(k) n^1_{beta/k} rather than the GV invariants n^1_beta. As GV invariants, 21 printed
  entries differ (all multiples, e.g. n^1_(d,0) = 3 for every d, local P^2 n^1_(0,6) = 80948 vs printed 80958).
  The 35 CFKM d_jk agree as well.
* g = 2: 63/63, g = 3: 63/63.
* f^(2), f^(3) agree with ASYZ Appendix B up to the constant terms, which their print omits
  (+511/144 and -2105053/1959552 in our normalization of P^(g)).
* No enumerative input: the conifold normalizations are taken from the integral periods (`normalization.py`):
  the vanishing cycle on D1 is the D6 brane, on D2 a D4 brane on the section E (class -E); nu_D1 = 3, nu_D2 = -3
  to 34 digits, i.e. Pi_D6 = -i Delta_1/(2 sqrt3 pi (1-zbar1)^3) + O(Delta_1^2). n^(2)_(0,1) = 0 is then a prediction.
* Genus 4 and 5 (beyond ASYZ): fixed with no enumerative input once the involution symmetry of the moduli space is added
  (`genus4_inv.py`, `genus5.py` + `genus5_solve.py`); tables in the report and in `GVTables_X18.m`, data in
  `genus4_inv.json`, `genus5_X18.json`. They agree with the HKK tables (arXiv:1501.04891, Appendix A).
* Genus 6 (`genus6.py`, `genus6_X18.json`, `table_g6_X18.tex`): same conditions, rank 773 of 774 before the involution,
  774 with it; exactly consistent (2131 equations), all 63 invariants integral, the 40 HKK entries (d_E <= 7, d_B <= 5),
  the HKK base-degree-one formula, the HKR local P^2 column (21, -90390, 42297741) and the 20 genus-bound zeros all agree
  (none imposed). Needs 24 orders in b at the conifold points (see below).
* Reduced recursion (two-parameter version of `code/one-parameter/reduced-recursion/reduced.py`, five generators instead of six) and fast exact local
  evaluation: genus 2..5 with no enumerative input in about 4 min (`python3 reduced_run.py`) instead of 1 h 41 min, with the
  same f^(g) coefficient by coefficient. See "Reduced recursion and fast evaluation" below.

## Conventions
Index 1 = fiber (l^(1) = (-6;3,2,1,0,0,0), J1 = H), index 2 = base (l^(2) = (0;0,0,-3,1,1,1), J2 = L).
n^(g)_(d1,d2): d1 = fiber degree, d2 = base degree. The ASYZ tables print rows d2 and columns d1 (their header
"d_1 \ d_2" is transposed). zbar1 = 432 z1, zbar2 = -27 z2, Delta_1 = (1-zbar1)^3 + zbar1^3 zbar2, Delta_2 = 1 - zbar2.
All tensors of the polynomial ring are taken in x_i = log z_i (theta_i = z_i d/dz_i); ASYZ's "hatted" holomorphic
functions are exactly these tensors, except s^k_ij which picks up delta^k_i delta^k_j.

## Method (see the report for details)
1. `lcs.py`: Frobenius periods at the LCS point, mirror map, genus-0 GV.
2. `dmod.py`: D-module of the PF system (sympy): Gauss-Manin matrices, Yukawa couplings, the symplectic form Q(z)
   (cached in `dmod_cache.pkl`, built by `dmod.load_cache()` on first use, about one minute; not distributed).
3. `ring.py`, `holo.py`, `asyz_data.py`: generators S^ij, S^i, S, K_i in ASYZ's gauge; their holomorphic limits;
   the h-functions are recomputed and agree with ASYZ (4.2)-(4.5) except h^{22}_1 = -60 z1 (1 + 27 z2) (sign typo).
4. `bcov.py`: genus 1 (F^(1) = -25 log w0 - 1/2 log det(dt/dx) - 17/4 x1 - 3/2 x2 - 1/12 log(Delta_1 Delta_2)),
   recursion for P^(g) (K-structure and integrability are checked), GV extraction.
5. Boundary conditions for f^(g) = p(zbar)/(Delta_1 Delta_2)^(2g-2), p in ASYZ's box
   (i <= 7(g-1), j <= 6(g-1)-1, 3j - i <= 9(g-1)): 39 unknowns at g = 2, 135 at g = 3.
   * `conifold.py`: gap at generic rational points of D1 and D2 (local Frobenius solutions, vanishing period,
     Lagrangian frame from Q, expansion in t_c), with the normalization nu (= 3 on D1, -3 on D2 in the local
     normalization X_c = b(1+...)) from `normalization.py`: integral (Gamma-class) periods at the MUM point,
     transported along the ray z = s P by power-series steps of the Gauss-Manin system (mpmath, 40 digits) and
     matched with the exact local series of X_c; nu = (2 pi i lambda)^-2 with Pi_gamma = lambda X_c.
   * `regular.py`: regularity at the interior divisor D_(1,-3) (zbar1 -> 0, zbar2 -> infinity) in a holomorphic
     frame, and at the Z_6 orbifold divisor D_(-1,0) (zbar1 -> infinity) in the frame X^0, X^2 ~ w^(1/6),
     X^1 ~ w^(5/6).
   * constant map. No vanishing GV invariant is needed up to genus 3. With `gvinput=1` nu is left free at genus 2
     and n^(2)_(0,1) = 0 is imposed instead (ASYZ's route); the solution is the same.
   * `ambiguity.py`: linear system, ranks, solution.
   Counting (`counting.py`, ranks saturated in the expansion order):

   | g | unknowns | gap D1 | gap D2 | D1+D2 | +const | +reg D(1,-3) | +reg D(-1,0) | +n^(2)_(0,1)=0 |
   |---|----------|--------|--------|-------|--------|--------------|--------------|----------------|
   | 2 | 39+2 nu (ASYZ route) | 31 | 16 | 35 | 36    | 38           | 40           | 41             |
   | 2 | 39 (nu from periods) | 31 | 16 | 35 | 36 | 38                | 39           | (not used)     |
   | 3 | 135      | 114    | 60     | 126   | 127    | 133          | 135          | -              |

   With the enlarged box ext = (2,2,3) (62 / 176 monomials) the solution is still unique and identical.

   Genus 4 and 5 (beyond ASYZ): gap/regularity/constant map have rank 289 of 290 (g = 4) and 502 of 503 (g = 5).
   The missing condition comes from the involution symmetry I of the moduli space (CFKM; HKK arXiv:1501.04891 sec. 3),
   I: (zbar1, zbar2) -> (1 - zbar1, -zbar1^3 zbar2/(1 - zbar1)^3), F^(g) -> (-1)^(g-1) F^(g). It is imposed on holomorphic
   limits (`involution.py`): the PF system is I-invariant, so a frame of local solutions at p is also a frame at I(p) in the
   pulled-back chart, and F^(g) in the two charts must agree up to (-1)^(g-1), Taylor coefficient by coefficient (checked
   identically on F^(2), F^(3)). Its rank is 27, 95, 206, 359, 554 at g = 2..6 (= box minus the I-symmetric ambiguities,
   12, 40, 84, 144, 220), reached with the pairs p = (1/3, 1/5), (1/4, 2/7) (and (-1/3, 1/7) at g = 6), series to order 24.

   | g | unknowns | gap+reg+const | involution | gap+const+inv | all |
   |---|----------|---------------|------------|---------------|-----|
   | 4 | 290      | 289           | 206        | 288           | 290 |
   | 5 | 503      | 502           | 359        | 500           | 503 |
   | 6 | 774      | 773           | 554        | 770           | 774 |

   No enumerative input at g = 4, 5, 6. Checks not imposed: all invariants integral; HKK Appendix A tables (35 entries per
   genus, d_E <= 6, d_B <= 5; 40 at g = 6, d_E <= 7) agree at g = 0..6 (`hkk_tables.py`); base-degree-one rows = HKK Jacobi
   formula (d1 <= 7); the genus-bound zeros hold (19 at g = 5, 20 at g = 6); local P^2 column = Haghighat-Klemm-Rauch
   arXiv:0809.1674 (n^5_(0,5..7) = -270, 196857, -40492272; n^6_(0,5..7) = 21, -90390, 42297741). At g = 4 the solution
   coincides coefficient by coefficient with the one fixed instead by vanishing GV invariants (`genus4.py`, `genus4_X18.json`).

   Genus 6, block ranks: gap D1 549, gap D2 360, D_(1,-3) 180 (b-order 46), D_(-1,0) 52, const 1, involution 554 (three
   pairs; 512 with two). Conifold precision: the gap columns (X^0)^(2g-2) zbar^m/(Delta_1 Delta_2)^(2g-2) must be known to
   b^-1, and every factor 1/Delta_1 costs one order of b. With NBG = 22 (enough for g <= 5) they reached only b^-3 at g = 6,
   and `conifold.polar_tau` silently dropped b^-2, b^-1: the gap blocks came out inconsistent (rank 440, augmented 441 at D1)
   through the tau^-1, tau^-2 rows. `polar_tau` now raises in that case; NBG = 24 suffices at g = 6
   (`reduced_run.py` uses max(22, 2 gmax + 12)); g <= 5 unchanged.

6. Reduced recursion and fast evaluation (`reduced.py`, `fasteval.py`, `reduced_run.py`; report Section 8).
   * Z(s) = exp(sum_g s^(g-1) F^(g)) = sum_n s^n Z_n satisfies d_v Z_n = 1/2 L_v[calD_jk Z_(n-1)], linear in Z, with
     calD_jk = D_j D_k + F1_j D_k + F1_k D_j + F1_j F1_k + D_j F1_k (D_k = theta_k - 2m K_k on Z_m),
     F1_k = 47/2 K_k + 1/2 C_kmn S^mn + f1_k, and L_v the K-extractions of bcov.py.
   * The S-equation is algebraic: d_S Z_n = K(n-1) Z_(n-1), K(m) = (2m - 47/2)(2m - 45/2) (beta = 1 - chi/24 = 47/2), so
     Z_n = sum_j S^j/j! K(n-1)...K(n-j) Zbar_(n-j), Zbar_n = Z_n|_(S=0). The other five equations at S = 0 close on Zbar_n
     (they need Z_(n-1) mod S^3). Integration constant: Zbar_n = integral + [s^n] exp(sum_(h<=n) s^(h-1) f^(h)) + f^(n+1),
     so P^(g) and the ansatz for f^(g) are exactly those of bcov.py.
   * Zbar_1..Zbar_4: 28, 188, 728, 2100 terms (P^(2..5): 28, 216, 944, 3044). P^(g) rebuilt from the Zbar's = full recursion,
     exactly, g <= 5 (`check_reduced.py`). Recursion at g = 5: 7.2 s (full: 12 s). Zbar_5: 5016 terms, 35 s.
   * At each point the series of the Zbar_k are cached and P^(g) is assembled (Z_k with the series of S, then
     Phat_n = Z_n - sum_k k/n Phat_k Z_(n-k)). `fasteval.py` evaluates ring polynomials on local series exactly: terms grouped
     by Delta_1^e1 Delta_2^e2, nested Horner scheme in the generators, Kronecker-packed bivariate series (integer polynomial +
     common denominator: one FLINT product per series product), numerators exact in b from the form of z1, z2 in each chart.
   * D_(1,-3) at the genus-5 orders (24 x 84), local series of P^(g), seconds:

     | g | term by term (before) | fast, full P^(g) | reduced: Zbar_(g-1) + assembly |
     |---|-----------------------|------------------|--------------------------------|
     | 2 | 15                    | 1.0              | 1.2                            |
     | 3 | 178                   | 8.1              | 7.0                            |
     | 4 | 993                   | 38.7             | 29.9                           |
     | 5 | 3680                  | 137.5            | 100.0                          |

     Identical coefficients and precision. The b-order 84 at D_(1,-3) was more than needed with either evaluation (final
     precision b^51 at g = 5, the rows need b^-1): with 10 + 6 gmax = 40 the result is unchanged.
   * End to end, genus 2..5, gap + regularity + const map + involution at every genus, no GV input (seconds, one core):

     | step              | before (genus5.py + genus5_solve.py) | reduced + fast, same orders | reduced + fast, NB13 = 40 |
     |-------------------|--------------------------------------|-----------------------------|---------------------------|
     | points + charts   | 274                                  | 287                  | 111                |
     | genus 2           | 17                                   | 2.3                      | 1.3                    |
     | genus 3           | 191                                  | 12.4                      | 6.6                    |
     | genus 4           | 1049 (no involution rows)            | 52.3                      | 28.2                    |
     | genus 5           | 4540                                 | 170                      | 94.1                    |
     | total             | 6071                                 | 526                     | 242                   |

     Now the largest single costs are the construction of the D_(1,-3) point (exact row reduction for the local Frobenius
     solutions, 150 s at 24 x 84) and the involution rows (20-24 s per pair at g = 5).
   * gmax = 6 (`reduced_run.py gmax=6`, `reduced_X18_g6.json`; NB13 = 46, NBG = 24, two involution pairs): genus 2..6 in
     569 s (points + charts 147 s; genus 2..5: 1.5, 7.4, 30.4, 99.9 s; genus 6: 278 s = recursion 37 + gap 30 + 27 +
     D_(1,-3) 63 + D_(-1,0) 4.8 + involution 51 + 61 + solve 2.8 s). f^(6) identical to `genus6.py` (three pairs).

## Files
* `run.py`        main driver: `python3 run.py [gmax=3] [dmax=7] [out=results_X18.json] [gvinput=0|1]`
* `normalization.py` conifold normalizations from the integral periods (`normalization_X18.json`, about 4 min)
* `checks.py`     run + independent checks (Yukawas vs periods, h's, gap at D1/D2 points zbar1 = 2, -1 and
                  regularity at other points not used in the solve, unimposed vanishing GV): `checks_X18.log`
* `counting.py`   unknowns vs conditions (`counting_X18.json`, `counting_X18.log`)
* `hkk_check.py`  base-degree-one row of all genera from the HKK Jacobi-form formula
                  Z_1 = E4(31E4^3+113E6^2)/(48 eta^36 phi_{-2,1}); agrees for g <= 3 (and gives g = 4)
* `export.py`     `tables_X18.tex`, `table_g4_X18.tex`, `table_g5_X18.tex`, `table_g6_X18.tex` (report tables) and
                  `GVTables_X18.m` (GVTab[[g+1,d1+1,d2+1]] for g = 0..6, GVTabD1)
* `involution.py` the involution symmetry on holomorphic limits (charts at p and I(p) sharing a frame; rows)
* `genus4_inv.py` genus 4 with gap + regularity + const map + involution, no GV input (`genus4_inv.json`, `.log`; 12 min)
* `genus4.py`     genus 4 with vanishing GV invariants instead of the involution (`genus4_X18.json`, `genus4_X18.log`)
* `genus5.py`     builds and caches the genus-5 blocks (gap, regularity, const map, GV linear map) after fixing g <= 4:
                  `genus5_blocks.pkl`, `genus5_f4.json`, `genus5_build.log` (90 min, dominated by D_(1,-3))
* `genus5_solve.py` adds the involution rows (cached in `genus5_inv_rows.pkl`, 20 min) and solves:
                  `genus5_X18.json` (f^(5) numerator, n^(5)), `genus5_solve.log`
* `reduced.py`    reduced partition-function recursion (two-parameter version of `code/one-parameter/reduced-recursion/reduced.py`): stores
                  Zbar_n = Z_n|_(S=0) in five generators, restores S and P^(g) as local series at the points
* `fasteval.py`   fast exact evaluation of ring polynomials on local series (grouping by denominators, Horner in the
                  generators, Kronecker-packed bivariate series, exact numerators)
* `check_reduced.py` reduced vs full recursion for g <= 5 (`check_reduced.json`)
* `genus6.py`     genus 6 from the stored f^(2..5): reduced recursion, fast evaluation, gap + regularity + const map +
                  involution (three pairs), ranks mod 2^61-1, exact solve on independent rows, every row checked exactly,
                  comparison with HKK / HKR / genus bounds: `genus6_X18.json`, `genus6_X18.log`; blocks cached per block in
                  `genus6_blocks.pkl` (keyed by the orders they depend on)
* `reduced_run.py` genus 2..gmax with the reduced recursion and fast evaluation, gap + regularity + const map + involution
                  at every genus, no GV input; compares with the stored results and times every step (`reduced_X18.json`;
                  `reduced_X18_g6.json` for gmax = 6)
* `hkk_tables.py` HKK Appendix A GV tables, genus 0..8 (exact entries only), transcribed by script
* data: `asyz_tables.py` (Appendix C), `asyz_ambiguity.py` (Appendix B numerators), `cfkm_table.py`
  (CFKM Tables 7.1, 7.2), all transcribed by script from the arXiv sources.
* `series2.py`, `ratfun.py`, `model.py`: bivariate truncated Laurent series, rational functions with
  Delta_1, Delta_2 denominators, model data.

## Usage
```
python3 normalization.py     # nu_D1 = 3, nu_D2 = -3 from the integral periods (40 digits)
python3 run.py               # genus 0..3, comparison with CFKM and ASYZ, results_X18.json
python3 checks.py            # same plus independent checks
python3 counting.py Mlist=16,24,32,40,48 ext=2,2,3
python3 hkk_check.py gmax=5
python3 genus4_inv.py        # genus 4 without GV input (12 min)
python3 genus5.py            # genus-5 blocks (90 min)
python3 genus5_solve.py      # involution rows (20 min, cached) + solve: n^(5)
python3 check_reduced.py     # reduced recursion = full recursion, g <= 5 (30 s)
python3 reduced_run.py       # genus 2..5 in 242 s, reduced recursion + fast evaluation, no GV input
python3 genus6.py            # genus 6 from the stored f^(2..5) (about 12 min; 1.5 min with all blocks cached)
python3 reduced_run.py gmax=6 out=reduced_X18_g6.json   # genus 2..6 from scratch in 569 s
python3 export.py            # tables_X18.tex, table_g4/g5/g6_X18.tex, GVTables_X18.m
python3 genus_bound.py       # genus bound on data/two-parameter/GVTables_X18.m (needs wolframscript)
```
