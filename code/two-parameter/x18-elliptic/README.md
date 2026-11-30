# Direct integration for the elliptic fibration X_18(1,1,1,6,9)

Exact-arithmetic BCOV direct integration for the two-parameter elliptic fibration X_18(1,1,1,6,9) -> P^2, in the
special polynomial ring of Alim–Länge / Alim–Scheidegger–Yau–Zhou (ASYZ, arXiv:1205.1784). The holomorphic ambiguity is
fixed by boundary conditions only: conifold gap on both discriminant components with the normalization fixed by the
integral periods, regularity at the interior divisor D_(1,-3) and at the Z_6 orbifold divisor, constant map, and from
genus 4 the involution symmetry of the moduli space. No enumerative input is needed through genus 6.

This is the code of the preliminary draft [`notes/two-parameter/x18-elliptic`](../../../notes/two-parameter/x18-elliptic/)
([`elliptic-fibration-x18.pdf`](../../../notes/two-parameter/x18-elliptic/elliptic-fibration-x18.pdf)). The GV tables
(g = 0..6, d1, d2 <= 7) are in [`data/two-parameter/GVTables_X18.m`](../../../data/two-parameter/GVTables_X18.m). The
one-parameter counterpart (analytic continuation of periods, reduced recursion) is
[`code/one-parameter/reduced-recursion`](../../one-parameter/reduced-recursion/).

Licensed under MIT (see [`../../LICENSE`](../../LICENSE)).

## Requirements

Python 3, `python-flint` (>= 0.9, for `fmpq_mpoly`), `sympy`, `mpmath`. `genus_bound.py` also needs `wolframscript`
(to read the Mathematica table). Single core; timings below are on a laptop.

## How to run

    python3 run.py                    # genus 0-3, compared with CFKM and ASYZ Appendix C (about 35 s; 85 s the first time)
    python3 reduced_run.py            # genus 2-5, reduced recursion + fast evaluation, no GV input (about 4 min)
    python3 reduced_run.py gmax=6 out=reduced_X18_g6.json   # genus 2-6 from scratch (about 10 min)
    python3 export.py                 # LaTeX tables and GVTables_X18.m from the stored JSON results
    python3 genus_bound.py            # conjectured genus bound on data/two-parameter/GVTables_X18.m (a few seconds)

The scripts write their output in the current folder (run them from this folder). Running them here overwrites the
stored JSON results with the recomputed ones; to compare, run in a copy.

The first run builds `dmod_cache.pkl` (the D-module matrices A, P, Q of `dmod.py`, about one minute) and reuses it
afterwards. The pickle is not distributed; only the file written locally by `dmod.load_cache()` is loaded. The older
drivers `genus5.py`, `genus5_solve.py`, `genus6.py` also write local caches (`genus5_blocks.pkl`, `genus5_inv_rows.pkl`,
`genus6_blocks.pkl`).

## Files

| file | role | draft |
|---|---|---|
| `model.py`, `lcs.py`, `cfkm_table.py` | model data; Frobenius periods, mirror map, genus 0 at the LCS point; CFKM Tables 7.1, 7.2 | Geometry and mirror |
| `dmod.py` | D-module of the Picard–Fuchs system: Gauss–Manin matrices, Yukawa couplings, symplectic form Q(z) | D-module |
| `series2.py`, `ratfun.py`, `ring.py`, `holo.py`, `asyz_data.py` | bivariate series, rational functions, special polynomial ring and its holomorphic limits in the ASYZ gauge | Special polynomial ring |
| `bcov.py` | genus one and the BCOV recursion | Genus one, Higher genus |
| `conifold.py`, `regular.py`, `normalization.py` | conifold gap on D1, D2; regularity at D_(1,-3), D_(-1,0); conifold normalizations from the integral periods (`normalization_X18.json`, about 4 min) | Boundary conditions |
| `ambiguity.py`, `counting.py` | ansatz and linear solve; ranks of the conditions (`counting_X18.json`) | Counting unknowns and conditions |
| `run.py` | main driver, genus 0-3 (`results_X18.json`) | Results |
| `asyz_tables.py`, `asyz_ambiguity.py`, `checks.py`, `hkk_check.py` | ASYZ Appendices B, C; independent checks; HKK base-degree-one formula | Results, Independent checks |
| `involution.py` | involution symmetry on holomorphic limits | The involution symmetry |
| `genus4_inv.py`, `genus4.py` | genus 4 with the involution (`genus4_inv.json`, 12 min) / with vanishing invariants instead (`genus4_X18.json`) | Genus 4 to 6 |
| `genus5.py`, `genus5_solve.py` | genus 5, first pipeline (`genus5_f4.json`, `genus5_X18.json`; 90 + 20 min) | Genus 4 to 6 |
| `genus6.py` | genus 6 from the stored f^(2..5) (`genus6_X18.json`, about 12 min) | Genus 6 |
| `reduced.py`, `fasteval.py`, `check_reduced.py`, `reduced_run.py` | reduced recursion in five generators, fast exact local evaluation, check against the full recursion (`check_reduced.json`), driver (`reduced_X18.json`, `reduced_X18_g6.json`) | Reduced recursion and fast local evaluation |
| `genus_bound.py` | conjectured genus bound, KKV top-genus and bisection checks | A conjectural genus bound |
| `hkk_tables.py` | HKK Appendix A tables, transcribed by script | Comparison with HKK |
| `export.py` | LaTeX tables and `GVTables_X18.m` | GV tables (appendix) |

`NOTES.md` gives the method, the condition counts, all usage lines and the timings in more detail.

## Quick check

`python3 run.py` should end with

    genus 2: f^(g) fixed (39 unknowns, rank 39) in 1.4s; ASYZ table: 0 mismatches of 63; f - f_ASYZ(App. B) = 511/144
    genus 3: f^(g) fixed (135 unknowns, rank 135) in 16.1s; ASYZ table: 0 mismatches of 63; f - f_ASYZ(App. B) = -2105053/1959552

and write a `results_X18.json` identical to the stored one. (At genus 1 the 21 mismatches "vs GV n^1" are expected: ASYZ
print the BCOV-convention numbers d_beta, with which there are 0 mismatches.) `python3 genus_bound.py` prints
`disagreements: []`, `True`, and `predicted -18, table -18`.

`export.py` reproduces the invariants, chi, kappa and c2J of `data/two-parameter/GVTables_X18.m` exactly; the published
file has a longer header (with `model`, `glsm` and the variable `GV`, `GVTab` being an alias), so the two files are
not byte-identical.
