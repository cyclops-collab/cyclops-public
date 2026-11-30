# h2-x5

Code and results for the preliminary draft *Rank 2 MSW invariants for the quintic threefold*
([`notes/one-parameter/h2-x5/`](../../../notes/one-parameter/h2-x5/), PDF `h2-quintic.pdf`): the 36 polar terms of the
generating function h_2 of rank-0 (D4-D2-D0) invariants of D4 charge 2 on the quintic X_5, obtained by wall-crossing, the
depth-one mock modular form h_2 they determine, and the checks against four non-polar coefficients computed directly.
All arithmetic is exact (Python fractions and sympy).

Licensed under MIT (see [`../../LICENSE`](../../LICENSE)).

## Requirements

Python 3 with sympy (tested with Python 3 and sympy 1.14). Run the scripts from any directory; they locate their files
relative to this folder. Input data:

- [`../../../data/one-parameter/GVTables_X5.m`](../../../data/one-parameter/GVTables_X5.m): GV invariants of the quintic
  (complete for degree <= 29, genus <= 99), the rank-one series h1Tab / h1fun, and the rank-two block written by
  `h2table.py`;
- `data/quintic_gv_g83_d44.csv`: GV invariants to genus 83 and degree 44 from the holomorphic anomaly equations;
- `data/x5_h1_ext.json`: h1fun expanded to 90 terms per component (output of `h1ext.py`, kept for convenience).

`data/x5_gv.json` is not stored: create it first with `python3 make_gv.py` (instantaneous).

## Files

Library modules:

| file | content |
|---|---|
| `msw1.py` | rank-one MSW invariants and PT invariants from GV invariants (Theorems 1 and 4 of AFKPS) |
| `cydata.py` | PT and DT invariants from the GV table, Castelnuovo bound, common to one-parameter threefolds |
| `mockk.py` | generating functions of D4 charge 1 and 2 from their modular expressions (Serre derivatives, Hurwitz class numbers) |
| `x5data.py` | quintic data: GV, PT, DT invariants and the rank-one indices Omega1 from h1Tab / `data/x5_h1_ext.json` |
| `genrank_x5.py` | rank -1 wall-crossing theorem (Section 3.1): PT(Q,m) in terms of D4 charge <= 2 indices; also a script |

Scripts, in the order of the pipeline (outputs in `results/` unless stated):

| command | time | output | section of the note |
|---|---|---|---|
| `python3 make_gv.py` | <1 s | `data/x5_gv.json` (merged GV table) | input |
| `python3 h1ext.py 90` | 1 s | `data/x5_h1_ext.json` (checked against the 30 terms of h1Tab) | Section 2 |
| `python3 group1.py` | 20 s | `group1.json`: 25 direct (Group I) polar terms | Sections 3, 4.3 |
| `RANGE=improved python3 genrank_x5.py` | 30 s | `genrank_improved.json` (not stored): 9 polar terms from the rank -1 theorem | Section 3.1 |
| `RANGE=afkp python3 genrank_x5.py` | 30 s | `genrank_afkp.json` (not stored): same with the original AFKP range | Section 3.1 |
| `OM2_INPUT=results/group1.json TAG=_g1 python3 genrank_x5.py` | 30 s | `genrank_improved_g1.json` (not stored): with the Group I values as input | Sections 3.1, 6 |
| `python3 group2.py` | 20 s | `group2.json`: framed (Group II) formulas for (5,2), (0,5), (1,5), (2,5) | Section 3.2 |
| `python3 allpolar.py` | 20 s | `allpolar.json`: all 36 polar terms from the closed D6-anti-D6 formulas | Sections 4.1, 5 (Table of polar terms) |
| `python3 mock2.py 64` | 10 s | `h2_X5.json`: the mock modular h_2, 64 terms per component | Section 5 |
| `python3 nonpolar.py` | 20 s | `nonpolar.json`: four direct non-polar coefficients compared with h_2 | Section 4.2 |
| `python3 walls.py` | 20 s | `appendix_walls.tex`: walls and jumps of the 36 polar classes | Appendix A |
| `python3 nonpolar_walls.py` | 20 s | `appendix_nonpolar.tex`: layered evaluation of the 4 non-polar classes | Appendix B |
| `python3 h2table.py` | <1 s | `h2_X5_block.m` (rank-two block of `GVTables_X5.m`: h2fun, h2Delta, h2RatTab, h2IntTab to q^50), `h2_f_latex.tex` (not stored) | Section 5 |
| `H2=1 python3 genrank_x5.py` | | rank -1 theorem with the full h_2 of `mock2.py` as input | Section 6 |

`results/group12.json` collects the values of Groups I and II used by `allpolar.py`; `results/perturb_summary.json`
summarises a perturbation test (each Group I value shifted by +1: only the 9 values fixed by the theorem are detected),
whose per-run files are not stored.

`h2table.py` compares the block it produces with the one already contained in `data/one-parameter/GVTables_X5.m`
(the numerical part must agree); if the data file had no rank-two block, it would write `results/GVTables_X5.m` with the
block inserted.

`parse_x5ai.py` is optional and not needed for the note: it compares the numerical GV invariants of `X5-AI.m`, a
Mathematica file of an earlier project that is **not** in this repository, with `data/x5_gv.json` and with
`results/genrank_improved_g1.json` (Section 6). Set `X5AI=/path/to/X5-AI.m` to run it.

The closed formulas of `allpolar.py`, `walls.py`, `nonpolar.py` and `nonpolar_walls.py` are those of the notes by
S. Feyzbakhsh cited in the draft (all polar terms, and non-polar coefficients, of divisor class 2H on the quintic);
the docstrings refer to their sections and equations.

## Quick check

    python3 make_gv.py && python3 allpolar.py && python3 mock2.py 64 && python3 nonpolar.py

`allpolar.py` prints the 36 polar terms, each marked `= ours` or `= Hecht`; `nonpolar.py` ends with four lines `AGREE`;
the regenerated `results/allpolar.json`, `results/h2_X5.json`, `results/nonpolar.json` are identical to the stored ones
(`git diff --stat results/` is empty). Likewise `walls.py` prints `all 36: jumps add up to the formal totals and to the
closed formulas: True`, and `h2table.py` prints `all 336 integer invariants are integers` and that the block agrees with
`GVTables_X5.m`.
