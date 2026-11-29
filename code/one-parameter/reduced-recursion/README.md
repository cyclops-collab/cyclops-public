# Direct integration for one-parameter models

Exact-arithmetic BCOV direct integration (Yamaguchi–Yau / Hosono–Konishi polynomial form of the holomorphic anomaly
equation) for one-parameter Calabi–Yau threefolds, with boundary conditions at the conifold (gap), at apparent
singularities and at the other special points (MUM, orbifold, C- and K-points), constant maps and vanishing GV
invariants, with the reduced recursion of the preliminary draft
[`notes/one-parameter/reduced-recursion`](../../../notes/one-parameter/reduced-recursion/). Licensed under MIT (see
[`../../LICENSE`](../../LICENSE)).

Requirements: Python 3, `python-flint` (>= 0.9), `sympy`, `mpmath`.

    python3 run_reduced.py <model> hk <gmax> <Dmax> out.json tables.m     # fast reduced recursion
    python3 run_model.py   <model> hk <gmax> <Dmax> out.json tables.m     # full recursion, same results

Models are defined in `models.py` (X5, X33, X42, X44, X66, X322, HK, HT, A51, A63, A99, A109, A210, A211, A241, ...).
`gv_X8.json` and `gv_X10K.json` supply the even multicovers needed by the A99 (Z_2 nc-resolution) and A210 runs.
The tables written by `export_mathematica.py`/`gv_to_pt.py` follow the format of `data/one-parameter/GVTables_*.m`.

Check: `python3 run_reduced.py X5 hk 3 8 x5.json x5.m` runs in about one second and gives the quintic invariants
n^(2) = 0, 0, 0, 534750, 75478987900, ... and n^(3) = 0, 0, 0, 8625, -15663750, ...

`NOTES.md` describes every file and option in detail; it also mentions scripts for special models (K-points,
Argyres–Douglas points) that are not included here.
