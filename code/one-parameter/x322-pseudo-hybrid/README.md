# Finite checks for the X322 pseudo-hybrid draft

These scripts check the released GV tables, candidate rank-one D4–D2–D0 (MSW) series and finite certificates accompanying the [manuscript](../../../notes/one-parameter/x322-pseudo-hybrid/). They use exact integers and rational numbers. The numerical inputs and their assumptions are documented in the [data package](../../../data/one-parameter/x322-pseudo-hybrid/).

## Run

Use Python 3.10 or later and SymPy. The release was checked with Python 3.14.2 and SymPy 1.14.0. From the repository root:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r code/one-parameter/x322-pseudo-hybrid/requirements.txt
.venv/bin/python code/one-parameter/x322-pseudo-hybrid/check_certificates.py
```

The checker resolves data paths relative to its own location, so it can also be invoked from another working directory. Run it normally, without Python's `-O` option, which disables assertions. Successful completion prints a JSON report; a failed check raises an exception.

## What is checked

- Agreement of all 2,150 GV entries (genera 0–42, degrees 1–50) in JSON, CSV and the canonical Mathematica file; preservation of the 504 earlier public entries and the existing PT, DT and MSW assignments.
- The 21 GV entries printed in the manuscript and the three triangular wall conversions used for the modular fit.
- The 20-dimensional modular basis and two full-rank certificates at Fourier orders 12 and 16. In each certificate the determinant is 20 modulo 101; removing any of the five non-geometric fitting rows lowers the rank to 19.
- Agreement of all 210 previously published MSW coefficients with the candidate modular solution, and the exact sum in the worked genus-eight example.
- The SHA-256 integrity manifest for the released data.

`modular_rank.py` constructs the modular basis and can be used separately:

```sh
.venv/bin/python code/one-parameter/x322-pseudo-hybrid/modular_rank.py --order 16
```

Its docstring specifies the theta-component convention and its relation to arXiv:2301.08066. The historical modular solution and the replacement fit are both retained in the data package; the latter uses 15 geometric conditions, two degree-4/5 relations and three ordinary-wall relations.

These are checks of the released finite results. They do not rerun direct integration or establish its physical boundary assumptions. The genus-42 input taken from the modular series is supplied information, rather than an independent test of that series.

Prepared with OpenAI Codex under Thorsten Schimannek's direction. Code is licensed under MIT; see [code/LICENSE](../../LICENSE).
