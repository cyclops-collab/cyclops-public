# Direct integration for the elliptic fibration X_18(1,1,1,6,9)

Exact-arithmetic BCOV direct integration for the two-parameter elliptic fibration X_18(1,1,1,6,9) -> P^2, in the
special polynomial ring of Alim–Länge / Alim–Scheidegger–Yau–Zhou (ASYZ, arXiv:1205.1784). Boundary conditions: conifold
gap on both discriminant components with the normalization fixed by the integral periods, regularity at the interior
divisor D_(1,-3) and at the Z_6 orbifold divisor, constant map, and from genus 4 the involution symmetry of the moduli
space. No enumerative input is needed through genus 6. Code for the preliminary draft
[`notes/two-parameter/x18-elliptic`](../../../notes/two-parameter/x18-elliptic/). Licensed under MIT (see
[`../../LICENSE`](../../LICENSE)).

Requirements: Python 3, `python-flint` (>= 0.9, `fmpq_mpoly`), `sympy`, `mpmath`.

    python3 run.py                    # genus 0-3, compared with ASYZ Appendix C (about 35 s)
    python3 reduced_run.py gmax=5     # genus 2-5, reduced recursion and fast evaluation (about 4 min)
    python3 reduced_run.py gmax=6     # genus 2-6
    python3 export.py                 # writes GVTables_X18.m (format of data/two-parameter/)

Main modules: `model.py`, `lcs.py`, `dmod.py` (D-module, cached in `dmod_cache.pkl`), `ring.py`, `holo.py`,
`asyz_data.py`, `bcov.py` (genus 1 and the recursion), `conifold.py`, `regular.py`, `normalization.py`, `involution.py`,
`ambiguity.py`, `reduced.py`, `fasteval.py`. The older drivers `genus4*.py`, `genus5*.py`, `genus6.py` and the checks
`check_reduced.py`, `hkk_check.py`, `hkk_tables.py`, `checks.py`, `counting.py` are kept. The JSON files are the stored
results (genus 2-6) against which the drivers compare; the GV tables themselves are in `data/two-parameter/GVTables_X18.m`.

Checks run on this copy: `run.py` reproduces the 63 entries of ASYZ at each genus 0-3 with no mismatch;
`reduced_run.py gmax=5` fixes f^(2..5) uniquely (39, 135, 290, 503 unknowns), identical to the stored results, with all
invariants integral.

`genus_bound.py` checks the conjectured genus bound of the draft on `data/two-parameter/GVTables_X18.m`.

`NOTES.md` gives the method, the condition counts and timings in more detail.
