# aesz51-msw

Code for the preliminary draft *Abelian D4-D2-D0 indices on the double cover of $B_5$*
([`notes/one-parameter/aesz51-msw/`](../../../notes/one-parameter/aesz51-msw/)).

The GV invariants of this model (AESZ 51, operator 4.2.7 of the Calabi–Yau operator database) to genus 60 were computed
with the direct-integration code in [`code/one-parameter/reduced-recursion/`](../reduced-recursion/), model `A51`:

    python3 run_reduced.py A51 hk <gmax> <Dmax> out.json tables.m

The resulting table, with the rank-one MSW generating series (`h1fun`, `h1Tab`), is
[`data/one-parameter/GVTables_A51.m`](../../../data/one-parameter/GVTables_A51.m).

Licensed under MIT (see [`../../LICENSE`](../../LICENSE)).
