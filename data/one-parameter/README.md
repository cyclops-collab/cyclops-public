# Data: one-parameter models

Gopakumar–Vafa invariants of Calabi–Yau threefolds with one Kähler parameter ($h^{1,1}=1$), in Mathematica format,
one file per model: `GVTab[[g+1, d]]` is the GV invariant $\mathrm{GV}^{(g)}_d$ of genus $g$ and degree $d$. Load a table
with `Get["GVTables_X10.m"]`. The header of each file gives the model data ($H^3$, $c_2\cdot H$, $\chi$), the range in
genus and degree, the method and the range in which the table is complete.

All files also define the rank-one D4-D2-D0 (MSW) generating series: `h1fun` (symbolic, in $E_4$, $E_6$, $\eta$ and
Serre derivatives of theta series), `h1Delta` and `h1Tab` (first 30 coefficients per component); the header of that
block gives the conventions and the source. In addition:
- `GVTables_X5.m`, `GVTables_X8.m` and `GVTables_X10.m` define the rank-two series (`h2fun`, `h2Delta`, `h2RatTab`,
  `h2IntTab`);
- `GVTables_X10.m` defines the rank-three series (`h3Delta`, `h3RatTab`, `h3IntTab`, 50 rational and 50 integer
  coefficients per component) and its explicit depth-two mock modular form `h3fun[mu]`;
  `Series[q^h3Delta[[mu+1]] (h3fun[mu] /. h3Rules[60]), {q, 0, 49}]` reproduces `h3RatTab`.

In these files `DTh[l]` is a placeholder whose meaning depends on the block (see the block headers).

| File | Model | Draft |
|---|---|---|
| `GVTables_X5.m`, `GVTables_X6.m`, `GVTables_X8.m`, `GVTables_X10.m` | hypersurfaces in weighted projective space | [`h2-x5`](../../notes/one-parameter/h2-x5/) ($X_5$), [`h3-x10`](../../notes/one-parameter/h3-x10/) ($X_{10}$) |
| `GVTables_X33.m`, `GVTables_X42.m`, `GVTables_X43.m`, `GVTables_X44.m`, `GVTables_X62.m`, `GVTables_X64.m`, `GVTables_X66.m`, `GVTables_X2222.m`, `GVTables_X322.m` | complete intersections | [`x322-pseudo-hybrid`](../../notes/one-parameter/x322-pseudo-hybrid/) ($X_{3,2,2}$) |
| `GVTables_A51.m` | double cover of $B_5$ (AESZ 51) | [`aesz51-msw`](../../notes/one-parameter/aesz51-msw/) |

For $X_{3,2,2}$, `GVTables_X322.m` contains genera 0–42 and degrees 1–50. The accompanying
[JSON/CSV tables and finite certificates](x322-pseudo-hybrid/) state the boundary and modular inputs used in this extension;
the existing PT, DT and MSW definitions are retained.

## Highest genus of each table

The highest genus $g$ in each file (`Length[GVTab] - 1`) and the range of degrees. Above the Castelnuovo bound of a degree the
invariants vanish; the header of each file says up to which degree the table is complete, and which entries near the Castelnuovo bound
come from rank-one modularity rather than direct integration.

| File | Model | Highest genus | Degrees | Remark |
|---|---|---|---|---|
| `GVTables_X5.m` | quintic | 99 | 1–29 | genus ≤ 83 by exact direct integration, 84–99 near the Castelnuovo bound from rank-one modularity |
| `GVTables_X6.m` | sextic | 100 | 1–23 |  |
| `GVTables_X8.m` | octic | 112 | 1–60 |  |
| `GVTables_X10.m` | decantic | 105 | 1–60 | genus 96–105 conditional on the general-rank wall-crossing theorem of `h3-x10` |
| `GVTables_X33.m` | $X_{3,3}$ | 24 | 1–40 |  |
| `GVTables_X42.m` | $X_{4,2}$ | 76 | 1–31 |  |
| `GVTables_X43.m` | $X_{4,3}$ | 27 | 1–15 |  |
| `GVTables_X44.m` | $X_{4,4}$ | 23 | 1–36 |  |
| `GVTables_X62.m` | $X_{6,2}$ | 113 | 1–28 |  |
| `GVTables_X64.m` | $X_{6,4}$ | 21 | 1–8 |  |
| `GVTables_X66.m` | $X_{6,6}$ | 15 | 1–14 |  |
| `GVTables_X2222.m` | $X_{2,2,2,2}$ | 31 | 1–24 |  |
| `GVTables_X322.m` | $X_{3,2,2}$ | 42 | 1–50 | extension described in [`x322-pseudo-hybrid`](x322-pseudo-hybrid/) |
| `GVTables_A51.m` | AESZ 51 | 60 | 1–30 |  |

The GV invariants were computed by direct integration of the holomorphic anomaly equations (see the header of each
file); the reduced recursion used for the high-genus runs is described in
[`reduced-recursion`](../../notes/one-parameter/reduced-recursion/).
