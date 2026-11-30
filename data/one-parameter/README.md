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

The GV invariants were computed by direct integration of the holomorphic anomaly equations (see the header of each
file); the reduced recursion used for the high-genus runs is described in
[`reduced-recursion`](../../notes/one-parameter/reduced-recursion/).
