# Data: two-parameter models

Gopakumar–Vafa invariants of Calabi–Yau threefolds with two Kähler parameters ($h^{1,1}=2$), in Mathematica format,
one file per model, loaded with `Get["GVTables_X18.m"]`. Each file defines:
- `model` (name), `chi`, `kappa` (`kappa[[i,j,k]]` $=J_iJ_jJ_k$), `c2J` ($c_2\cdot J_i$);
- `glsm`: for a GLSM/toric construction, an association with the U(1) charges of the homogeneous coordinates
  (`"CoordinateCharges"`), the degrees of the constraints (`"ConstraintDegrees"`) and the ambient space, in the basis
  dual to $(J_1,J_2)$;
- `GV[[g+1, d1+1, d2+1]]` $=\mathrm{GV}^{(g)}_{(d_1,d_2)}$, with $d_i$ the degree along $J_i$. The shift by one keeps the
  classes with $d_1=0$ or $d_2=0$. All genus blocks have the same size; entries outside the computed window are
  `Missing[]`. Genus one is in the GV convention (not the BCOV numbers $d_\beta$).

The header comment gives the basis $(J_1,J_2)$, the sources, the method, the window at each genus, and the checks.

| File | Model | Genera | Draft |
|---|---|---|---|
| `GVTables_X18.m` | $X_{18}(1,1,1,6,9)$, elliptic fibration over $\mathbb P^2$ | 0–6, $d_1,d_2\le7$ | [`x18-elliptic`](../../notes/two-parameter/x18-elliptic/) |

`GVTables_X18.m` also defines `GVTabD1`, the genus-one numbers in the BCOV/CFKM convention printed in the literature
(not GV invariants).
