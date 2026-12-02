# X322 pseudo-hybrid boundary

Preliminary draft: **Light branes, effective interactions and topological strings at the pseudo-hybrid boundary of X_{3,2,2}**.
Author: Thorsten Schimannek, Utrecht University.

- LaTeX entry point: [`x322.tex`](x322.tex)
- Compiled manuscript: [`x322.pdf`](x322.pdf)
- Zenodo record: [doi:10.5281/zenodo.24757106](https://doi.org/10.5281/zenodo.24757106)
- [Data and finite certificates](../../../data/one-parameter/x322-pseudo-hybrid/)
- [Mathematica GV, PT, DT and MSW tables](../../../data/one-parameter/GVTables_X322.m)
- [Verification scripts](../../../code/one-parameter/x322-pseudo-hybrid/)

The source package contains exactly the sections, appendices, figures and short GV extract used by the master document. All LaTeX inputs are local to this folder. `cyclops.bib` contains the cited entries from the collaboration bibliography, including citations referenced inside those entries, with the X322 paths adapted to this public repository. The accompanying `utphys.bst` is the bibliography style; `cyclops_mark.png` supplies the collaboration header.

## Build

With a standard TeX Live installation and `latexmk`, run:

```sh
make
```

Alternatively:

```sh
pdflatex -interaction=nonstopmode -halt-on-error x322.tex
bibtex x322
pdflatex -interaction=nonstopmode -halt-on-error x322.tex
pdflatex -interaction=nonstopmode -halt-on-error x322.tex
```

## Results and assumptions

The released GV window is genera 0 through 42 and degrees 1 through 50. Genera zero and one supply the large-volume seeds. The higher-genus calculation uses mirror symmetry and the direct-integration ansatz, the stated large-volume and conifold conditions, curve-support and geometric wall-crossing inputs, and the proposed infinity boundary law. The final genus-42 input also uses the candidate modular MSW series. The manuscript distinguishes supplied data from withheld comparisons and states the physical assumptions of the boundary model.

The data and scripts reproduce the printed GV extract, the modular rank and determinant certificates, triangular wall conversions, and the worked genus-eight sum. They do not rerun the full direct-integration calculation. Conditional genus-43–45 research outputs are outside this release.

AI assistance and checks are described in the manuscript's provenance paragraph. Notes and data are licensed under CC BY 4.0; see the [repository licence](../../../LICENSE).
