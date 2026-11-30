# X₃,₂,₂ pseudo-hybrid boundary: data

Data accompanying [the x322 pseudo-hybrid note](../../../notes/one-parameter/x322-pseudo-hybrid/),
a preliminary draft on the smooth complete intersection of degrees 3, 2 and 2 in
ℙ⁶. The model has H³ = 12, c₂·H = 60 and χ(X) = −144.
The [source and PDF](../../../notes/one-parameter/x322-pseudo-hybrid/),
[finite-check code](../../../code/one-parameter/x322-pseudo-hybrid/)
and the tables below form one release. The note states the mathematical results
and physical assumptions; passing a numerical check does not prove an assumption.

## Files and indexing

| File | Contents |
|---|---|
| [`../GVTables_X322.m`](../GVTables_X322.m) | Canonical Mathematica table: `GVTab[[g+1,d]] = n_d^g`, for genera 0–42 and degrees 1–50. The existing PT/DT tables and symbolic and numerical rank-one MSW expressions remain in this file. |
| [`gv_invariants.json`](gv_invariants.json) | The same 2150 exact integers, with `GV[g][d-1] = n_d^g`, model data and input provenance. |
| [`gv_invariants.csv`](gv_invariants.csv) | The same values as rows `genus,degree,gv_invariant`, in increasing genus and degree. |
| [`completed_modular_form.json`](completed_modular_form.json) | Exact coefficients of the candidate rank-one MSW modular expression in the code's twenty-element basis, its 21 polar coefficients, and archived Fourier-order-12 and Fourier-order-16 certificates. |
| [`replacement_fit.json`](replacement_fit.json) | The current determination from fifteen geometric conditions, two sheaf relations in degrees four and five, and three ordinary-wall relations, with the exact independent matrices. |
| [`worked_examples.json`](worked_examples.json) | Rational box-observable, coupling-matching and genus-eight examples from the specified effective-theory calculation. |
| [`release_provenance.json`](release_provenance.json) | Baseline repository commit and hashes identifying the preserved earlier GV window and Mathematica assignments. |
| [`SHA256SUMS`](SHA256SUMS) | SHA-256 checksums of the release data, documentation and the canonical Mathematica table. |

JSON integers and CSV integer strings require arbitrary-precision arithmetic;
many entries exceed the exact range of a floating-point number. Rational modular
coefficients are strings, for example `"-1/108"`. In a polar entry, `mu` is the
flux residue and `qhat` is the positive rational number in the power `q^(-qhat)`.
Charge conjugation identifies components μ and 12−μ, so seven components μ = 0,…,6
are displayed. In the Mathematica file,
`h1Tab[[mu+1,n+1]]` multiplies `q^(n-h1Delta[[mu+1]])`, for n = 0,…,29.
Its header defines the modular and theta-function conventions for `h1fun`.

## Inputs and status of the GV table

Genera zero and one are supplied seed data. Genera 2–42 contain 2050 integers
obtained from completed direct integration of the BCOV holomorphic anomaly
equations, under the mirror-symmetry identification, rational ambiguity ansatz
and boundary conditions specified in the note. At each genus these conditions
include the large-volume constant-map formula, the one-hypermultiplet conifold
gap, the adopted Castelnuovo cutoff, and the proposed principal part at infinity.
Lower-genus amplitudes feed the next genus in the recursion.

The infinity law is a physically motivated effective-theory proposal, supported
by geometric and finite-genus enumerative evidence. It has not been derived
microscopically or proved mathematically. Its parameter η = −1/108 is fixed from
the genus-five pole; the higher interactions are matched using lower-genus
regular amplitudes. Those matching data are inputs to subsequent predictions.

The archived run additionally imposed the following curve counts. Other genera
in the released range use the boundary system without an additional prescribed
finite-degree GV value.

| Genus | Additional input | Source |
|---|---|---|
| 13 | n₁₂¹³ = 21 | Extremal complete-intersection curve count; the note also discusses exchanging this condition with an infinity condition. |
| 37 | n₂₄³⁷ = 133 | Geometric hyperplane index and an ordinary wall relation. |
| 39 | n₂₅³⁹ = 0 | Proved degree-25 support bound, also an ordinary-wall consequence. |
| 40 | n₂₆⁴⁰ = 1794240 | Geometric MSW coefficient and an ordinary wall relation. |
| 41 | n₂₆⁴¹ = 0 | Proved degree-26 support bound, also an ordinary-wall consequence. |
| 42 | n₂₆⁴² = 0; n₂₇⁴² = 101632272 | The degree-26 zero is geometric; the degree-27 value is prescribed from the candidate modular MSW series. |

The note proves the geometric coefficient relations and the required
ordinary-wall and charge-specific support statements in its mathematical
appendices, under their stated geometric hypotheses. Through genus 41 the
construction uses the mirror/direct-integration and infinity-law assumptions.
Genus 42 also uses rank-one MSW modularity. Reproducing its prescribed
n₂₇⁴² value is therefore not an independent test of the modular expression.
The general rule that a vanishing GV invariant must remain zero at every higher
genus is not imposed.

The full conditional continuation tables at genera 43–45 are not included.
Individual higher-genus predictions retained in the archived modular JSON are
labelled as predictions, rather than as completed released amplitudes.

## Determination of the MSW modular expression

MSW invariants are the rank-one D4–D2–D0 indices. Assuming their stated modular
transformation law and polar behavior gives a twenty-dimensional space.
Fifteen geometric coefficient conditions, including nine zeros, leave five
parameters. The five numerical curve inputs that fix them are

| (degree, genus) | GV invariant | Use |
|---|---:|---|
| (4,1) | 265113 | Degree-4 sheaf relation, Ω₁,₄(1/3) = 3 n₄¹ = 795339. |
| (5,2) | 10080 | Degree-5 sheaf relation, Ω₁,₅(11/24) = 3 n₅² = 30240. |
| (23,33) | −57600 | Ordinary wall at (d,m) = (23,−32). |
| (24,35) | 92412 | Ordinary wall at (d,m) = (24,−34). |
| (25,37) | 2208960 | Ordinary wall at (d,m) = (25,−36). |

Here Ω₁,μ(q̂) denotes the coefficient of `q^(-qhat)` in component μ, and
(d,m) is the stable-pair curve degree and Euler characteristic. The line count
PT(1,1) = 720 also enters. The higher-genus tail values needed to convert the
last three GV counts to stable-pair counts follow from preparatory ordinary
walls; they are not extra inputs from later amplitudes.
The resulting twenty coefficient equations have an exact rank certificate
with determinant 20 modulo 101. Their solution agrees with the MSW expression
already present in `GVTables_X322.m`.

The `runs` in `completed_modular_form.json` preserve the original 18-wall
calculation, including its certificates and numerical solution. Their labels
describe that archived calculation. The updated `construction` metadata and
`replacement_fit.json` describe the current fifteen-plus-two-plus-three
determination; the old eighteen-wall hypotheses are not the current input set.
The worked localization examples check the chosen effective-theory model and
its matched interactions, rather than deriving the physical model itself.

## Provenance and checks

The 2150 GV integers agree in Mathematica, JSON and CSV. Every one of the 504
previously public entries (genera 0–20, degrees 1–24) is preserved. The 2050
higher-genus entries were also compared with the current completed computation
records. The existing `PTTab`, `DTTab`, `h1fun`, `h1Delta` and `h1Tab` assignments
are preserved byte for byte. The inherited PT/DT ranges are unchanged; their
headers refer to the earlier genus-20 release used to produce those tables.

`archival_provenance`, `source_hashes` and `source_sha256` record the original
data and calculation identifiers. The named private computation files are
historical references, not dependencies of the public checker.
`sealed_certificate_sha256` identifies the original archived modular JSON;
`modular_solution_sha256` identifies the accompanying metadata-refreshed file.
The numerical modular solutions, certificates and worked-example values were
not changed when the metadata was updated.

Run the finite checker as described in the
[code README](../../../code/one-parameter/x322-pseudo-hybrid/README.md).
It checks exact consistency, the modular coefficient matrices and examples;
it does not repeat the full high-genus BCOV computation or prove mirror symmetry,
the infinity boundary law or MSW modularity.

These data and their documentation are licensed under
[CC BY 4.0](../../../LICENSE), in accordance with the repository policy.
