#!/usr/bin/env python3
"""Reproduce the finite X322 checks using only this public repository.

Prepared with OpenAI Codex under Thorsten Schimannek's direction.
Licensed under MIT; see code/LICENSE. Requires Python 3 and SymPy.
This checks the released results; it does not rerun direct integration.
"""

import ast
import csv
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path
import re

import sympy as sp

from modular_rank import ModularBasis, primitive_integer_row

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DATA = ROOT / "data/one-parameter/x322-pseudo-hybrid"
MATHEMATICA = ROOT / "data/one-parameter/GVTables_X322.m"
NOTE = ROOT / "notes/one-parameter/x322-pseudo-hybrid"
GEO = [0, 1, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 18, 19]
ORDINARY = [2, 4, 5]


def read_json(name):
    return json.loads((DATA / name).read_text())


def assignment(source, name):
    match = re.search(r"(?m)^" + re.escape(name) + r"\s*=\s*(.*?);", source, re.S)
    if match is None:
        raise ValueError(f"Missing Mathematica assignment {name}")
    return match.group(1).strip()


def integer_table(source, name):
    block = assignment(source, name)
    return ast.literal_eval(block.replace("{", "[").replace("}", "]"))


def digest_json(value):
    return sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()


def determinant_mod_prime(rows, prime):
    matrix = [[int(value) % prime for value in row] for row in rows]
    determinant = 1
    for col in range(len(matrix)):
        pivot = next((i for i in range(col, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            matrix[pivot], matrix[col] = matrix[col], matrix[pivot]
            determinant = -determinant
        value = matrix[col][col]
        determinant = determinant * value % prime
        inverse = pow(value, -1, prime)
        for i in range(col + 1, len(matrix)):
            factor = matrix[i][col] * inverse % prime
            matrix[i] = [(x - factor * y) % prime
                         for x, y in zip(matrix[i], matrix[col])]
    return determinant % prime


def main():
    table = read_json("gv_invariants.json")
    gv = table["GV"]
    assert len(gv) == 43 and all(len(row) == 50 for row in gv)
    assert all(isinstance(value, int) for row in gv for value in row)
    with (DATA / "gv_invariants.csv").open(newline="") as source:
        csv_values = list(csv.DictReader(source))
    assert len(csv_values) == 2150
    assert {(int(row["genus"]), int(row["degree"])) for row in csv_values} == {
        (g, d) for g in range(43) for d in range(1, 51)}
    for row in csv_values:
        assert gv[int(row["genus"])][int(row["degree"]) - 1] == int(row["gv_invariant"])
    mathematica = MATHEMATICA.read_text()
    assert integer_table(mathematica, "GVTab") == gv

    provenance = read_json("release_provenance.json")
    legacy = [row[:24] for row in gv[:21]]
    assert digest_json(legacy) == provenance["legacy_gv_sha256"]
    for name, digest in provenance["preserved_mathematica_assignments"].items():
        assert sha256(assignment(mathematica, name).encode()).hexdigest() == digest

    inputs = {(4, 1): 265113, (5, 2): 10080, (23, 33): -57600,
              (24, 35): 92412, (25, 37): 2208960}
    for (d, g), value in inputs.items():
        assert gv[g][d - 1] == value
    n24g37 = 19 * 7
    n24g36 = -18 * (-864) - 72 * n24g37
    omega1top = sp.Rational(gv[33][22], -16)
    n25g38 = 19 * omega1top
    assert [n24g37, n24g36, n25g38] == [133, 5976, 68400]
    pt23 = gv[33][22]
    pt24 = gv[35][23] + 70 * n24g36 + comb(72, 2) * n24g37
    pt25 = gv[37][24] + 74 * n25g38
    assert [pt23, pt24, pt25] == [-57600, 850680, 7270560]
    omega = [sp.Rational(pt24, 17), omega1top, sp.Rational(pt25 + 90720, -18)]
    assert omega == [50040, 3600, -408960]

    solution_data = read_json("completed_modular_form.json")
    replacement = read_json("replacement_fit.json")
    assert len(solution_data["runs"]) == len(replacement["certificates"]) == 2
    if "modular_solution_sha256" in replacement:
        assert sha256((DATA / "completed_modular_form.json").read_bytes()).hexdigest() == replacement["modular_solution_sha256"]
    certificates = []
    for run, saved in zip(solution_data["runs"], replacement["certificates"]):
        basis = ModularBasis(run["series_order"])
        solution = sp.Matrix([sp.Rational(x) for x in run["physical_basis_coefficients"]])
        old_certificate = run["nonzero_determinant_certificate"]
        historical_rows = []
        for label, rhs in zip(run["labels"], run["right_hand_side"], strict=True):
            row = [sp.Rational(0)] * solution.rows
            terms = re.findall(r"(?:(\d+)\*)?Omega\((\d+),(-?\d+(?:/\d+)?)\)", label)
            assert terms, label
            for scale, mu, qhat in terms:
                exponent24 = -24 * sp.Rational(qhat)
                assert exponent24.q == 1
                term = basis.row(int(mu), int(exponent24))
                row = [x + int(scale or 1) * y for x, y in zip(row, term)]
            assert (sp.Matrix([row]) * solution)[0] == sp.Rational(rhs), label
            primitive = primitive_integer_row(row)
            saved_row = old_certificate["primitive_integer_rows"][len(historical_rows)]
            # The archived convention permits either sign of a primitive row.
            if primitive != saved_row:
                primitive = [-value for value in primitive]
            assert primitive == saved_row, label
            historical_rows.append(primitive)
        assert historical_rows == old_certificate["primitive_integer_rows"]
        assert determinant_mod_prime(historical_rows, old_certificate["prime"]) == old_certificate["determinant_mod_prime"]
        for polar in run["polar_coefficients"]:
            exponent24 = -24 * sp.Rational(polar["qhat"])
            assert exponent24.q == 1
            assert (sp.Matrix([basis.row(polar["mu"], int(exponent24))]) * solution)[0] == sp.Rational(polar["value"])
        q5 = basis.row(5, -11)
        q4 = basis.row(4, -8)
        assert (sp.Matrix([q5]) * solution)[0] == 3 * gv[2][4] == 30240
        assert (sp.Matrix([q4]) * solution)[0] == 3 * gv[1][3] == 795339
        rows = [historical_rows[i] for i in GEO + ORDINARY]
        rows += [primitive_integer_row(q5), primitive_integer_row(q4)]
        assert rows == saved["primitive_integer_rows"]
        assert determinant_mod_prime(rows, 101) == 20 == saved["determinant_mod_prime"]
        assert sp.Matrix(rows).rank() == 20
        assert all(sp.Matrix(rows[:i] + rows[i + 1:]).rank() == 19 for i in range(15, 20))
        certificates.append({"Fourier_order": run["series_order"], "rank": 20,
                             "determinant_mod_101": 20})

    # Check every previously published MSW coefficient, not just its polar part.
    msw = integer_table(mathematica, "h1Tab")
    delta = [Fraction(x.strip()) for x in assignment(mathematica, "h1Delta").strip("{}").split(",")]
    assert len(msw) == len(delta) == 7 and all(len(row) == 30 for row in msw)
    basis = ModularBasis(30)
    solution = sp.Matrix([sp.Rational(x) for x in solution_data["runs"][0]["physical_basis_coefficients"]])
    for mu, row in enumerate(msw):
        for n, value in enumerate(row):
            exponent24 = 24 * (n - delta[mu])
            assert exponent24.denominator == 1
            assert (sp.Matrix([basis.row(mu, int(exponent24))]) * solution)[0] == value

    extract = (NOTE / "research/computation/gv_examples.tex").read_text()
    printed = 0
    for g, d, raw in re.findall(r"(?m)^\s*(\d+)\s*&\s*(\d+)\s*&\s*\$(-?\d+)", extract):
        assert gv[int(g)][int(d) - 1] == int(raw), (g, d, raw)
        printed += 1
    assert printed == 21
    example = read_json("worked_examples.json")["genus_eight"]
    correction = sum(map(Fraction, example["compact_correction_per_coupling"]))
    assert correction == Fraction(example["compact_total_correction"])
    assert Fraction(example["bare_compact_coefficient"]) + correction == Fraction(example["compact_final_coefficient"])

    integrity = 0
    for line in (DATA / "SHA256SUMS").read_text().splitlines():
        digest, relative = line.split("  ", 1)
        assert sha256((DATA / relative).read_bytes()).hexdigest() == digest, relative
        integrity += 1
    assert integrity >= 7
    report = {"GV_entries": 2150, "all_three_data_formats_agree": True,
              "legacy_GV_entries_preserved": 504,
              "existing_MSW_coefficients_checked": 210,
              "printed_GV_entries_checked": printed,
              "modular_certificates": certificates,
              "worked_genus_eight_sum": "passed",
              "manifest_entries_checked": integrity}
    print(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    main()
