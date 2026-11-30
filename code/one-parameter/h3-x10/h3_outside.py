"""X10: GenRank's Theorem 1 (r = 3) applied OUTSIDE its proven range, to relations PT(Q,m) (Q <= 21, genus 1-m <= 105) that
violate hypotheses (A)-(C) and contain, besides known invariants, only coefficients of h_3.  These coefficients are taken from the
mock modular h_3 of h3mock.py (results/h3mock.json) as functions of t = Omega_3(3/8), and each relation is solved for t.
Note h3-x10, Section sec:t, paragraph "Sharpness" (34 relations, seven give t = 248116927923 exactly).
Usage: python3 h3_outside.py     (needs results/genrank.json and results/h3mock.json; GV table of genus <= 105)
-> results/h3_outside.json
"""
import os, sys, json
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); os.chdir(HERE)
sys.argv = [sys.argv[0], "X10"]
import genrank as G
import sympy as sp

vals = {k: Fr(v) for k, v in json.load(open(os.path.join(G.OUT, "genrank.json")))["values"].items()}
for Q in range(G.src.DLO, 22): G.complete_degree(Q, vals, [])
t = sp.Symbol("t")
om3 = {f"Om3[qh={q0},mu={mu}]": sp.sympify(v)
       for mu, rows in json.load(open(os.path.join(G.OUT, "h3mock.json")))["h3"].items() for q0, v in rows}
T0 = 248116927923
out, hits = [], 0
for Q in range(10, 22):
    for m in range(max(-G.src.castelnuovo(Q), -104), -10):
        try: pt = G.PT(Q, m)
        except Exception: continue
        ok, _, why = G.conditions(Q, m, 3)
        if ok: continue
        try: rhs = G.theorem_rhs(Q, m, 3)[0].subs(vals)
        except G.NA: continue
        unk = rhs.unknowns()
        if not unk or not all(u in om3 for u in unk): continue
        c0 = rhs.get("", Fr(0))
        eq = sp.expand(sp.Rational(c0.numerator, c0.denominator) - pt
                       + sum(sp.Rational(rhs[u].numerator, rhs[u].denominator) * om3[u] for u in unk))
        sol = sp.solve(eq, t)[0] if eq.coeff(t) != 0 else None
        res = eq.subs(t, T0)
        hits += res == 0
        line = (f"PT({Q},{m}) genus {1 - m} alpha={float(Fr(-3 * m, 2 * Q)):.3f} violates {why}: {sorted(unk)}  t = {sol}"
                f"  residual at t0 = {res}")
        print(line); out.append(line)
print(f"{len(out)} relations, {hits} give t = {T0} exactly")
json.dump({"t0": T0, "relations": out, "hits": hits}, open(os.path.join(G.OUT, "h3_outside.json"), "w"), indent=1)
