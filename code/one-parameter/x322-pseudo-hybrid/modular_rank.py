#!/usr/bin/env python3
"""Exact coefficient/rank analysis for the primitive X322 D4 series.

Constructs the Ansatz (5.5) of arXiv:2301.08066v2 with kappa=12,
c2.H=60 and ell=0,...,6.  Its 30 raw vectors have ten forbidden
coefficients below q^-3.  Removing these gives the physical 20-dimensional
space, with 21 polar slots and one relation.

Slots are pairs (mu, exponent24): the coefficient of q^(exponent24/24)
in h_mu, mu=0,...,6.  This label is the charge convention of (2.55),
not an unshifted theta-component label.

Convention caveat: the literal +kappa/2 shift printed in (5.2) for the
even lattice is inconsistent with (2.59) and the eta identity (5.4).
The theta functions used here have the half-integer shift +1/2, giving
theta_0=2*q^(3/2)+... for kappa=12 and the correct T phases.  Equivalently
this is a relabelling mu -> mu+6 of the literal even-lattice formula.
This choice is checked against the charge quantization in (2.55).

Only tiny rational series and matrices are used; no GV or production
polynomial is read or modified.  The rank depends only on slots, not
on their values.  Values, when provided, also permit a consistency check.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import comb, gcd, lcm
from pathlib import Path

import sympy as sp

SOURCE = "https://arxiv.org/html/2301.08066v2#S5.SS1"


def mul(a, b, n):
    c = [Q(0)] * (n + 1)
    for i, ai in enumerate(a[:n+1]):
        if ai:
            for j, bj in enumerate(b[:n+1-i]):
                if bj:
                    c[i+j] += ai*bj
    return c


def power(a, k, n):
    out = [Q(1)] + [Q(0)] * n
    while k:
        if k & 1:
            out = mul(out, a, n)
        k //= 2
        if k:
            a = mul(a, a, n)
    return out


def eisenstein(weight, n):
    scale = {2: -24, 4: 240, 6: -504}[weight]
    return [Q(1)] + [Q(scale*sum(d**(weight-1) for d in range(1, j+1)
                                              if j % d == 0))
                     for j in range(1, n+1)]


def eta_inverse(n):
    out = [Q(1)] + [Q(0)]*n
    for d in range(1, n+1):
        term = [Q(0)]*(n+1)
        for k in range(n//d+1):
            term[k*d] = Q(comb(107+k, k))
        out = mul(out, term, n)
    return out


def primitive_integer_row(row):
    vals = [Q(x) for x in row]
    den = lcm(*(x.denominator for x in vals))
    ints = [int(x*den) for x in vals]
    common = gcd(*ints)
    if common:
        ints = [x//common for x in ints]
    first = next((x for x in ints if x), 0)
    return [-x for x in ints] if first < 0 else ints


class ModularBasis:
    """Exact basis with coefficient slots available through q^order."""

    def __init__(self, order=5):
        self.order = int(order)
        # The raw eta factor is q^(-108/24); n=order+5 gives a margin.
        self.n = self.order+5
        n = self.n
        e2, e4, e6 = (eisenstein(w, n) for w in (2, 4, 6))
        etainv = eta_inverse(n)
        self.labels = []
        scalars = []
        for ell in range(7):
            w = 52-2*ell
            eps = int((w//2-1) % 2 == 0)
            kmax = w//12-int((w-2) % 12 == 0)
            for k in range(kmax+1):
                a, b = w//4-eps-3*k, 2*k+eps
                assert 4*a+6*b == w and a >= 0 and b >= 0
                self.labels.append((ell, k, a, b))
                scalars.append(mul(etainv, mul(power(e4, a, n),
                                                power(e6, b, n), n), n))
        assert len(self.labels) == 30
        self.raw = {}
        for mu in range(7):
            r = 6-mu
            self.raw[mu] = []
            th = [Q(0)]*(n+1)
            for m in range(-n-2, n+3):
                difference = (12*m+r)**2-r*r
                assert difference % 24 == 0
                j = difference//24
                if 0 <= j <= n:
                    th[j] += (-1)**mu
            derivatives = [th]
            for ell in range(6):
                weight = Q(1, 2)+2*ell
                previous = derivatives[-1]
                corr = mul(e2, previous, n)
                derivatives.append([(Q(j)+Q(r*r, 24))*previous[j]
                                    - weight*Q(1, 12)*corr[j]
                                    for j in range(n+1)])
            shift = r*r-108
            # This phase is exactly the one required by (2.55)/(2.59).
            phase = -Q(3)+Q(mu*mu, 24)+Q(mu, 2)
            assert (Q(shift, 24)-phase).denominator == 1
            self.raw[mu] = [mul(scalars[i], derivatives[ell], n)
                            for i, (ell, k, a, b) in enumerate(self.labels)]
        self.forbidden_slots = [(mu, (6-mu)**2-108+24*j)
                                for mu in range(7) for j in range(n+1)
                                if (6-mu)**2-108+24*j < -72]
        self.polar_slots = [(mu, (6-mu)**2-108+24*j)
                            for mu in range(7) for j in range(n+1)
                            if -72 <= (6-mu)**2-108+24*j < 0]
        assert len(self.forbidden_slots) == 10
        assert len(self.polar_slots) == 21
        forbidden = sp.Matrix([primitive_integer_row(self.raw_row(*slot))
                               for slot in self.forbidden_slots])
        null = forbidden.nullspace()
        self.kernel = sp.Matrix.hstack(*[sp.Matrix(primitive_integer_row(v))
                                        for v in null])
        self.forbidden_rank = forbidden.rank()
        assert self.kernel.shape == (30, 20)
        assert forbidden*self.kernel == sp.zeros(10, 20)
        polars = sp.Matrix([self.row(*slot) for slot in self.polar_slots])
        self.polar_rank = polars.rank()
        assert self.polar_rank == 20
        relations = polars.T.nullspace()
        assert len(relations) == 1
        self.polar_relation = primitive_integer_row(relations[0])

    def raw_row(self, mu, exponent24):
        mu = min(mu % 12, (-mu) % 12)
        shift = (6-mu)**2-108
        j, residue = divmod(int(exponent24)-shift, 24)
        if residue or j < 0:
            return [Q(0)]*30
        if j > self.n:
            raise ValueError(f"slot {(mu, exponent24)} exceeds series precision")
        return [x[j] for x in self.raw[mu]]

    @lru_cache(maxsize=None)
    def row(self, mu, exponent24):
        return tuple((sp.Matrix([self.raw_row(mu, exponent24)])*self.kernel).tolist()[0])

    def constraint_rank(self, slots):
        rows = [self.row(int(mu), int(e24)) for mu, e24 in slots]
        return sp.Matrix(rows).rank() if rows else 0

    def assess(self, slots, values=None):
        slots = [(int(mu), int(e)) for mu, e in slots]
        rank = self.constraint_rank(slots)
        out = {"slots": [list(s) for s in slots], "rank": rank,
               "dimension": 20, "remaining_dimension": 20-rank,
               "uniquely_determined": rank == 20}
        if values is not None:
            matrix = sp.Matrix([self.row(*slot) for slot in slots])
            augmented = matrix.row_join(sp.Matrix([sp.Rational(v) for v in values]))
            out["consistent"] = augmented.rank() == rank
        return out

    def report(self):
        return {"source": SOURCE, "kappa": 12, "c2H": 60,
                "theta_label": "physical mu; k in Z+mu/12+1/2",
                "theta_caveat": "The literal +kappa/2 in (5.2) conflicts with (2.59) and (5.4); use the half-integer shift, or relabel by mu+6.",
                "largest_q_exponent": self.order,
                "raw_basis_count": len(self.labels),
                "forbidden_slots": [list(s) for s in self.forbidden_slots],
                "forbidden_rank": self.forbidden_rank,
                "dimension": self.kernel.cols,
                "polar_slots": [list(s) for s in self.polar_slots],
                "polar_rank": self.polar_rank,
                "polar_relation_coefficients": self.polar_relation,
                "polar_relation_definition": "sum_i c_i [q^(e24_i/24)]h_(mu_i)=0, in polar_slots order"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=5)
    parser.add_argument("--slots", type=Path,
                        help="JSON list [[mu,24*q_exponent],...] or dict with slots and optional values")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    basis = ModularBasis(args.order)
    report = basis.report()
    if args.slots:
        data = json.loads(args.slots.read_text())
        if isinstance(data, list):
            report["constraints"] = basis.assess(data)
        else:
            report["constraints"] = basis.assess(data["slots"], data.get("values"))
    text = json.dumps(report, indent=2)+"\n"
    if args.output:
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
