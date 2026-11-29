"""
Independent consistency checks (run after the ambiguities are fixed by run.py's conditions):
  1. Yukawa couplings hat C_ijk of asyz_data (= D-module result) against the LCS periods (8x8 coefficients);
  2. holomorphic functions h of the polynomial ring against the holomorphic limits at LCS (ASYZ (4.2)-(4.5));
  3. gap and regularity of the final F^(2), F^(3) at points NOT used to fix f^(g):
       D1 at zbar1 = 2, -1;  D2 at zbar1 = 2, -1;  D(-1,0) at zbar2 = -2;  D(1,-3) at v0 = 3;
  4. vanishing GV invariants not imposed: n^(g)_(d,0) = 0 (g >= 2), n^(g)_(d,1) = 0 for d < g.
"""
import sys, time
from flint import fmpq
import sympy as sp
from series2 import Ser2, compose2
from bcov import X18, gap_coeff
from conifold import ConifoldPoint
from regular import RegularPoint
from ring import RP
import model
import run


def check_yukawa(X):
    L = X.lcs
    N = L.N1
    I = L.genus0_inst()
    th = lambda f, i: f.theta_a() if i == 0 else f.theta_b()
    C = {}
    for a in range(2):
        for b in range(2):
            for c in range(2):
                C[(a, b, c)] = compose2(th(th(I[a], b), c) + model.kappa(a, b, c), L.q_of_z[0], L.q_of_z[1])
    J = L.jacobian()
    w02 = L.w0 * L.w0
    bad = 0
    for (i, j, k), rf in X.data["C"].items():
        acc = Ser2.zero(N, N)
        for a in range(2):
            for b in range(2):
                for c in range(2):
                    acc = acc + C[(a, b, c)] * J[a][i] * J[b][j] * J[c][k]
        acc = acc * w02
        e = X.ev(rf)
        bad += sum(1 for p in range(N) for q in range(N) if acc.coef(p, q) != e.coef(p, q))
    return bad


def check_h(X):
    F = X.frame
    ev = X.ev
    d = X.data
    bad = []
    h2 = F.h2_ser()
    for (i, j, k), v in h2.items():
        e = ev(d["h2"][i][(j, k)])
        if any(v.coef(p, q) != e.coef(p, q) for p in range(v.na) for q in range(v.nb)):
            bad.append(("h2", i, j, k))
    for i in range(2):
        for j in range(2):
            e = ev(d["hK"][i][j])
            v = F.hK_ser[i][j]
            if any(v.coef(p, q) != e.coef(p, q) for p in range(v.na) for q in range(v.nb)):
                bad.append(("hK", i, j))
    h1 = F.h1_ser(F.hK_ser)
    for (i, j), v in h1.items():
        e = ev(d["h1"][i][j])
        if any(v.coef(p, q) != e.coef(p, q) for p in range(v.na) for q in range(v.nb)):
            bad.append(("h1", i, j))
    h0 = F.h0_ser(F.hK_ser)
    for i in range(2):
        e = ev(d["h0"][i])
        if any(h0[i].coef(p, q) != e.coef(p, q) for p in range(h0[i].na) for q in range(h0[i].nb)):
            bad.append(("h0", i))
    res = [r.is_zero() for r in F.res_s.values()]
    return bad, all(res)


def main():
    X, S, res = run.main()
    print("\n---------------- independent checks")
    print("1. Yukawa couplings vs periods: %d mismatching coefficients" % check_yukawa(X))
    bad, ok = check_h(X)
    print("2. h-functions vs holomorphic limits at LCS: mismatches %s; s-consistency %s" % (bad, ok))
    print("3. boundary behaviour at points not used in the solve:")
    for div, x0 in (("D1", "2"), ("D1", "-1"), ("D2", "2"), ("D2", "-1")):
        cp = ConifoldPoint(div, x0, 14, 14, X.data)
        nus = []
        line = []
        for g in (2, 3):
            F = cp.ring_value(X.P[g] + RP.const(X.f[g]))
            T = cp.polar_tau(F * cp.X0 ** (2 * g - 2))
            sub = all(T.coef(l, -k) == 0 for k in range(1, 2 * g - 2) for l in range(T.na))
            lead = [T.coef(l, -(2 * g - 2)) for l in range(T.na)]
            const_lead = all(x == 0 for x in lead[1:])
            nu = lead[0] / gap_coeff(g)
            nus.append(nu)
            line.append("g=%d: subleading poles vanish (a^<%d): %s, leading coefficient constant: %s, c_g^-1 x lead = %s"
                        % (g, T.na, sub, const_lead, nu))
        print("   %s at zbar1=%s: %s; nu(g=3) = nu(g=2)^2: %s" % (div, x0, "; ".join(line), nus[1] == nus[0] ** 2))
    for kind, p0, NA, NB, safe in (("Rinf", -2, 14, 14, 4), ("R13", 3, 12, 44, 6)):
        rp = RegularPoint(kind, p0, NA, NB, X.data, safe=safe)
        out = []
        for g in (2, 3):
            F = rp.ring_value(X.P[g]) + rp.ev(X.f[g])
            out.append("g=%d lowest power %d (allowed >= %d)" % (g, F.strip().v, rp.nmin(g)))
        print("   %s at %s: %s" % (kind, p0, "; ".join(out)))
    print("4. vanishing GV invariants (not imposed):")
    for g in (2, 3):
        ng = X.gv[g]
        fib = all(ng[(d, 0)] == 0 for d in range(1, 8))
        b1 = all(ng[(d, 1)] == 0 for d in range(0, g))
        print("   genus %d: n_(d,0) = 0 for d=1..7: %s;  n_(d,1) = 0 for d < %d: %s;  first nonzero n_(d,1): d=%d (%s)"
              % (g, fib, g, b1, g, ng[(g, 1)]))


if __name__ == "__main__":
    main()
