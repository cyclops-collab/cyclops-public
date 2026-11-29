"""
Numerical analytic continuation of the integral periods from the MUM point x=0 to the conifold
points and to the point at infinity (orbifold / C-point), for a model of models.py.

Integral basis at the MUM point (Gamma-class / prepotential conventions), in terms of the Frobenius
basis  varpi_k = (1/k!) d^k/d eps^k [ x^eps sum_n a_n(eps) x^n ]_{eps=0}:
   Pi_D0 = varpi_0
   Pi_D2 = varpi_1 / (2 pi i)
   Pi_D4 = -kappa varpi_2/(2 pi i)^2 - sigma varpi_1/(2 pi i) + (c2H/24) varpi_0          (sigma = kappa/2 mod 1)
   Pi_D6 =  kappa varpi_3/(2 pi i)^3 + (c2H/24) varpi_1/(2 pi i) + s zeta(3) chi/(2 pi i)^3 varpi_0   (s = +-1, tested)
At a conifold c the local Frobenius basis is (w_0, w_van, w_log, w_2) with w_van = (x-c) + ..., the coefficient of
log(x-c) in w_log; Picard-Lefschetz implies that the integral vanishing period is Pi_c = A * w_van exactly.
At the point at infinity (exponents a1 < a2 = a2 < 1-a1) the basis is (w_{a1}, w_{a2}, w_log, w_{1-a1}) and the
vanishing period (image of M^N - 1) is Pi_v = A_v z^{a2} w_hat(z).
The monodromy matrices in the integral basis are computed as well; the content (gcd) of T-1 at a conifold is
the number of massless hypermultiplets.

usage: python3 continuation.py <model> [dps]
"""
import sys, os, json
from fractions import Fraction
from mpmath import mp, mpf, mpc, pi, zeta, log, exp, matrix, lu_solve, nstr, fabs, binomial, factorial, pslq
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from models import MODELS
from picardfuchs import local_operator, frobenius_solve, STIRLING
from kseries import FQ, Field
from flint import fmpq

mp.dps = int(sys.argv[2]) if len(sys.argv) > 2 else 50
EXTRA_DPS = 800   # extra working precision for number-field series at conjugate roots
TWOPII = 2 * pi * mpc(0, 1)


def q2mp(v):
    v = fmpq(v)
    return mpf(int(v.p)) / mpf(int(v.q))


# ------------------------------------------------------------------ MUM Frobenius basis (eps-polynomials)
def eps_mul(a, b):
    return [sum(a[i] * b[j - i] for i in range(j + 1)) for j in range(4)]


def eps_pow(c, k):
    return [binomial(k, j) * mpf(c) ** (k - j) if j <= k else mpf(0) for j in range(4)]


def eps_inv_pow4(n):
    n = mpf(n)
    return [n ** -4, -4 * n ** -5, 10 * n ** -6, -20 * n ** -7]


def mum_coefficients(PF_C, N):
    deg = max(len(c) for c in PF_C)
    for k in range(4):
        assert PF_C[k][0] == 0
    c40 = q2mp(PF_C[4][0])
    a = [[mpf(1), mpf(0), mpf(0), mpf(0)]]
    for n in range(1, N + 1):
        tot = [mpf(0)] * 4
        for i in range(1, min(n, deg - 1) + 1):
            for k in range(5):
                c = PF_C[k][i] if i < len(PF_C[k]) else 0
                if c == 0:
                    continue
                term = eps_mul(eps_pow(n - i, k), a[n - i])
                tot = [tot[j] + q2mp(c) * term[j] for j in range(4)]
        an = eps_mul(tot, eps_inv_pow4(n))
        a.append([-v / c40 for v in an])
    return a


class LogSeries:
    """sum_m L^m g_m(x) with L = log x and g_m Laurent polynomials (dict power -> coefficient)."""

    def __init__(self, g):
        self.g = g   # dict m -> dict p -> coef

    def deriv(self):
        new = {}
        for m, ser in self.g.items():
            d = new.setdefault(m, {})
            for p, c in ser.items():
                if p != 0:
                    d[p - 1] = d.get(p - 1, 0) + p * c
            if m >= 1:
                d2 = new.setdefault(m - 1, {})
                for p, c in ser.items():
                    d2[p - 1] = d2.get(p - 1, 0) + m * c
        return LogSeries(new)

    def __call__(self, x):
        L = log(x)
        tot = mpc(0)
        for m, ser in self.g.items():
            s = mpc(0)
            for p, c in ser.items():
                s += c * x ** p
            tot += s * L ** m
        return tot


def mum_basis(PF_C, N, czero=1):
    """Frobenius basis built with log(czero x): varpi'_k = sum_j (log czero)^(k-j)/(k-j)! varpi_j."""
    a = mum_coefficients(PF_C, N)
    basis = []
    for k in range(4):
        g = {}
        for m in range(k + 1):        # L^m / m! * T_{k-m}
            j = k - m
            g[m] = {n: a[n][j] / factorial(m) for n in range(N + 1) if a[n][j] != 0}
        basis.append(LogSeries(g))
    if fmpq(czero) != 1:
        l = log(q2mp(czero))
        shifted = []
        for k in range(4):
            g = {}
            for j in range(k + 1):
                coef = l ** (k - j) / factorial(k - j)
                for m, ser in basis[j].g.items():
                    d = g.setdefault(m, {})
                    for p, c in ser.items():
                        d[p] = d.get(p, 0) + coef * c
            shifted.append(LogSeries(g))
        basis = shifted
    return basis


def jet(ls, x):
    out = []
    cur = ls
    for d in range(4):
        out.append(cur(x))
        cur = cur.deriv()
    return out


# ------------------------------------------------------------------ Taylor transport at ordinary points
def deriv_form(PF_C):
    """p_j(x) coefficient lists (in powers of x) of sum_j p_j(x) d^j/dx^j."""
    deg = max(len(c) for c in PF_C)
    P = []
    for j in range(5):
        q = [mpf(0)] * (deg + j)
        for k in range(5):
            if STIRLING[k][j]:
                for i, c in enumerate(PF_C[k]):
                    if c:
                        q[i + j] += STIRLING[k][j] * q2mp(c)
        P.append(q)
    return P


def poly_shift_mp(coeffs, c):
    deg = len(coeffs) - 1
    cur = [coeffs[deg]]
    for i in range(deg - 1, -1, -1):
        new = [mpc(0)] * (len(cur) + 1)
        for j, a in enumerate(cur):
            new[j] += a * c
            new[j + 1] += a
        new[0] += coeffs[i]
        cur = new
    return cur


def ff(n, j):
    r = 1
    for i in range(j):
        r *= (n - i)
    return r


def taylor_coeffs(PJ, xa, jt, N):
    q = [poly_shift_mp(p, xa) for p in PJ]
    a = [jt[n] / factorial(n) for n in range(4)]
    lead = q[4][0]
    assert fabs(lead) > 0
    for m in range(0, N - 3):
        tot = mpc(0)
        for j in range(5):
            for i, qc in enumerate(q[j]):
                if qc == 0:
                    continue
                idx = m - i + j
                if idx < 0 or idx > m + 3:
                    continue
                tot += qc * a[idx] * ff(idx, j)
        a.append(-tot / (lead * ff(m + 4, 4)))
    return a


def eval_taylor(a, s, d=0):
    return sum(a[n] * ff(n, d) * s ** (n - d) for n in range(d, len(a)))


def transport(PJ, sing, x, jets, x_end, N=260, frac=0.4):
    while True:
        rem = x_end - x
        if fabs(rem) == 0:
            return x, jets
        dist = min(fabs(x - s) for s in sing)
        step = min(fabs(rem), frac * dist)
        xn = x + rem / fabs(rem) * step
        jets = [[eval_taylor(taylor_coeffs(PJ, x, jt, N), xn - x, d) for d in range(4)] for jt in jets]
        x = xn


def values_near(PJ, x, jets, points, N=260):
    """values of the solutions (given by jets at x) at nearby points."""
    co = [taylor_coeffs(PJ, x, jt, N) for jt in jets]
    return [[eval_taylor(c, p - x) for p in points] for c in co]


# ------------------------------------------------------------------ local bases
def ser_eval(coeffs, s, offset=0):
    tot = mpc(0)
    sp = s ** offset if offset != 0 else 1
    for n, c in enumerate(coeffs):
        if c != 0:
            tot += q2mp(c) * s ** n
    return tot * sp


def conifold_field(data, ci):
    fidx, minpoly = data.conifolds[ci]
    pk = fmpq(minpoly[-1])
    rel = [-fmpq(v) / pk for v in minpoly[:-1]]
    if len(rel) == 1:
        return FQ, rel[0], None
    return Field(rel), None, rel


def conifold_basis(data, ci, N, alpha0):
    """local Frobenius basis at the root alpha0 (numerical) of the minimal polynomial of conifold factor ci."""
    F, c, rel = conifold_field(data, ci)
    if rel is None:
        tomp = q2mp
    else:
        c = F.alpha()

        def tomp(v):
            comps = F.comps_of(v)
            # the components in the power basis of the generic root cancel massively at the far conjugate roots:
            # evaluate at very high working precision (alpha0 must have been computed at that precision)
            with mp.workdps(mp.dps + EXTRA_DPS):
                val = sum(q2mp(comps[i]) * alpha0 ** i for i in range(len(comps)))
            return +val
    P = local_operator(data.PF_C, c, F)
    _, b0, _ = frobenius_solve(P, F, N, False, {("b", 0): 1, ("b", 1): 0, ("b", 2): 0})
    _, b2, _ = frobenius_solve(P, F, N, False, {("b", 0): 0, ("b", 1): 0, ("b", 2): 1})
    a1, b1, _ = frobenius_solve(P, F, N, True, {("a", 0): 0, ("a", 1): 1})
    cc = alpha0

    def ev(coeffs, s):
        tot = mpc(0)
        for n, co in enumerate(coeffs):
            v = tomp(co)
            if v != 0:
                tot += v * s ** n
        return tot

    def f0(x): return ev(b0, x - cc)
    def fvan(x): return ev(a1, x - cc)
    def flog(x): return ev(a1, x - cc) * log(x - cc) + ev(b1, x - cc)
    def f2(x): return ev(b2, x - cc)
    return [f0, fvan, flog, f2]      # vanishing index 1, log index 2


def infinity_basis(data, N):
    a1 = fmpq(data.orbifold["a1"]); a2 = fmpq(data.orbifold["a2"]); a3 = 1 - a1
    P = local_operator(data.PF_C, None, FQ, at_infinity=True)
    _, w1, _ = frobenius_solve(P, FQ, N, False, {("b", 0): 1}, offset=a1)
    av, bl, _ = frobenius_solve(P, FQ, N, True, {("a", 0): 1, ("b", 0): 0}, offset=a2)
    _, w3, _ = frobenius_solve(P, FQ, N, False, {("b", 0): 1}, offset=a3)
    e1, e2, e3 = q2mp(a1), q2mp(a2), q2mp(a3)

    def f1(x): z = 1 / x; return ser_eval(w1, z) * exp(e1 * log(z))
    def fv(x): z = 1 / x; return ser_eval(av, z) * exp(e2 * log(z))
    def fl(x): z = 1 / x; return (ser_eval(av, z) * log(z) + ser_eval(bl, z)) * exp(e2 * log(z))
    def f3(x): z = 1 / x; return ser_eval(w3, z) * exp(e3 * log(z))
    return [f1, fv, fl, f3]          # vanishing index 1, log index 2


def connection(local_funcs, vals, points):
    """vals[i][p] = value of integral period i at points[p]; returns C with Pi_i = sum_b C[i][b] w_b."""
    W = matrix(4, 4)
    for p, x in enumerate(points):
        for b, f in enumerate(local_funcs):
            W[p, b] = f(x)
    C = []
    for i in range(4):
        rhs = matrix([vals[i][p] for p in range(4)])
        sol = lu_solve(W, rhs)
        C.append([sol[b] for b in range(4)])
    return C


def rational(x, maxden=10 ** 8):
    fr = Fraction(str(nstr(mp.re(x), 40))).limit_denominator(maxden)
    err = fabs(x - mpf(fr.numerator) / fr.denominator)
    return fr, err


def integer_null_vector(C, keep):
    """integer vector n with sum_i n_i C[i][b] = 0 for b in keep (3 columns) -> 1-dim null space."""
    M = matrix(3, 4)
    for r, b in enumerate(keep):
        for i in range(4):
            M[r, i] = C[i][b]
    # solve for the null vector with n[last]=1 among the 3 others, trying pivots
    best = None
    for piv in range(4):
        others = [i for i in range(4) if i != piv]
        A = matrix(3, 3); rhs = matrix(3, 1)
        for r in range(3):
            for k, i in enumerate(others):
                A[r, k] = M[r, i]
            rhs[r] = -M[r, piv]
        try:
            sol = lu_solve(A, rhs)
        except ZeroDivisionError:
            continue
        v = [mpc(0)] * 4
        v[piv] = mpc(1)
        for k, i in enumerate(others):
            v[i] = sol[k]
        # rationalize
        frs = []
        ok = True
        for comp in v:
            if fabs(mp.im(comp)) > mpf(10) ** (-mp.dps // 3):
                ok = False
                break
            fr, err = rational(comp)
            if err > mpf(10) ** (-mp.dps // 3):
                ok = False
                break
            frs.append(fr)
        if not ok:
            continue
        from math import lcm, gcd
        L = 1
        for fr in frs:
            L = lcm(L, fr.denominator)
        ints = [int(fr * L) for fr in frs]
        G = 0
        for v_ in ints:
            G = gcd(G, abs(v_))
        ints = [v_ // G for v_ in ints]
        best = ints
        break
    return best


def monodromy_matrix(C, loc_mon):
    """T (integral basis) = C loc_mon C^{-1} acting on row vectors Pi_i = sum_b C[i][b] w_b."""
    Cm = matrix(4, 4)
    for i in range(4):
        for b in range(4):
            Cm[i, b] = C[i][b]
    T = Cm * loc_mon * Cm ** -1
    return T


def int_matrix(T):
    out = []
    maxerr = mpf(0)
    for i in range(4):
        row = []
        for j in range(4):
            v = T[i, j]
            r = int(mp.nint(mp.re(v)))
            maxerr = max(maxerr, fabs(v - r))
            row.append(r)
        out.append(row)
    return out, maxerr


def main():
    name = sys.argv[1]
    data = MODELS[name]
    PF_C = data.PF_C
    kappa = data.sides["X"]["H3"]; c2H = data.sides["X"]["c2H"]; chi = data.chi
    sigma = Fraction(kappa % 2, 2)
    sing = [mpc(0)]
    from mpmath import polyroots
    con_roots = []
    for fidx, minpoly in data.conifolds:
        coeffs = [q2mp(v) for v in reversed(minpoly)]      # highest degree first
        with mp.workdps(mp.dps + EXTRA_DPS):
            coeffs = [q2mp(v) for v in reversed(minpoly)]
            rts = polyroots(coeffs, maxsteps=500, extraprec=500) if len(coeffs) > 2 else [-coeffs[1] / coeffs[0]]
            rts = [mpc(r) for r in rts]
        con_roots.append(rts)
        sing += rts
    for ap in data.apparent:
        sing.append(mpc(q2mp(ap)))
    R0 = min(fabs(s) for s in sing[1:])
    print("model %s: kappa=%d c2H=%d chi=%d; singular points %s" % (name, kappa, c2H, chi, [nstr(s, 8) for s in sing]))
    NMUM = int(mp.dps * 3.3 / 1.3) + 60
    basis = mum_basis(PF_C, NMUM, getattr(data, "c_zero", 1))
    x1 = mpc(0, 1) * R0 * mpf("0.3")
    jets = [jet(b, x1) for b in basis]
    PJ = deriv_form(PF_C)
    results = {}
    for sgn in (+1, -1):
        c0 = sgn * zeta(3) * chi / TWOPII ** 3
        # integral periods as combinations of varpi_k
        comb = [[1, 0, 0, 0],
                [0, 1 / TWOPII, 0, 0],
                [mpf(c2H) / 24, -mpf(sigma.numerator) / sigma.denominator / TWOPII, -kappa / TWOPII ** 2, 0],
                [c0, mpf(c2H) / 24 / TWOPII, 0, kappa / TWOPII ** 3]]
        ijets = [[sum(comb[i][k] * jets[k][d] for k in range(4)) for d in range(4)] for i in range(4)]
        results[sgn] = dict(comb=comb, ijets=ijets)
    # ---- targets
    targets = []
    for ci, (fidx, minpoly) in enumerate(data.conifolds):
        for ri, cc in enumerate(con_roots[ci]):
            rad = min(fabs(cc - s) for s in sing if fabs(cc - s) > 0)
            targets.append(("conifold%d%s" % (ci, "" if len(con_roots[ci]) == 1 else "_root%d" % ri), (ci, cc), cc, rad))
    if getattr(data, "orbifold", None) is not None:
        Rz = min(1 / fabs(s) for s in sing[1:])      # radius of convergence in z = 1/x
        targets.append(("infinity", None, None, Rz))
    out = {}
    for tname, c, cc, rad in targets:
        if tname != "infinity":
            center = cc + (mpc(0, 1) if mp.im(cc) >= 0 else mpc(0, -1)) * rad * mpf("0.3")
            pts = [center + rad * mpf("0.05") * exp(mpc(0, 1) * 2 * pi * k / 4) for k in range(4)]
            NLOC = int(mp.dps * 3.3 / 1.1) + 40
            loc = conifold_basis(data, c[0], NLOC, c[1])
            # local monodromy (counterclockwise around c): w_log -> w_log + 2 pi i w_van
            lm = matrix(4, 4)
            for b in range(4):
                lm[b, b] = 1
            lm[2, 1] = TWOPII
        else:
            center = mpc(0, 1) / (rad * mpf("0.3"))
            dist = min(fabs(center - s) for s in sing)
            pts = [center + dist * mpf("0.1") * exp(mpc(0, 1) * 2 * pi * k / 4) for k in range(4)]
            NLOC = int(mp.dps * 3.3 / 1.1) + 40
            loc = infinity_basis(data, NLOC)
            a1 = q2mp(data.orbifold["a1"]); a2 = q2mp(data.orbifold["a2"])
            # monodromy z -> e^{2 pi i} z: w_a -> e^{2 pi i a} w_a, w_log -> e^{2 pi i a2}(w_log + 2 pi i w_v)
            lm = matrix(4, 4)
            lm[0, 0] = exp(TWOPII * a1); lm[1, 1] = exp(TWOPII * a2); lm[2, 2] = exp(TWOPII * a2)
            lm[3, 3] = exp(TWOPII * (1 - a1)); lm[2, 1] = TWOPII * exp(TWOPII * a2)
        print("\n=== %s: center %s, radius %s" % (tname, nstr(center, 10), nstr(rad, 8)))
        xe, tj = transport(PJ, sing, x1, [list(j) for j in jets], center)
        vals_frob = values_near(PJ, xe, tj, pts)
        rec = {}
        for sgn in (+1, -1):
            comb = results[sgn]["comb"]
            vals = [[sum(comb[i][k] * vals_frob[k][p] for k in range(4)) for p in range(4)] for i in range(4)]
            C = connection(loc, vals, pts)
            # local monodromy acts on the local basis column vector: w -> lm w ; Pi = C w -> C lm w = (C lm C^-1) Pi
            T = monodromy_matrix(C, lm)
            Tint, err = int_matrix(T)
            print(" zeta(3) sign %+d: monodromy integral to %s: %s" % (sgn, nstr(err, 5), Tint))
            if err < mpf(10) ** (-mp.dps // 4):
                rec[sgn] = (C, Tint)
        if not rec:
            print(" !! no integral monodromy found; connection matrices:")
            for sgn in (+1, -1):
                comb = results[sgn]["comb"]
                vals = [[sum(comb[i][k] * vals_frob[k][p] for k in range(4)) for p in range(4)] for i in range(4)]
                C = connection(loc, vals, pts)
                for i in range(4):
                    print("   ", sgn, i, [nstr(v, 12) for v in C[i]])
            continue
        sgn = sorted(rec)[-1] if len(rec) == 1 else (+1 if +1 in rec else -1)
        C, Tint = rec[sgn]
        from math import gcd
        Tm1 = [[Tint[i][j] - (1 if i == j else 0) for j in range(4)] for i in range(4)]
        if tname == "infinity":
            # use T^4 (or T^N with N = denominator of a1)
            from math import lcm
            Nn = lcm(Fraction(str(data.orbifold["a1"])).denominator, Fraction(str(data.orbifold["a2"])).denominator)
            Tm = matrix(Tint)
            Tp = Tm ** Nn
            Tm1 = [[int(Tp[i, j]) - (1 if i == j else 0) for j in range(4)] for i in range(4)]
            print(" T^%d - 1 = %s" % (Nn, Tm1))
        G = 0
        for row in Tm1:
            for v in row:
                G = gcd(G, abs(v))
        print(" zeta(3) sign used: %+d;  content of T-1 (number of hypermultiplets / charge multiplicity): %d" % (sgn, G))
        keep = [0, 2, 3]
        nvec = integer_null_vector(C, keep)
        print(" integral vanishing period: n . (D0,D2,D4,D6) with n =", nvec)
        if nvec is None:
            for i in range(4):
                print("   C[%d] =" % i, [nstr(v, 15) for v in C[i]])
            continue
        A = sum(nvec[i] * C[i][1] for i in range(4))
        resid = max(fabs(sum(nvec[i] * C[i][b] for i in range(4))) for b in keep)
        print(" A = %s   (residual of other components %s)" % (nstr(A, 25), nstr(resid, 3)))
        A2 = A * A
        print(" A^2 = %s" % nstr(A2, 25))
        print(" 1/A^2 = %s" % nstr(1 / A2, 25))
        kap = -1 / (4 * pi ** 2 * A2)
        frk, errk = rational(kap, 10 ** 12)
        print(" kappa_code = 1/(2 pi i A)^2 = %s  ~ %s (err %s)" % (nstr(kap, 25), frk, nstr(errk, 3)))
        ident = {}
        for k in range(-4, 5):
            v = A2 * (2 * pi) ** (2 * k)
            fr, err = rational(v, 10 ** 9)
            if err < mpf(10) ** (-mp.dps // 3):
                ident[k] = str(fr)
                print("   A^2 (2 pi)^%d = %s  (rational!)" % (2 * k, fr))
            v = A2 / (2 * pi) ** (2 * k)
        out[tname] = dict(A=str(A), A2=str(A2), kappa=str(frk), kappa_err=str(errk), kappa_re=str(mp.re(kap)), kappa_im=str(mp.im(kap)), n=nvec, T=Tint, content=G, zeta3_sign=sgn, ident=ident)
    # express kappa of each conifold factor as an element of its number field (components in the power basis)
    for ci, (fidx, minpoly) in enumerate(data.conifolds):
        rts = con_roots[ci]
        if len(rts) < 2:
            continue
        keys = ["conifold%d_root%d" % (ci, ri) for ri in range(len(rts))]
        if not all(k in out for k in keys):
            continue
        k = len(rts)
        Mv = matrix(k, k); rhs = matrix(k, 1)
        for ri in range(k):
            for j in range(k):
                Mv[ri, j] = rts[ri] ** j
            rhs[ri] = mpc(out[keys[ri]]["kappa_re"], out[keys[ri]]["kappa_im"])
        comps = lu_solve(Mv, rhs)
        fr = [rational(comps[j], 10 ** 12) for j in range(k)]
        print("\nkappa at conifold factor %d as number-field element (components in powers of alpha): %s  (errors %s)"
              % (ci, [str(f[0]) for f in fr], [nstr(f[1], 3) for f in fr]))
        out["kappa_nf_%d" % ci] = [str(f[0]) for f in fr]
    json.dump(out, open(os.path.join(HERE, "cont_%s.json" % name), "w"), indent=1)


if __name__ == "__main__":
    main()
