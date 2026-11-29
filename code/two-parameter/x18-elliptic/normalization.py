"""
Conifold normalizations from the integral periods (numerical analytic continuation, mpmath).

Integral basis at the MUM point (Gamma-class conventions of code/one-parameter/reduced-recursion/continuation.py, two moduli), in terms of the
Taylor coefficients T_alpha of varpi(rho; z) = exp(rho.L) sum_n c(n+rho)/c(rho) z^n  (L_a = log z_a):
   Pi_D0   = T_00
   Pi_D2,a = T_{e_a} / (2 pi i)
   Pi_D4,a = -(1/2) kappa_abc (1 + d_bc) T_{e_b+e_c} / (2 pi i)^2 - sigma_ab T_{e_b} / (2 pi i) + (c2.J_a / 24) T_00
   Pi_D6   = (kappa_111 T_30 + kappa_112 T_21 + kappa_122 T_12 + kappa_222 T_03) / (2 pi i)^3
             + sum_a (c2.J_a / 24) T_{e_a} / (2 pi i) + s zeta(3) chi / (2 pi i)^3 T_00          (s = +-1)
The derivative matrix W[m][k] = B_m Pi_k (B = 1, th1, th2, th1 th2, th2^2, th1 th2^2) is transported along the ray
z = s P from s = s0 (Frobenius series) to s = s1 close to the conifold point P (power-series steps of the
Gauss-Manin system dW/ds = (A_1 + A_2)(sP) W / s), and matched there with the exact local series of
X_c = b (1 + O(a, b)) of conifold.py:  Pi_gamma = lambda X_c  with  Pi_gamma = sum_k v_k Pi_k, v primitive integral.
The gap normalization of ambiguity.py is then  nu = (2 pi i lambda)^(-2),  since t_c = 2 pi i Pi_gamma / Pi_D0.
usage: python3 normalization.py [dps=40]
"""
import sys, os, pickle
from fractions import Fraction
import sympy as sp
from mpmath import mp, mpf, mpc, pi, zeta, log, matrix, lu_solve, nstr, fabs, polyroots, identify
from flint import fmpq
import model
from lcs import frobenius_coeffs
from conifold import ConifoldPoint
from asyz_data import data_asyz

HERE = os.path.dirname(os.path.abspath(__file__))
BASIS = [(0, 0), (1, 0), (0, 1), (1, 1), (0, 2), (1, 2)]


def q2mp(v):
    v = fmpq(v)
    return mpf(int(v.p)) / mpf(int(v.q))


# ---------------------------------------------------------------- Frobenius data with derivatives
def rho_theta(S, i):
    """(theta_i + rho_i) acting on the rho-expansion S[alpha] (Ser2), truncated at |alpha| <= 3."""
    out = {}
    for al, ser in S.items():
        t = ser.theta_a() if i == 0 else ser.theta_b()
        out[al] = out.get(al, None)
        out[al] = t if out[al] is None else out[al] + t
    for al, ser in S.items():
        be = (al[0] + (i == 0), al[1] + (i == 1))
        if be[0] + be[1] <= 3:
            out[be] = ser if out.get(be) is None else out[be] + ser
    return out


def ser_eval(ser, z1, z2):
    tot = mpc(0)
    for k, p in enumerate(ser.c):
        j = ser.v + k
        if p.is_zero():
            continue
        acc = mpc(0)
        for c in reversed(p.coeffs()):
            acc = acc * z1 + q2mp(c)
        tot += acc * z2 ** j
    return tot


def initial_W(z1, z2, L1, L2, N, sgn):
    """W[m][k] at (z1, z2) with logs L1, L2 (chosen branch)."""
    S = frobenius_coeffs(N, N)
    tp = 2 * pi * mpc(0, 1)
    chi = model.CHI
    c2 = model.C2J
    kap = model.kappa
    sigma = [[mpf(1) / 2, mpf(1) / 2], [mpf(1) / 2, 0]]
    W = matrix(6, 6)
    for m, (p, q) in enumerate(BASIS):
        U = dict(S)
        for _ in range(p):
            U = rho_theta(U, 0)
        for _ in range(q):
            U = rho_theta(U, 1)
        Uv = {al: ser_eval(s, z1, z2) for al, s in U.items()}
        # Taylor coefficients of exp(rho.L) U(rho)
        T = {}
        for b1 in range(4):
            for b2 in range(4 - b1):
                acc = mpc(0)
                for g1 in range(b1 + 1):
                    for g2 in range(b2 + 1):
                        u = Uv.get((b1 - g1, b2 - g2))
                        if u is not None:
                            acc += L1 ** g1 * L2 ** g2 / (mp.factorial(g1) * mp.factorial(g2)) * u
                T[(b1, b2)] = acc
        e = [(1, 0), (0, 1)]
        per = [T[(0, 0)], T[(1, 0)] / tp, T[(0, 1)] / tp]
        for a in range(2):
            acc = mpf(c2[a]) / 24 * T[(0, 0)]
            for b in range(2):
                for c in range(2):
                    key = (e[b][0] + e[c][0], e[b][1] + e[c][1])
                    acc -= mpf(kap(a, b, c)) / 2 * (1 + (b == c)) * T[key] / tp ** 2
                acc -= sigma[a][b] * T[e[b]] / tp
            per.append(acc)
        d6 = (kap(0, 0, 0) * T[(3, 0)] + kap(0, 0, 1) * T[(2, 1)] + kap(0, 1, 1) * T[(1, 2)] + kap(1, 1, 1) * T[(0, 3)]) / tp ** 3
        d6 += (mpf(c2[0]) / 24 * T[(1, 0)] + mpf(c2[1]) / 24 * T[(0, 1)]) / tp
        d6 += sgn * zeta(3) * chi / tp ** 3 * T[(0, 0)]
        per.append(d6)
        for k in range(6):
            W[m, k] = per[k]
    return W


# ---------------------------------------------------------------- transport along a ray
def ray_system(P1, P2):
    """M(s) = (A1 + A2)(s P)/s as (numerator matrix of polynomial coefficient lists, denominator coefficients)."""
    A = pickle.load(open(os.path.join(HERE, "dmod_cache.pkl"), "rb"))["A"]
    z1, z2, s = sp.symbols("z1 z2 s")
    sub = {z1: sp.Rational(P1) * s, z2: sp.Rational(P2) * s}
    Ms = sp.Matrix(6, 6, lambda m, n: sp.cancel((A[0][m][n] + A[1][m][n]).subs(sub) / s))
    den = sp.Integer(1)
    for e in Ms:
        den = sp.lcm(den, sp.fraction(sp.cancel(e))[1])
    den = sp.Poly(den, s)
    num = [[sp.Poly(sp.cancel(Ms[m, n] * den.as_expr()), s) for n in range(6)] for m in range(6)]
    return num, den


def poly_shift(coeffs_low_first, c):
    """coefficients (low degree first) of p(c + h) in h."""
    n = len(coeffs_low_first)
    out = [mpc(0)] * n
    for k, a in enumerate(coeffs_low_first):
        # a (c + h)^k
        b = mpc(1)
        for j in range(k + 1):
            out[j] += a * mp.binomial(k, j) * c ** (k - j)
    return out


def transport(W, num, den, s0, s1, sing, order=70, frac=mpf("0.35")):
    numc = [[[q2mp(fmpq(int(sp.Rational(x).p), int(sp.Rational(x).q))) for x in reversed(num[m][n].all_coeffs())]
             for n in range(6)] for m in range(6)]
    denc = [q2mp(fmpq(int(sp.Rational(x).p), int(sp.Rational(x).q))) for x in reversed(den.all_coeffs())]
    s = mpc(s0)
    while True:
        dist = min(fabs(s - r) for r in sing)
        h = min(frac * dist, fabs(s1 - s))
        step = (s1 - s) / fabs(s1 - s) * h
        # series of M around s
        D = poly_shift(denc, s) + [mpc(0)] * order
        Dinv = [mpc(0)] * order
        Dinv[0] = 1 / D[0]
        for k in range(1, order):
            Dinv[k] = -sum(D[j] * Dinv[k - j] for j in range(1, k + 1)) / D[0]
        Mser = []
        Nsh = [[poly_shift(numc[m][n], s) for n in range(6)] for m in range(6)]
        for k in range(order):
            Mk = matrix(6, 6)
            for m in range(6):
                for n in range(6):
                    Nmn = Nsh[m][n]
                    Mk[m, n] = sum(Nmn[j] * Dinv[k - j] for j in range(min(k + 1, len(Nmn))))
            Mser.append(Mk)
        # W(s + h) = sum W_k h^k, (k+1) W_{k+1} = sum_j M_j W_{k-j}
        Wk = [W]
        for k in range(order - 1):
            acc = matrix(6, 6)
            for j in range(k + 1):
                acc += Mser[j] * Wk[k - j]
            Wk.append(acc / (k + 1))
        Wn = matrix(6, 6)
        hp = mpc(1)
        for k in range(order):
            Wn += Wk[k] * hp
            hp *= step
        W = Wn
        s = s + step
        if fabs(s - s1) < mpf(10) ** (-mp.dps + 5):
            return W


def local_wc(cp, a, b):
    """derivative vector B_m X_c at local coordinates (a, b)."""
    th = cp.th
    f = cp.Xc
    t1, t2 = th(f, 0), th(f, 1)
    vecs = [f, t1, t2, th(t2, 0), th(t2, 1), th(th(t2, 1), 0)]
    out = []
    for g in vecs:
        tot = mpc(0)
        for k, p in enumerate(g.c):
            j = g.v + k
            acc = mpc(0)
            for c in reversed(p.coeffs()):
                acc = acc * a + q2mp(c)
            tot += acc * b ** j
        out.append(tot)
    return out, min(g.na for g in vecs), min(g.nb for g in vecs)


def run(div, dps=40, s0="0.25", s1="0.999", N=60, verbose=True):
    mp.dps = dps
    if div == "D1":
        P1, P2 = Fraction(1, 864), Fraction(1, 27)       # zbar = (1/2, -1)
    else:
        P1, P2 = Fraction(1, 864), Fraction(-1, 27)      # zbar = (1/2, 1)
    num, den = ray_system(P1, P2)
    sroots = [mpc(r) for r in polyroots([q2mp(fmpq(int(sp.Rational(x).p), int(sp.Rational(x).q))) for x in den.all_coeffs()],
                                        maxsteps=200, extraprec=200)] if den.degree() > 0 else []
    sing = [r for r in sroots] + [mpc(0)]
    s0 = mpf(s0)
    s1 = mpf(s1)
    z1 = q2mp(fmpq(P1.numerator, P1.denominator)) * s0
    z2 = q2mp(fmpq(P2.numerator, P2.denominator)) * s0
    L1 = log(z1)
    L2 = log(z2) if z2 > 0 else log(-z2) + mpc(0, 1) * pi
    cp = ConifoldPoint(div, "1/2", 30, 22, data_asyz())
    x = s1 / 2
    a = x - mpf(1) / 2
    if div == "D1":
        b = ((1 - x) ** 3 - x ** 3 * s1) / (1 - x) ** 3
    else:
        b = 1 - s1
    wc, na, nb = local_wc(cp, a, b)
    if verbose:
        print("%s: ray z = s P, P = (%s, %s); singular s: %s; local series a^<%d b^<%d at (a, b) = (%s, %s)"
              % (div, P1, P2, [nstr(r, 6) for r in sing], na, nb, nstr(a, 4), nstr(b, 4)))
    res = {}
    for sgn in (+1, -1):
        W0 = initial_W(z1, z2, L1, L2, N, sgn)
        W1 = transport(W0, num, den, s0, s1, sing)
        y = lu_solve(W1, matrix(wc))
        k = max(range(6), key=lambda i: fabs(y[i]))
        ratios = [y[i] / y[k] for i in range(6)]
        res[sgn] = (y, ratios)
        if verbose:
            print("  zeta(3) sign %+d: W^-1 w_c / max component = %s" % (sgn, [nstr(r, 12) for r in ratios]))
    return res


def nu_values(dps=40, verbose=True):
    """nu for D1 (vanishing cycle = D6, zeta(3) sign +1) and D2 (vanishing cycle = D4 on E, primitive vector
    3 x ratios), from Pi_gamma = lambda X_c, nu = (2 pi i lambda)^-2."""
    mp.dps = dps
    out = {}
    tp = 2 * pi * mpc(0, 1)
    for div in ("D1", "D2"):
        res = run(div, dps, verbose=verbose)
        y, ratios = res[+1]
        if div == "D1":
            assert all(fabs(ratios[i]) < mpf(10) ** (-dps // 2) for i in range(5)), "D1: vanishing cycle is not D6"
            lam = 1 / y[5]                      # v = (0,0,0,0,0,1)
            v = [0, 0, 0, 0, 0, 1]
        else:
            v = [3 * ratios[i] for i in range(6)]
            vi = [int(mp.nint(mp.re(x))) for x in v]
            assert all(fabs(v[i] - vi[i]) < mpf(10) ** (-dps // 2) for i in range(6)), "D2: not integral"
            lam = 3 / y[4]                      # D4 charge -E = (-1, 3): primitive
            v = vi
        nu = 1 / (tp * lam) ** 2
        out[div] = (v, lam, nu)
        if verbose:
            print("  %s: vanishing cycle v = %s (basis D0, D2_1, D2_2, D4_1, D4_2, D6); lambda = %s;  nu = (2 pi i lambda)^-2 = %s"
                  % (div, v, nstr(lam, 20), nstr(nu, 25)))
    return out


if __name__ == "__main__":
    import json
    args = dict(a.split("=") for a in sys.argv[1:])
    out = nu_values(int(args.get("dps", 40)))
    rec = {div: {"vanishing_cycle": v, "lambda": nstr(lam, 30), "nu": nstr(nu, 30),
                 "nu_minus_rounded": nstr(fabs(nu - mp.nint(mp.re(nu))), 5)} for div, (v, lam, nu) in out.items()}
    json.dump(rec, open("normalization_X18.json", "w"), indent=1)
    print("written normalization_X18.json")
