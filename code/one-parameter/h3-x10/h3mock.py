"""Depth-two mock modular generating function h_3 of D4-D2-D0 invariants with D4 charge 3 on X_10 (kappa = 1),
following Alexandrov-Bendriss, arXiv:2411.17699 (AB).

Redefined series (AB (2.12)): ht_{r,mu} = (-1)^{(r-1)mu} h_{r, mu - kappa r(r-1)/2}, so ht_1 = h_1,
ht_{2,0} = h_{2,1}, ht_{2,1} = -h_{2,0}, ht_{3,mu} = h_{3,mu}.  Theorem 3.1 of AB with r = 3, kappa = 1:
    ht_{3,mu} = ht^(0)_{3,mu} + 2 h_1 sum_{mu2} g^{(1,2)}_{mu,0,mu2} ht^(0)_{2,mu2} + g^{(1,1,1)}_mu h_1^3,
    ht^(0)_{2,mu} = ht_{2,mu} - H_mu h_1^2          (g^{(1,1)} = H, AB (4.17)),
    g^{(1,2)}_{mu,0,mu2} = G^(3)_{2mu-3mu2},  G^(3) = (1/2) T_3[H]   (AB (4.2), (4.9), (4.10), (D.24): kappa_12 = 3),
    g^{(1,1,1)}_mu = (1/9) frak g_{3,mu}           (AB (4.23), explicit SU(3) Vafa-Witten series on P^2, AB (H.6)-(H.7)).
The (2,1) term equals the (1,2) term (mu_12 -> -mu_12), hence the factor 2.
The modular part is ht^(0)_{3,mu} = eta^{-138} (A(E4,E6) vt_mu + B(E4,E6) Dser vt_mu), with the weight-3/2 theta series
vt_mu = -i sum_{n in Z+3/2+mu/3} e^{9 pi i n} n q^{3n^2/2} (vt_0 = eta(3 tau)^3), wt(A) = 66, wt(B) = 64; the Wronskian of
(vt, Dser vt) is proportional to eta^10, so these span all symmetric forms with the multiplier of h_3.

Usage: python3 h3mock.py [N]     (N = number of terms per series, default 14)
Output: results/h3mock.json and printout: h_3 as a function of the last polar term t = Omega_3(3/8).
"""
import sys, os, json
from fractions import Fraction as Fr
from functools import lru_cache
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 14
NX = N + 8                                      # internal precision (terms)


def sigma(k, n): return sum(d ** k for d in range(1, n + 1) if n % d == 0)


# ---------------------------------------------------------------- series: (offset, [c_0, c_1, ...]) = sum c_k q^(offset+k)
def S(off, c): return (Fr(off), list(c)[:NX])
def add(*ss):
    off = min(s[0] for s in ss)
    out = [0] * NX
    for o, c in ss:
        d = o - off
        assert d.denominator == 1, (o, off)
        for i, x in enumerate(c):
            if int(d) + i < NX: out[int(d) + i] += x
    return (off, out)
def scal(a, s): return (s[0], [a * x for x in s[1]])
def mul(a, b):
    out = [0] * NX
    for i, x in enumerate(a[1]):
        if x:
            for j in range(NX - i):
                if j < len(b[1]): out[i + j] += x * b[1][j]
    return (a[0] + b[0], out)
def power(a, k):
    r = (Fr(0), [1] + [0] * (NX - 1))
    for _ in range(k): r = mul(r, a)
    return r
def D(s):                                       # q d/dq
    return (s[0], [(s[0] + i) * x for i, x in enumerate(s[1])])
def coeff(s, e):
    k = Fr(e) - s[0]
    if k.denominator != 1 or k < 0: return 0
    return s[1][int(k)] if int(k) < len(s[1]) else None

E2 = S(0, [1] + [-24 * sigma(1, n) for n in range(1, NX)])
E4 = S(0, [1] + [240 * sigma(3, n) for n in range(1, NX)])
E6 = S(0, [1] + [-504 * sigma(5, n) for n in range(1, NX)])
def eta_power(e):
    """eta^e = q^{e/24} prod (1-q^n)^e."""
    inv = [Fr(0)] * NX; inv[0] = Fr(1)
    for n in range(1, NX):
        inv[n] = Fr(sum(-e * sigma(1, k) * inv[n - k] for k in range(1, n + 1)), n)
    return (Fr(e, 24), inv)
def serre(s, k): return add(D(s), scal(Fr(-k, 12), mul(E2, s)))


# ---------------------------------------------------------------- Hurwitz class numbers, G^(3)
@lru_cache(None)
def hurwitz(n):
    if n == 0: return Fr(-1, 12)
    if n % 4 in (1, 2): return Fr(0)
    h = Fr(0); a = 1
    while 3 * a * a <= n:
        for b in range(-a + 1, a + 1):
            if (b * b + n) % (4 * a) == 0:
                c = (b * b + n) // (4 * a)
                if c < a or (c == a and b < 0): continue
                w = Fr(1, 2) if (b == 0 and a == c) else Fr(1, 3) if (a == b == c) else Fr(1)
                h += w
        a += 1
    return h

def G3(x):
    """G^(3)_x = (1/2)[ sum_{N = -x^2 mod 12} H(N) q^{N/12} + 3 [3|x] sum_{N = -(x/3)^2 mod 4} H(N) q^{3N/4} ]."""
    x %= 6
    terms = {}
    for n in range(0, 12 * NX + 12):
        if (n + x * x) % 12 == 0: terms[Fr(n, 12)] = terms.get(Fr(n, 12), 0) + hurwitz(n)
    if x % 3 == 0:
        y = x // 3
        for n in range(0, 4 * NX):
            if (n + y * y) % 4 == 0: terms[Fr(3 * n, 4)] = terms.get(Fr(3 * n, 4), 0) + 3 * hurwitz(n)
    off = min(terms)
    out = [0] * NX
    for e, v in terms.items():
        k = e - off
        assert k.denominator == 1
        if k < NX: out[int(k)] += v / 2
    return (off, out)

def Hser(mu):                                   # H_mu(tau) = sum_{N = -mu^2 mod 4} H(N) q^{N/4}
    terms = {Fr(n, 4): hurwitz(n) for n in range(0, 4 * NX + 4) if (n + mu * mu) % 4 == 0}
    off = min(terms)
    out = [0] * NX
    for e, v in terms.items():
        if e - off < NX: out[int(e - off)] += v
    return (off, out)


# ---------------------------------------------------------------- SU(3) Vafa-Witten on P^2, normalised: AB (H.6)-(H.7)
def laurent_mul(a, b, cap):
    out = {}
    for e1, x in a.items():
        for e2, y in b.items():
            e = e1 + e2
            if e <= cap: out[e] = out.get(e, 0) + x * y
    return out
def geom(a, power, cap):
    """1/(1-q^a)^power as Laurent dict (a != 0), expanded around q = 0, exponents <= cap."""
    if a > 0:
        base = {0: 1}; ser = {a * j: 1 for j in range(0, cap // a + 2)}
        sign, shift = 1, 0
    else:                                       # 1/(1-q^{-b}) = -q^b/(1-q^b)
        b = -a
        base = {0: 1}; ser = {b * j: 1 for j in range(0, cap // b + 2)}
        sign, shift = (-1) ** power, b * power
    out = base
    for _ in range(power): out = laurent_mul(out, ser, cap)
    return {e + shift: sign * v for e, v in out.items() if e + shift <= cap}

def frak_g3(mu):
    cap = NX + 2
    E2d = {i: x for i, x in enumerate(E2[1])}
    one = {0: 1}
    def lin(*terms):
        out = {}
        for c, d in terms:
            for e, v in d.items(): out[e] = out.get(e, 0) + c * v
        return out
    br = {}
    def acc(d, shift=0):
        for e, v in d.items():
            if e + shift <= cap: br[e + shift] = br.get(e + shift, 0) + v
    K = int((cap / 3) ** 0.5) + 3
    def S1(k):
        a = 3 * k - mu; m = k - mu
        g1, g2, g3, g4 = (geom(a, p, cap) for p in (1, 2, 3, 4))
        t1 = laurent_mul(lin((-1, one), (1, E2d)), g1, cap); t1 = {e: v * Fr(m + 1, 2) for e, v in t1.items()}
        t2 = laurent_mul(lin((9 * m * m + 33 * m + 31, one), (-1, E2d)), g2, cap); t2 = {e: v * Fr(1, 2) for e, v in t2.items()}
        t3 = {e: -(15 * m + 34) * v for e, v in g3.items()}
        t4 = {e: 19 * v for e, v in g4.items()}
        return lin((1, t1), (1, t2), (1, t3), (1, t4))
    def S2(A, B):
        c2 = cap + 3 * (abs(A) + abs(B)) + 4          # the factors q^A, q^B (A, B < 0 allowed) shift the truncation
        gA = {p: geom(A, p, c2) for p in (1, 2, 3)}; gB = {p: geom(B, p, c2) for p in (1, 2, 3)}
        qA = {A: 1}; qB = {B: 1}
        def prod(*ds):
            out = {0: 1}
            for d in ds: out = laurent_mul(out, d, c2)
            return {e: v for e, v in out.items() if e <= cap + 2}
        terms = [(4, prod(qB, gA[1], gB[3])), (4, prod(qA, gA[3], gB[1])), (4, prod(gA[2], gB[2])),
                 (-2 * (A + B + 1), prod(qB, gA[1], gB[2])), (-2 * (A + B + 1), prod(qA, gA[2], gB[1])),
                 (Fr((A + B - 2) ** 2 - 8, 2), prod(gA[1], gB[1]))]
        return lin(*terms)
    if mu == 0:
        E22 = laurent_mul(E2d, E2d, cap)
        acc({e: Fr(13, 240) * v for e, v in one.items()})
        acc({e: Fr(1, 24) * v for e, v in E2d.items()}); acc({e: Fr(1, 72) * v for e, v in E22.items()})
        acc({i: Fr(x, 720) for i, x in enumerate(E4[1])})
        for k in range(-K, K + 1): acc({3 * k * k: Fr(-9, 2) * k * k})
        for k1 in range(-2 * K - 4, 2 * K + 5):
            for k2 in range(-2 * K - 4, 2 * K + 5):
                e = k1 * k1 + k2 * k2 + k1 * k2
                if e <= cap: acc({e: Fr((k1 + 2 * k2) ** 2, 6)})
        for k in range(-K, K + 1):
            if k != 0: acc(S1(k), 3 * k * k)
        for k1 in range(-2 * K - 4, 2 * K + 5):
            for k2 in range(-2 * K - 4, 2 * K + 5):
                e = k1 * k1 + k2 * k2 + k1 * k2 + 2 * k1 + k2
                if 2 * k1 + k2 != 0 and k2 != k1 and e <= cap + 2:
                    acc(S2(2 * k1 + k2, k2 - k1), e)
        off = Fr(0)
    else:
        for k in range(-K, K + 1): acc(S1(k), 3 * k * k)
        for k1 in range(-2 * K - 4, 2 * K + 5):
            for k2 in range(-2 * K - 4, 2 * K + 5):
                e = k1 * k1 + k2 * k2 + k1 * k2
                if 2 * k1 + k2 != 1 and k2 != k1 and e <= cap + 2:
                    acc(S2(2 * k1 + k2 - 1, k2 - k1), e)
        off = Fr(-1, 3)
    lo = min(e for e, v in br.items() if v != 0)
    assert lo >= 0, lo
    bracket = (off, [br.get(i, 0) for i in range(NX)])
    # 1/T_3, T_3 = theta series of A_2
    T3 = [0] * NX
    for k1 in range(-NX, NX + 1):
        for k2 in range(-NX, NX + 1):
            e = k1 * k1 + k2 * k2 + k1 * k2
            if e < NX: T3[e] += 1
    inv = [Fr(0)] * NX; inv[0] = Fr(1)
    for n in range(1, NX): inv[n] = -sum(T3[k] * inv[n - k] for k in range(1, n + 1))
    return mul(bracket, (Fr(0), inv))


# ---------------------------------------------------------------- inputs: h_1, h_2 of X_10
import x10data
h1 = (Fr(-35, 24), [Fr(x) for x in x10data.h1_coeffs()[:NX]])
h2 = {mu: (Fr(o), list(c)[:NX]) for mu, (o, c) in x10data.h2_series().items()}
ht2 = {0: h2[1], 1: scal(-1, h2[0])}
ht20 = {mu: add(ht2[mu], scal(-1, mul(Hser(mu), power(h1, 2)))) for mu in (0, 1)}

# polar terms of h_3 (Table tab:polar and eq. (t) of the note), Omega3bar(qhat0); t = Omega_3(3/8) unknown
t = sp.Symbol("t")
POLAR = {0: {Fr(43, 8): 13, Fr(35, 8): Fr(-10313, 3), Fr(27, 8): 441436, Fr(19, 8): -31770938,
             Fr(11, 8): Fr(5638620565, 9), Fr(3, 8): t},
         1: {Fr(113, 24): 33, Fr(89, 24): -11500, Fr(65, 24): 3922539, Fr(41, 24): -706393619, Fr(17, 24): 2725058408}}


def main():
    g3 = {mu: frak_g3(mu) for mu in (0, 1)}
    VW = {mu: mul(g3[mu], eta_power(-9)) for mu in (0, 1)}
    h13 = power(h1, 3)
    an = {}
    for mu in (0, 1):
        terms = [scal(2, mul(h1, mul(G3(2 * mu - 3 * mu2), ht20[mu2]))) for mu2 in (0, 1)]
        terms.append(scal(Fr(1, 9), mul(g3[mu], h13)))
        an[mu] = add(*terms)
    # modular basis
    vt = {}
    for mu in (0, 1):
        terms = {}
        for j in range(-12 * NX, 12 * NX + 1):         # n = j/6
            n = Fr(j, 6)
            if (n - Fr(3, 2) - Fr(mu, 3)).denominator != 1: continue
            e = Fr(3, 2) * n * n
            ph = sp.exp(sp.I * sp.pi * 9 * sp.Rational(n.numerator, n.denominator))
            terms[e] = terms.get(e, 0) + (-sp.I) * ph * sp.Rational(n.numerator, n.denominator)
        off = min(terms)
        c = [0] * NX
        for e, v in terms.items():
            if e - off < NX: c[int(e - off)] += sp.nsimplify(sp.expand_complex(v))
        vt[mu] = (off, [Fr(int(sp.numer(x)), int(sp.denom(x))) for x in c])
    dvt = {mu: serre(vt[mu], Fr(3, 2)) for mu in (0, 1)}
    W = add(mul(vt[0], D(vt[1])), scal(-1, mul(vt[1], D(vt[0]))))
    Wn = mul(W, eta_power(-10))
    print("Wronskian/eta^10:", Wn[0], Wn[1][:6])
    def Mbasis(w):
        return [mul(power(E4, a), power(E6, (w - 4 * a) // 6)) for a in range(w // 4 + 1) if (w - 4 * a) % 6 == 0]
    BA, BB = Mbasis(66), Mbasis(64)
    eta = eta_power(-138)
    params = sp.symbols(f"a0:{len(BA)}") + sp.symbols(f"b0:{len(BB)}")
    mod = {}
    for mu in (0, 1):
        pieces = [mul(eta, mul(f, vt[mu])) for f in BA] + [mul(eta, mul(f, dvt[mu])) for f in BB]
        off = min(p[0] for p in pieces)
        mod[mu] = (off, [sum(sp.Rational(p[1][int(k - (p[0] - off))].numerator, p[1][int(k - (p[0] - off))].denominator) * c
                             if 0 <= k - (p[0] - off) < NX else 0 for p, c in zip(pieces, params)) for k in range(NX)])
    # h3 = mod + an ; impose the polar terms (and vanishing beyond the Bogomolov bound)
    def h3coef(mu, e):
        m = coeff(mod[mu], e); a = coeff(an[mu], e)
        return (m if m is not None else 0) + sp.Rational(Fr(a).numerator, Fr(a).denominator)
    eqs = []
    for mu in (0, 1):
        o = min(mod[mu][0], an[mu][0])
        e = o
        while e < 0:
            q0 = -e
            target = POLAR[mu].get(q0, 0)
            eqs.append(sp.Eq(h3coef(mu, e), target))
            e += 1
    sol = sp.solve(eqs, list(params), dict=True)
    assert len(sol) == 1, sol
    sol = sol[0]
    free = [p for p in params if p not in sol]
    print("equations:", len(eqs), " params:", len(params), " free after solve:", free)
    res = {}
    for mu in (0, 1):
        o = min(mod[mu][0], an[mu][0])
        res[mu] = []
        for k in range(N):
            e = o + k
            v = sp.expand(h3coef(mu, e).subs(sol))
            res[mu].append((e, v))
    # output
    out = {"note": "h_{3,mu} = sum Omega3bar(qhat0) q^{-qhat0}, t = Omega_3(3/8)", "VW_eta9": {}, "h3": {}, "Omega3": {}}
    # check of frak g_3 against Table 1 of Manschot, arXiv:1709.10098 (f_{3,mu} = frak g_{3,mu}, first 15 coefficients)
    MANSCHOT = {0: [Fr(1, 9), -1, 3, 17, 41, 78, 120, 193, 240, 359, 414, 579, 626, 856, 906],
                1: [0, 0, 3, 15, 36, 69, 114, 165, 246, 303, 432, 492, 669, 726, 975]}
    for mu in (0, 1):
        n = min(len(MANSCHOT[mu]), N)
        assert list(g3[mu][1][:n]) == MANSCHOT[mu][:n], (mu, g3[mu][1][:n])
    print("frak g_3 agrees with Manschot's Table 1")
    nonint = []
    for mu in (0, 1):
        print(f"mu={mu}  eta^-9 frak_g3 (VW, P^2):", VW[mu][0], [str(x) for x in VW[mu][1][:6]])
        out["VW_eta9"][mu] = [str(VW[mu][0]), [str(x) for x in VW[mu][1][:N]]]
        out["h3"][mu] = []; out["Omega3"][mu] = []
        for e, v in res[mu]:
            q0 = -e
            # integer index: subtract (1/9) Omega_1(qhat0/3) when gamma/3 is a lattice class
            mc = Fr(x10data.Omega1(0, q0 / 3), 9) if mu == 0 and (Fr(35, 24) - q0 / 3).denominator == 1 else 0
            om = sp.expand(v - sp.Rational(mc.numerator, mc.denominator))
            if min(POLAR[mu]) > q0 and any(sp.Rational(c).q != 1 for c in sp.Poly(om, t).all_coeffs()):
                nonint.append((mu, q0))
            print(f"   qhat0 = {q0}:  Omega3bar = {v}" + (f",  Omega3 = {om}" if mc else ""))
            out["h3"][mu].append([str(q0), str(v)]); out["Omega3"][mu].append([str(q0), str(om)])
    print("non-polar coefficients with non-integral Omega_3:", nonint or "none")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(out, open(os.path.join(HERE, "results", "h3mock.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
