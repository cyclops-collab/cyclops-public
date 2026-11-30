"""Generating functions of D4-D2-D0 invariants with D4 charge 1 and 2 from their modular expressions, any kappa prime
(AFKP, arXiv:2312.12629, eqs. (defnorm-G), (GkapH), (defHecke-exp), (genX8mod)):

  h_{1,mu} = sum_l P_l(E4,E6) D^l theta^{(1)}_mu / eta^e                         (h1fun in X*.m)
  h_{2,mu} = hhat_{2,mu} + (-1)^{mu+kappa} sum_{mu1=0}^{kappa-1} G_{mu-2mu1+kappa} h_{1,mu1} h_{1,mu-mu1}
  hhat_{2,mu} = sum_l P'_l(E4,E6) D^l theta^{(2)}_mu / eta^e'                    (h2fun in X*.m)
  G_mu = (1/2) V_kappa[H]_mu = 1/2 sum_{N = -mu^2 mod 4 kappa} H(N) q^{N/(4 kappa)}
                               + (kappa/2) [kappa | mu] sum_{N = -(mu/kappa)^2 mod 4} H(N) q^{kappa N/4},

with theta^{(r)}_mu = sum_{n in Z + r/2 + mu/(kappa r)} (-1)^{kappa r^2 n} q^{kappa r n^2/2} (Th[r,kappa,mu] of
GVPTDTlib), D the Serre derivative, H(N) the Hurwitz class numbers (H(0) = -1/12).  For kappa = 1 this is
h_2 = hhat_2 + (-1)^{mu+1} H_{mu+1} h_1^2.  Series are (offset, [coefficients of q^(offset+n)]).
"""
import re
from fractions import Fraction as Fr
from functools import lru_cache
import sympy as sp


def sigma(k, n): return sum(d ** k for d in range(1, n + 1) if n % d == 0)


class Series:
    def __init__(self, N):
        self.N = N
        self.E2 = (Fr(0), [Fr(1)] + [Fr(-24 * sigma(1, n)) for n in range(1, N)])
        self.E4 = (Fr(0), [Fr(1)] + [Fr(240 * sigma(3, n)) for n in range(1, N)])
        self.E6 = (Fr(0), [Fr(1)] + [Fr(-504 * sigma(5, n)) for n in range(1, N)])

    def mul(self, a, b):
        (oa, la), (ob, lb) = a, b
        N = self.N
        c = [Fr(0)] * N
        for i, x in enumerate(la[:N]):
            if x:
                for j in range(min(N - i, len(lb))):
                    c[i + j] += x * lb[j]
        return (oa + ob, c)

    def scal(self, c, a): return (a[0], [c * x for x in a[1]])

    def lower(self, a, off):
        d = a[0] - off
        assert d.denominator == 1 and d >= 0, (a[0], off)
        return (off, ([Fr(0)] * int(d) + list(a[1]))[:self.N])

    def add(self, a, b, s=1):
        off = min(a[0], b[0])
        a, b = self.lower(a, off), self.lower(b, off)
        return (off, [x + s * y for x, y in zip(a[1], b[1])])

    def power(self, a, k):
        r = (Fr(0), [Fr(1)] + [Fr(0)] * (self.N - 1))
        for _ in range(k): r = self.mul(r, a)
        return r

    def eta_power(self, e):
        """eta^e = q^(e/24) prod (1-q^n)^e."""
        N = self.N
        c = [Fr(0)] * N; c[0] = Fr(1)
        for n in range(1, N):
            c[n] = Fr(sum(-e * sigma(1, k) * c[n - k] for k in range(1, n + 1)), n)
        return (Fr(e, 24), c)

    def theta(self, r, kappa, mu):
        """Th[r,kappa,mu] = sum_{n in Z + r/2 + mu/(kappa r)} (-1)^(kappa r^2 n) q^(kappa r n^2/2)."""
        n0 = Fr(r, 2) + Fr(mu, kappa * r)
        terms = {}
        K = int(2 * (self.N + 2) ** 0.5) + 4
        for k in range(-K, K + 1):
            n = n0 + k
            sgn = kappa * r * r * n
            assert sgn.denominator == 1
            e = Fr(kappa * r, 2) * n * n
            terms[e] = terms.get(e, 0) + (-1) ** (int(sgn) % 2)
        off = min(terms)
        c = [Fr(0)] * self.N
        for e, v in terms.items():
            d = e - off
            assert d.denominator == 1
            if d < self.N: c[int(d)] += v
        return (off, c)

    def serre(self, f, w):
        off, l = f
        d = (off, [(off + n) * x for n, x in enumerate(l)])
        return self.add(d, self.scal(Fr(w, 12), self.mul(self.E2, f)), -1)


@lru_cache(None)
def hurwitz(n):
    """Hurwitz class number H(n) (H(0) = -1/12, H(3) = 1/3, H(4) = 1/2)."""
    if n == 0: return Fr(-1, 12)
    if n % 4 in (1, 2): return Fr(0)
    tot = Fr(0)
    a = 1
    while 3 * a * a <= n:
        for b in range(-a + 1, a + 1):
            if (b * b + n) % (4 * a): continue
            c = (b * b + n) // (4 * a)
            if c < a or (c == a and b < 0): continue
            w = Fr(1)
            if b == 0 and a == c: w = Fr(1, 2)
            if b == a and a == c: w = Fr(1, 3)
            tot += w
        a += 1
    return tot


def G(S, kappa, mu):
    """G_mu = (1/2) V_kappa[H]_mu, kappa prime (or 1)."""
    mu %= 2 * kappa
    terms = {}
    top = 4 * kappa * (S.N + 2)
    for N in range(0, top):
        if (N + mu * mu) % (4 * kappa) == 0:
            e = Fr(N, 4 * kappa); terms[e] = terms.get(e, 0) + Fr(1, 2) * hurwitz(N)
    if mu % kappa == 0:
        nu = mu // kappa
        for N in range(0, 4 * (S.N + 2)):
            if (N + nu * nu) % 4 == 0:
                e = Fr(kappa * N, 4); terms[e] = terms.get(e, 0) + Fr(kappa, 2) * hurwitz(N)
    off = min(e for e, v in terms.items() if v)
    c = [Fr(0)] * S.N
    for e, v in terms.items():
        d = e - off
        assert d.denominator == 1
        if 0 <= d < S.N: c[int(d)] += v
    return (off, c)


def modular_form(S, expr, r, kappa, nmu):
    """evaluate a Mathematica expression in e4, e6, Eta, DTh[l] (DTh[l] = D^l Th[r,kappa,mu]) for mu = 0..nmu-1."""
    t = expr.replace("^", "**")
    t = re.sub(r'DTh\[(\d+)\]', r'DTh\1', t)
    e4, e6, Eta = sp.symbols("e4 e6 Eta")
    ex = sp.expand(sp.sympify(t))
    out = []
    for mu in range(nmu):
        th = [S.theta(r, kappa, mu)]
        tot = None
        for term in sp.Add.make_args(ex):
            c, rest = term.as_coeff_Mul()
            pw = rest.as_powers_dict()
            l = [int(str(k)[3:]) for k in pw if str(k).startswith("DTh")]
            assert len(l) == 1 and pw[sp.Symbol(f"DTh{l[0]}")] == 1, term
            l = l[0]
            while len(th) <= l:
                th.append(S.serre(th[-1], Fr(1, 2) + 2 * (len(th) - 1)))
            f = S.mul(S.mul(S.power(S.E4, int(pw.get(e4, 0))), S.power(S.E6, int(pw.get(e6, 0)))), th[l])
            f = S.mul(f, S.eta_power(int(pw.get(Eta, 0))))
            f = S.scal(Fr(int(c.p), int(c.q)), f)
            tot = f if tot is None else S.add(tot, f)
        out.append(tot)
    return out


def h1_h2(h1fun, h2fun, kappa, N=40):
    """(h1[mu], mu = 0..kappa-1), (h2bar[mu], mu = 0..kappa): rational invariants of D4 charge 2, each as
    (offset, coefficients); N terms."""
    S = Series(N + 4)
    h1 = modular_form(S, h1fun, 1, kappa, kappa)
    hh = modular_form(S, h2fun, 2, kappa, kappa + 1)
    h2 = []
    for mu in range(kappa + 1):
        tot = hh[mu]
        for mu1 in range(kappa):
            f = S.mul(G(S, kappa, mu - 2 * mu1 + kappa), S.mul(h1[mu1], h1[(mu - mu1) % kappa]))
            tot = S.add(tot, S.scal((-1) ** ((mu + kappa) % 2), f))
        h2.append(tot)
    trim = lambda a: (a[0], a[1][:N])
    return [trim(x) for x in h1], [trim(x) for x in h2]
