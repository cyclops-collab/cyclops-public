"""Mock modular forms for rank-2 D4-D2-D0 indices, kappa = 1 (arXiv:2312.12629, eqs. (2.24)-(2.30)).

h_{2,mu} = hhat_{2,mu} + (-1)^{mu+1} H_{mu+1} h_1^2,   hhat_2 in M_2 spanned by E4^a E6^b D^l theta_mu / eta^(32+2 c2),
theta_mu = sum_{k in Z + mu/2} q^{k^2}, D the Serre derivative.  Series are (offset, [coefficients of q^(offset+n)]).
"""
from fractions import Fraction as Fr
import itertools

N = 40            # number of terms kept


def sigma(k, n): return sum(d ** k for d in range(1, n + 1) if n % d == 0)

E2 = (Fr(0), [Fr(1)] + [Fr(-24 * sigma(1, n)) for n in range(1, N)])
E4 = (Fr(0), [Fr(1)] + [Fr(240 * sigma(3, n)) for n in range(1, N)])
E6 = (Fr(0), [Fr(1)] + [Fr(-504 * sigma(5, n)) for n in range(1, N)])


def mul(a, b):
    oa, la = a; ob, lb = b
    c = [Fr(0)] * N
    for i, x in enumerate(la):
        if x:
            for j in range(N - i):
                c[i + j] += x * lb[j]
    return (oa + ob, c)

def add(a, b, s=1):
    assert a[0] == b[0], (a[0], b[0])
    return (a[0], [x + s * y for x, y in zip(a[1], b[1])])

def scal(c, a): return (a[0], [c * x for x in a[1]])

def power(a, k):
    r = (Fr(0), [Fr(1)] + [Fr(0)] * (N - 1))
    for _ in range(k): r = mul(r, a)
    return r

def eta_power(e):
    """eta^e = q^(e/24) prod (1-q^n)^e, any integer e (exp-log recursion)."""
    c = [Fr(0)] * N; c[0] = Fr(1)
    for n in range(1, N):
        c[n] = Fr(sum(-e * sigma(1, k) * c[n - k] for k in range(1, n + 1)), n)
    return (Fr(e, 24), c)

def theta(mu):
    """sum_{k in Z+mu/2} q^{k^2} = q^{mu^2/4} sum_n q^{n^2+mu n}."""
    off = Fr(mu * mu, 4)
    c = [Fr(0)] * N
    for n in range(-2 * N, 2 * N):
        e = n * n + mu * n
        if 0 <= e < N: c[e] += 1
    return (off, c)

def serre(f, w):
    off, l = f
    d = (off, [(off + n) * x for n, x in enumerate(l)])
    return add(d, scal(Fr(w, 12), mul(E2, f)), -1)

def hurwitz(n):
    if n == 0: return Fr(-1, 12)
    if n % 4 in (1, 2): return Fr(0)
    tot = Fr(0)
    a = 1
    while 3 * a * a <= n:
        for b in range(-a + 1, a + 1):
            if (b * b + n) % (4 * a): continue
            c = (b * b + n) // (4 * a)
            if c < a: continue
            if c == a and b < 0: continue
            wgt = Fr(1)
            if b == 0 and a == c: wgt = Fr(1, 2)
            if b == a and a == c: wgt = Fr(1, 3)
            tot += wgt
        a += 1
    return tot

def H(mu):
    """H_0 = sum H(4n) q^n, H_1 = sum H(4n-1) q^(n-1/4)."""
    if mu % 2 == 0: return (Fr(0), [hurwitz(4 * n) for n in range(N)])
    return (Fr(3, 4), [hurwitz(4 * n + 3) for n in range(N)])


def h1_series(form, e):
    """h_1 = form(E4,E6) / eta^e."""
    return mul(form, eta_power(-e))


def anomaly(h1):
    """(-1)^{mu+1} H_{mu+1} h_1^2 for mu = 0, 1."""
    h1sq = mul(h1, h1)
    return [scal(-1, mul(H(1), h1sq)), mul(H(0), h1sq)]


def basis_M2(c2, Lmax=6):
    """overcomplete generators [component mu=0, component mu=1] of weight -3/2."""
    e = 32 + 2 * c2
    eta = eta_power(-e)
    gens = []
    for l in range(Lmax + 1):
        w = 16 + c2 - 2 - 2 * l
        if w < 0: break
        th = [theta(0), theta(1)]
        for _ in range(l):
            pass
        # D^l theta_mu with weights 1/2, 5/2, ...
        th = [theta(0), theta(1)]
        for j in range(l):
            th = [serre(t, Fr(1, 2) + 2 * j) for t in th]
        for a in range(w // 4 + 1):
            for b in range(w // 6 + 1):
                if 4 * a + 6 * b != w: continue
                P = mul(power(E4, a), power(E6, b))
                gens.append(((l, a, b), [mul(mul(P, t), eta) for t in th]))
    return gens


def lower(a, off):
    """re-express series a with a lower offset off (difference must be a non-negative integer)."""
    d = a[0] - off
    assert d.denominator == 1 and d >= 0, (a[0], off)
    d = int(d)
    return (off, ([Fr(0)] * d + list(a[1]))[:N])

def addany(a, b, s=1):
    off = min(a[0], b[0])
    return add(lower(a, off), lower(b, off), s)
