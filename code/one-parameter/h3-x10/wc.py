"""Wall-crossing in the space of weak (tilt) stability conditions nu_{b,w} for a CY3 with Pic = Z.H, kappa = H^3.

Conventions follow S. Feyzbakhsh, arXiv:2203.10617, Section 2 (and AFKPS, arXiv:2301.08066, Appendix A):
  classes v = (ch0, ch1/H, ch2.H, ch3) = (r, c, s, d) with s in kappa c/2 + Z, d in kappa c/6 + Z, so that
  ch_H(v) = (kappa r, kappa c, s, d).  The tilt geometry only depends on the normalised class (r, c, s/kappa, d/kappa):
  nu_{b,w}(v) = (s/kappa - w r) / (c - b r),   Pi(v) = (c/r, s/(kappa r)),   Delta(v) = c^2 - 2 r s/kappa
  (= Delta_H(v)/kappa^2),  B_{b,w}(v)/(2 kappa^2) = Delta w + (3 r d - c s) b/kappa + (2 s^2/kappa^2 - 3 c d/kappa) >= 0
  for nu_{b,w}-semistable objects (BMT),
  chi(v1,v2) = r1 d2 - r2 d1 + c2 s1 - c1 s2 + (c2(X).H/12) (r1 c2 - r2 c1).
The geometry (kappa, c2(X).H) is set by set_cy(), called when a Data object is created.
J_{b,w}(v) is the Joyce-Song invariant counting nu_{b,w}-semistable objects of class v in A_b.  Across a wall the
Joyce-Song formula (eq. (2.6) of arXiv:2203.10617, [JS, (5.13)]) with the coefficients U of [JS, Def. 3.12] is used
verbatim, for any number of factors.

All computations are done along one vertical line b = b0: J(v, b0, h, side) is the invariant just above (side=+1)
or just below (side=-1) the point (b0, h).  It equals J_inf(v) (large volume limit along b = b0) plus the jumps
across all walls of v crossing {b0} x (h, oo).  The walls and the factors are enumerated from the necessary
conditions (i) both factors lie in A_b along the whole wall, (ii) Delta >= 0 and sqrt(Delta_1)+sqrt(Delta_2) <=
sqrt(Delta), (iii) the BMT inequality for both factors along the whole wall.  Factor invariants are computed
recursively (Delta strictly decreases).
"""
import math, itertools
from fractions import Fraction as Fr
from functools import lru_cache
import sympy as sp
import mpmath as mpm

mpm.mp.dps = 40

KAPPA = 1                     # H^3
C2X = 34                      # c2(X).H


def set_cy(kappa, c2x):
    global KAPPA, C2X
    KAPPA, C2X = kappa, c2x


def nrm(v):
    """normalised class (r, c, s/kappa, d/kappa)."""
    r, c, s, d = v
    return (r, c, s / KAPPA, d / KAPPA)


# ------------------------------------------------------------------ lattice
def V(r, c, s, d):
    return (Fr(r), Fr(c), Fr(s), Fr(d))

def add(u, v): return tuple(a + b for a, b in zip(u, v))
def sub(u, v): return tuple(a - b for a, b in zip(u, v))
def neg(u): return tuple(-a for a in u)
def smul(k, u): return tuple(k * a for a in u)

def in_lattice(v):
    r, c, s, d = v
    return (r.denominator == 1 and c.denominator == 1 and (s - KAPPA * c / 2).denominator == 1
            and (d - KAPPA * c / 6).denominator == 1)

def chi(u, v):
    r1, c1, s1, d1 = u; r2, c2, s2, d2 = v
    x = r1 * d2 - r2 * d1 + c2 * s1 - c1 * s2 + Fr(C2X, 12) * (r1 * c2 - r2 * c1)
    assert x.denominator == 1, (u, v, x)
    return int(x)

def Delta(v):
    r, c, s, d = v
    return c * c - 2 * r * s / KAPPA

def ch1b(v, b):
    return v[1] - b * v[0]

def Bhalf(v, b, w):
    r, c, s, d = nrm(v)
    return Delta(v) * w + (3 * r * d - c * s) * b + (2 * s * s - 3 * c * d)

def twist(v, k):
    """v . e^{kH}"""
    r, c, s, d = v
    k = Fr(k)
    K = KAPPA
    return (r, c + k * r, s + K * (k * c + k * k * r / 2), d + k * s + K * (k * k * c / 2 + k ** 3 * r / 6))

def chO(k): return twist(V(1, 0, 0, 0), k)


# ------------------------------------------------------------------ exact tests on a chord
class Line:
    """w = A + g b, intersected with U = {w > b^2/2}: chord b = g -+ sqrt(D), D = g^2 + 2A."""
    __slots__ = ("A", "g", "D", "lo", "hi")
    def __init__(self, A, g):
        self.A, self.g = Fr(A), Fr(g)
        self.D = self.g * self.g + 2 * self.A
        if self.D > 0:
            sq = mpm.sqrt(mpm.mpf(self.D.numerator) / self.D.denominator)
            gg = mpm.mpf(self.g.numerator) / self.g.denominator
            self.lo, self.hi = gg - sq, gg + sq
        else:
            self.lo = self.hi = None
    def key(self): return (self.A, self.g)
    def height(self, b): return self.A + self.g * b
    def __repr__(self): return f"Line(w={self.A}+({self.g})b)"

def nonneg_on_chord(L, alpha, beta):
    """alpha*b + beta >= 0 at both chord endpoints b = g -+ sqrt(D) (exact)."""
    m = alpha * L.g + beta
    if m < 0: return False
    return m * m >= alpha * alpha * L.D

def line_through(P, Q):
    (b1, w1), (b2, w2) = P, Q
    if b1 == b2: return None
    g = (w2 - w1) / (b2 - b1)
    return Line(w1 - g * b1, g)

def wall_line(v, gam):
    """the numerical wall of v defined by the sub-class gam (None if not a wall)."""
    r, c, s, d = nrm(v); r1, c1, s1, d1 = nrm(gam)
    if r != 0 and r1 != 0:
        if c1 * r == c * r1: return None          # same slope mu: vertical or not a wall
        return line_through((c / r, s / r), (c1 / r1, s1 / r1))
    if r != 0 and r1 == 0:
        if c1 == 0: return None
        g = s1 / c1
        return Line(s / r - g * c / r, g)
    if r == 0 and r1 != 0:
        g = s / c
        return Line(s1 / r1 - g * c1 / r1, g)
    return None

def on_line(L, gam):
    r, c, s, d = nrm(gam)
    if r != 0: return s / r == L.A + L.g * c / r
    return c != 0 and s == L.g * c


# ------------------------------------------------------------------ large volume invariants
class Data:
    """J_inf for each class type; unknown ones are returned as sympy symbols (recorded in self.unknown)."""
    def __init__(self, src, ti_rule=None):
        self.src = src           # data module (x10data)
        set_cy(src.KAPPA, src.C2)
        self.unknown = {}
        self.ti_rule = ti_rule
    def sym(self, name):
        s = sp.Symbol(name)
        self.unknown[name] = s
        return s
    def Jinf(self, v):
        r, c, s, d = v
        src = self.src
        try:
            K = src.KAPPA
            if r == 1:
                Q = K * c * c / 2 - s; m = K * c ** 3 / 6 - c * Q - d
                assert Q.denominator == 1 and m.denominator == 1
                try:
                    return sp.Integer(src.DT(int(Q), int(m)))
                except src.Unknown:
                    # DT = sum_k M_k PT(Q, m-k): keep the unknown PT invariants as symbols
                    Q, m = int(Q), int(m); lo = -src.castelnuovo(Q)
                    M = src.macmahon_chi(m - lo)
                    tot = sp.Integer(0)
                    for k in range(0, m - lo + 1):
                        try: p = sp.Integer(src.PT(Q, m - k))
                        except src.Unknown: p = self.sym(f"PT{(Q, m - k)}")
                        tot += M[k] * p
                    return tot
            if r == -1:
                Q = s + K * c * c / 2; m = -d - c * s - K * c ** 3 / 3
                assert Q.denominator == 1 and m.denominator == 1
                return sp.Integer(src.PT(int(Q), int(m)))
            if r == 0:
                # D4-D2-D0 charge: qhat0 = d - s^2/(2 kappa c) + c2.H c/24, mu = -s - kappa c^2/2 mod kappa c
                if c <= 0: raise ValueError(v)
                qh = d - s * s / (2 * K * c) + Fr(src.C2 * c, 24)
                if qh > Fr(K * c ** 3 + src.C2 * c, 24): return sp.Integer(0)
                mu = int(-s - K * c * c / 2) % int(K * c)
                mu = min(mu, int(K * c) - mu)                 # Omega_{r,mu} = Omega_{r,-mu} (derived duality)
                if c == 1:
                    return sp.Integer(src.Omega1(mu, qh))
                if c == 2:
                    x = src.Omega2bar(mu, qh)
                    return sp.Rational(x.numerator, x.denominator)
                return self.sym(f"Om{int(c)}[qh={qh},mu={mu}]")
                raise ValueError(v)
        except src.Unknown as e:
            a = e.args[0]
            return self.sym(a[0] if len(a) == 1 else f"{a[0]}{a[1:]}")
        # |rank| >= 2: normalise by a twist
        if abs(r) == 2:
            sgn = 1 if r > 0 else -1
            w = v if r > 0 else neg(v)
            k = -(w[1] // 2)                          # c -> c mod 2
            w = twist(w, k)
            if w[1] == 0 and Delta(w) == 0:
                if w == smul(2, V(1, 0, 0, 0)): return sp.Rational(1, 4)
                if sgn > 0 and w == V(2, 0, 0, -1) and self.ti_rule is not None:
                    # tilt-semistable sheaves of class 2[O]-[pt]: no Gieseker-semistable ones; J_ti from the
                    # Gieseker->tilt Joyce-Song formula with the factors O, I_p (equal tilt slope):
                    #   ti_rule = 'half': coefficient (1/2)(-1)^{chi+1}chi (JS U-coefficients onto a wall),
                    #   ti_rule = 'full': coefficient (-1)^{chi+1}chi (as printed at the end of Sec. 6 of 2203.10617)
                    x = chi(V(1, 0, 0, 0), V(1, 0, 0, -1))
                    c = sp.Integer((-1) ** ((x + 1) % 2) * x) * self.src.DT(0, 1)
                    return c / 2 if self.ti_rule == "half" else c
            tag = "J2" if w[1] == 1 else "J2e"
            if sgn < 0: tag = "Jm2" if w[1] == 1 else "Jm2e"
            return self.sym(f"{tag}[{w[2]},{w[3]}]")
        if r != 0 and Delta(v) == 0 and v == smul(r, chO(c / r)):
            return sp.Rational(1, int(r * r))
        # |rank| >= 3: J is invariant under twists; name the class by its twist with 0 <= ch1/H < |rank|
        k = -(c // r) if r > 0 else c // abs(r)
        w = twist(v, k) if k else v
        return self.sym(f"J{int(r)}[{w[1]},{w[2]},{w[3]}]")


# ------------------------------------------------------------------ Joyce-Song coefficients
def _comps(q):
    """compositions of q: lists of block sizes."""
    for cuts in itertools.product((0, 1), repeat=q - 1):
        sizes, cur = [], 1
        for x in cuts:
            if x: sizes.append(cur); cur = 1
            else: cur += 1
        sizes.append(cur)
        yield sizes

def js_coefficient(alphas, b0):
    """coefficient of prod_i J_{w+}(alpha_i) in J_{w-}(sum alpha_i), Joyce-Song (5.13), at a wall crossed
    downwards at b = b0 (all alpha_i on the wall)."""
    q = len(alphas)
    rho = [a[0] / ch1b(a, b0) for a in alphas]
    def rho_of(vs):
        R = sum(v[0] for v in vs); K = sum(ch1b(v, b0) for v in vs)
        return R / K
    # tau1 = above (key -rho), tau2 = below (key +rho)
    tot_rho = rho_of(alphas)
    def S(blocks):
        k = len(blocks); r = 0
        for i in range(k - 1):
            t1i, t1j = -rho_of(blocks[i]), -rho_of(blocks[i + 1])
            left = [x for bl in blocks[:i + 1] for x in bl]; right = [x for bl in blocks[i + 1:] for x in bl]
            t2l, t2r = rho_of(left), rho_of(right)
            if t1i <= t1j and t2l > t2r: r += 1
            elif t1i > t1j and t2l <= t2r: pass
            else: return 0
        return (-1) ** r
    U = Fr(0)
    for sizes in _comps(q):
        blocks, pos, ok = [], 0, True
        for sz in sizes:
            bl = list(range(pos, pos + sz)); pos += sz
            if len(set(rho[i] for i in bl)) != 1: ok = False; break
            blocks.append(bl)
        if not ok: continue
        t = len(blocks)
        fac = Fr(1)
        for bl in blocks: fac /= math.factorial(len(bl))
        bcls = [[alphas[i] for i in bl] for bl in blocks]
        for gs in _comps(t):
            groups, p0, ok = [], 0, True
            for sz in gs:
                grp = bcls[p0:p0 + sz]; p0 += sz
                if rho_of([x for bl in grp for x in bl]) != tot_rho: ok = False; break
                groups.append(grp)
            if not ok: continue
            p = len(groups)
            prodS = 1
            for grp in groups:
                prodS *= S([[x for x in bl] for bl in grp]) if len(grp) > 1 else 1
                if prodS == 0: break
            if prodS == 0: continue
            U += Fr((-1) ** (p - 1), p) * prodS * fac
    if U == 0: return Fr(0)
    # sum over trees of prod chi(alpha_i, alpha_j) (i<j): matrix-tree theorem
    W = [[0] * q for _ in range(q)]
    sgn = 0
    for i in range(q):
        for j in range(i + 1, q):
            x = chi(alphas[i], alphas[j]); W[i][j] = W[j][i] = x; sgn += x
    if q == 1: T = 1
    else:
        L = sp.Matrix(q - 1, q - 1, lambda i, j: (sum(W[i]) if i == j else -W[i][j]))
        T = int(L.det())
    return Fr((-1) ** ((q - 1 + sgn) % 2), 2 ** (q - 1)) * U * T


# ------------------------------------------------------------------ the engine
def isqrt_le(a, b, c):
    """sqrt(a) + sqrt(b) <= sqrt(c) for rationals a, b, c >= 0."""
    e = c - a - b
    return e >= 0 and 4 * a * b <= e * e

def frange_int(lo, hi):
    return range(math.ceil(lo), math.floor(hi) + 1)

def to_mpf(x): return mpm.mpf(x.numerator) / x.denominator


class Engine:
    def __init__(self, data, b0, verbose=False, max_parts=8):
        self.data, self.b0, self.verbose = data, Fr(b0), verbose
        self.max_parts = max_parts
        self.cache = {}
        self.wallcache = {}
        self.jumpcache = {}
        self.log = []

    # ---- d-bound for a part with ch<=2 = (r,c,s) on a wall L from BMT along the wall (None = excluded)
    def d_upper(self, L, r, c, s):
        s = s / KAPPA                                   # normalised; the bound on d/kappa is rescaled below
        Dl = c * c - 2 * r * s
        bound = None
        for be in (L.lo, L.hi):
            ke = to_mpf(c) - to_mpf(r) * be
            we = be * be / 2
            num = to_mpf(Dl) * we - to_mpf(c * s) * be + 2 * to_mpf(s * s)
            if ke > mpm.mpf(10) ** -30:
                ub = num / (3 * ke)
                bound = ub if bound is None else min(bound, ub)
            else:
                if num < -mpm.mpf(10) ** -25: return "excluded"
        return None if bound is None else bound * KAPPA

    def bmt_ok(self, L, v):
        r, c, s, d = nrm(v)
        Dl = Delta(v)
        alpha = Dl * L.g + 3 * r * d - c * s
        beta = Dl * L.A + 2 * s * s - 3 * c * d
        return nonneg_on_chord(L, alpha, beta)

    def heart_ok(self, L, gam, v):
        """0 <= ch1^b(gam) <= ch1^b(v) on the closed chord, >0 and < at b0."""
        b0 = self.b0
        k0 = ch1b(gam, b0)
        if not (0 < k0 < ch1b(v, b0)): return False
        if not nonneg_on_chord(L, -gam[0], gam[1]): return False
        rest = sub(v, gam)
        return nonneg_on_chord(L, -rest[0], rest[1])

    def d_values(self, L, r, c, s):
        """admissible ch3 values: d in c/6 + Z with BMT along L; returns (dmax_exact_check_fn, upper float)."""
        ub = self.d_upper(L, r, c, s)
        return ub

    # ---- enumerate the walls of v crossing {b0} x (h_low, oo)
    def walls(self, v, h_low, inclusive):
        key = (v, h_low, inclusive)
        if key in self.wallcache: return self.wallcache[key]
        b0 = self.b0
        r, c, s, d = v
        Dv = Delta(v)
        out = {}
        if Dv <= 0:
            self.wallcache[key] = []; return []
        # L0: the line of v-walls through (b0, h_low)
        K = KAPPA
        if r != 0:
            L0 = line_through((c / r, s / (K * r)), (b0, h_low))
        else:
            g = s / (K * c); L0 = Line(h_low - g * b0, g)
        assert L0.D > 0 and L0.lo < to_mpf(b0) < L0.hi, (v, h_low, L0)
        eps = mpm.mpf(10) ** -12
        blo = Fr(str(mpm.nstr(L0.lo + eps, 15))); bhi = Fr(str(mpm.nstr(L0.hi - eps, 15)))
        blo = min(blo, b0); bhi = max(bhi, b0)
        pts = [blo, b0, bhi]
        M = max(ch1b(v, b) for b in pts)
        Rmax = math.floor(M / (bhi - blo)) + 1
        for r1 in range(-Rmax, Rmax + 1):
            clo = max(b * r1 for b in pts); chi_ = min(b * r1 + ch1b(v, b) for b in pts)
            for c1 in frange_int(clo, chi_):
                c1 = Fr(c1)
                if not (0 < c1 - b0 * r1 < ch1b(v, b0)): continue
                # range of s1
                if r1 != 0:
                    a1, a2 = K * (c1 * c1 - Dv) / (2 * r1), K * c1 * c1 / (2 * r1)
                    slo, shi = min(a1, a2), max(a1, a2)
                elif r != 0:
                    if c1 * c1 > Dv: continue
                    # Delta(v-gam) = (c-c1)^2 - 2 r (s - s1)/kappa in [0, Dv]
                    a1 = s - K * ((c - c1) ** 2) / (2 * r); a2 = s - K * ((c - c1) ** 2 - Dv) / (2 * r)
                    slo, shi = min(a1, a2), max(a1, a2)
                else:
                    continue
                off = K * c1 / 2
                for k in frange_int(slo - off, shi - off):
                    s1 = off + k
                    gam2 = (Fr(r1), c1, s1)
                    D1 = c1 * c1 - 2 * r1 * s1 / K
                    rest2 = (r - r1, c - c1, s - s1)
                    D2 = rest2[1] ** 2 - 2 * rest2[0] * rest2[2] / K
                    if D1 < 0 or D2 < 0 or not isqrt_le(D1, D2, Dv): continue
                    L = wall_line(v, (Fr(r1), c1, s1, Fr(0)))
                    if L is None or L.D <= 0: continue
                    h = L.height(b0)
                    if h < h_low or (h == h_low and not inclusive): continue
                    if not (L.lo < to_mpf(b0) < L.hi): continue
                    gam0 = (Fr(r1), c1, s1, Fr(0))
                    if not self.heart_ok(L, gam0, v): continue
                    # BMT: d1 <= U1 and d - d1 <= U2
                    U1 = self.d_upper(L, Fr(r1), c1, s1)
                    U2 = self.d_upper(L, rest2[0], rest2[1], rest2[2])
                    if U1 == "excluded" or U2 == "excluded": continue
                    lo_d = -mpm.inf if U2 is None else to_mpf(d) - U2
                    hi_d = mpm.inf if U1 is None else U1
                    if lo_d > hi_d + mpm.mpf(10) ** -20: continue
                    if U1 is None or U2 is None:
                        ok = True
                    else:
                        ok = False
                        doff = K * c1 / 6
                        for kk in frange_int(float(lo_d - to_mpf(doff)) - 1, float(hi_d - to_mpf(doff)) + 1):
                            d1 = doff + kk
                            g1 = (Fr(r1), c1, s1, d1)
                            if self.bmt_ok(L, g1) and self.bmt_ok(L, sub(v, g1)): ok = True; break
                    if ok:
                        out[L.key()] = L
        res = sorted(out.values(), key=lambda L: -L.height(b0))
        self.wallcache[key] = res
        return res

    # ---- on-wall parts and decompositions
    def parts_on_wall(self, v, L):
        """ch<=2 triples (r,c,s) of possible factors on the wall L of v."""
        b0 = self.b0
        r, c, s, d = v
        Dv = Delta(v)
        W = L.hi - L.lo
        K = max(to_mpf(ch1b(v, Fr(0))) - to_mpf(r) * x for x in (L.lo, L.hi))
        Rmax = int(mpm.floor(K / W)) + 1
        res = []
        for r1 in range(-Rmax, Rmax + 1):
            lo = max(to_mpf(r1) * x for x in (L.lo, L.hi)); hi = min(to_mpf(r1) * x + to_mpf(c) - to_mpf(r) * x for x in (L.lo, L.hi))
            for c1 in range(int(mpm.floor(lo)) - 1, int(mpm.ceil(hi)) + 2):
                c1 = Fr(c1)
                if r1 != 0:
                    s1 = KAPPA * (L.A * r1 + L.g * c1)
                else:
                    if c1 == 0: continue
                    s1 = KAPPA * L.g * c1
                if (s1 - KAPPA * c1 / 2).denominator != 1: continue
                g = (Fr(r1), c1, s1, Fr(0))
                if not self.heart_ok(L, g, v): continue
                D1 = c1 * c1 - 2 * r1 * s1 / KAPPA
                if D1 < 0 or D1 > Dv: continue
                ub = self.d_upper(L, Fr(r1), c1, s1)
                if ub == "excluded": continue
                res.append((Fr(r1), c1, s1, ub))
        return res

    def decompositions(self, v, L):
        """multisets of full classes (each on L, in the heart, BMT along L) summing to v, with >= 2 parts."""
        b0 = self.b0
        parts = self.parts_on_wall(v, L)
        parts.sort(key=lambda p: (ch1b(p, b0), p[0], p[2]))
        target = v[:3]
        Dv = Delta(v)
        found = []
        def rec(start, rem, chosen):
            if rem == (0, 0, 0):
                if len(chosen) >= 2: found.append(list(chosen))
                return
            if len(chosen) >= self.max_parts: return
            for i in range(start, len(parts)):
                p = parts[i]
                if ch1b(p, b0) > ch1b(rem + (0,), b0): continue
                rem2 = (rem[0] - p[0], rem[1] - p[1], rem[2] - p[2])
                chosen.append(p); rec(i, rem2, chosen); chosen.pop()
        rec(0, target, [])
        # distribute ch3
        out = []
        for ms in found:
            if len(ms) < 2: continue
            ubs = [p[3] for p in ms]
            if any(u is None for u in ubs):
                raise RuntimeError(("unbounded ch3 for a part", v, L, ms))
            n = len(ms)
            offs = [KAPPA * p[1] / 6 for p in ms]
            maxk = [int(mpm.floor(ubs[i] - to_mpf(offs[i]) + mpm.mpf(10) ** -20)) for i in range(n)]
            # sum d_i = d -> sum k_i = d - sum offs
            K = v[3] - sum(offs)
            assert K.denominator == 1
            K = int(K)
            def dist(i, remk, ks):
                if i == n - 1:
                    if remk <= maxk[i]:
                        yield ks + [remk]
                    return
                rest_max = sum(maxk[i + 1:])
                for k in range(remk - rest_max, maxk[i] + 1):
                    yield from dist(i + 1, remk - k, ks + [k])
            for ks in dist(0, K, []):
                cls = [(ms[i][0], ms[i][1], ms[i][2], offs[i] + ks[i]) for i in range(n)]
                if all(self.bmt_ok(L, g) for g in cls):
                    out.append(tuple(sorted(cls)))
        return sorted(set(out))

    def jump(self, v, L):
        """J_{w-}(v) - J_{w+}(v) at the wall L crossed at b = b0."""
        key = (v, L.key())
        if key in self.jumpcache: return self.jumpcache[key]
        h = L.height(self.b0)
        tot = sp.Integer(0)
        terms = []
        for ms in self.decompositions(v, L):
            Js = {}
            zero = False
            for g in set(ms):
                Js[g] = self.J(g, h, +1)
                if Js[g] == 0: zero = True; break
            if zero: continue
            coef = Fr(0)
            for perm in set(itertools.permutations(ms)):
                coef += js_coefficient(list(perm), self.b0)
            if coef == 0: continue
            term = sp.Rational(coef.numerator, coef.denominator)
            for g in ms: term = term * Js[g]
            tot += term
            terms.append((ms, coef, {g: Js[g] for g in Js}))
        tot = sp.expand(tot)
        self.jumpcache[key] = (tot, terms)
        return tot, terms

    def J(self, v, h, side):
        """J_{b0, h +- 0}(v)."""
        key = (v, h, side)
        if key in self.cache: return self.cache[key]
        b0 = self.b0
        res = sp.Integer(0)
        if ch1b(v, b0) > 0 and Delta(v) >= 0 and h > b0 * b0 / 2:
            B = Bhalf(v, b0, h)
            dead = B < 0 or (side < 0 and B == 0 and Delta(v) > 0)
            if not dead:
                res = self.data.Jinf(v)
                if Delta(v) > 0:
                    for L in self.walls(v, h, inclusive=(side < 0)):
                        res += self.jump(v, L)[0]
                res = sp.expand(res)
        self.cache[key] = res
        return res

    def total(self, v, h_low):
        """J_inf(v) + all jumps across walls above (b0, h_low), without the BMT shortcut at the top level."""
        res = self.data.Jinf(v)
        report = []
        for L in self.walls(v, h_low, inclusive=False):
            jv, terms = self.jump(v, L)
            report.append((L, jv, terms))
            res += jv
        return sp.expand(res), report


def bmt_line(v):
    """ell_f(v): B_{b,w}(v) = 0 as w = A + g b (requires Delta(v) > 0)."""
    r, c, s, d = nrm(v)
    Dl = Delta(v)
    return Line(-(2 * s * s - 3 * c * d) / Dl, -(3 * r * d - c * s) / Dl)

def bottom_point(v, b0=None, den=8):
    """a rational b0 inside the chord of ell_f(v) where v is in A_b0, and a height h_low strictly between the
    parabola and ell_f(v) at b0 (so that the region just below is empty by BMT)."""
    if Delta(v) <= 0: return None
    L = bmt_line(v)
    if L.D <= 0: return None
    lo, hi = L.lo, L.hi
    if b0 is None:
        cands = []
        for k in range(int(mpm.floor(lo * den)) - 1, int(mpm.ceil(hi * den)) + 2):
            b = Fr(k, den)
            if lo < to_mpf(b) < hi and ch1b(v, b) > 0: cands.append(b)
        if not cands: return None
        mid = (lo + hi) / 2
        b0 = min(cands, key=lambda b: (abs(to_mpf(b) - mid), b.denominator))
    b0 = Fr(b0)
    hf = L.height(b0); hp = b0 * b0 / 2
    if not hf > hp: return None
    return b0, (hf + hp) / 2
