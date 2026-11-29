"""
Fast local evaluation of ring polynomials (P^(g), or the reduced coefficients Zbar_n of reduced.py) at a point.

P = sum_k c_k(z) g^k with c_k = N_k(z) / (Delta_1^e1 Delta_2^e2) and g^k a monomial in the generators.
  * Terms are grouped by (e1, e2): the series of 1/(Delta_1^e1 Delta_2^e2) multiplies each group once, not each term.
  * Within a group, P_e = sum_k N_k g^k is evaluated by a nested Horner scheme over the generators
    (P_e = sum_d g_v^d P_{e,d}(remaining generators), with cached powers of g_v): one series product per node of the
    exponent tree instead of one per generator factor of every term.
  * All bivariate products are done by Kronecker substitution: a series sum_{j, i<na} c_ji a^i b^(v+j) is packed into
    one univariate polynomial sum c_ji x^(i + j S), S = 2 na - 1 (integer polynomial and common denominator), so that
    a product is a single FLINT polynomial product (followed by discarding the a^i, i >= na) instead of ~L^2/2
    products of polynomials in a.
  * Numerators N(z1, z2) are evaluated from the structure z1 = b^p1 A1(a), z2 = b^t0 (B0(a) + b B1(a)) of the charts
    (exact in b), by products of polynomials in a only.
The result is a Ser2 with the same absolute precision rules as Ser2.__mul__ / __add__ (precision is tracked exactly;
coefficients beyond it raise in Ser2.coef).
"""
from math import comb as binomial
from flint import fmpq, fmpz, fmpq_poly, fmpz_poly
from series2 import Ser2


class KSer:
    """Kronecker-packed truncated Laurent series in (a, b): coefficient of a^i b^(v+j) at x^(i + j S), stored as an
    integer polynomial n and a common denominator d (so that discarding the a^i, i >= na, only touches integers)."""
    __slots__ = ("n", "d", "v", "nb", "na", "S")

    def __init__(self, n, d, v, nb, na, S):
        self.n, self.d, self.v, self.nb, self.na, self.S = n, d, v, nb, na, S

    @staticmethod
    def from_fmpq(p, v, nb, na, S):
        return KSer(p.numer(), p.denom(), v, nb, na, S)

    @staticmethod
    def from_ser(s, na, S):
        L = s.nb - s.v
        co = []
        for j in range(L):
            q = s.c[j] if j < len(s.c) else None
            cj = q.coeffs()[:na] if q is not None else []
            co.extend(cj)
            if j < L - 1:
                co.extend([0] * (S - len(cj)))
        return KSer.from_fmpq(fmpq_poly(co), s.v, s.nb, na, S).strip()

    def to_ser(self):
        L = self.nb - self.v
        co = self.n.coeffs()
        S, na, d = self.S, self.na, self.d
        c = [fmpq_poly(fmpz_poly(co[j * S: j * S + na]), d) for j in range(max(L, 0))]
        return Ser2(c, self.v, na, self.nb)

    def _new(self, n, d, v, nb):
        """canonical form: remove the common content of n and d."""
        if n.is_zero():
            return KSer(n, fmpz(1), v, nb, self.na, self.S)
        g = n.content().gcd(d)
        if g != 1:
            n, d = n // g, d // g
        if d < 0:
            n, d = -n, -d
        return KSer(n, d, v, nb, self.na, self.S)

    def strip(self):
        """raise v past vanishing leading b-slots."""
        n = self.n
        if n.is_zero():
            return KSer(n, fmpz(1), self.nb, self.nb, self.na, self.S)
        co = n.coeffs()
        k = 0
        while co[k] == 0:
            k += 1
        j = k // self.S
        if j == 0:
            return self
        return KSer(n.right_shift(j * self.S), self.d, self.v + j, self.nb, self.na, self.S)

    def _mask(self, n, L):
        """drop x^(i + j S) with i >= na or j >= L."""
        co = n.coeffs()
        S, na = self.S, self.na
        m = min(len(co), L * S)
        out = []
        for j in range(0, m, S):
            out.extend(co[j: min(j + na, m)])
            if j + S < m:
                out.extend([0] * (S - na))
        return fmpz_poly(out)

    def __mul__(self, o):
        # as in Ser2.__mul__: vanishing leading b-slots carry no information, drop them before the precision count
        if self.n.truncate(self.S).is_zero():
            self = self.strip()
        if o.n.truncate(o.S).is_zero():
            o = o.strip()
        v = self.v + o.v
        nb = min(self.nb + o.v, o.nb + self.v)
        L = nb - v
        if self.n.is_zero() or o.n.is_zero() or L <= 0:
            return KSer(fmpz_poly(), fmpz(1), min(v, nb), nb, self.na, self.S)
        n = self.n.mul_low(o.n, L * self.S)
        return self._new(self._mask(n, L), self.d * o.d, v, nb)

    def scale(self, x):
        x = fmpq(x)
        return self._new(self.n * x.p, self.d * x.q, self.v, self.nb)

    def __neg__(self):
        return KSer(-self.n, self.d, self.v, self.nb, self.na, self.S)

    def __sub__(self, o):
        return self + (-o)

    def __add__(self, o):
        v = min(self.v, o.v)
        nb = min(self.nb, o.nb)
        a = self.n.left_shift((self.v - v) * self.S) if self.v > v else self.n
        b = o.n.left_shift((o.v - v) * self.S) if o.v > v else o.n
        g = self.d.gcd(o.d)
        s = a * (o.d // g) + b * (self.d // g)
        L = nb - v
        if s.length() > L * self.S:
            s = s.truncate(L * self.S)
        return self._new(s, self.d // g * o.d, v, nb)


class FastEval:
    """Evaluator of RP polynomials at a point (ConifoldPoint, RegularPoint, bcov.LocalPoint)."""

    def __init__(self, pt, ngen=8):
        self.pt = pt
        self.ev = pt.ev
        gv = pt.gvals
        self.na = min(s.na for s in gv[:ngen])
        self.S = 2 * self.na - 1
        self.g = [KSer.from_ser(s.truncate(na=self.na), self.na, self.S) for s in gv[:ngen]]
        self.pows = {}
        self.inv = {}
        self.zs = self._zstruct()
        self._bqc, self._mc = {}, {}
        self._bpw = [[fmpq_poly([1])], [fmpq_poly([1])]]
        self._apw = [fmpq_poly([1])]

    def k(self, s):
        return KSer.from_ser(s.truncate(na=self.na), self.na, self.S)

    def gpow(self, v, d):
        key = (v, d)
        if key not in self.pows:
            self.pows[key] = self.g[v] if d == 1 else self.gpow(v, d - 1) * self.g[v]
        return self.pows[key]

    def invpow(self, e):
        """1/(Delta_1^e1 Delta_2^e2), built from the packed 1/Delta_a (cached)."""
        e = tuple(e)
        if e == (0, 0):
            return None
        if e not in self.inv:
            if e in ((1, 0), (0, 1)):
                self.inv[e] = self.k(self.ev.inv[0 if e == (1, 0) else 1])
            elif e[1] > 0:
                self.inv[e] = self.invpow((e[0], e[1] - 1)) * self.invpow((0, 1))
            else:
                self.inv[e] = self.invpow((e[0] - 1, 0)) * self.invpow((1, 0))
        return self.inv[e]

    # ------------------------------------------------------------ numerators N(z1, z2)
    def _zstruct(self):
        """In all our charts z1 = b^p1 A1(a) and z2 = b^t0 (B0(a) + b B1(a)) (B1 = 0, or p1 = 0), exactly in b.
        Returns (p1, A1, t0, [B0, (B1)]) truncated mod a^na, or None (then the generic Horner evaluation is used)."""
        na = self.na

        def slots(z):
            if isinstance(z, fmpq_poly):
                return {0: z}
            s = z.strip()
            return {s.v + k: p for k, p in enumerate(s.c) if not p.is_zero()}
        z1, z2 = getattr(self.ev, "z1", None), getattr(self.ev, "z2", None)
        if z1 is None or z2 is None:
            return None
        s1, s2 = slots(z1), slots(z2)
        t = sorted(s2)
        if len(s1) != 1 or not (len(t) == 1 or (len(t) == 2 and t[1] == t[0] + 1)):
            return None
        (p1, A1), = s1.items()
        if p1 != 0 and len(t) == 2:
            return None
        return p1, A1.truncate(na), t[0], [s2[x].truncate(na) for x in t]

    def _bq(self, j, k):
        """C(j, k) B0^(j-k) B1^k mod a^na."""
        key = (j, k)
        if key not in self._bqc:
            B = self.zs[3]
            pw = self._bpw
            for m in range(2):
                while len(pw[m]) <= j:
                    pw[m].append(pw[m][-1].mul_low(B[m] if m < len(B) else fmpq_poly(), self.na))
            self._bqc[key] = pw[0][j - k].mul_low(pw[1][k], self.na) * binomial(j, k)
        return self._bqc[key]

    def _mij(self, i, j):
        """A1^i B0^j mod a^na (single-slot z1, z2)."""
        key = (i, j)
        if key not in self._mc:
            A1 = self.zs[1]
            while len(self._apw) <= i:
                self._apw.append(self._apw[-1].mul_low(A1, self.na))
            self._mc[key] = self._apw[i].mul_low(self._bq(j, 0), self.na)
        return self._mc[key]

    def _num(self, n):
        """series of a numerator polynomial N(z1, z2) (no denominator), exact in b."""
        if self.zs is None:
            return self.k(self.ev.poly_dict(n.to_dict()) if hasattr(self.ev, "poly_dict") else self.ev.poly(n))
        p1, A1, t0, B = self.zs
        na = self.na
        d = n.to_dict()
        sl = {}
        if p1 == 0:
            byj = {}
            for (i, j), c in d.items():
                byj.setdefault(j, {})[i] = c
            for j, ci in byj.items():
                acc = fmpq_poly()
                for i in range(max(ci), -1, -1):
                    if not acc.is_zero():
                        acc = acc.mul_low(A1, na)
                    if i in ci:
                        acc = acc + ci[i]
                for k in range(len(B) and (j + 1 if len(B) == 2 else 1)):
                    s = t0 * j + k
                    q = acc.mul_low(self._bq(j, k), na)
                    sl[s] = sl[s] + q if s in sl else q
        else:
            for (i, j), c in d.items():
                s = p1 * i + t0 * j
                q = self._mij(i, j) * c
                sl[s] = sl[s] + q if s in sl else q
        sl = {s: q for s, q in sl.items() if not q.is_zero()}
        if not sl:
            return KSer(fmpz_poly(), fmpz(1), self.ev.nb, self.ev.nb, na, self.S)
        v, vmax = min(sl), max(sl)
        co = []
        S = self.S
        for s in range(v, vmax + 1):
            q = sl.get(s)
            cs = q.coeffs() if q is not None else []
            co.extend(cs)
            if s < vmax:
                co.extend([0] * (S - len(cs)))
        return KSer.from_fmpq(fmpq_poly(co), v, max(self.ev.nb, vmax + 1), na, S)

    def _horner(self, terms, var):
        """terms: list of (monomial, KSer coefficient), all monomials agreeing on variables < var."""
        if var == len(self.g) or all(m[var:] == (0,) * (len(m) - var) for m, _ in terms):
            acc = None
            for _, c in terms:
                acc = c if acc is None else acc + c
            return acc
        by = {}
        for m, c in terms:
            by.setdefault(m[var], []).append((m, c))
        acc = None
        for d in sorted(by):
            sub = self._horner(by[d], var + 1)
            t = sub if d == 0 else sub * self.gpow(var, d)
            acc = t if acc is None else acc + t
        return acc

    def kval(self, P):
        """value of the RP P as a KSer."""
        groups = {}
        for m, c in P.t.items():
            groups.setdefault(c.e, []).append((m, c.n))
        acc = None
        for e, terms in groups.items():
            ks = [(m, self._num(n)) for m, n in terms]
            val = self._horner(ks, 0)
            ip = self.invpow(e)
            if ip is not None:
                val = val * ip
            acc = val if acc is None else acc + val
        return acc

    def __call__(self, P):
        acc = self.kval(P)
        return acc.to_ser() if acc is not None else None
