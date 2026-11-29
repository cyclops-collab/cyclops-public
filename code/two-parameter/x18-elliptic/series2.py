"""
Exact truncated bivariate (Laurent) series in two variables (a, b).

A Ser2 stores sum_{j >= v} b^j c_j(a) with c_j in Q[[a]] truncated mod a^na (fmpq_poly),
known modulo b^nb (absolute b-precision).  Negative v gives Laurent series in b.
At the large complex structure point we use (a, b) = (z1, z2) with v = 0.
All arithmetic is exact (python-flint).
"""
from flint import fmpq, fmpq_poly

ZERO = fmpq(0)


def _trunc(p, n):
    if p.length() <= n:
        return p
    return fmpq_poly(p.coeffs()[:n])


def poly_inv(p, n):
    """1/p mod a^n (p[0] != 0)."""
    c0 = p[0]
    if c0 == 0:
        raise ZeroDivisionError("poly_inv: zero constant term")
    inv = fmpq_poly([1 / c0])
    prec = 1
    while prec < n:
        prec = min(2 * prec, n)
        e = fmpq_poly([2]) - _trunc(p, prec).mul_low(inv, prec)
        inv = inv.mul_low(e, prec)
    return inv


class Ser2:
    __slots__ = ("v", "c", "na", "nb")

    def __init__(self, c, v=0, na=10, nb=None):
        # c: list of fmpq_poly (b^v, b^(v+1), ...)
        self.v = v
        self.na = na
        if nb is None:
            nb = v + len(c)
        self.nb = nb
        L = nb - v
        cc = [_trunc(fmpq_poly(p) if not isinstance(p, fmpq_poly) else p, na) for p in c[:L]]
        while len(cc) < L:
            cc.append(fmpq_poly())
        self.c = cc

    # ---------------------------------------------------------------- constructors
    @staticmethod
    def const(x, na, nb):
        x = fmpq(x)
        return Ser2([fmpq_poly([x])], 0, na, nb)

    @staticmethod
    def zero(na, nb, v=0):
        return Ser2([], v, na, nb)

    @staticmethod
    def a_var(na, nb):
        return Ser2([fmpq_poly([0, 1])], 0, na, nb)

    @staticmethod
    def b_var(na, nb):
        return Ser2([fmpq_poly(), fmpq_poly([1])], 0, na, nb)

    @staticmethod
    def from_apoly(p, na, nb):
        return Ser2([p], 0, na, nb)

    @staticmethod
    def from_dict(d, na, nb):
        """d[(i, j)] = coefficient of a^i b^j (j >= 0)."""
        rows = [[ZERO] * na for _ in range(nb)]
        for (i, j), x in d.items():
            if i < na and 0 <= j < nb:
                rows[j][i] = fmpq(x)
        return Ser2([fmpq_poly(r) for r in rows], 0, na, nb)

    def copy(self):
        return Ser2(list(self.c), self.v, self.na, self.nb)

    # ---------------------------------------------------------------- access
    def coef(self, i, j):
        k = j - self.v
        if k < 0:
            return ZERO
        if k >= len(self.c):
            raise ValueError("coefficient b^%d beyond precision %d" % (j, self.nb))
        if i >= self.na:
            raise ValueError("coefficient a^%d beyond precision %d" % (i, self.na))
        p = self.c[k]
        return p[i] if i < p.length() else ZERO

    def bcoef(self, j):
        """fmpq_poly coefficient of b^j."""
        k = j - self.v
        if k < 0:
            return fmpq_poly()
        if k >= len(self.c):
            raise ValueError("coefficient b^%d beyond precision %d" % (j, self.nb))
        return self.c[k]

    def __repr__(self):
        terms = []
        for k, p in enumerate(self.c):
            if not p.is_zero():
                terms.append("b^%d*(%s)" % (self.v + k, p))
        return "Ser2[v=%d,na=%d,nb=%d](%s)" % (self.v, self.na, self.nb, " + ".join(terms) or "0")

    def is_zero(self):
        return all(p.is_zero() for p in self.c)

    def valuation(self):
        for k, p in enumerate(self.c):
            if not p.is_zero():
                return self.v + k
        return None

    # ---------------------------------------------------------------- precision
    def truncate(self, na=None, nb=None):
        na = self.na if na is None else min(na, self.na)
        nb = self.nb if nb is None else min(nb, self.nb)
        return Ser2(self.c[: max(0, nb - self.v)], self.v, na, nb)

    def shift_v(self, newv):
        """Re-express with offset newv <= v (pad with zeros)."""
        if newv > self.v:
            for k in range(newv - self.v):
                if k < len(self.c) and not self.c[k].is_zero():
                    raise ValueError("shift_v would drop nonzero terms")
            return Ser2(self.c[newv - self.v:], newv, self.na, self.nb)
        return Ser2([fmpq_poly()] * (self.v - newv) + self.c, newv, self.na, self.nb)

    def strip(self):
        """Raise v past exactly-zero leading coefficients (as stored)."""
        k = 0
        while k < len(self.c) and self.c[k].is_zero():
            k += 1
        return Ser2(self.c[k:], self.v + k, self.na, self.nb)

    # ---------------------------------------------------------------- arithmetic
    def _coerce(self, o):
        if isinstance(o, Ser2):
            return o
        return Ser2.const(o, self.na, self.nb if self.nb > 0 else 1)

    def __add__(self, o):
        if not isinstance(o, Ser2):
            o = fmpq(o)
            if o == 0:
                return self
            r = self.copy()
            if r.v > 0:
                r = r.shift_v(0)
            k = -r.v
            if k < len(r.c):
                r.c[k] = r.c[k] + o
            return r
        v = min(self.v, o.v)
        nb = min(self.nb, o.nb)
        na = min(self.na, o.na)
        c = []
        for j in range(v, nb):
            p = fmpq_poly()
            if j >= self.v:
                p = p + self.c[j - self.v]
            if j >= o.v:
                p = p + o.c[j - o.v]
            c.append(p)
        return Ser2(c, v, na, nb)

    __radd__ = __add__

    def __neg__(self):
        return Ser2([-p for p in self.c], self.v, self.na, self.nb)

    def __sub__(self, o):
        if not isinstance(o, Ser2):
            return self + (-fmpq(o))
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def scale(self, x):
        x = fmpq(x)
        return Ser2([p * x for p in self.c], self.v, self.na, self.nb)

    def mul_apoly(self, q):
        """multiply by a polynomial / series in a only."""
        return Ser2([p.mul_low(q, self.na) for p in self.c], self.v, self.na, self.nb)

    def __mul__(self, o):
        if not isinstance(o, Ser2):
            return self.scale(o)
        # leading coefficients that vanish mod a^na carry no information: drop them before the
        # precision bookkeeping (all results are understood mod a^na)
        if self.c and self.c[0].is_zero():
            self = self.strip()
        if o.c and o.c[0].is_zero():
            o = o.strip()
        na = min(self.na, o.na)
        v = self.v + o.v
        nb = min(self.nb + o.v, o.nb + self.v)
        L = nb - v
        A = self.c
        B = o.c
        c = [fmpq_poly() for _ in range(max(L, 0))]
        for i in range(min(len(A), L)):
            ai = A[i]
            if ai.is_zero():
                continue
            for j in range(min(len(B), L - i)):
                bj = B[j]
                if bj.is_zero():
                    continue
                c[i + j] += ai.mul_low(bj, na)
        return Ser2(c, v, na, nb)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        if n == 0:
            return Ser2.const(1, self.na, max(self.nb - self.v, 1))
        base = self
        r = None
        while n:
            if n & 1:
                r = base if r is None else r * base
            n >>= 1
            if n:
                base = base * base
        return r

    def inv(self):
        s = self.strip()
        if not s.c:
            raise ZeroDivisionError("Ser2.inv of zero")
        f0 = s.c[0]
        g0 = poly_inv(f0, s.na)
        r = s.nb - s.v  # relative precision
        g = [g0]
        for k in range(1, r):
            acc = fmpq_poly()
            for j in range(1, k + 1):
                if j < len(s.c) and not s.c[j].is_zero():
                    acc += s.c[j].mul_low(g[k - j], s.na)
            g.append(-(acc.mul_low(g0, s.na)))
        return Ser2(g, -s.v, s.na, -s.v + r)

    def __truediv__(self, o):
        if not isinstance(o, Ser2):
            return self.scale(1 / fmpq(o))
        return self * o.inv()

    def __rtruediv__(self, o):
        return self.inv() * o

    # ---------------------------------------------------------------- derivatives
    def da(self):
        return Ser2([p.derivative() for p in self.c], self.v, self.na - 1, self.nb)

    def db(self):
        """d/db.  For v >= 0 the result starts at b^max(v-1, 0) (no fake b^-1 slot)."""
        v = self.v - 1 if self.v != 0 else 0
        out = []
        for j in range(v, self.nb - 1):
            k = j + 1 - self.v
            if 0 <= k < len(self.c) and j + 1 != 0:
                out.append(self.c[k] * (j + 1))
            else:
                out.append(fmpq_poly())
        return Ser2(out, v, self.na, self.nb - 1)

    def mul_b(self, k=1):
        """multiply by b^k (exact shift)."""
        return Ser2(self.c, self.v + k, self.na, self.nb + k)

    def theta_a(self):
        return Ser2([_theta_poly(p) for p in self.c], self.v, self.na, self.nb)

    def theta_b(self):
        return Ser2([p * (self.v + k) for k, p in enumerate(self.c)], self.v, self.na, self.nb)

    # ---------------------------------------------------------------- composition helpers
    def exp0(self):
        """exp(f) for f with zero constant term (v >= 0, f(0,0) = 0)."""
        assert self.v >= 0
        assert self.coef(0, 0) == 0 if self.v == 0 else True
        r = Ser2.const(1, self.na, self.nb)
        term = Ser2.const(1, self.na, self.nb)
        k = 1
        while True:
            term = (term * self).scale(fmpq(1, k))
            if term.is_zero():
                break
            r = r + term
            k += 1
            if k > self.na + self.nb + 2:
                break
        return r

    def log1(self):
        """log(f) for f with f(0,0) = 1."""
        assert self.v == 0 and self.coef(0, 0) == 1
        g = self - 1
        r = Ser2.zero(self.na, self.nb)
        term = Ser2.const(1, self.na, self.nb)
        k = 1
        while True:
            term = term * g
            if term.is_zero():
                break
            r = r + term.scale(fmpq((-1) ** (k + 1), k))
            k += 1
            if k > self.na + self.nb + 2:
                break
        return r


def _theta_poly(p):
    cs = p.coeffs()
    return fmpq_poly([c * i for i, c in enumerate(cs)])


def compose2(f, z1, z2):
    """f(z1, z2) for a Ser2 f (v = 0) and Ser2 values z1, z2 with no constant term."""
    # Horner in b (=z2) of polynomials in a (=z1)
    na = min(z1.na, z2.na)
    nb = min(z1.nb, z2.nb)
    # powers of z1
    pw = [Ser2.const(1, na, nb)]
    for i in range(1, f.na):
        pw.append(pw[-1] * z1)
    def apoly_at(p):
        acc = Ser2.zero(na, nb)
        for i, c in enumerate(p.coeffs()):
            if c != 0:
                acc = acc + pw[i].scale(c)
        return acc
    assert f.v >= 0, "compose2 needs a power series"
    res = Ser2.zero(na, nb)
    for k in range(len(f.c) - 1, -1, -1):
        res = res * z2 + apoly_at(f.c[k])
    for _ in range(f.v):
        res = res * z2
    return res
