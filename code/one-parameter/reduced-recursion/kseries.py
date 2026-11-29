"""
Exact arithmetic helpers.

  * NF      : elements of a number field Q(alpha) = Q[alpha]/(p(alpha)), p monic of degree k,
              given by the relation alpha^k = sum_{i<k} rel[i] alpha^i.
  * Field   : descriptor for the coefficient field (Q if k=1, Q(alpha) otherwise) used by series.
  * Ser     : truncated Laurent series over a Field with explicit precision tracking,
              built on python-flint's fmpq_poly (fast C arithmetic).

All arithmetic is exact.
"""
from flint import fmpq, fmpq_poly, fmpq_mat


def Q(a, b=1):
    return fmpq(a, b)


# --------------------------------------------------------------------------------------
# number field elements
# --------------------------------------------------------------------------------------
class NF:
    """Element sum_i c[i] alpha^i of the number field described by `field` (a Field)."""
    __slots__ = ("F", "c")

    def __init__(self, F, c):
        self.F = F
        c = [fmpq(v) for v in c]
        c += [fmpq(0)] * (F.k - len(c))
        self.c = tuple(c[: F.k])

    def __repr__(self):
        if self.F.k == 1:
            return str(self.c[0])
        return " + ".join("(%s)*al^%d" % (v, i) if i else "(%s)" % v for i, v in enumerate(self.c))

    def is_zero(self):
        return all(v == 0 for v in self.c)

    def __eq__(self, o):
        o = self.F.scalar(o)
        return self.c == o.c

    def __add__(self, o):
        o = self.F.scalar(o)
        return NF(self.F, [a + b for a, b in zip(self.c, o.c)])

    __radd__ = __add__

    def __neg__(self):
        return NF(self.F, [-a for a in self.c])

    def __sub__(self, o):
        return self + (-self.F.scalar(o))

    def __rsub__(self, o):
        return self.F.scalar(o) - self

    def __mul__(self, o):
        if not isinstance(o, NF):
            o = fmpq(o)
            return NF(self.F, [a * o for a in self.c])
        k = self.F.k
        p = [fmpq(0)] * (2 * k - 1)
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j, b in enumerate(o.c):
                p[i + j] += a * b
        return NF(self.F, self.F.reduce_list(p))

    __rmul__ = __mul__

    def mulmat(self):
        k = self.F.k
        cols = []
        for j in range(k):
            e = [0] * k
            e[j] = 1
            cols.append((self * NF(self.F, e)).c)
        return fmpq_mat(k, k, [cols[j][i] for i in range(k) for j in range(k)])

    def inverse(self):
        k = self.F.k
        if k == 1:
            return NF(self.F, [1 / self.c[0]])
        M = self.mulmat()
        rhs = fmpq_mat(k, 1, [1] + [0] * (k - 1))
        v = M.solve(rhs)
        return NF(self.F, [v[i, 0] for i in range(k)])

    def __truediv__(self, o):
        return self * self.F.scalar(o).inverse()

    def __pow__(self, n):
        r = self.F.one_scalar()
        b = self
        while n:
            if n & 1:
                r = r * b
            b = b * b
            n >>= 1
        return r


# --------------------------------------------------------------------------------------
# Field descriptors.  A "comps" object is a tuple of k fmpq_poly's, representing
# sum_i comps[i](s) * alpha^i.
# --------------------------------------------------------------------------------------
class Field:
    def __init__(self, rel=None):
        """rel: list [r_0, ..., r_{k-1}] with alpha^k = sum r_i alpha^i; None or [] -> Q."""
        rel = [fmpq(v) for v in (rel or [])]
        self.k = max(1, len(rel))
        self.rel = rel
        # reduction table: alpha^m for m = k .. 2k-2 as lists of length k
        self._pow = {}
        if self.k > 1:
            cur = list(rel)
            self._pow[self.k] = list(cur)
            for m in range(self.k + 1, 2 * self.k - 1):
                # alpha^{m} = alpha * alpha^{m-1}
                sh = [fmpq(0)] + cur[:-1]
                top = cur[-1]
                cur = [sh[i] + top * rel[i] for i in range(self.k)]
                self._pow[m] = list(cur)

    def reduce_list(self, p):
        """reduce a list of length 2k-1 (coefficients of alpha^m) to length k."""
        k = self.k
        if k == 1:
            return [p[0]]
        out = list(p[:k])
        for m in range(k, len(p)):
            if p[m] == 0:
                continue
            tab = self._pow[m]
            for i in range(k):
                out[i] += p[m] * tab[i]
        return out

    # scalars -------------------------------------------------------------------------
    def scalar(self, v):
        if isinstance(v, NF):
            if self.k == 1:
                assert all(x == 0 for x in v.c[1:]), "cannot coerce number field element"
                return v.c[0]
            if v.F is self:
                return v
            assert all(x == 0 for x in v.c[1:]), "cannot coerce number field element"
            return NF(self, [v.c[0]])
        if self.k == 1:
            return fmpq(v)
        return NF(self, [fmpq(v)])

    def comps_of(self, v):
        """components tuple of a scalar."""
        v = self.scalar(v)
        return (v,) if self.k == 1 else v.c

    def alpha(self):
        return NF(self, [0, 1])

    def scalar_components(self, v):
        return self.comps_of(v)

    def scalar_from_components(self, cs):
        if self.k == 1:
            return fmpq(cs[0])
        return NF(self, list(cs))

    def zero_scalar(self):
        return fmpq(0) if self.k == 1 else NF(self, [0])

    def one_scalar(self):
        return fmpq(1) if self.k == 1 else NF(self, [1])

    def scalar_is_zero(self, v):
        v = self.scalar(v)
        return (v == 0) if self.k == 1 else v.is_zero()

    def scalar_inv(self, v):
        v = self.scalar(v)
        return (1 / v) if self.k == 1 else v.inverse()

    # comps -----------------------------------------------------------------------------
    def zero(self):
        return tuple(fmpq_poly() for _ in range(self.k))

    def from_scalar_list(self, lst):
        cs = [self.comps_of(v) for v in lst]
        return tuple(fmpq_poly([c[i] for c in cs]) for i in range(self.k))

    def coeff(self, comps, i):
        if self.k == 1:
            c = comps[0]
            return c[i] if i < c.length() else fmpq(0)
        return NF(self, [c[i] if i < c.length() else fmpq(0) for c in comps])

    def length(self, comps):
        return max(c.length() for c in comps)

    def add(self, A, B):
        return tuple(a + b for a, b in zip(A, B))

    def sub(self, A, B):
        return tuple(a - b for a, b in zip(A, B))

    def neg(self, A):
        return tuple(-a for a in A)

    def scal(self, v, A):
        v = self.scalar(v)
        if self.k == 1:
            return (A[0] * v,)
        if all(x == 0 for x in v.c[1:]):
            return tuple(a * v.c[0] for a in A)
        k = self.k
        p = [fmpq_poly() for _ in range(2 * k - 1)]
        for i, ci in enumerate(v.c):
            if ci == 0:
                continue
            for j in range(k):
                p[i + j] = p[i + j] + A[j] * ci
        return self._reduce_polys(p)

    def _reduce_polys(self, p):
        k = self.k
        if k == 1:
            return (p[0],)
        out = list(p[:k])
        for m in range(k, len(p)):
            if p[m].is_zero():
                continue
            tab = self._pow[m]
            for i in range(k):
                if tab[i] != 0:
                    out[i] = out[i] + p[m] * tab[i]
        return tuple(out)

    def mul_low(self, A, B, n):
        k = self.k
        if k == 1:
            return (A[0].mul_low(B[0], n),)
        p = [fmpq_poly() for _ in range(2 * k - 1)]
        for i in range(k):
            if A[i].is_zero():
                continue
            for j in range(k):
                if B[j].is_zero():
                    continue
                p[i + j] = p[i + j] + A[i].mul_low(B[j], n)
        return self._reduce_polys(p)

    def truncate(self, A, n):
        return tuple(a.truncate(n) for a in A)

    def shift_left(self, A, k):
        return tuple(a.left_shift(k) for a in A)

    def shift_right(self, A, k):
        return tuple(a.right_shift(k) for a in A)

    def deriv(self, A):
        return tuple(a.derivative() for a in A)

    def is_zero(self, A):
        return all(a.is_zero() for a in A)


FQ = Field()


# --------------------------------------------------------------------------------------
# Truncated Laurent series  s^val * (c_0 + c_1 s + ... + c_{n-1} s^{n-1} + O(s^n))
# n = relative precision (number of known coefficients). n = BIG means exact (polynomial).
# --------------------------------------------------------------------------------------
BIG = 10 ** 9


class Ser:
    __slots__ = ("F", "val", "n", "comps")

    def __init__(self, F, comps, val=0, n=BIG, normalize=True):
        self.F = F
        self.comps = comps
        self.val = val
        self.n = n
        if normalize:
            self._normalize()

    @staticmethod
    def from_list(F, lst, val=0, n=None):
        comps = F.from_scalar_list(lst)
        if n is None:
            n = len(lst)
        return Ser(F, comps, val, n)

    @staticmethod
    def const(F, v):
        return Ser(F, F.from_scalar_list([v]), 0, BIG)

    @staticmethod
    def poly(F, lst):
        return Ser(F, F.from_scalar_list(lst), 0, BIG)

    @staticmethod
    def zero(F, absprec):
        return Ser(F, F.zero(), absprec, 0, normalize=False)

    def _normalize(self):
        F = self.F
        if self.n <= 0:
            self.n = 0
            self.comps = F.zero()
            return
        if F.is_zero(self.comps):
            self.val += (self.n if self.n < BIG else 0)
            self.n = 0 if self.n < BIG else BIG
            self.comps = F.zero()
            return
        i = 0
        while F.scalar_is_zero(F.coeff(self.comps, i)):
            i += 1
        if i > 0:
            self.comps = F.shift_right(self.comps, i)
            self.val += i
            if self.n < BIG:
                self.n -= i
        if self.n < BIG and F.length(self.comps) > self.n:
            self.comps = F.truncate(self.comps, self.n)

    @property
    def absprec(self):
        return BIG if self.n >= BIG else self.val + self.n

    def copy(self):
        return Ser(self.F, self.comps, self.val, self.n, normalize=False)

    def is_zero(self):
        return self.F.is_zero(self.comps)

    def coeff(self, k):
        if k < self.val:
            return self.F.zero_scalar()
        if self.n < BIG and k >= self.val + self.n:
            raise ValueError("coefficient s^%d beyond precision (absprec=%d)" % (k, self.absprec))
        return self.F.coeff(self.comps, k - self.val)

    def coeffs_range(self, kmin, kmax):
        return [self.coeff(k) for k in range(kmin, kmax + 1)]

    def __add__(self, other):
        if not isinstance(other, Ser):
            other = Ser.const(self.F, other)
        F = self.F
        A, B = self, other
        if A.is_zero() and A.n == 0 and B.is_zero() and B.n == 0:
            return Ser(F, F.zero(), min(A.val, B.val), 0, normalize=False)
        v = min(A.val, B.val)
        p = min(A.absprec, B.absprec)
        n = BIG if p >= BIG else p - v
        ca = F.shift_left(A.comps, A.val - v)
        cb = F.shift_left(B.comps, B.val - v)
        c = F.add(ca, cb)
        if n < BIG:
            c = F.truncate(c, n)
        return Ser(F, c, v, n)

    __radd__ = __add__

    def __neg__(self):
        return Ser(self.F, self.F.neg(self.comps), self.val, self.n, normalize=False)

    def __sub__(self, other):
        if not isinstance(other, Ser):
            other = Ser.const(self.F, other)
        return self + (-other)

    def __rsub__(self, other):
        return Ser.const(self.F, other) - self

    def __mul__(self, other):
        F = self.F
        if not isinstance(other, Ser):
            v = F.scalar(other)
            if F.scalar_is_zero(v):
                return Ser(F, F.zero(), self.val, self.n if self.n < BIG else BIG, normalize=True)
            return Ser(F, F.scal(v, self.comps), self.val, self.n, normalize=False)
        A, B = self, other
        n = min(A.n, B.n)
        val = A.val + B.val
        if A.is_zero() or B.is_zero():
            return Ser(F, F.zero(), val, n, normalize=True)
        if n >= BIG:
            c = F.mul_low(A.comps, B.comps, F.length(A.comps) + F.length(B.comps))
        else:
            c = F.mul_low(A.comps, B.comps, n)
        return Ser(F, c, val, n)

    __rmul__ = __mul__

    def inverse(self):
        F = self.F
        assert not self.is_zero(), "inverse of zero series"
        n = self.n
        if n >= BIG:
            raise ValueError("inverse of exact polynomial: use .with_prec(n) first")
        c0 = F.coeff(self.comps, 0)
        g = F.from_scalar_list([F.scalar_inv(c0)])
        prec = 1
        while prec < n:
            prec2 = min(2 * prec, n)
            fg = F.mul_low(self.comps, g, prec2)
            two_minus = F.sub(F.from_scalar_list([2]), fg)
            g = F.mul_low(g, two_minus, prec2)
            prec = prec2
        return Ser(F, g, -self.val, n)

    def with_prec(self, n):
        c = self.copy()
        if n < c.n:
            c.n = n
            c.comps = self.F.truncate(c.comps, n)
            c._normalize()
        return c

    def __truediv__(self, other):
        if not isinstance(other, Ser):
            return self * self.F.scalar_inv(self.F.scalar(other))
        return self * other.inverse()

    def __pow__(self, e):
        if e < 0:
            return self.inverse() ** (-e)
        r = Ser.const(self.F, 1)
        b = self
        while e:
            if e & 1:
                r = r * b
            b = b * b
            e >>= 1
        return r

    def deriv(self):
        F = self.F
        L = F.length(self.comps)
        if L == 0:
            return Ser(F, F.zero(), self.val - 1, self.n, normalize=False)
        v = self.val
        if v >= 0:
            c = F.deriv(F.shift_left(self.comps, v))
            return Ser(F, c, 0, (self.n + v - 1) if self.n < BIG else BIG)
        lst = [F.coeff(self.comps, i) * (i + v) for i in range(L)]
        comps = F.from_scalar_list(lst)
        return Ser(F, comps, v - 1, self.n)

    def shift(self, k):
        return Ser(self.F, self.comps, self.val + k, self.n, normalize=False)

    def __repr__(self):
        F = self.F
        L = F.length(self.comps)
        terms = ["(%s) s^%d" % (F.coeff(self.comps, i), i + self.val) for i in range(min(L, 6))]
        return " + ".join(terms) + (" + O(s^%d)" % self.absprec if self.n < BIG else " [exact]")


def ser_compose(F, outer, inner, n):
    """outer(inner(s)), outer with val>=0, inner with val>=1; absolute precision n."""
    assert outer.val >= 0 and inner.val >= 1
    L = F.length(outer.comps)
    innerp = inner.with_prec(n)
    res = Ser.const(F, outer.coeff(L - 1 + outer.val)).with_prec(n)
    for i in range(L - 2, -1, -1):
        res = (res * innerp + outer.coeff(i + outer.val)).with_prec(n)
    for _ in range(outer.val):
        res = res * innerp
    return res.with_prec(n)


def ser_revert(F, f, n):
    """compositional inverse of f = s + O(s^2), to absolute precision n."""
    assert f.val == 1 and F.scalar_is_zero(f.coeff(1) - F.one_scalar())
    s = Ser.poly(F, [0, 1])
    g = s.with_prec(n)
    for _ in range(n):
        fg = ser_compose(F, f, g, n)
        g = (s - (fg - g)).with_prec(n)
    return g


def ser_exp(F, f, n):
    """exp(f) for f with val >= 1, to absolute precision n."""
    assert f.val >= 1
    res = Ser.const(F, 1).with_prec(n)
    term = Ser.const(F, 1).with_prec(n)
    fp = f.with_prec(n)
    for k in range(1, n + 1):
        term = (term * fp) * fmpq(1, k)
        if term.is_zero() and term.n == 0:
            break
        res = res + term
    return res.with_prec(n)
