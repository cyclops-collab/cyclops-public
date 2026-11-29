"""
Rational functions N(z1, z2) / (Delta_1^e1 Delta_2^e2) with N in Q[z1, z2] (FLINT fmpq_mpoly).

theta_i = z_i d/dz_i (derivative in the log-coordinate x_i = log z_i).
Local evaluation: N is evaluated by Horner in z2 with z1 a polynomial in the local variable a only.
"""
import sympy as sp
from flint import fmpq, fmpq_poly, fmpq_mpoly_ctx
from series2 import Ser2

CTX = fmpq_mpoly_ctx.get(("z1", "z2"), "lex")
Z1, Z2 = CTX.gens()
DEL1 = (1 - 432 * Z1) ** 3 - (432 * Z1) ** 3 * 27 * Z2
DEL2 = 1 + 27 * Z2
DEL3 = 1 - 432 * Z1
TH_DEL = [[Z1 * DEL1.derivative("z1"), Z2 * DEL1.derivative("z2")],
          [Z1 * DEL2.derivative("z1"), Z2 * DEL2.derivative("z2")]]
DELS = (DEL1, DEL2)


def mp_theta(N, i):
    return (Z1 * N.derivative("z1")) if i == 0 else (Z2 * N.derivative("z2"))


class RF:
    __slots__ = ("n", "e")

    def __init__(self, n, e=(0, 0)):
        if not hasattr(n, "context"):
            n = CTX.constant(fmpq(n))
        self.n = n
        self.e = tuple(e)

    def __repr__(self):
        return "(%s)/(D1^%d D2^%d)" % (self.n, self.e[0], self.e[1])

    def is_zero(self):
        return self.n.is_zero()

    def reduce(self):
        n, e = self.n, list(self.e)
        if n.is_zero():
            return RF(n, (0, 0))
        for k in range(2):
            while e[k] > 0:
                q, r = divmod(n, DELS[k])
                if not r.is_zero():
                    break
                n = q
                e[k] -= 1
        return RF(n, e)

    def _lift(self, e):
        n = self.n
        for k in range(2):
            if e[k] > self.e[k]:
                n = n * DELS[k] ** (e[k] - self.e[k])
        return n

    def __add__(self, o):
        if not isinstance(o, RF):
            o = RF(o)
        if self.n.is_zero():
            return o
        if o.n.is_zero():
            return self
        e = (max(self.e[0], o.e[0]), max(self.e[1], o.e[1]))
        return RF(self._lift(e) + o._lift(e), e)

    __radd__ = __add__

    def __neg__(self):
        return RF(-self.n, self.e)

    def __sub__(self, o):
        return self + (-o if isinstance(o, RF) else RF(-fmpq(o)))

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, RF):
            return RF(self.n * fmpq(o), self.e)
        return RF(self.n * o.n, (self.e[0] + o.e[0], self.e[1] + o.e[1]))

    __rmul__ = __mul__

    def theta(self, i):
        e1, e2 = self.e
        n = self.n
        if e1 == 0 and e2 == 0:
            return RF(mp_theta(n, i))
        # theta(N D1^-e1 D2^-e2) = (theta N D1 D2 - e1 N thD1 D2 - e2 N D1 thD2) / (D1^(e1+1) D2^(e2+1))
        num = mp_theta(n, i)
        ne = [e1, e2]
        f1 = DEL1 if e1 > 0 else None
        f2 = DEL2 if e2 > 0 else None
        out = num
        if f1 is not None:
            out = out * DEL1
        if f2 is not None:
            out = out * DEL2
        if e1 > 0:
            t = TH_DEL[0][i] * n * e1
            if f2 is not None:
                t = t * DEL2
            out = out - t
            ne[0] += 1
        if e2 > 0:
            t = TH_DEL[1][i] * n * e2
            if f1 is not None:
                t = t * DEL1
            out = out - t
            ne[1] += 1
        return RF(out, ne)

    # ------------------------------------------------------------ conversions
    @staticmethod
    def from_sympy(expr):
        z1, z2 = sp.symbols("z1 z2")
        expr = sp.factor(sp.cancel(sp.sympify(expr)))
        num, den = sp.fraction(expr)
        d1 = (1 - 432 * z1) ** 3 - (432 * z1) ** 3 * 27 * z2
        d2 = 1 + 27 * z2
        e = [0, 0]
        den = sp.expand(den)
        for k, d in enumerate((d1, d2)):
            while True:
                q, r = sp.div(den, sp.expand(d), z1, z2)
                if r == 0 and sp.Poly(den, z1, z2).total_degree() > 0:
                    den = sp.expand(q)
                    e[k] += 1
                else:
                    break
        if sp.Poly(den, z1, z2).total_degree() != 0:
            raise ValueError("denominator not a product of Delta_1, Delta_2: %s" % den)
        c = sp.Rational(den)
        P = sp.Poly(sp.expand(num / c), z1, z2)
        d = {}
        for (i, j), v in P.terms():
            d[(i, j)] = fmpq(int(v.p), int(v.q))
        return RF(CTX.from_dict(d), e)

    def to_sympy(self):
        z1, z2 = sp.symbols("z1 z2")
        num = 0
        for (i, j), v in self.n.to_dict().items():
            num += sp.Rational(int(v.p), int(v.q)) * z1 ** i * z2 ** j
        d1 = (1 - 432 * z1) ** 3 - (432 * z1) ** 3 * 27 * z2
        d2 = 1 + 27 * z2
        return num / (d1 ** self.e[0] * d2 ** self.e[1])


class Evaluator:
    """Evaluates RF at a point given z1 = poly in a (fmpq_poly), z2 = Ser2 in (a, b),
    and the Laurent series of 1/Delta_1, 1/Delta_2."""

    def __init__(self, z1_apoly, z2_ser, inv_d1, inv_d2, na, nb):
        self.z1 = z1_apoly
        self.z2 = z2_ser
        self.na, self.nb = na, nb
        self.inv = (inv_d1, inv_d2)
        self.pow_cache = {(0, 0): None}
        self.z1pows = [fmpq_poly([1])]

    def _z1pow(self, i):
        while len(self.z1pows) <= i:
            self.z1pows.append(self.z1pows[-1].mul_low(self.z1, self.na))
        return self.z1pows[i]

    def inv_pow(self, e):
        key = tuple(e)
        if key in self.pow_cache and self.pow_cache[key] is not None:
            return self.pow_cache[key]
        r = None
        for k in range(2):
            for _ in range(e[k]):
                r = self.inv[k] if r is None else r * self.inv[k]
        self.pow_cache[key] = r
        return r

    def poly(self, N):
        cols = {}
        for (i, j), v in N.to_dict().items():
            cols.setdefault(j, {})[i] = v
        if not cols:
            return Ser2.zero(self.na, self.nb)
        jmax = max(cols)
        res = None
        for j in range(jmax, -1, -1):
            p = fmpq_poly()
            for i, v in cols.get(j, {}).items():
                p += self._z1pow(i) * v
            p = fmpq_poly(p.coeffs()[: self.na]) if p.length() > self.na else p
            term = Ser2.from_apoly(p, self.na, self.nb)
            res = term if res is None else res * self.z2 + term
        return res

    def __call__(self, f):
        if isinstance(f, RF):
            val = self.poly(f.n)
            ip = self.inv_pow(f.e)
            return val if ip is None else val * ip
        return Ser2.const(f, self.na, self.nb)


def lcs_evaluator(N1, N2):
    z1 = fmpq_poly([0, 1])
    z2 = Ser2.b_var(N1, N2)
    zz1 = Ser2.a_var(N1, N2)
    d1 = (Ser2.const(1, N1, N2) - zz1.scale(432)) ** 3 - (zz1.scale(432)) ** 3 * z2.scale(27)
    d2 = Ser2.const(1, N1, N2) + z2.scale(27)
    return Evaluator(z1, z2, d1.inv(), d2.inv(), N1, N2)
