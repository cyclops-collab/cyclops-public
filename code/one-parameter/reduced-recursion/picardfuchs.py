"""
Generic Frobenius solver (with at most one power of log) over Q or a number field, and the
normalized local periods of a one-parameter Picard-Fuchs operator sum_k c_k(x) theta^k at
  * x=0 and x=infinity (MUM points, exponents (0,0,0,0) and (1,1,1,1)),
  * conifold points (exponents (0,1,1,2)),
  * apparent singularities (exponents (0,1,3,4)).
"""
from flint import fmpq
from kseries import NF, Field, FQ, Ser, BIG

# Stirling numbers of the second kind S(k,j): theta^k = sum_j S(k,j) x^j d^j/dx^j
_FIELDS = {}

STIRLING = [[1, 0, 0, 0, 0],
            [0, 1, 0, 0, 0],
            [0, 1, 1, 0, 0],
            [0, 1, 3, 1, 0],
            [0, 1, 7, 6, 1]]


def poly_shift(coeffs, c, F):
    """coefficients of p(c + s) as list of F-scalars."""
    deg = len(coeffs) - 1
    cur = [F.scalar(coeffs[deg])]
    for i in range(deg - 1, -1, -1):
        new = [F.zero_scalar() for _ in range(len(cur) + 1)]
        for j, a in enumerate(cur):
            new[j] = new[j] + a * c
            new[j + 1] = new[j + 1] + a
        new[0] = new[0] + F.scalar(coeffs[i])
        cur = new
    return cur


def local_operator(PF_C, c, F, at_infinity=False):
    """L = sum_j p_j(s) d^j/ds^j in the local coordinate: x = c + s, or x = 1/s at infinity
    (operator multiplied by s^5)."""
    deg = max(len(ck) for ck in PF_C)
    P = []
    for j in range(5):
        q = [0] * deg
        for k in range(5):
            if STIRLING[k][j]:
                for i, a in enumerate(PF_C[k]):
                    if not at_infinity:
                        q[i] += STIRLING[k][j] * a
                    else:
                        q[deg - 1 - i] += STIRLING[k][j] * a * ((-1) ** k)
        q = [0] * j + q
        if not at_infinity:
            P.append(poly_shift(q, F.scalar(c), F))
        else:
            P.append([F.scalar(v) for v in q])
    return P


class AffineForm:
    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = dict(d) if d else {}

    @staticmethod
    def const(F, v):
        return AffineForm({"1": F.scalar(v)})

    @staticmethod
    def param(F, name):
        return AffineForm({name: F.one_scalar()})

    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
        return AffineForm(d)

    def scale(self, v):
        return AffineForm({k: a * v for k, a in self.d.items()})

    def __sub__(self, o):
        return self + o.scale(-1)

    def subs(self, name, form):
        if name not in self.d:
            return self
        a = self.d[name]
        d = {k: v for k, v in self.d.items() if k != name}
        return AffineForm(d) + form.scale(a)

    def value(self, F):
        v = F.zero_scalar()
        for k, a in self.d.items():
            assert k == "1", "unresolved parameter %s" % k
            v = v + a
        return v


def frobenius_solve(P, F, N, with_log, normalization, offset=0):
    """Solve sum_j P[j](s) d^j/ds^j w = 0 for w = s^offset sum_{n<=N} (a_n log s + b_n) s^n
    (offset rational).  Returns (a, b, remaining free parameter names)."""
    from math import comb, factorial
    offset = fmpq(offset)

    def falling(n, k):
        r = fmpq(1)
        for i in range(k):
            r *= (n + offset - i)
        return r

    ordP = [next((i for i, v in enumerate(p) if not F.scalar_is_zero(v)), None) for p in P]
    k0 = max(j - o for j, o in enumerate(ordP) if o is not None)

    def E_row(n):
        row = {}
        for j in range(5):
            fj = falling(n, j)
            if fj == 0:
                continue
            for i, v in enumerate(P[j]):
                if F.scalar_is_zero(v):
                    continue
                m = n - j + i
                row[m] = row.get(m, F.zero_scalar()) + v * fj
        return row

    def Ep_row(n):
        row = {}
        for j in range(5):
            for l in range(1, j + 1):
                coef = comb(j, l) * ((-1) ** (l - 1)) * factorial(l - 1) * falling(n, j - l)
                if coef == 0:
                    continue
                for i, v in enumerate(P[j]):
                    if F.scalar_is_zero(v):
                        continue
                    m = n - j + i
                    row[m] = row.get(m, F.zero_scalar()) + v * coef
        return row

    Erows = [E_row(n) for n in range(N + 1)]
    Eprows = [Ep_row(n) for n in range(N + 1)] if with_log else None
    a = [None] * (N + 1)
    b = [None] * (N + 1)
    subs_log = []

    def apply_subs(form):
        for name, f in subs_log:
            form = form.subs(name, f)
        return form

    def eliminate(form):
        form = apply_subs(form)
        d = {k: v for k, v in form.d.items() if not F.scalar_is_zero(v)}
        if not d:
            return
        names = [k for k in d if k != "1"]
        if not names:
            raise RuntimeError("inconsistent Frobenius recursion: constraint %s" % d)
        name = names[-1]
        coef = d[name]
        rest = AffineForm({k: v for k, v in d.items() if k != name}).scale(-F.scalar_inv(coef))
        subs_log.append((name, rest))
        for lst in (a, b):
            for i in range(N + 1):
                if lst[i] is not None:
                    lst[i] = lst[i].subs(name, rest)

    for m in range(-k0, N + 1 - k0):
        ntop = m + k0
        if ntop > N:
            break
        if with_log:
            form = AffineForm()
            top_coef = None
            for n in range(0, ntop + 1):
                c = Erows[n].get(m)
                if c is None or F.scalar_is_zero(c):
                    continue
                if n == ntop:
                    top_coef = c
                    continue
                form = form + a[n].scale(c)
            if top_coef is not None:
                a[ntop] = apply_subs(form).scale(-F.scalar_inv(top_coef))
            else:
                a[ntop] = AffineForm.param(F, "a%d" % ntop)
                eliminate(form)
        form = AffineForm()
        top_coef = None
        for n in range(0, ntop + 1):
            c = Erows[n].get(m)
            if c is not None and not F.scalar_is_zero(c):
                if n == ntop:
                    top_coef = c
                else:
                    form = form + b[n].scale(c)
            if with_log:
                cp = Eprows[n].get(m)
                if cp is not None and not F.scalar_is_zero(cp):
                    form = form + a[n].scale(cp)
        if top_coef is not None:
            b[ntop] = apply_subs(form).scale(-F.scalar_inv(top_coef))
        else:
            b[ntop] = AffineForm.param(F, "b%d" % ntop)
            eliminate(form)
    for n in range(N + 1):
        if b[n] is None or (with_log and a[n] is None):
            raise RuntimeError("order %d not determined" % n)
    for (which, n), val in normalization.items():
        lst = a if which == "a" else b
        eliminate(lst[n] - AffineForm.const(F, val))
    remaining = set()
    for lst in (a, b):
        for f in lst:
            if f is not None:
                remaining |= {k for k in f.d if k != "1"}
    for name in sorted(remaining):
        eliminate(AffineForm.param(F, name))
    avals = [apply_subs(f).value(F) if f is not None else F.zero_scalar() for f in a]
    bvals = [apply_subs(f).value(F) for f in b]
    return avals, bvals, sorted(remaining)


def period_data(model, point, N):
    """
    point: ('mum0',), ('muminf',), ('apparent', c), ('conifold', factor_index)
    Returns dict with F, c, w0, w1 / w1reg, theta_sign.
    """
    kind = point[0]
    if kind == "mum0":
        F = FQ
        P = local_operator(model.PF_C, 0, F)
        a, b, _ = frobenius_solve(P, F, N, True, {("a", 0): 1, ("b", 0): 0})
        return dict(F=F, c=fmpq(0), w0=Ser.from_list(F, a), w1reg=Ser.from_list(F, b))
    if kind == "muminf":
        F = FQ
        P = local_operator(model.PF_C, None, F, at_infinity=True)
        a, b, _ = frobenius_solve(P, F, N, True, {("a", 1): 1, ("b", 1): 0})
        return dict(F=F, c=None, w0=Ser.from_list(F, a), w1reg=Ser.from_list(F, b))
    if kind == "apparent":
        F = FQ
        c = fmpq(point[1])
        P = local_operator(model.PF_C, c, F)
        _, b0, _ = frobenius_solve(P, F, N, False, {("b", 0): 1, ("b", 1): 0, ("b", 3): 0, ("b", 4): 0})
        _, b1, _ = frobenius_solve(P, F, N, False, {("b", 0): 0, ("b", 1): 1, ("b", 3): 0, ("b", 4): 0})
        return dict(F=F, c=c, w0=Ser.from_list(F, b0), w1=Ser.from_list(F, b1))
    if kind == "orbinf":
        # orbifold point at infinity: exponents a1 < a2 (a2 possibly degenerate), power-series solutions
        F = FQ
        a1, a2 = fmpq(model.orbifold["a1"]), fmpq(model.orbifold["a2"])
        P = local_operator(model.PF_C, None, F, at_infinity=True)
        _, b0, _ = frobenius_solve(P, F, N, False, {("b", 0): 1}, offset=a1)
        _, b1, _ = frobenius_solve(P, F, N, False, {("b", 0): 1}, offset=a2)
        return dict(F=F, c=None, w0=Ser.from_list(F, b0), w1=Ser.from_list(F, b1), a1=a1, a2=a2)
    if kind == "kpow":
        # K-point, 'power-series frame': w0 = z^a1 w0hat, w2 = z^a3 w2hat (both power series, a3 = 1 - a1 unless given)
        F = FQ
        a1 = fmpq(model.kpoint["a1"]); a3 = fmpq(model.kpoint.get("a3", 1 - a1))
        P = local_operator(model.PF_C, None, F, at_infinity=True)
        nrm = {("b", 0): 1}
        if "w0lin" in model.kpoint:          # a3 = a1 + 1: w0 is defined up to w2; w0hat = 1 + w0lin z + ...
            nrm[("b", 1)] = fmpq(model.kpoint["w0lin"])
        _, b0, _ = frobenius_solve(P, F, N, False, nrm, offset=a1)
        _, b2, _ = frobenius_solve(P, F, N, False, {("b", 0): 1}, offset=a3)
        return dict(F=F, c=None, w0=Ser.from_list(F, b0), w1=Ser.from_list(F, b2), a1=a1, a2=a3)
    if kind in ("kinf", "ncinf"):
        # K-point at infinity: exponents (a1,a1,a3,a3); w0 = z^a1 w0hat, w1 = z^a1 (w0hat log z + w1reg)
        # ncinf: non-commutative MUM point at infinity, exponents (a1,a1,a1,a1) (a1 = 1/2 for a Z_2 nc-resolution), same frame
        F = FQ
        a1 = fmpq(model.kpoint["a1"] if kind == "kinf" else model.ncpoint["a1"])
        P = local_operator(model.PF_C, None, F, at_infinity=True)
        nrm = {("a", 0): 1, ("b", 0): 0}
        if kind == "kinf" and "w0lin" in model.kpoint:   # (w0, w1) -> (w0 + c w2, w1 + c w3), c = w0lin
            nrm[("a", 1)] = fmpq(model.kpoint["w0lin"])
            nrm[("b", 1)] = fmpq(0)
        a, b, _ = frobenius_solve(P, F, N, True, nrm, offset=a1)
        return dict(F=F, c=None, w0=Ser.from_list(F, a), w1reg=Ser.from_list(F, b), a1=a1)
    if kind == "conifold":
        fidx, minpoly = model.conifolds[point[1]]
        # monic relation alpha^k = -sum_{i<k} (p_i/p_k) alpha^i
        pk = fmpq(minpoly[-1])
        rel = [-fmpq(v) / pk for v in minpoly[:-1]]
        if len(rel) == 1:
            F = FQ
            c = rel[0]
        else:
            key = tuple(rel)
            if key not in _FIELDS:
                _FIELDS[key] = Field(rel)
            F = _FIELDS[key]
            c = F.alpha()
        P = local_operator(model.PF_C, c, F)
        if point[1] in getattr(model, "hconifolds", ()):
            # half-conifold, exponents (0,1/2,1/2,1): w0 = 1 + O(s^2), vanishing period s^(1/2) w1hat(s)
            _, b0, _ = frobenius_solve(P, F, N, False, {("b", 0): 1, ("b", 1): 0})
            _, bh, _ = frobenius_solve(P, F, N, False, {("b", 0): 1}, offset=fmpq(1, 2))
            return dict(F=F, c=c, w0=Ser.from_list(F, b0), w1hat=Ser.from_list(F, bh), half=True)
        _, b0, _ = frobenius_solve(P, F, N, False, {("b", 0): 1, ("b", 1): 0, ("b", 2): 0})
        a1, b1, free = frobenius_solve(P, F, N, True, {("a", 0): 0, ("a", 1): 1})
        return dict(F=F, c=c, w0=Ser.from_list(F, b0), w1=Ser.from_list(F, a1), w1free=free)
    raise ValueError(point)
