"""
Regularity conditions away from the conifold divisors.

  R13  : the toric divisor D_(1,-3) of the secondary fan (z1 -> 0, z2 -> infinity with zbar1^3 zbar2 fixed).
         It lies in the interior of the moduli space (ASYZ sec. 4.2, CFKM): the six periods are holomorphic there
         and F^(g) is holomorphic in any regular frame.  Local coordinates u = 1/(zbar1^2 zbar2) -> 0 (= b) and
         v = zbar1^3 zbar2 = v0 + a:  zbar1 = u v, zbar2 = 1/(u^3 v^2),
         theta_1 = -2 theta_u + 3 theta_v,  theta_2 = -theta_u + theta_v.
  Rinf : the Z_6 orbifold divisor D_(-1,0) (zbar1 -> infinity).  w = 1/zbar1 (= b), zbar2 = c0 + a:
         theta_1 = -theta_w, theta_2 = (c0 + a) d_a.  The periods are w^(1/6) h and w^(5/6) h (h holomorphic).
         Frame: X^0 = w^(1/6) h0, X^2 = w^(1/6) h2, X^1 = w^(5/6) h1 orthogonal to X^0 and X^2 (the
         1/6 and 5/6 families are each isotropic); t_o = X^1/X^0 ~ w^(2/3).
         Regularity (X^0)^(2g-2) F^(g) = O(t_o^0) means w^((g-1)/3 + n) with n >= -floor((g-1)/3).
"""
import os, pickle
import sympy as sp
from flint import fmpq, fmpq_poly, fmpq_mat
from series2 import Ser2
from ratfun import RF

HERE = os.path.dirname(os.path.abspath(__file__))
_Q = None


def Q_sym():
    global _Q
    if _Q is None:
        _Q = pickle.load(open(os.path.join(HERE, "dmod_cache.pkl"), "rb"))["Q"]
    return _Q


class GenEvaluator:
    """Evaluates polynomials / RF / sympy rational functions at Laurent series z1, z2."""

    def __init__(self, z1, z2, na, nb):
        self.z1, self.z2, self.na, self.nb = z1, z2, na, nb
        self.z1p = [Ser2.const(1, na, nb)]
        one = Ser2.const(1, na, nb)
        zb1 = z1.scale(432)
        d1 = (one - zb1) ** 3 + zb1 ** 3 * z2.scale(-27)
        d2 = one + z2.scale(27)
        self.inv = (d1.inv(), d2.inv())
        self.cache = {}

    def _z1pow(self, i):
        while len(self.z1p) <= i:
            self.z1p.append(self.z1p[-1] * self.z1)
        return self.z1p[i]

    def poly_dict(self, d):
        cols = {}
        for (i, j), v in d.items():
            cols.setdefault(j, {})[i] = v
        if not cols:
            return Ser2.zero(self.na, self.nb)
        res = None
        for j in range(max(cols), -1, -1):
            term = None
            for i, v in cols.get(j, {}).items():
                t = self._z1pow(i).scale(v)
                term = t if term is None else term + t
            if res is None:
                res = term if term is not None else Ser2.zero(self.na, self.nb)
            else:
                res = res * self.z2
                if term is not None:
                    res = res + term
        return res

    def inv_pow(self, e):
        key = tuple(e)
        if key not in self.cache:
            r = None
            for k in range(2):
                for _ in range(e[k]):
                    r = self.inv[k] if r is None else r * self.inv[k]
            self.cache[key] = r
        return self.cache[key]

    def __call__(self, f):
        if isinstance(f, RF):
            val = self.poly_dict(f.n.to_dict())
            ip = self.inv_pow(f.e)
            return val if ip is None else val * ip
        return Ser2.const(f, self.na, self.nb)

    def sym(self, expr):
        z1, z2 = sp.symbols("z1 z2")
        num, den = sp.fraction(sp.cancel(sp.sympify(expr)))
        def todict(p):
            P = sp.Poly(sp.expand(p), z1, z2)
            return {m: fmpq(int(sp.Rational(c).p), int(sp.Rational(c).q)) for m, c in P.terms()}
        N = self.poly_dict(todict(num))
        D = self.poly_dict(todict(den))
        return N * D.strip().inv()


class TSer(Ser2):
    """Ser2 h standing for w^twist h (twist w.r.t. the chart variable carrying log-derivative dlogw)."""
    __slots__ = ("twist",)


def twisted(s, e):
    t = TSer(s.c, s.v, s.na, s.nb)
    t.twist = fmpq(e)
    return t


class GenChart:
    def __init__(self, kind, p0, NA, NB):
        self.kind, self.p0, self.NA, self.NB = kind, fmpq(p0), NA, NB
        na, nb = NA, NB
        a = Ser2.a_var(na, nb)
        b = Ser2.b_var(na, nb)
        one = Ser2.const(1, na, nb)
        if kind == "R13":
            v = a + self.p0                                 # v = v0 + a
            self.alpha = [None, None]
            vinv = v.inv()
            zb1 = b * v
            zb2 = Ser2([fmpq_poly([1])], -3, na, nb - 3) * (vinv * vinv)
            self.dlogw = (-2, -1)                           # theta_i log u
        elif kind == "Rinf":
            zb1 = Ser2([fmpq_poly([1])], -1, na, nb - 1)    # 1/w
            zb2 = a + self.p0
            self.dlogw = (-1, 0)                            # theta_i log w
        else:
            raise ValueError(kind)
        self.zb1, self.zb2 = zb1, zb2
        self.z1 = zb1.scale(fmpq(1, 432))
        self.z2 = zb2.scale(fmpq(-1, 27))
        self.ev = GenEvaluator(self.z1, self.z2, na, nb)

    # theta-operators on local series (plain Ser2, or TSer with twist)
    def th(self, f, i):
        if self.kind == "R13":
            tu = f.theta_b()
            tv = f.da().mul_apoly(fmpq_poly([self.p0, 1]))
            r = (tu.scale(-2) + tv.scale(3)) if i == 0 else (tv - tu)
        else:
            if i == 0:
                r = -f.theta_b()
            else:
                r = f.da().mul_apoly(fmpq_poly([self.p0, 1]))
        tw = getattr(f, "twist", None)
        if tw is not None:
            if self.dlogw[i] != 0:
                r = r + f.scale(tw * self.dlogw[i])
            r = twisted(r, tw)
        return r

    def th_tw(self, f, i, tw):
        """theta_i on w^tw f, with the w^tw stripped (plain series in and out)."""
        f = Ser2(f.c, f.v, f.na, f.nb)
        if self.kind == "R13":
            tu = f.theta_b()
            tv = f.da().mul_apoly(fmpq_poly([self.p0, 1]))
            r = (tu.scale(-2) + tv.scale(3)) if i == 0 else (tv - tu)
        else:
            r = -f.theta_b() if i == 0 else f.da().mul_apoly(fmpq_poly([self.p0, 1]))
        if tw and self.dlogw[i] != 0:
            r = r + f.scale(tw * self.dlogw[i])
        return r

    def pf(self, f, tw=0):
        th = lambda h, i: self.th_tw(h, i, tw)
        t1 = th(f, 0)
        t2 = th(f, 1)
        t11 = th(t1, 0)
        L1 = t11 - th(t2, 0).scale(3) - (t11.scale(36) + t1.scale(36) + f.scale(5)) * self.zb1.scale(fmpq(1, 36))
        U = lambda h: th(h, 0) - th(h, 1).scale(3)
        u1 = U(f)
        u2 = U(u1) - u1
        u3 = U(u2) - u2.scale(2)
        L2 = th(th(t2, 1), 1) - self.z2 * u3
        return L1, L2

    def solutions(self, twist=0, safe=4):
        """Power-series h (box NA x NB) with PF(w^twist h) = 0, trusted on (NA-safe) x (NB-safe)."""
        NA, NB = self.NA, self.NB
        cols = [(i, j) for j in range(NB) for i in range(NA)]
        rows = {}
        for ci, (i, j) in enumerate(cols):
            m = Ser2.from_dict({(i, j): 1}, NA + 4, NB + 4)
            for k, L in enumerate(self.pf(m, twist)):
                for q in range(L.v, min(L.nb, NB - 4)):
                    p_ = L.bcoef(q)
                    for p, c in enumerate(p_.coeffs()):
                        if p < NA - 4 and c != 0:
                            rows.setdefault((k, p, q), {})[ci] = c
        keys = sorted(rows)
        M = fmpq_mat(len(keys), len(cols))
        for r, key in enumerate(keys):
            for ci, c in rows[key].items():
                M[r, ci] = c
        R, rank = M.rref()
        piv, r = [], 0
        for c in range(len(cols)):
            if r < rank and R[r, c] != 0:
                piv.append(c)
                r += 1
        pivset = set(piv)
        free = [c for c in range(len(cols)) if c not in pivset]
        basis = []
        for fc in free:
            vec = {fc: fmpq(1)}
            for k, c in enumerate(piv):
                if R[k, fc] != 0:
                    vec[c] = -R[k, fc]
            basis.append(vec)
        ta, tb = NA - safe, NB - safe
        trusted = [k for k, (i, j) in enumerate(cols) if i < ta and j < tb]
        T = fmpq_mat(len(basis), len(trusted))
        for r, vec in enumerate(basis):
            for c, k in enumerate(trusted):
                if k in vec:
                    T[r, c] = vec[k]
        TR, trank = T.rref()
        sols = []
        for r in range(trank):
            d = {cols[k]: TR[r, c] for c, k in enumerate(trusted) if TR[r, c] != 0}
            sols.append(twisted(Ser2.from_dict(d, ta, tb), twist))
        return sols

    def wvec(self, f):
        th = self.th
        t1, t2 = th(f, 0), th(f, 1)
        return [f, t1, t2, th(t2, 0), th(t2, 1), th(th(t2, 1), 0)]

    def pairing(self, f, g):
        """<f, g> as a Laurent series (should be constant); f, g TSer.  Returns the series with the
        w-power twist_f + twist_g stripped."""
        if not hasattr(self, "_Qser"):
            Q = Q_sym()
            self._Qser = [[None if Q[i, j] == 0 else self.ev.sym(Q[i, j]) for j in range(6)] for i in range(6)]
        wf, wg = self.wvec(f), self.wvec(g)
        acc = None
        for i in range(6):
            for j in range(6):
                if self._Qser[i][j] is None:
                    continue
                t = self._Qser[i][j] * Ser2(wf[i].c, wf[i].v, wf[i].na, wf[i].nb) * Ser2(wg[j].c, wg[j].v, wg[j].na, wg[j].nb)
                acc = t if acc is None else acc + t
        return acc


class RegularPoint(GenChart):
    def __init__(self, kind, p0, NA, NB, data, safe=4):
        super().__init__(kind, p0, NA, NB)
        self.data = data
        from holo import Frame
        if kind == "R13":
            sols = self.solutions(0, safe)
            assert len(sols) == 6, "expected 6 holomorphic solutions at D_(1,-3), got %d" % len(sols)
            self.sols = sols
            P = lambda f, g: self.pairing(f, g).coef(0, 0)
            n = len(sols)
            G = [[P(sols[i], sols[j]) for j in range(n)] for i in range(n)]
            comb = lambda vec: sum((sols[k].scale(vec[k]) for k in range(n) if vec[k] != 0), Ser2.zero(sols[0].na, sols[0].nb))
            gp = lambda u, v: sum(u[i] * G[i][j] * v[j] for i in range(n) for j in range(n))
            def perp(vecs):
                A = fmpq_mat(len(vecs), n)
                for r, u in enumerate(vecs):
                    for j in range(n):
                        A[r, j] = sum(u[i] * G[i][j] for i in range(n))
                R, rk = A.rref()
                piv = [next(c for c in range(n) if R[r, c] != 0) for r in range(rk)]
                out = []
                for fc in [c for c in range(n) if c not in piv]:
                    v = [fmpq(0)] * n
                    v[fc] = fmpq(1)
                    for r, c in enumerate(piv):
                        v[c] = -R[r, fc] / R[r, c]
                    out.append(v)
                return out
            i0 = next(k for k in range(n) if sols[k].coef(0, 0) != 0)
            e0 = [fmpq(1) if k == i0 else fmpq(0) for k in range(n)]
            X0 = sols[i0]
            inv0 = X0.inv()
            th = self.th
            def jac_ok(X1, X2):
                t1, t2 = X1 * inv0, X2 * inv0
                det = (th(t1, 0) * th(t2, 1) - th(t1, 1) * th(t2, 0)).strip()
                return (not det.is_zero()) and det.c[0][0] != 0 if det.c and det.c[0].length() else False
            found = None
            P0 = perp([e0])
            for u1 in P0:
                if u1 == e0:
                    continue
                for u2 in perp([e0, u1]):
                    if u2 == e0 or u2 == u1:
                        continue
                    X1, X2 = comb(u1), comb(u2)
                    if jac_ok(X1, X2):
                        found = (X1, X2)
                        break
                if found:
                    break
            assert found is not None, "no regular isotropic frame found"
            X1, X2 = found
            self.checks = [P(X0, X1), P(X0, X2), P(X1, X2)]
            assert all(x == 0 for x in self.checks)
            inv0 = X0.inv()
            self.X0 = X0
            self.frame = Frame(self.th, X0, [X1 * inv0, X2 * inv0], self.ev, data)
            self.gauge_shift = fmpq(0)
        else:
            s1 = self.solutions(fmpq(1, 6), safe)
            s5 = self.solutions(fmpq(5, 6), safe)
            assert len(s1) == 3 and len(s5) == 3, (len(s1), len(s5))
            self.s1, self.s5 = s1, s5
            P = lambda f, g: self.pairing(f, g).coef(0, -1)    # stripped w^(1/6) w^(5/6) = w: constant sits at w^-1
            X0 = next(s for s in s1 if s.coef(0, 0) != 0)
            X2 = next(s for s in s1 if s is not X0)
            # X1 in the 5/6 family orthogonal to X0 and X2
            A = fmpq_mat(2, 3)
            for c, s in enumerate(s5):
                A[0, c] = P(X0, s)
                A[1, c] = P(X2, s)
            R, rk = A.rref()
            assert rk == 2
            piv = [next(c for c in range(3) if R[r, c] != 0) for r in range(2)]
            fc = next(c for c in range(3) if c not in piv)
            vec = [fmpq(0)] * 3
            vec[fc] = fmpq(1)
            for r, c in enumerate(piv):
                vec[c] = -R[r, fc] / R[r, c]
            X1 = None
            for c in range(3):
                if vec[c] != 0:
                    X1 = s5[c].scale(vec[c]) if X1 is None else X1 + s5[c].scale(vec[c])
            X1 = twisted(X1, fmpq(5, 6))
            self.checks = [P(X0, X1), P(X2, X1)]
            inv0 = Ser2(X0.c, X0.v, X0.na, X0.nb).inv()
            t1 = twisted(Ser2(X1.c, X1.v, X1.na, X1.nb) * inv0, fmpq(2, 3))
            t2 = twisted(Ser2(X2.c, X2.v, X2.na, X2.nb) * inv0, 0)
            self.X0 = X0
            self.frame = Frame(self.th, X0, [t1, t2], self.ev, data)
            self.gauge_shift = fmpq(1, 6)
        self.gvals = self.frame.gens()

    def ring_value(self, P):
        gv = self.gvals
        cache = {}

        def gpow(v, e):
            key = (v, e)
            if key not in cache:
                cache[key] = gv[v] if e == 1 else gpow(v, e - 1) * gv[v]
            return cache[key]

        acc = None
        for k, c in P.t.items():
            term = self.ev(c)
            for v, e in enumerate(k):
                if e:
                    term = term * gpow(v, e)
            acc = term if acc is None else acc + term
        return acc

    def nmin(self, g):
        """lowest allowed power of b in F^(g) (times the holomorphic part of the gauge factor)."""
        if self.kind == "R13":
            return 0
        return -((g - 1) // 3)
