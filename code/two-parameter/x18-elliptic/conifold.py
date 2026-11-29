"""
Local expansions at a generic point of the conifold divisors D1 = {Delta_1 = 0} and D2 = {Delta_2 = 0}.

Charts (local coordinates (a, b), the divisor is b = 0, x = zbar1 = 432 z1 = x0 + a):
  D1:  zbar2 = (b - 1)(1 - x)^3 / x^3,  i.e.  Delta_1 = (1 - x)^3 b ,
       theta_1 = x d_a + 3 (b - 1)/(1 - x) d_b ,   theta_2 = (b - 1) d_b
  D2:  zbar2 = 1 - b,  i.e.  Delta_2 = b ,
       theta_1 = x d_a ,   theta_2 = (b - 1) d_b
(zbar2 = -27 z2).  Near a generic point of a conifold divisor the Picard-Fuchs system has five holomorphic
solutions and one with log b; the vanishing period X_c is the holomorphic solution with X_c|_{b=0} = 0.
A Lagrangian frame {X^0, X_c, X^2} of holomorphic periods is chosen with the symplectic form Q(z) of dmod.py.
"""
import pickle, os
import sympy as sp
from flint import fmpq, fmpq_poly, fmpz_mat, fmpq_mat, fmpz
from series2 import Ser2, poly_inv
from ratfun import Evaluator

HERE = os.path.dirname(os.path.abspath(__file__))


def apoly_series_inv(p, n):
    return poly_inv(p, n)


class Chart:
    def __init__(self, div, x0, NA, NB):
        self.div, self.x0, self.NA, self.NB = div, fmpq(x0), NA, NB
        x0 = self.x0
        na = NA
        self.x = fmpq_poly([x0, 1])                      # x = x0 + a
        omx = fmpq_poly([1 - x0, -1])                    # 1 - x
        self.inv_omx = poly_inv(omx, na)
        self.inv_x = poly_inv(self.x, na)
        b = Ser2.b_var(na, NB)
        one = Ser2.const(1, na, NB)
        self.z1 = self.x * fmpq(1, 432)                  # poly in a
        if div == "D1":
            g = (omx ** 3).mul_low(poly_inv(self.x ** 3, na), na)      # (1-x)^3 / x^3
            zb2 = (b - 1).mul_apoly(g)
            self.z2 = zb2.scale(fmpq(-1, 27))
            # 1/Delta_1 = b^-1 (1-x)^-3 ;  Delta_2 = 1 - zbar2
            inv_omx3 = poly_inv(omx ** 3, na)
            self.inv_d1 = Ser2([inv_omx3], -1, na, NB - 1)
            self.inv_d2 = (one - zb2).inv()
            self.c13 = (self.inv_omx * 3)                 # 3/(1-x)
        else:
            zb2 = one - b
            self.z2 = zb2.scale(fmpq(-1, 27))
            d1 = Ser2.from_apoly((omx ** 3), na, NB) + zb2.mul_apoly(self.x ** 3)
            self.inv_d1 = d1.inv()
            self.inv_d2 = Ser2([fmpq_poly([1])], -1, na, NB - 1)
            self.c13 = None
        self.zb2 = zb2
        self.ev = Evaluator(self.z1, self.z2, self.inv_d1, self.inv_d2, na, NB)

    # ---------------------------------------------------------------- derivatives
    def th(self, f, i):
        if i == 1:
            return _bm1_db(f)
        r = f.da().mul_apoly(self.x)
        if self.div == "D1":
            r = r + _bm1_db(f).mul_apoly(self.c13)
        return r

    def pf(self, f):
        th = self.th
        t1 = th(f, 0)
        t2 = th(f, 1)
        t11 = th(t1, 0)
        L1 = t11 - th(t2, 0).scale(3) - (t11.scale(36) + t1.scale(36) + f.scale(5)).mul_apoly(self.x * fmpq(1, 36))
        U = lambda h: th(h, 0) - th(h, 1).scale(3)
        u1 = U(f)
        u2 = U(u1) - u1
        u3 = U(u2) - u2.scale(2)
        L2 = th(th(t2, 1), 1) - self.z2 * u3
        return L1, L2

    # ---------------------------------------------------------------- local solutions
    def holomorphic_solutions(self, NA=None, NB=None, safe=4):
        """Basis of power-series solutions sum c_ij a^i b^j (i < NA, j < NB), trusted for i < NA - safe,
        j < NB - safe.  Returns list of Ser2 (precision (NA - safe, NB - safe))."""
        NA = NA or self.NA
        NB = NB or self.NB
        cols = []
        for j in range(NB):
            for i in range(NA):
                cols.append((i, j))
        rows = {}
        for ci, (i, j) in enumerate(cols):
            m = Ser2.from_dict({(i, j): 1}, NA + 4, NB + 4)
            L1, L2 = self.pf(m)
            for k, L in enumerate((L1, L2)):
                for q in range(max(L.v, 0), min(L.nb, NB - 3)):
                    p_ = L.bcoef(q)
                    for p, c in enumerate(p_.coeffs()):
                        if p < NA - 3 and c != 0:
                            rows.setdefault((k, p, q), {})[ci] = c
        keys = sorted(rows)
        M = fmpq_mat(len(keys), len(cols))
        for r, key in enumerate(keys):
            for ci, c in rows[key].items():
                M[r, ci] = c
        R, rank = M.rref()
        # free columns -> nullspace basis
        piv = []
        r = 0
        for c in range(len(cols)):
            if r < rank and R[r, c] != 0:
                piv.append(c)
                r += 1
        free = [c for c in range(len(cols)) if c not in set(piv)]
        pivrow = {c: k for k, c in enumerate(piv)}
        basis = []
        for fc in free:
            vec = [fmpq(0)] * len(cols)
            vec[fc] = fmpq(1)
            for c, k in pivrow.items():
                vec[c] = -R[k, fc]
            basis.append(vec)
        # restrict to trusted box and extract independent solutions
        ta, tb = NA - safe, NB - safe
        trusted = [k for k, (i, j) in enumerate(cols) if i < ta and j < tb]
        T = fmpq_mat(len(basis), len(trusted))
        for r, vec in enumerate(basis):
            for c, k in enumerate(trusted):
                T[r, c] = vec[k]
        TR, trank = T.rref()
        sols = []
        for r in range(trank):
            d = {}
            for c, k in enumerate(trusted):
                if TR[r, c] != 0:
                    d[cols[k]] = TR[r, c]
            sols.append(Ser2.from_dict(d, ta, tb))
        self.n_free = len(free)
        return sols


def _bm1_db(f):
    """(b - 1) d_b f, valid also for Laurent f."""
    d = f.db()
    return d.mul_b() - d


# ======================================================================================================
# frame and gap expansions
# ======================================================================================================
_QCACHE = None


def Q_at(z1v, z2v):
    global _QCACHE
    if _QCACHE is None:
        _QCACHE = pickle.load(open(os.path.join(HERE, "dmod_cache.pkl"), "rb"))["Q"]
    z1, z2 = sp.symbols("z1 z2")
    Qm = _QCACHE.subs({z1: sp.Rational(int(z1v.p), int(z1v.q)), z2: sp.Rational(int(z2v.p), int(z2v.q))})
    return [[fmpq(int(sp.Rational(Qm[i, j]).p), int(sp.Rational(Qm[i, j]).q)) for j in range(6)] for i in range(6)]


def compose_b(F, B, Binv):
    """F(a, b) -> F(a, B(a, tau)), B = tau * unit; Binv = 1/B (Laurent)."""
    res = None
    for k in range(len(F.c) - 1, -1, -1):
        j = F.v + k
        Fj = F.c[k]
        if Fj.is_zero():
            continue
        if j >= 0:
            term = (B ** j).mul_apoly(Fj) if j > 0 else Ser2.from_apoly(Fj, B.na, B.nb)
        else:
            term = (Binv ** (-j)).mul_apoly(Fj)
        res = term if res is None else res + term
    # precision: F known mod b^nb -> result mod tau^nb
    if res is None:
        return Ser2.zero(min(B.na, F.na), F.nb, v=F.v)
    return res.truncate(na=F.na, nb=F.nb)


class ConifoldPoint(Chart):
    def __init__(self, div, x0, NA, NB, data, safe=4):
        super().__init__(div, x0, NA, NB)
        self.data = data
        sols = self.holomorphic_solutions(NA, NB, safe)
        assert len(sols) == 5, "expected 5 holomorphic solutions, got %d" % len(sols)
        self.sols = sols
        self._frame()

    def wvec(self, f):
        th = self.th
        t1, t2 = th(f, 0), th(f, 1)
        t12 = th(t2, 0)
        t22 = th(t2, 1)
        t122 = th(t22, 0)
        return [g.coef(0, 0) for g in (f, t1, t2, t12, t22, t122)]

    def _frame(self):
        sols = self.sols
        z1P = self.x0 / 432
        z2P = self.z2.coef(0, 0)
        self.zP = (z1P, z2P)
        Q = Q_at(z1P, z2P)
        W = [self.wvec(s) for s in sols]
        pair = lambda u, v: sum(u[i] * Q[i][j] * v[j] for i in range(6) for j in range(6))
        G = [[pair(W[r], W[c]) for c in range(5)] for r in range(5)]
        # vanishing period: combination with zero restriction to b = 0
        na = sols[0].na
        M = fmpq_mat(na, 5)
        for c, s in enumerate(sols):
            p = s.bcoef(0)
            for i in range(na):
                M[i, c] = p[i] if i < p.length() else 0
        R, rk = M.rref()
        assert rk == 4, "vanishing period not unique (rank %d)" % rk
        piv = [next(c for c in range(5) if R[r, c] != 0) for r in range(rk)]
        fc = next(c for c in range(5) if c not in piv)
        vec = [fmpq(0)] * 5
        vec[fc] = 1
        for r, c in enumerate(piv):
            vec[c] = -R[r, fc]
        Xc = None
        for c in range(5):
            if vec[c] != 0:
                Xc = sols[c].scale(vec[c]) if Xc is None else Xc + sols[c].scale(vec[c])
        lead = Xc.coef(0, 1)
        assert lead != 0
        Xc = Xc.scale(1 / lead)            # X_c = b (1 + O(a, b))
        self.Xc = Xc
        wc = self.wvec(Xc)
        self.Xc_pairings = [pair(wc, W[r]) for r in range(5)]
        assert all(x == 0 for x in self.Xc_pairings), "X_c not orthogonal to holomorphic solutions"
        # X^0: solution with value 1 at P (and no b-linear vanishing part), X^2 orthogonal to X^0
        X0 = next(s for s in sols if s.coef(0, 0) != 0)
        w0 = self.wvec(X0)
        cand = []
        for s in sols:
            ws = self.wvec(s)
            cand.append((s, pair(w0, ws)))
        # pick X2 = s - (<X0,s>/<X0,r>) r with r having <X0, r> != 0, chosen to have d_a(X2/X0) != 0
        r_ = next((s for s, pv in cand if pv != 0), None)
        X2 = None
        for s, pv in cand:
            if s is X0:
                continue
            y = s if pv == 0 else (s - r_.scale(pv / next(p for q, p in cand if q is r_)))
            if y.is_zero():
                continue
            w2 = self.wvec(y)
            assert pair(w0, w2) == 0
            t2 = y * X0.inv()
            if t2.coef(1, 0) != 0 and pair(wc, w2) == 0:
                X2 = y
                break
        assert X2 is not None
        self.X0, self.X2 = X0, X2
        from holo import Frame
        inv0 = X0.inv()
        self.tc = (Xc * inv0)
        self.t2 = X2 * inv0
        self.frame = Frame(self.th, X0, [self.tc, self.t2], self.ev, self.data)
        self.gvals = self.frame.gens()
        # tau = t_c = b u(a, b): invert b = B(a, tau)
        tc = self.tc.strip()
        assert tc.v == 1
        u = Ser2(tc.c, 0, tc.na, tc.nb - 1)
        uinv = u.inv()
        # b = tau / u(a, b) : fixed point
        tau = Ser2.b_var(tc.na, tc.nb - 1)
        B = tau * uinv
        for _ in range(tc.nb + 1):
            Bn = tau * compose_b(uinv, B, None) if False else tau * compose_b(uinv, B, B.strip().inv())
            if all(Bn.coef(i, j) == B.coef(i, j) for i in range(Bn.na) for j in range(1, Bn.nb)):
                B = Bn
                break
            B = Bn
        self.B = B
        self.Binv = B.strip().inv()

    # ---------------------------------------------------------------- evaluation of ring elements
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

    def Bpow(self, j):
        if not hasattr(self, "_bp"):
            self._bp = {}
        if j not in self._bp:
            if j == 1:
                self._bp[j] = self.B
            elif j == -1:
                self._bp[j] = self.Binv
            elif j > 1:
                self._bp[j] = self.Bpow(j - 1) * self.B
            else:
                self._bp[j] = self.Bpow(j + 1) * self.Binv
        return self._bp[j]

    def polar_tau(self, G):
        """polar part in tau of G(a, b) (G already including the gauge factor): sum_{j<0} G_j(a) B^j."""
        if G.nb < 0:
            raise ValueError("polar part needs b^-1, series known to b^%d only (increase NBG)" % (G.nb - 1))
        res = None
        for k in range(len(G.c)):
            j = G.v + k
            if j >= 0:
                break
            Gj = G.c[k]
            if Gj.is_zero():
                continue
            term = self.Bpow(j).mul_apoly(Gj)
            res = term if res is None else res + term
        return None if res is None else res.truncate(na=G.na)

    def to_tau(self, F, g):
        """(X^0)^(2g-2) F as a Laurent series in tau = t_c (local normalization) and a."""
        w = self.X0 ** (2 * g - 2)
        return compose_b(F * w, self.B, self.Binv)
