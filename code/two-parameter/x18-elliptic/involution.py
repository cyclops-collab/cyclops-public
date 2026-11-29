"""
The involution symmetry I of the X_18(1,1,1,6,9) moduli space (CFKM hep-th/9403187; HKK arXiv:1501.04891 sec. 3):
    I : (zbar1, zbar2) -> (1 - zbar1, -zbar1^3 zbar2 / (1 - zbar1)^3),     I(Delta_1) ~ Delta_2,  I(Delta_2) ~ Delta_1,
under which F^(g) -> (-1)^(g-1) F^(g)  (Omega -> i Omega).

Holomorphic-limit form used here.  Take a generic point p and local coordinates (a, b), zbar = p + (a, b), and the
chart at I(p) with the pulled-back coordinates, zbar = I(p + (a, b)).  The Picard-Fuchs system is I-invariant
(checked below: the local solutions at p solve the PF system in the I-chart), so a frame (X^0, X^1, X^2) of local
solutions at p is also a frame at I(p), with the same flat coordinates.  The holomorphic limits of F^(g) in the two
charts must then agree up to the constant eps_g = lambda^(2-2g):
        F^(g)_{I-chart}(a, b) = eps_g F^(g)_{p-chart}(a, b),
coefficient by coefficient in a^i b^j.  This is linear in the ambiguity f^(g).
"""
from flint import fmpq, fmpq_poly, fmpq_mat
from series2 import Ser2
from regular import GenChart, GenEvaluator, twisted


def I_map(zb1, zb2):
    one = Ser2.const(1, zb1.na, zb1.nb)
    omz = one - zb1
    return omz, -(zb1 ** 3) * zb2 * (omz ** 3).inv()


class MapChart(GenChart):
    """Chart with zbar_i = given power series in (a, b) (regular point, invertible Jacobian)."""

    def __init__(self, zb1, zb2, NA, NB, label="map"):
        self.kind, self.p0, self.NA, self.NB = label, fmpq(0), NA, NB
        self.zb1, self.zb2 = zb1, zb2
        self.z1 = zb1.scale(fmpq(1, 432))
        self.z2 = zb2.scale(fmpq(-1, 27))
        self.ev = GenEvaluator(self.z1, self.z2, NA, NB)
        self.dlogw = (0, 0)
        J00, J01 = zb1.da(), zb1.db()
        J10, J11 = zb2.da(), zb2.db()
        det = J00 * J11 - J01 * J10
        di = det.inv()
        # theta_1 = zb1/det (J11 d_a - J10 d_b), theta_2 = zb2/det (-J01 d_a + J00 d_b)
        self.cth = [[zb1 * di * J11, -(zb1 * di * J10)], [-(zb2 * di * J01), zb2 * di * J00]]

    def th_tw(self, f, i, tw=0):
        f = Ser2(f.c, f.v, f.na, f.nb)
        return self.cth[i][0] * f.da() + self.cth[i][1] * f.db()

    def th(self, f, i):
        return self.th_tw(f, i)

    def frame(self, data, safe=4):
        """Isotropic frame (X^0, X^1, X^2) of local solutions with X^0(0) != 0 and invertible Jacobian."""
        from holo import Frame
        sols = self.solutions(0, safe)
        assert len(sols) == 6, "expected 6 solutions at a regular point, got %d" % len(sols)
        sols = [Ser2(s.c, s.v, s.na, s.nb) for s in sols]
        self.sols = sols
        n = 6
        P = lambda f, g: self.pairing(f, g).coef(0, 0)
        G = [[P(sols[i], sols[j]) for j in range(n)] for i in range(n)]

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

        comb = lambda vec: sum((sols[k].scale(vec[k]) for k in range(n) if vec[k] != 0), Ser2.zero(sols[0].na, sols[0].nb))
        i0 = next(k for k in range(n) if sols[k].coef(0, 0) != 0)
        e0 = [fmpq(1) if k == i0 else fmpq(0) for k in range(n)]
        X0 = sols[i0]
        inv0 = X0.inv()
        th = self.th
        found = None
        for u1 in perp([e0]):
            if u1 == e0:
                continue
            for u2 in perp([e0, u1]):
                if u2 in (e0, u1):
                    continue
                X1, X2 = comb(u1), comb(u2)
                t1, t2 = X1 * inv0, X2 * inv0
                det = th(t1, 0) * th(t2, 1) - th(t1, 1) * th(t2, 0)
                if det.coef(0, 0) != 0:
                    found = (X1, X2)
                    break
            if found:
                break
        assert found is not None, "no isotropic frame with invertible Jacobian"
        X1, X2 = found
        self.isotropy = [P(X0, X1), P(X0, X2), P(X1, X2)]
        assert all(x == 0 for x in self.isotropy)
        self.X0, self.Xa = X0, [X1, X2]
        return X0, [X1 * inv0, X2 * inv0]


class InvolutionPair:
    """Charts at p and I(p) sharing one frame; values of ring polynomials / RF in both."""

    def __init__(self, p1, p2, N, data, safe=4):
        from holo import Frame
        self.p = (fmpq(p1), fmpq(p2))
        a = Ser2.a_var(N, N)
        b = Ser2.b_var(N, N)
        zb1 = a + self.p[0]
        zb2 = b + self.p[1]
        self.cp = MapChart(zb1, zb2, N, N, "p")
        Izb1, Izb2 = I_map(zb1, zb2)
        self.cI = MapChart(Izb1, Izb2, N, N, "Ip")
        X0, t = self.cp.frame(data, safe)
        # PF invariance: the solutions at p solve the PF system in the I-chart
        self.pf_residual = []
        for s in self.cp.sols:
            L1, L2 = self.cI.pf(s)
            m = N - safe - 4
            self.pf_residual.append(all(L.coef(i, j) == 0 for L in (L1, L2) for i in range(m) for j in range(m)))
        self.Fp = Frame(self.cp.th, X0, t, self.cp.ev, data)
        self.FI = Frame(self.cI.th, X0, t, self.cI.ev, data)
        self.gp = self.Fp.gens()
        self.gI = self.FI.gens()
        self.N, self.safe = N, safe
        from bcov import LocalPoint
        self.pts = (LocalPoint(lambda P: self._ring_value(P, self.cp.ev, self.gp), self.cp.ev, self.gp),
                    LocalPoint(lambda P: self._ring_value(P, self.cI.ev, self.gI), self.cI.ev, self.gI))

    @staticmethod
    def _ring_value(P, ev, gv):
        cache = {}

        def gpow(v, e):
            key = (v, e)
            if key not in cache:
                cache[key] = gv[v] if e == 1 else gpow(v, e - 1) * gv[v]
            return cache[key]

        acc = None
        for k, c in P.t.items():
            term = ev(c)
            for v, e in enumerate(k):
                if e:
                    term = term * gpow(v, e)
            acc = term if acc is None else acc + term
        return acc

    def values(self, P):
        return self._ring_value(P, self.cp.ev, self.gp), self._ring_value(P, self.cI.ev, self.gI)


def inv_rows(X, pair, g, mons, m=None):
    """Rows of  F_I - eps F_p = 0  (eps = (-1)^(g-1)) on the coefficients a^i b^j, i, j < m."""
    from ambiguity import monomial_rf
    eps = fmpq((-1) ** (g - 1))
    m = m if m is not None else pair.N - pair.safe - 4
    vp, vI = X.P_value(pair.pts[0], g), X.P_value(pair.pts[1], g)
    inh = vI - vp.scale(eps)
    cols = []
    fe = getattr(pair, "fe", None)
    if fe is None:
        from fasteval import FastEval
        fe = pair.fe = (FastEval(pair.pts[0]), FastEval(pair.pts[1]))
    if min(f.na for f in fe) >= m:
        from ring import RP
        for (i, j) in mons:
            f = RP.const(monomial_rf(i, j, g))
            cols.append((fe[1].kval(f) - fe[0].kval(f).scale(eps)).to_ser())
    else:
        for (i, j) in mons:
            f = monomial_rf(i, j, g)
            cols.append(pair.cI.ev(f) - pair.cp.ev(f).scale(eps))
    rows = []
    for i in range(m):
        for j in range(m):
            row = {}
            for ci, T in enumerate(cols):
                v = T.coef(i, j)
                if v != 0:
                    row[ci] = v
            rows.append((row, -inh.coef(i, j)))
    return rows
