"""
Reduced partition-function form of the BCOV recursion (generalization of Section 3 of the note
"Conditional exact amplitudes for one-parameter Calabi-Yau threefolds", Oct 2026, from the quintic to an
arbitrary one-parameter model in the conventions of engine.py / driver.py).

Notation.  F^{(g)} = P_g / Y^{g-1} + f_g with Y = x^3 C_xxx, P_g in Q(x)[v1,v2,v3] the particular solution of
engine.integrate_Q and f_g the holomorphic ambiguity; write PP_g = P_g + Y^{g-1} f_g (the complete amplitude).
Genus one enters through P^{(1)}_1 = a1 + b1 u  (a1 in Q(x)[v1], b1 = chi/24 - 1 for h11 = 1).
Partition function  Z(s) = exp( sum_{g>=2} s^{g-1} PP_g ) = sum_n s^n Z_n,  Z_0 = 1.
The three anomaly equations of the driver (dP/dv1 = -Q0, dP/dv2 = Q1 - L3 Q2, dP/dv3 = Q2, where
Q = (P2^{(g-1)} + sum_r P1^{(g-r)} P1^{(r)})/2 = Q0 + Q1 u + Q2 u^2) become linear in Z:

    d_{v3} Z_n = K(n-1) Z_{n-1},                         K(m) = (2m + b1)(2m + b1 + 1) / 2,
    d_{v2} Z_n = (2m + b1 + 1) T_m - L3 K(m) Z_m,        m = n - 1,
    d_{v1} Z_n = -1/2 [ theta T_m - m L3 T_m + a1 T_m + v2 (2m + b1) Z_m - v1 T_m ],

with T_m = theta Z_m - m L3 Z_m + a1 Z_m  (T_0 = a1).  Restricting to v3 = 0 (bar) closes on the reduced
coefficients Zbar_n in Q(x)[v1,v2]:  theta|_{v3=0} = D0 + W d_{v3}, with D0 = theta_x + (theta v1) d_{v1}
- v1 v2 d_{v2} and W = (theta v3)|_{v3=0}, and d_{v3} T_m |_{v3=0} = C_m = d_{v2} Zbar_m
+ K(m-1) (Tbar_{m-1} + L3 Zbar_{m-1}).  Hence

    Tbar_m = D0 Zbar_m + (a1 - m L3) Zbar_m + K(m-1) W Zbar_{m-1},
    R_b    = (2m + b1 + 1) Tbar_m - L3 K(m) Zbar_m,
    R_a    = -1/2 [ D0 Tbar_m + (a1 - m L3 - v1) Tbar_m + W C_m + (2m + b1) v2 Zbar_m ],
    Zbar_n = int R_b dv2 + int ( R_a - d_{v1} int R_b dv2 ) dv1  + Y^n f_{n+1}(x).

The complete Z_n is recovered as  Z_n = sum_j v3^j/j! K(n-1)...K(n-j) Zbar_{n-j}  and the amplitude as
PP_{n} = Z_n - sum_{k<n} (k/n) PP_k Z_{n-k}; both are only needed as local series at the special points, where
the boundary conditions (gap, regularity, constant maps, vanishing GV invariants) are imposed exactly as in
driver.py.  Only the reduced polynomials Zbar_m (m <= n) are stored.
"""
import time
from flint import fmpq
from engine import RF, X, V1, V2, IX, IU, IV1, IV2, IV3, Point
from kseries import Ser
from driver import Model


class LazyFP:
    """Placeholder for FP = P_g^{part} / Y^{g-1}: only its denominator exponents (for the series precision)."""
    __slots__ = ("e",)

    def __init__(self, e):
        self.e = tuple(e)


class ReducedModel(Model):
    def __init__(self, data, Dmax=12, verbose=True, f1_exps=None):
        super().__init__(data, Dmax, verbose, f1_exps)
        M = self.M
        P11 = self.P1[1]
        N = P11.N
        self.a1 = RF(M, N.subs({"u": 0}), P11.e).reduce()
        Nb = N.derivative(IU)
        assert Nb.derivative(IU).is_zero(), "P1^(1) must be linear in u"
        b1 = RF(M, Nb, P11.e).reduce()
        assert not any(b1.e) and (b1.N.is_zero() or b1.N.is_constant()), "u-coefficient of P1^(1) must be constant"
        self.b1 = fmpq(0) if b1.N.is_zero() else fmpq(b1.N.coeffs()[0])
        self.W = RF(M, M.TH_V3.N.subs({"v3": 0}), M.TH_V3.e).reduce()
        self.Zbar = {0: RF.const(M, 1)}      # reduced coefficients of the partition function (complete)
        self.Tbar = {}                        # Tbar_m for the last m
        self.Zpart = None                     # reduced particular solution of the current genus
        self._cur = None
        self._points = {}                     # spec -> Point (kept across genera, with a precision margin)
        self._zser = {}                       # spec -> {k: local series of the complete Zbar_k at that Point}
        self._zpart_ser = {}                  # spec -> local series of the current Zpart
        self.say("reduced recursion: b1 = %s, K(m) = (2m + b1)(2m + b1 + 1)/2" % self.b1)

    # ------------------------------------------------------------------ operators
    def K(self, m):
        return (2 * m + self.b1) * (2 * m + self.b1 + 1) / 2

    def D0(self, rf):
        """theta restricted to Q(x)[v1,v2]: theta_x + (theta v1) d_v1 - v1 v2 d_v2."""
        M = self.M
        N, e = rf.N, rf.e
        res = RF(M, X * N.derivative(IX), e)
        if any(e):
            for i, ei in enumerate(e):
                if ei:
                    res = res + RF(M, -N * (ei * X * M.fprimes[i]),
                                   tuple(e[j] + (1 if j == i else 0) for j in range(M.nf)))
        d1 = N.derivative(IV1)
        if not d1.is_zero():
            res = res + RF(M, d1, e) * M.TH_V1
        d2 = N.derivative(IV2)
        if not d2.is_zero():
            res = res + RF(M, d2 * (-V1 * V2), e)
        return res.reduce()

    # ------------------------------------------------------------------ recursion interface
    def particular(self, g, t0):
        M = self.M
        n = g - 1
        m = n - 1
        L3 = M.L3
        Zm = self.Zbar[m]
        if m == 0:
            Tm = self.a1
            Cm = None
        else:
            Zmm = self.Zbar[m - 1]
            Tm = (self.D0(Zm) + (self.a1 - L3 * m) * Zm + (self.W * Zmm) * self.K(m - 1)).reduce()
            Cm = (Zm.deriv_v(IV2) + (self.Tbar[m - 1] + L3 * Zmm) * self.K(m - 1)).reduce()
        t1 = time.time()
        Rb = (Tm * (2 * m + self.b1 + 1) - (L3 * Zm) * self.K(m)).reduce()
        Ra = self.D0(Tm) + (self.a1 - L3 * m - RF(M, V1)) * Tm + RF(M, V2 * (2 * m + self.b1)) * Zm
        if Cm is not None:
            Ra = Ra + self.W * Cm
        Ra = (Ra * fmpq(-1, 2)).reduce()
        Zb = Rb.integral_v(IV2)
        T2 = (Ra - Zb.deriv_v(IV1)).reduce()
        if T2.N.degrees()[IV2] != 0:
            raise RuntimeError("integrability failure (v2-dependence of the v1 source) at genus %d" % g)
        Zpart = (Zb + T2.integral_v(IV1)).reduce()
        if not (Zpart.deriv_v(IV2) - Rb).reduce().is_zero() or not (Zpart.deriv_v(IV1) - Ra).reduce().is_zero():
            raise RuntimeError("derivative check of the reduced solution failed at genus %d" % g)
        assert Zpart.N.degrees()[IV3] == 0 and Zpart.N.degrees()[IU] == 0
        self.Tbar[m] = Tm
        if m - 1 in self.Tbar:
            del self.Tbar[m - 1]
        self.Zpart = Zpart
        self._cur = g
        self.say("  Zbar_%d (particular): %d terms, denominators %s, x-degree %d, %.1fs (sources %.1fs)"
                 % (n, Zpart.nterms(), dict(zip(M.fnames, Zpart.e)), Zpart.N.degrees()[0], time.time() - t0, t1 - t0))
        # denominator exponents of the complete FP, for the choice of the series precision
        e = [0] * M.nf
        for k in range(n):
            e = [max(a, b) for a, b in zip(e, self.Zbar[k].e)]
        e = [max(a, b) for a, b in zip(e, Zpart.e)]
        e = [a + n * b for a, b in zip(e, M.Yinv.e)]
        return Zpart, LazyFP(e)

    def point(self, spec, nprec):
        """Points are kept across genera (with a precision margin) so that the local series of the stored
        Zbar_k can be cached; a point is rebuilt, and its cache cleared, only when more precision is needed."""
        key = tuple(spec)
        pt = self._points.get(key)
        if pt is None or pt.nprec < nprec:
            g = self._cur or 2
            pt = Point(self.M, spec, nprec + 3 * g + 10)
            self._points[key] = pt
            self._zser[key] = {}
            self._zpart_ser.pop(key, None)
        return pt

    def eval_FP(self, pt, FP):
        """Local series of P_g^{part} / Y^{g-1} at pt from the reduced coefficients."""
        t0 = time.time()
        M = self.M
        g = self._cur
        n = g - 1
        F = pt.F
        key = tuple(pt.spec)
        cache = self._zser.setdefault(key, {})
        nnew = 0
        for k in range(n):
            if k not in cache:
                cache[k] = pt.eval_rf(self.Zbar[k])
                nnew += 1
        Zs = [cache[k] for k in range(n)] + [pt.eval_rf(self.Zpart)]
        self._zpart_ser[key] = Zs[n]
        v3 = pt.v3
        v3pow = [Ser.const(F, 1).with_prec(pt.nprec)]
        for j in range(1, n + 1):
            v3pow.append(v3pow[-1] * v3)
        Zfull = []
        for k in range(n + 1):
            tot = Zs[k]
            coef = fmpq(1)
            for j in range(1, k + 1):
                coef = coef * self.K(k - j) / j
                if coef != 0:
                    tot = tot + (Zs[k - j] * v3pow[j]) * coef
            Zfull.append(tot)
        Pser = {}
        for k in range(1, n + 1):
            tot = Zfull[k]
            for i in range(1, k):
                tot = tot - (Pser[i] * Zfull[k - i]) * fmpq(i, k)
            Pser[k] = tot
        Yinv = pt.eval_rf_xonly(M.Yinv)
        res = Pser[n] * (Yinv ** n)
        if self.verbose:
            print("    eval_FP at %s: %d reduced polynomials evaluated (%d cached), %.1fs" % (pt.kind, nnew + 1, n - nnew, time.time() - t0))
        return res

    def store(self, g, P, fg, t0):
        M = self.M
        n = g - 1
        Yn = RF.const(M, 1)
        for _ in range(n):
            Yn = Yn * M.Y
        self.Zbar[n] = (self.Zpart + Yn * fg).reduce()
        amb = (Yn * fg).reduce()
        for key, zp in self._zpart_ser.items():
            pt = self._points[key]
            self._zser[key][n] = zp + pt.eval_rf_xonly(amb)
        self._zpart_ser = {}
        self.Zpart = None
        self.say("  Zbar_%d stored: %d terms (total stored %d terms); genus %d total %.1fs"
                 % (n, self.Zbar[n].nterms(), sum(z.nterms() for z in self.Zbar.values()), g, time.time() - t0))

    # ------------------------------------------------------------------ checkpoint
    def last_genus(self):
        return max(self.Zbar) + 1

    def recursion_state(self):
        return {"reduced": True,
                "Zbar": {k: self._rf_dump(rf) for k, rf in self.Zbar.items() if k > 0},
                "Tbar": {m: self._rf_dump(rf) for m, rf in self.Tbar.items()}}

    def load_recursion_state(self, state):
        if "Zbar" not in state:
            raise RuntimeError("checkpoint was written by the full recursion (run_model.py)")
        for k, dump in state["Zbar"].items():
            self.Zbar[k] = self._rf_load(dump)
        for m, dump in state["Tbar"].items():
            self.Tbar[m] = self._rf_load(dump)
