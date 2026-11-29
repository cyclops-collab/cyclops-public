"""
Polynomial (Yamaguchi-Yau / Hosono-Konishi) form of the BCOV recursion for a one-parameter
Calabi-Yau family (see models.py for the model data).

Generators:  u = B_1,  v1 = A_1 + 2u + 1,  v2 = B_2 - u v1,
             v3 = B_3 - u (2 v1 + L v1 - v2 + 3 L + r - 1),      L = theta log(x C_xxx)
P^{(g)} = (x^3 C_xxx)^{g-1} F^{(g)}  in  Q(x)[v1,v2,v3]   (independent of u),
P^{(g)}_n = (x^3 C_xxx)^{g-1} x^n D_x^n F^{(g)}.

Rational functions in x are represented as N(x,u,v1,v2,v3) / prod_i f_i(x)^{e_i},
with N an exact multivariate polynomial (python-flint fmpq_mpoly) and f_i the model's factors.
"""
import time
from flint import fmpq, fmpq_mpoly_ctx, fmpq_mpoly, Ordering
from kseries import Ser, FQ, BIG, ser_exp
from picardfuchs import period_data

ctx = fmpq_mpoly_ctx.get(("x", "u", "v1", "v2", "v3"), Ordering.degrevlex)
X, U, V1, V2, V3 = ctx.gens()
IX, IU, IV1, IV2, IV3 = 0, 1, 2, 3, 4


def xpoly(coeffs):
    return sum((fmpq(c) * X ** i for i, c in enumerate(coeffs)), ctx.from_dict({}))


def xderiv(coeffs):
    return [fmpq(c) * i for i, c in enumerate(coeffs)][1:] or [0]


class Model:
    """Holds the model's rational functions and derivative rules."""

    def __init__(self, data):
        self.data = data
        self.nf = len(data.factors)
        self.fnames = [f[0] for f in data.factors]
        self.fpolys = [xpoly(f[1]) for f in data.factors]
        self.fprimes = [xpoly(xderiv(f[1])) for f in data.factors]
        self.fdeg = [len(f[1]) - 1 for f in data.factors]
        self.fcoeffs = [f[1] for f in data.factors]
        nf = self.nf
        zero = tuple([0] * nf)
        self.zero_e = zero

        def unit(i):
            e = [0] * nf
            e[i] = 1
            return tuple(e)
        self.unit = unit
        # c4 = c4_const * prod f_i^{m_i}
        c4 = xpoly(data.PF_C[4])
        prod = ctx.from_dict({(0, 0, 0, 0, 0): fmpq(data.c4_const)})
        for i, m in enumerate(data.c4_exps):
            prod = prod * self.fpolys[i] ** m
        assert c4 == prod, "c4 factorization mismatch"
        self.c4exps = tuple(data.c4_exps)
        # theta log f_i  = x f_i' / f_i
        self.thlog = [RF(self, X * self.fprimes[i], unit(i)) for i in range(nf)]
        # Y = Ynum / prod f_i^{Yexps}
        self.Y = RF(self, xpoly(data.Ynum), tuple(data.Yexps))
        # 1/Y: Ynum must be const * product of powers of factors and x? we need Ynum factorization:
        # we require Ynum = const * f_j (one of the factors, possibly) or constant
        self.Yinv = self._invert_Y(data)
        # L3 = theta log Y
        Ynum = data.Ynum
        L3 = RF(self, X * xpoly(xderiv(Ynum)) * 1, zero)  # placeholder; build properly:
        # theta log Ynum = x Ynum'/Ynum : need Ynum as factor; handled via Yinv structure
        self.L3 = self._theta_log_Y(data)
        self.L = self.L3 - 2
        r1 = RF(self, xpoly(data.PF_C[3]) * fmpq(1, data.c4_const), self.c4exps)
        r2 = RF(self, xpoly(data.PF_C[2]) * fmpq(1, data.c4_const), self.c4exps)
        r3 = RF(self, xpoly(data.PF_C[1]) * fmpq(1, data.c4_const), self.c4exps)
        r4 = RF(self, xpoly(data.PF_C[0]) * fmpq(1, data.c4_const), self.c4exps)
        self.R1, self.R2, self.R3, self.R4 = r1, r2, r3, r4
        # consistency: r1 = -2L - 4
        chk = (r1 + self.L * 2 + 4).reduce()
        assert chk.is_zero(), "Yukawa coupling inconsistent with Picard-Fuchs operator: r1+2L+4 = %s" % chk
        self.R_FUN = (self.L * self.L + self.L - self.theta(self.L) - r2 + 5).reduce()
        dL, dr = self.theta(self.L), self.theta(self.R_FUN)
        third = (-3 * self.L * self.L - self.L * self.R_FUN - 3 * self.L * r1 - 5 * self.L - 3 * dL - dr
                 - self.R_FUN * r1 - 2 * self.R_FUN + r1 - r3 + 2).reduce()
        assert third.is_zero(), "Picard-Fuchs operator not of CY type (third relation fails)"
        L, R = self.L, self.R_FUN
        self.TH_U = RF(self, V2 + U * V1 - U * U, zero)
        self.TH_V1 = (L * 3 + R - 1) + (L + 2) * V1 + RF(self, -V1 * V1 - 2 * V2, zero)
        self.TH_V2 = RF(self, V3 - V1 * V2, zero)
        self.TH_V3 = (-r1) * V3 - r4 + RF(self, V2 * V2, zero) - (L + 2) * (V1 * V2) + (1 - L * 3 - R - r2) * V2
        self._rules = True

    def _invert_Y(self, data):
        """1/Y = prod f_i^{Yexps} / Ynum.  Ynum must be const * x^0 * (a factor or 1)."""
        num = xpoly(data.Ynum)
        # try to identify Ynum as const * f_j
        for j, fp in enumerate(self.fpolys):
            q, rem = divmod(num, fp)
            if rem.is_zero() and q.is_constant():
                c = q.coeffs()[0] if q.coeffs() else fmpq(0)
                e = list(data.Yexps)
                e[j] += 1
                numinv = ctx.from_dict({(0, 0, 0, 0, 0): fmpq(1) / c})
                prod = numinv
                for i, m in enumerate(data.Yexps):
                    prod = prod * self.fpolys[i] ** m
                self._Ynum_factor = (j, c)
                return RF(self, prod, tuple(self.unit(j)))
        if num.is_constant():
            c = num.coeffs()[0]
            prod = ctx.from_dict({(0, 0, 0, 0, 0): fmpq(1) / c})
            for i, m in enumerate(data.Yexps):
                prod = prod * self.fpolys[i] ** m
            self._Ynum_factor = (None, c)
            return RF(self, prod, self.zero_e)
        raise ValueError("Ynum must be a constant times one of the factors")

    def _theta_log_Y(self, data):
        j, c = self._Ynum_factor
        res = RF(self, ctx.from_dict({}), self.zero_e)
        if j is not None:
            res = res + self.thlog[j]
        for i, m in enumerate(data.Yexps):
            if m:
                res = res - self.thlog[i] * m
        return res

    # theta acting on an RF, with chain rule through u, v1, v2, v3 -------------------------
    def theta(self, rf):
        N, e = rf.N, rf.e
        res = RF(self, X * N.derivative(IX), e)
        if any(e):
            # theta(1/D) = -sum e_i x f_i'/f_i
            corr = None
            for i, ei in enumerate(e):
                if ei:
                    t = RF(self, -N * (ei * X * self.fprimes[i]), tuple(e[j] + (1 if j == i else 0) for j in range(self.nf)))
                    corr = t if corr is None else corr + t
            res = res + corr
        if getattr(self, "_rules", False):
            for idx, thv in ((IU, self.TH_U), (IV1, self.TH_V1), (IV2, self.TH_V2), (IV3, self.TH_V3)):
                dN = N.derivative(idx)
                if not dN.is_zero():
                    res = res + RF(self, dN, e) * thv
        return res

    # ------------------------------------------------------------------ recursion steps
    def P1_from_P(self, g, P, fg):
        res = self.theta(P) + (self.L3 * (1 - g)) * P + RF(self, U * (2 * g - 2), self.zero_e) * P
        if fg is not None and not fg.is_zero():
            Yg = self.Y
            for _ in range(g - 2):
                Yg = Yg * self.Y
            res = res + Yg * (self.theta(fg) + RF(self, U * (2 * g - 2), self.zero_e) * fg)
        return res.reduce()

    def P2_from_P1(self, g, P1):
        res = self.theta(P1) + (self.L3 * (1 - g)) * P1 + RF(self, U * (2 * g) - V1, self.zero_e) * P1
        return res.reduce()

    def genus1_P1(self, f1_exps=None):
        """P^{(1)}_1 = x F^{(1)}_1 = 1/2 { -A1 - (3+h11-chi/12) B1 - (1 + c2H/12) + sum_i e_i theta log f_i }
        with the side-independent part; c2H enters as a constant and is taken from side 'X'
        (the difference between the two sides is accounted for by the gauge f_1 = z at infinity)."""
        d = self.data
        if f1_exps is None:
            f1_exps = d.f1_exps
        w = fmpq(3 + d.h11) - fmpq(d.chi, 12)
        c2 = fmpq(1) + fmpq(d.sides["X"]["c2H"], 12)
        res = RF(self, (-V1 + (2 - w) * U + (1 - c2)) * fmpq(1, 2), self.zero_e)
        for i, name in enumerate(self.fnames):
            ei = fmpq(f1_exps.get(name, 0))
            if ei != 0:
                res = res + self.thlog[i] * (ei / 2)
        return res.reduce()

    def integrate_Q(self, g, Q):
        Q0, Q1, Q2 = Q.u_coefficients()
        Pa = (-Q0).integral_v(IV1)
        T2 = ((Q1 - self.L3 * Q2) - Pa.deriv_v(IV2)).reduce()
        # (the zero polynomial has degrees -1: T3 vanishes identically when chi = 24 for h11 = 1)
        if T2.N.degrees()[IV1] > 0:
            raise RuntimeError("integrability failure (v1-dependence) at genus %d" % g)
        Pb = T2.integral_v(IV2)
        T3 = (Q2 - (Pa + Pb).deriv_v(IV3)).reduce()
        if T3.N.degrees()[IV1] > 0 or T3.N.degrees()[IV2] > 0:
            raise RuntimeError("integrability failure (v3 eq) at genus %d" % g)
        Pc = T3.integral_v(IV3)
        return (Pa + Pb + Pc).reduce()


class RF:
    """N / prod f_i^{e_i}"""
    __slots__ = ("M", "N", "e")

    def __init__(self, M, N, e=None):
        self.M = M
        self.N = N
        self.e = tuple(e) if e is not None else M.zero_e

    @staticmethod
    def const(M, c):
        return RF(M, ctx.from_dict({(0, 0, 0, 0, 0): fmpq(c)}), M.zero_e)

    def __repr__(self):
        return "[%s] / (%s)" % (self.N, " ".join("%s^%d" % (n, k) for n, k in zip(self.M.fnames, self.e)))

    def is_zero(self):
        return self.N.is_zero()

    def _lift(self, e):
        N = self.N
        for i, (a, b) in enumerate(zip(self.e, e)):
            if b > a:
                N = N * self.M.fpolys[i] ** (b - a)
        return N

    def __add__(self, o):
        if not isinstance(o, RF):
            o = RF.const(self.M, o)
        e = tuple(max(a, b) for a, b in zip(self.e, o.e))
        return RF(self.M, self._lift(e) + o._lift(e), e)

    __radd__ = __add__

    def __neg__(self):
        return RF(self.M, -self.N, self.e)

    def __sub__(self, o):
        if not isinstance(o, RF):
            o = RF.const(self.M, o)
        return self + (-o)

    def __rsub__(self, o):
        return RF.const(self.M, o) - self

    def __mul__(self, o):
        if isinstance(o, RF):
            return RF(self.M, self.N * o.N, tuple(a + b for a, b in zip(self.e, o.e)))
        if isinstance(o, fmpq_mpoly):
            return RF(self.M, self.N * o, self.e)
        return RF(self.M, self.N * fmpq(o), self.e)

    __rmul__ = __mul__

    def reduce(self):
        N, e = self.N, list(self.e)
        if N.is_zero():
            return RF(self.M, N, self.M.zero_e)
        for i in range(self.M.nf):
            fp = self.M.fpolys[i]
            while e[i] > 0:
                if self.M.fdeg[i] == 1:
                    root = -fmpq(self.M.fcoeffs[i][0]) / fmpq(self.M.fcoeffs[i][1])
                    if not N.subs({"x": root}).is_zero():
                        break
                q, rem = divmod(N, fp)
                if not rem.is_zero():
                    break
                N, e[i] = q, e[i] - 1
        return RF(self.M, N, tuple(e))

    def deriv_v(self, idx):
        return RF(self.M, self.N.derivative(idx), self.e)

    def integral_v(self, idx):
        return RF(self.M, self.N.integral(idx), self.e)

    def u_coefficients(self):
        N = self.N
        assert N.degrees()[IU] <= 2
        Q0 = N.subs({"u": 0})
        Nu = N.derivative(IU)
        Q1 = Nu.subs({"u": 0})
        Q2 = Nu.derivative(IU).subs({"u": 0}) * fmpq(1, 2)
        return RF(self.M, Q0, self.e), RF(self.M, Q1, self.e), RF(self.M, Q2, self.e)

    def nterms(self):
        return len(self.N.coeffs())


# ---------------------------------------------------------------- local expansions
class Point:
    """Local data at a special point for the holomorphic (topological) limit."""

    def __init__(self, M, spec, nprec, verbose=False):
        self.M = M
        self.spec = spec
        self.kind = spec[0]
        self.nprec = nprec
        self._xpow_cache = {}
        self._dencache = {}
        d = period_data(M.data, spec, nprec + 6)
        F = self.F = d["F"]
        self.c = d["c"]
        self.at_inf = (self.kind in ("muminf", "orbinf", "kinf", "kpow", "ncinf"))
        n = nprec
        s = Ser.poly(F, [0, 1])
        self.s = s
        if self.at_inf:
            self.x_of_s = None
            self.th = lambda S: -(S.deriv() * s)
        else:
            cs = Ser.poly(F, [self.c, 1])
            self.x_of_s = cs
            self.th = lambda S: S.deriv() * cs
        th = self.th
        w0 = d["w0"].with_prec(n + 6)
        if self.kind == "muminf":
            w0 = w0 * M.data.winf_norm
        self.w0 = w0
        self.w0inv = w0.inverse()
        if self.kind in ("kinf", "ncinf"):
            a1 = d["a1"]
            self.a1 = a1
            thz = lambda S: S.deriv() * s
            op = lambda S: -(S * a1 + thz(S))
            w1reg = d["w1reg"].with_prec(n + 6)
            rho = w1reg * self.w0inv
            self.rho = rho
            one_plus = 1 + thz(rho)
            self.one_plus = one_plus
            self.A1 = -1 - thz(one_plus) * one_plus.inverse()
            self.q_of_x = s * ser_exp(F, rho, n + 6)       # q_K = z exp(rho) = exp(s)
            self.B1 = op(w0) * self.w0inv
            self.B2 = op(op(w0)) * self.w0inv
            self.B3 = op(op(op(w0))) * self.w0inv
            self.U = None
        elif self.kind in ("orbinf", "kpow"):
            # w0 = z^a1 w0hat, flat coordinate s = z^(a2-a1) shat, shat = w1hat/w0hat
            a1, a2 = d["a1"], d["a2"]
            self.a1, self.a2 = a1, a2
            thz = lambda S: S.deriv() * s
            op = lambda S: -(S * a1 + thz(S))          # theta_x acting on z^a1 f, divided by z^a1
            w1 = d["w1"].with_prec(n + 6)
            shat = w1 * self.w0inv
            self.shat = shat
            D = shat * (a2 - a1) + thz(shat)
            self.A1 = -1 - (a2 - a1) - thz(D) * D.inverse()
            self.B1 = op(w0) * self.w0inv
            self.B2 = op(op(w0)) * self.w0inv
            self.B3 = op(op(op(w0))) * self.w0inv
            self.U = None
        elif self.kind in ("mum0", "muminf"):
            w1reg = d["w1reg"].with_prec(n + 6)
            if self.at_inf:
                w1reg = w1reg * M.data.winf_norm
            rho = w1reg * self.w0inv
            self.rho = rho
            if not self.at_inf:
                one_plus = 1 + th(rho)
                self.one_plus = one_plus
                self.A1 = th(one_plus) * one_plus.inverse() - 1
                self.q_of_x = (s * ser_exp(F, rho, n + 6)) * getattr(M.data, "c_zero", 1)
            else:
                thz = lambda S: S.deriv() * s
                one_plus = 1 + thz(rho)
                self.one_plus = one_plus
                self.A1 = -(thz(one_plus) * one_plus.inverse() - 1) - 2
                self.q_of_x = (s * ser_exp(F, rho, n + 6)) * M.data.c_inf
            self.U = None
        elif d.get("half"):
            # half-conifold: U = s^(1/2) Uhat, dU/ds = s^(-1/2) D with D = Uhat/2 + s Uhat',
            # A1 = theta log(dU/ds) = theta(D)/D - (c+s)/(2s)
            Uhat = d["w1hat"].with_prec(n + 6) * self.w0inv
            self.U = None
            self.Uhat = Uhat
            D = Uhat * fmpq(1, 2) + Uhat.deriv().shift(1)
            self.A1 = th(D) * D.inverse() - (Ser.poly(F, [self.c, 1]) * fmpq(1, 2)).shift(-1)
        else:
            w1 = d["w1"].with_prec(n + 6)
            Uu = w1 * self.w0inv
            self.U = Uu
            dU = Uu.deriv()
            self.A1 = th(dU) * dU.inverse()
        if self.kind not in ("orbinf", "kinf", "kpow", "ncinf"):
            self.B1 = th(w0) * self.w0inv
            self.B2 = th(th(w0)) * self.w0inv
            self.B3 = th(th(th(w0))) * self.w0inv
        self.Lser = self.eval_rf_xonly(M.L)
        self.rser = self.eval_rf_xonly(M.R_FUN)
        self.v1 = self.A1 + 2 * self.B1 + 1
        self.v2 = self.B2 - self.B1 * self.v1
        self.v3 = self.B3 - self.B1 * (2 * self.v1 + self.Lser * self.v1 - self.v2 + 3 * self.Lser + self.rser - 1)
        self.v1 = self.v1.with_prec(n)
        self.v2 = self.v2.with_prec(n)
        self.v3 = self.v3.with_prec(n)

    def xpoly_ser(self, coeffs):
        F = self.F
        if self.at_inf:
            deg = len(coeffs) - 1
            return Ser(F, F.from_scalar_list([F.scalar(c) for c in reversed(coeffs)]), -deg, BIG)
        if self.c == 0:
            return Ser(F, F.from_scalar_list([F.scalar(c) for c in coeffs]), 0, BIG)
        comps = F.zero()
        for k, ck in enumerate(coeffs):
            if ck == 0:
                continue
            comps = F.add(comps, F.scal(ck, self.xpow(k)))
        return Ser(F, comps, 0, BIG)

    def xpow(self, k):
        F = self.F
        if k in self._xpow_cache:
            return self._xpow_cache[k]
        if k == 0:
            r = F.from_scalar_list([1])
        else:
            prev = self.xpow(k - 1)
            r = F.add(F.scal(self.c, prev), F.shift_left(prev, 1))
        self._xpow_cache[k] = r
        return r

    def den_pow(self, e):
        """Ser for 1/prod f_i^{e_i} with precision nprec."""
        e = tuple(e)
        if e in self._dencache:
            return self._dencache[e]
        n = self.nprec
        r = Ser.const(self.F, 1)
        for i, ei in enumerate(e):
            if ei == 0:
                continue
            key = ("f", i)
            if key not in self._dencache:
                self._dencache[key] = self.xpoly_ser(self.M.fcoeffs[i]).with_prec(n + 4).inverse()
            for _ in range(ei):
                r = r * self._dencache[key]
        self._dencache[e] = r
        return r

    def eval_rf_xonly(self, rf):
        d = rf.N.to_dict()
        coeffs = {}
        for k, c in d.items():
            assert k[1] == 0 and k[2] == 0 and k[3] == 0 and k[4] == 0
            coeffs[k[0]] = c
        deg = max(coeffs) if coeffs else 0
        lst = [coeffs.get(i, fmpq(0)) for i in range(deg + 1)]
        num = self.xpoly_ser(lst)
        if any(rf.e):
            return num * self.den_pow(rf.e)
        return num.with_prec(self.nprec)

    def eval_rf(self, rf, verbose=False):
        """evaluate N(x, u=B1, v(s)) / D at the point."""
        t0 = time.time()
        F = self.F
        d = rf.N.to_dict()
        groups = {}
        for k, c in d.items():
            e = (k[1], k[2], k[3], k[4])
            groups.setdefault(e, {})[k[0]] = c
        vser = {(0, 0, 0, 0): Ser.const(F, 1).with_prec(self.nprec)}
        gens = (self.B1, self.v1, self.v2, self.v3)

        def vmono(e):
            if e in vser:
                return vser[e]
            for i in range(4):
                if e[i] > 0:
                    e0 = list(e)
                    e0[i] -= 1
                    r = vmono(tuple(e0)) * gens[i]
                    vser[e] = r
                    return r
            raise RuntimeError

        total = Ser.zero(F, self.nprec)
        for e, coeffs in groups.items():
            deg = max(coeffs)
            lst = [coeffs.get(i, fmpq(0)) for i in range(deg + 1)]
            xs = self.xpoly_ser(lst)
            total = total + xs * vmono(e)
        if any(rf.e):
            total = total * self.den_pow(rf.e)
        if verbose:
            print("    eval_rf at %s: %d monomials, %.1fs" % (self.kind, len(groups), time.time() - t0))
        return total
