"""
Driver: integrates the BCOV holomorphic anomaly equation genus by genus for a one-parameter
model with two MUM points (see models.py), fixing the holomorphic ambiguity f_g(x) with
   * the conifold gap conditions at all conifold points (number fields handled exactly),
   * regularity at the apparent singularities,
   * the constant-map contributions at both MUM points,
   * vanishing of Gopakumar-Vafa invariants in low degree.
"""
import sys, time, json, os
from math import floor, factorial
from flint import fmpq, fmpq_mat, fmpq_poly
import sympy
from kseries import Ser, FQ, NF, BIG, ser_revert, ser_compose
from engine import Model as EngineModel, RF, ctx, X, U, V1, V2, V3, xpoly, Point
from models import MODELS, HK


def bernoulli(n):
    b = sympy.bernoulli(n)
    return fmpq(int(b.p), int(b.q))


def const_map(chi, g):
    return fmpq((-1) ** g * chi, 2) * abs(bernoulli(2 * g)) * abs(bernoulli(2 * g - 2)) / (2 * g * (2 * g - 2) * factorial(2 * g - 2))


def gap_leading(g):
    return abs(bernoulli(2 * g)) / (2 * g * (2 * g - 2))


_AHG = {}


def gv_coeff(h, g):
    key = (h, g)
    if key in _AHG:
        return _AHG[key]
    n = g + 2
    T = fmpq_poly([fmpq((-1) ** m, 4 ** m * factorial(2 * m + 1)) for m in range(n)])
    if h == 0:
        T2 = T.mul_low(T, n)
        inv = fmpq_poly([1])
        prec = 1
        while prec < n:
            prec = min(2 * prec, n)
            inv = inv.mul_low(fmpq_poly([2]) - T2.mul_low(inv, prec), prec)
        val = inv[g] if g < inv.length() else fmpq(0)
    else:
        P = T.pow_trunc(2 * h - 2, n) if h > 1 else fmpq_poly([1])
        idx = g - h
        val = P[idx] if 0 <= idx < P.length() else fmpq(0)
    _AHG[key] = val
    return val


def gv_from_N(Ng, g, d, n_lower):
    val = Ng
    for k in range(2, d + 1):
        if d % k == 0:
            dd = d // k
            for h in range(0, g + 1):
                nh = n_lower.get(h, {}).get(dd)
                if nh is None or nh == 0:
                    continue
                val -= nh * gv_coeff(h, g) * fmpq(k) ** (2 * g - 3)
    for h in range(0, g):
        nh = n_lower.get(h, {}).get(d)
        if nh:
            val -= nh * gv_coeff(h, g)
    return val


def N_from_gv_zero(g, d, n_lower):
    return -gv_from_N(fmpq(0), g, d, n_lower)


# ---------------- non-commutative MUM point (Z_2 nc-resolution, Katz-Klemm-Schimannek-Sharpe arXiv:2212.08655)
# F_g^{nc} = sum_{beta,l} n_g^{beta,l} sum_m m^{2g-3} c(h,g) (-1)^{ml} q_nc^{m beta}: odd covers carry
# d_h(gamma) = n_h^{gamma,0} - n_h^{gamma,1} (zero for odd gamma, since F^{nc} is even in q_nc), even covers carry
# s_h(gamma) = n_h^{gamma,0} + n_h^{gamma,1} = n_h(gamma) of the smooth deformation X_def.  The expansion variable is
# Q = q_nc^2, and the coefficient of Q^k is N_g(beta = 2k).
def const_map_nc(chi_hat, ms, g):
    """KKSS (3.38): chi/2 -> chi(Xhat)/2 + (1 - 2^(2g-2)) m_s for the nc-resolution with m_s 2-torsion exceptional curves."""
    return const_map(chi_hat + 2 * (1 - 4 ** (g - 1)) * ms, g)


def gv_from_N_nc(Ng, g, k, dlow, sdef):
    """d_g(2k) from N_g(2k); dlow[h][k'] = d_h(2k') (genus g entries for k' < k as known so far), sdef(h, gamma) = s_h(gamma)."""
    beta = 2 * k
    val = Ng
    for m in range(1, beta + 1):
        if beta % m:
            continue
        gam = beta // m
        for h in range(0, g + 1):
            if m == 1 and h == g:
                continue
            if m % 2:
                w = dlow.get(h, {}).get(gam // 2)
            else:
                w = sdef(h, gam)
            if not w:
                continue
            val -= w * gv_coeff(h, g) * fmpq(m) ** (2 * g - 3)
    return val


def N_from_gv_zero_nc(g, k, dlow, sdef):
    return -gv_from_N_nc(fmpq(0), g, k, dlow, sdef)


def _nc_rows(k, G, Nk, kappa_def, known_d, known_s, gd, gs):
    """rows (g = 0..G) of the linear relations N_g(2k) - known = sum coeff * unknown; unknowns d_h(2k), s_h(k)."""
    gC = lambda b: floor(1 + fmpq(b, 2) + fmpq(b * b, 2 * kappa_def))
    unk = [("d", h) for h in range(gd + 1)] + [("s", h) for h in range(gs + 1)]
    rows, rhs = [], []
    for g in range(G + 1):
        val = Nk[g] if Nk is not None else fmpq(0)
        for m in range(3, 2 * k + 1):
            if (2 * k) % m:
                continue
            gam = 2 * k // m
            for h in range(g + 1):
                w = (known_d.get(gam // 2, {}) if m % 2 else known_s.get(gam, {})).get(h)
                if w is None:
                    if h > gC(gam):
                        continue
                    return None
                val -= w * gv_coeff(h, g) * fmpq(m) ** (2 * g - 3)
        rows.append([fmpq(0) if h > g else (gv_coeff(h, g) * (fmpq(1) if kind == "d" else fmpq(2) ** (2 * g - 3)))
                     for kind, h in unk])
        rhs.append(val)
    return unk, rows, rhs


def _particular(rows, rhs, n):
    """rref particular solution (free variables 0); returns (x, rank(A), rank([A|b]))."""
    A = fmpq_mat(len(rows), n, [v for rw in rows for v in rw])
    Ab = fmpq_mat(len(rows), n + 1, [v for rw, bb in zip(rows, rhs) for v in rw + [bb]])
    R, rk = Ab.rref()
    x = [fmpq(0)] * n
    for i in range(rk):
        for p in range(n):
            if R[i, p] != 0:
                x[p] = R[i, n] / R[i, p]
                break
    return x, A.rank(), rk


def nc_fit_k(k, G, Nk, kappa_def, known_d, known_s):
    """Unknown X_def (ncpoint sdef_fit=True): fit d_h(2k) (h <= gC(2k)) and s_h(k) (h <= gC(k)) of the Z_2 nc point from
    N_h(2k), h = 0..G (Nk[h]); gC(beta) = floor(1 + beta/2 + beta^2/(2 kappa_def)) (Hodge-index bound of X_def, both sectors).
    The even covers are not all identifiable: (2 sin lambda)^(2h-2) = (u(4-u))^(h-1), u = (2 sin lambda/2)^2, so the double
    cover of s_h (h >= 1) is a combination of single covers of genus h..2h-1 and can be absorbed into d_j(2k), j <= gC(2k)
    (consistently for every multicover m, 2m).  The particular solution with the free unknowns set to 0 is returned;
    predictions are made only for rows in the row space (nc_fit_predict), so they do not depend on this choice.
    Returns (d, s, consistent) or None if the multicover data of lower degrees are missing."""
    gC = lambda b: floor(1 + fmpq(b, 2) + fmpq(b * b, 2 * kappa_def))
    gd, gs = gC(2 * k), gC(k)
    r = _nc_rows(k, G, Nk, kappa_def, known_d, known_s, gd, gs)
    if r is None:
        return None
    unk, rows, rhs = r
    x, rA, rAb = _particular(rows, rhs, len(unk))
    d = {h: x[i] for i, (kind, h) in enumerate(unk) if kind == "d"}
    s_ = {h: x[i] for i, (kind, h) in enumerate(unk) if kind == "s"}
    for h in range(gd + 1, G + 2):
        d[h] = fmpq(0)
    for h in range(gs + 1, G + 2):
        s_[h] = fmpq(0)
    return d, s_, rA == rAb


def nc_fit_predict(k, g, Nk_low, kappa_def, known_d, known_s):
    """Predicted N_g(2k) from N_h(2k), h < g, when genus g is above both bounds and its relation lies in the row space
    of the relations at genus < g; else None."""
    gC = lambda b: floor(1 + fmpq(b, 2) + fmpq(b * b, 2 * kappa_def))
    gd, gs = gC(2 * k), gC(k)
    if g <= gd or g <= gs:
        return None
    Next = dict(Nk_low); Next[g] = fmpq(0)
    r = _nc_rows(k, g, Next, kappa_def, known_d, known_s, gd, gs)
    if r is None:
        return None
    unk, rows, rhs = r
    x, rA, rAb = _particular(rows[:g], rhs[:g], len(unk))
    if rA != rAb:
        return None
    A2 = fmpq_mat(g + 1, len(unk), [v for rw in rows for v in rw])
    if A2.rank() != rA:
        return None
    return sum((rows[g][i] * x[i] for i in range(len(unk))), fmpq(0)) - rhs[g]


class Model:
    def __init__(self, data=HK, Dmax=12, verbose=True, f1_exps=None):
        self.data = data
        self.M = EngineModel(data)
        self._lead_data = {}
        self.Dmax = Dmax
        self.verbose = verbose
        self.P, self.P1, self.P2, self.f, self.fcoef = {}, {}, {}, {}, {}
        self.n = {sd: {} for sd in data.sides}
        self.N = {sd: {} for sd in data.sides}
        self.kappa = {}          # per conifold spec: NF element (k_U^2)
        self.log = []
        self.P1[1] = self.M.genus1_P1(f1_exps).reduce()
        self.P2[1] = self.M.P2_from_P1(1, self.P1[1])
        self.sides = tuple((sd, {"X": ("mum0",), "Xp": ("muminf",), "Xnc": ("ncinf",)}[sd]) for sd in data.sides)
        self.nc = getattr(data, "ncpoint", None)
        if self.nc is not None:
            T = self.nc["sdef_table"]
            self.sdef = lambda h, gam: (fmpq(T[h][gam - 1]) if h < len(T) and gam <= len(T[h]) and T[h][gam - 1] is not None
                                        else (_ for _ in ()).throw(KeyError("X_def invariant n_%d(%d) not available" % (h, gam))))
            self.nc_refined = {}
        self.orbifold = getattr(data, "orbifold", None)
        self.known_kappa = dict(getattr(data, "known_kappa", {}))
        for ci, comps in getattr(data, "kappa_nf", {}).items():
            Fc = Point(self.M, ("conifold", ci), 4).F
            self.known_kappa[ci] = Fc.scalar_from_components([fmpq(c) for c in comps])
        self.kpoint = getattr(data, "kpoint", None)
        self.poly_deg = getattr(data, "poly_deg", lambda g: 2 * g - 2)
        self.genus01()

    def say(self, *a):
        if self.verbose:
            print(*a, flush=True)
        self.log.append(" ".join(str(x) for x in a))

    # ---------------------------------------------------------- genus 0 and 1
    def genus01(self):
        Dmax = self.Dmax
        M = self.M
        for side, spec in self.sides:
            pt = Point(M, spec, Dmax + 6)
            F = pt.F
            s = pt.s
            cc = fmpq(self.data.c_inf if side == "Xp" else (self.nc["c"] if side == "Xnc" else getattr(self.data, "c_zero", 1)))
            # (q_of_x includes the constant c for mum0/muminf, not for ncinf, where Q = c z exp(rho))
            xq = ser_revert(F, pt.q_of_x * (1 / cc) if side != "Xnc" else pt.q_of_x, Dmax + 2)
            # with q = c x exp(rho): invert q/c = x exp(rho) -> x(q/c); handle c by scaling the series
            if cc != 1:
                xq = scale_series(F, xq, 1 / cc)   # x as a function of q
            self._xq = getattr(self, "_xq", {})
            self._xq[side] = xq
            Yser = pt.eval_rf_xonly(M.Y)
            one_plus = pt.one_plus
            sign = 1 if side == "X" else -1
            K = (pt.w0inv * pt.w0inv) * Yser * (one_plus.inverse() ** 3) * sign
            if side == "Xnc":
                # W0 = N z^(1/2) w0hat: C_QQQ = -Y/W0^2 (dlog x/dlog Q)^3 tends to kappa/8 (Q = q_nc^2); fix N^2 by it
                K = K.shift(-1)
                self._ncnorm2 = K.coeff(0) / (fmpq(self.nc["kappa"]) / 8)
                K = K * (1 / self._ncnorm2)
                self.say("  nc point: W0^2 normalization N^2 = %s" % self._ncnorm2)
            Kq = ser_compose(F, K.with_prec(Dmax + 1), xq, Dmax + 1)
            H3 = self.data.sides[side]["H3"]
            if side != "Xnc" and Kq.coeff(0) != H3:
                raise RuntimeError("classical triple intersection mismatch at %s: %s vs %d" % (side, Kq.coeff(0), H3))
            self.N[side][0], self.n[side][0] = {}, {}
            for d in range(1, Dmax + 1):
                Nd = Kq.coeff(d) / d ** 3
                self.N[side][0][d] = Nd
                try:
                    self.n[side][0][d] = (gv_from_N_nc(Nd, 0, d, self.n[side], self.sdef) if side == "Xnc"
                                          else gv_from_N(Nd, 0, d, self.n[side]))
                except KeyError:        # X_def invariant not available (nc point): keep N, skip n
                    continue
            P1s = pt.eval_rf(self.P1[1])
            thq_logx = (xq.deriv() * s) * xq.inverse()
            dF1 = thq_logx * ser_compose(F, P1s.with_prec(Dmax + 1), xq, Dmax + 1) * sign
            self.N[side][1], self.n[side][1] = {}, {}
            for d in range(1, Dmax + 1):
                Nd = dF1.coeff(d) / d
                self.N[side][1][d] = Nd
                try:
                    self.n[side][1][d] = (gv_from_N_nc(Nd, 1, d, self.n[side], self.sdef) if side == "Xnc"
                                          else gv_from_N(Nd, 1, d, self.n[side]))
                except KeyError:
                    continue
            self.say("genus 0 GV %s:" % side, [str(self.n[side][0][d]) for d in range(1, min(Dmax, 8) + 1) if d in self.n[side][0]])
            self.say("genus 1 GV %s:" % side, [str(self.n[side][1][d]) for d in range(1, min(Dmax, 8) + 1) if d in self.n[side][1]])
            c2exp = -fmpq(self.data.sides[side]["c2H"], 24) * (fmpq(1, 2) if side == "Xnc" else 1)
            self.say("  F_1 constant term at %s: %s (expected -c2H/24 = %s%s)" % (side, dF1.coeff(0), c2exp,
                     " in the variable Q = q_nc^2" if side == "Xnc" else ""))
            if side == "Xnc":
                for g in (0, 1):
                    self.nc_refined[g] = self.refine_nc(g)

    def refine_nc(self, g):
        """n_g^{beta,0}, n_g^{beta,1} = (s +- d)/2 for beta = 1..2 Dmax (s from X_def, d from the nc point; d = 0 for odd beta)."""
        out = {}
        for beta in range(1, 2 * self.Dmax + 1):
            try:
                sv = self.sdef(g, beta)
            except KeyError:
                break
            dv = self.n["Xnc"][g].get(beta // 2, fmpq(0)) if beta % 2 == 0 else fmpq(0)
            out[beta] = ((sv + dv) / 2, (sv - dv) / 2)
        return out

    # ---------------------------------------------------------- ambiguity basis
    def ambiguity_basis(self, g):
        M = self.M
        basis = []
        e = 2 * g - 2
        for i in range(0, self.poly_deg(g) + 1):
            basis.append(("a%d" % i, RF(M, X ** i)))
        for fi, name in enumerate(M.fnames):
            if name not in self.data.pole_factors:
                continue
            deg = M.fdeg[fi]
            if deg == 1:
                # b_j / f^j, j=1..e  (written over f^e)
                for j in range(1, e + 1):
                    basis.append(("%s_%d" % (name, j), RF(M, M.fpolys[fi] ** (e - j), tuple(e if k == fi else 0 for k in range(M.nf)))))
            else:
                for k in range(0, deg * e):
                    basis.append(("%s_%d" % (name, k), RF(M, X ** k, tuple(e if kk == fi else 0 for kk in range(M.nf)))))
        return basis

    def f_from_solution(self, g, sol, basis):
        tot = RF.const(self.M, 0)
        for (label, rf), v in zip(basis, sol):
            if v != 0:
                tot = tot + rf * v
        return tot.reduce()

    def kernel_diagnostic(self, A, Rb, rank, ncol):
        """Underdetermined system: print the local coefficients at a C-point at infinity for a particular solution and
        the effect of each kernel vector on them, so that coefficients untouched by the kernel can still be read off."""
        orb = getattr(self, "_orb_series", None)
        if orb is None:
            return
        RA, rA = A.rref()

        def pivots(Rm, r):
            piv = []
            for i in range(r):
                j = 0
                while j < ncol and Rm[i, j] == 0:
                    j += 1
                piv.append(j)
            return piv
        piv = pivots(RA, rA)
        kers = []
        for f in [j for j in range(ncol) if j not in piv]:
            v = [fmpq(0)] * ncol
            v[f] = fmpq(1)
            for i, p in enumerate(piv):
                v[p] = -RA[i, f]
            kers.append(v)
        sol = [fmpq(0)] * ncol
        for i, p in enumerate(pivots(Rb, rank)):
            sol[p] = Rb[i, ncol]
        ser_inh_o, ser_cols_o, m2 = orb
        ks = list(range(-m2, -m2 + 5))

        def combo(k, vec, base):
            tot = base.coeff(k) if base is not None else None
            for j in range(min(ncol, len(ser_cols_o))):      # the normalization columns (genus 2) have no series
                if vec[j] != 0:
                    term = ser_cols_o[j].coeff(k) * vec[j]
                    tot = term if tot is None else tot + term
            return tot
        self.say("  kernel dimension %d; C-point coefficients z^%d..z^%d for a particular solution: %s"
                 % (len(kers), ks[0], ks[-1], [str(combo(k, sol, ser_inh_o)) for k in ks]))
        for v in kers:
            self.say("    effect of a kernel vector on these coefficients: %s" % [str(combo(k, v, None)) for k in ks])

    # ---------------------------------------------------------- one genus
    def run_genus(self, g, vanishing=None, skip_leading=()):
        """skip_leading: conifold indices (or "orb") whose leading gap coefficient is not imposed (measured instead)."""
        M = self.M
        self.skip_leading_set = set(skip_leading) if g > 2 else set()
        t0 = time.time()
        self.say("=" * 70)
        self.say("genus %d" % g)
        P, FP = self.particular(g, t0)
        basis = self.ambiguity_basis(g)
        nunk = len(basis)
        unknowns = [b[0] for b in basis]
        kappa_cols = {}
        if g == 2:
            for ci, (fidx, minpoly) in enumerate(self.data.conifolds):
                if ci in self.known_kappa:
                    self.kappa[ci] = self.known_kappa[ci]
                    continue
                k = len(minpoly) - 1
                kappa_cols[ci] = []
                for comp in range(k):
                    kappa_cols[ci].append(len(unknowns))
                    unknowns.append("kappa%d_%d" % (ci, comp))
            if self.orbifold is not None and not self.orbifold.get("regular"):
                if "orb" in self.known_kappa:
                    self.kappa["orb"] = self.known_kappa["orb"]
                else:
                    kappa_cols["orb"] = [len(unknowns)]
                    unknowns.append("kappa_orb")
        rows = []
        Dmax = self.Dmax
        lead = gap_leading(g)

        # ---------------- conifold gap conditions
        for ci, (fidx, minpoly) in enumerate(self.data.conifolds):
            t1 = time.time()
            nprec = sum(FP.e) + 2 * g + 10
            pc = self.point(("conifold", ci), nprec)
            F = pc.F
            k = F.k
            w0pow = pc.w0 ** (2 * g - 2)
            if pc.U is None:
                # half-conifold (exponents 0,1/2,1/2,1): w0^(2g-2) F^(g) = mult^(2-g) c_g kappa^(g-1) U^(2-2g) + O(s^0) with
                # U^(2-2g) = s^(1-g) Uhat^(2-2g), Uhat(0) = 1: all coefficients of s^-1 ... s^-(2g-2) are fixed
                m = 2 * g - 2
                Gi = self.eval_FP(pc, FP) * w0pow
                Gc = [pc.eval_rf(rf) * w0pow for label, rf in basis]
                assert min([Gi.val] + [S.val for S in Gc]) >= -m, "pole order too high at half-conifold %d" % ci
                assert pc.Uhat.coeff(0) == F.one_scalar()
                Lser = (pc.Uhat.with_prec(m + 2).inverse() ** m).shift(1 - g) * lead
                inh = [F.comps_of(Gi.coeff(-kk)) for kk in range(1, m + 1)]
                cols_c = [[F.comps_of(S.coeff(-kk)) for kk in range(1, m + 1)] for S in Gc]
                self._lead_data[ci] = (F, inh[g - 2], [c[g - 2] for c in cols_c])
                mult = getattr(self.data, "gap_mult", {}).get(ci, 1)
                for kk in range(1, m + 1):
                    if kk == g - 1 and ci in skip_leading and g > 2:
                        continue
                    if g == 2 and ci not in self.known_kappa:
                        rhs = None if kk == 1 else F.comps_of(F.zero_scalar())
                    else:
                        rhs = F.comps_of((self.kappa[ci] ** (g - 1)) * Lser.coeff(-kk) * (fmpq(mult) ** (2 - g)))
                    for comp in range(k):
                        row = {j: cols_c[j][kk - 1][comp] for j in range(nunk) if cols_c[j][kk - 1][comp] != 0}
                        if rhs is None:
                            row[kappa_cols[ci][comp]] = -lead
                            r = -inh[kk - 1][comp]
                        else:
                            r = rhs[comp] - inh[kk - 1][comp]
                        rows.append((row, r, "half-conifold%d s^-%d comp %d" % (ci, kk, comp)))
                self.say("  half-conifold %d: %d rows (%.1fs)" % (ci, k * m, time.time() - t1))
                continue
            Uc = pc.U.with_prec(2 * g + 4)
            sU = ser_revert(F, Uc, 2 * g + 4)
            m = 2 * g - 2

            def to_U(G):
                H = G.shift(m)
                assert H.val >= 0, "pole order too high at conifold %d: val %d" % (ci, G.val)
                Hc = ser_compose(F, H.with_prec(m + 1), sU, m + 1)
                ratio = sU.shift(-1).with_prec(m + 1)
                fac = (ratio.inverse() ** m).with_prec(m + 1)
                tot = (Hc * fac).shift(-m)
                return [tot.coeff(-kk) for kk in range(1, m + 1)]

            inh = [F.comps_of(v) for v in to_U(self.eval_FP(pc, FP) * w0pow)]
            cols_c = [[F.comps_of(v) for v in to_U(pc.eval_rf(rf) * w0pow)] for label, rf in basis]
            self._lead_data[ci] = (F, inh[m - 1], [c[m - 1] for c in cols_c])
            for kk in range(1, m + 1):
                if kk == m and ci in skip_leading and g > 2:
                    continue
                mult = getattr(self.data, "gap_mult", {}).get(ci, 1)
                if kk < m:
                    rhs = F.comps_of(F.zero_scalar())
                elif g == 2 and ci not in self.known_kappa:
                    rhs = None
                else:
                    # leading coefficient mult * c_g * kappa^(g-1); kappa fitted at g=2 absorbs mult: mult^(2-g)
                    rhs = F.comps_of((self.kappa[ci] ** (g - 1)) * lead * (fmpq(mult) ** (2 - g)))
                for comp in range(k):
                    row = {}
                    for j in range(nunk):
                        cv = cols_c[j][kk - 1][comp]
                        if cv != 0:
                            row[j] = cv
                    if rhs is None:
                        row[kappa_cols[ci][comp]] = -lead
                        r = -inh[kk - 1][comp]
                    else:
                        r = rhs[comp] - inh[kk - 1][comp]
                    rows.append((row, r, "conifold%d U^-%d comp %d" % (ci, kk, comp)))
            self.say("  conifold %d (degree %d field): %d rows (%.1fs)" % (ci, k, k * m, time.time() - t1))

        # ---------------- orbifold point at infinity without massless states (HKQ class 1): regularity of
        # F_orb = z^{a1(2g-2)} w0hat^{2g-2} G(z), i.e. the coefficients of z^k in w0hat^{2g-2} G with k < -a1(2g-2) vanish.
        # spow = p > 0 (AESZ #63) imposes only the bound F_orb = O(s^{-p(g-1)}), s = z^{a2-a1} shat, i.e. the coefficients
        # with k < -(g-1)(2 a1 + p(a2-a1)) vanish: p = 2 is the HKQ class-4 bound, p = 1 (with a2 = 1-a1) the K-point
        # behaviour t_K^{1-g}, i.e. pole order at most g-1 of w0hat^{2g-2} G
        if self.orbifold is not None and self.orbifold.get("regular"):
            t1 = time.time()
            po = self.point(("orbinf",), sum(FP.e) + 4 * g + 10)
            spow = self.orbifold.get("spow", 0)
            orb_label = {0: "regularity", 1: "bound s^(1-g)", 2: "class-4 bound s^(2-2g)"}.get(spow, "bound s^(-%s(g-1))" % spow)
            m0 = (g - 1) * (2 * po.a1 + spow * (po.a2 - po.a1))
            kmax = -(int(m0.p) // int(m0.q)) - 1          # largest k with k + m0 < 0
            pref = po.w0 ** (2 * g - 2)
            ser_inh_o = self.eval_FP(po, FP) * pref
            ser_cols_o = [po.eval_rf(rf) * pref for label, rf in basis]
            kmin = min([ser_inh_o.val] + [S.val for S in ser_cols_o])
            nrow = 0
            for k in range(kmin, kmax + 1):
                row = {}
                for j in range(nunk):
                    cv = ser_cols_o[j].coeff(k)
                    if cv != 0:
                        row[j] = cv
                rows.append((row, -ser_inh_o.coeff(k), "orbifold %s z^%d" % (orb_label, k)))
                nrow += 1
            self._orb_series = (ser_inh_o, ser_cols_o, -kmin)
            self.say("  orbifold at infinity (%s): %d conditions on z^%d..z^%d; valuation of the P-part %d, of the ambiguity %d (%.1fs)"
                     % (orb_label, nrow, kmin, kmax, ser_inh_o.val,
                        min(S.val for S in ser_cols_o), time.time() - t1))

        # ---------------- C-point at infinity: leading coefficient  mult(g) c_g kappa^(g-1) / s^(2g-2)
        if self.orbifold is not None and not self.orbifold.get("regular"):
            t1 = time.time()
            po = self.point(("orbinf",), sum(FP.e) + 2 * g + 10)
            Fo = po.F
            m2 = po.a2 * (2 * g - 2)
            assert m2.q == 1, "a2 (2g-2) must be an integer"
            m2 = int(m2)
            pref = (po.w0 * po.shat) ** (2 * g - 2)

            def lead_orb(G):
                T = G * pref
                assert T.val >= -m2, "orbifold singularity worse than s^(2-2g): val %d" % T.val
                return T.coeff(-m2)

            ser_inh_o = self.eval_FP(po, FP) * pref
            ser_cols_o = [po.eval_rf(rf) * pref for label, rf in basis]
            self._orb_series = (ser_inh_o, ser_cols_o, m2)
            inh_o = ser_inh_o.coeff(-m2)
            cols_o = [S.coeff(-m2) for S in ser_cols_o]
            mult = self.orbifold["mult"](g)
            row = {j: cols_o[j] for j in range(nunk) if cols_o[j] != 0}
            if g == 2 and "orb" not in self.known_kappa:
                row[kappa_cols["orb"][0]] = -lead * mult
                rows.append((row, -inh_o, "orbifold leading"))
            elif "orb" not in getattr(self, "skip_leading_set", ()):
                rhs = (self.kappa["orb"] ** (g - 1)) * lead * mult
                rows.append((row, rhs - inh_o, "orbifold leading"))
            self._lead_data["orb"] = (Fo, (inh_o,), [(c,) for c in cols_o])
            # conjectured subleading coefficients: the model may supply subs = {k: (gmin_k, e_k)} where e_k(g) kappa^(g-1)
            # is the coefficient of s^(2-2g+nk) in w0^(2g-2) F^(g), n = 1/(a2-a1) (s = z^(a2-a1) shat), singular hence
            # frame independent for g >= gmin_k.  In the z-expansion T = w0hat^(2g-2) shat^(2g-2) F = sum_k T_k z^(1-g+k),
            # with z = s^n/shat^n and shat = 1 + sigma1 z + ..., one has T_1 = e_1 and T_2 = e_2 + n sigma1 e_1.
            # IMPOSE_CSUB = number of these coefficients imposed (default: all).
            # Alternatively gap=True (pseudo-hybrid gap, as for AESZ #241): every singular subleading coefficient vanishes,
            # e_k = 0 for 0 < nk < 2g-2, i.e. T_k = 0 for k = 1, ..., ceil((2g-2)/n) - 1.
            subs = dict(self.orbifold.get("subs", {}))
            nn = 1 / (po.a2 - po.a1)
            assert nn.q == 1, "1/(a2-a1) must be an integer"
            nn = int(nn)
            if self.orbifold.get("gap"):
                for k in range(1, -((2 * g - 2) // -nn)):          # k < (2g-2)/n
                    subs.setdefault(k, (0, lambda g: fmpq(0)))
            nmax = getattr(self, "impose_csub", None)
            nmax = max(subs) if (nmax is None or nmax is True) and subs else (0 if nmax is False else nmax)
            imposed = []
            if subs and nmax and "orb" in self.kappa and "orb" not in getattr(self, "skip_leading_set", ()):
                kpow = self.kappa["orb"] ** (g - 1)
                sigma1 = po.shat.coeff(1)
                evals = {}
                for k in sorted(subs):
                    if k > nmax or g < subs[k][0]:
                        continue
                    evals[k] = subs[k][1](g) * kpow
                    if k == 1:
                        Tk = evals[1]
                    elif k == 2:
                        Tk = evals[2] + evals[1] * sigma1 * nn
                    elif all(evals.get(j, 0) == 0 for j in range(1, k)):
                        Tk = evals[k]                                  # e_1 = ... = e_{k-1} = 0: T_k = e_k
                    else:
                        raise NotImplementedError("conversion of e_%d to the z-expansion" % k)
                    cols_k = [S.coeff(-m2 + k) for S in ser_cols_o]
                    row = {j: cols_k[j] for j in range(nunk) if cols_k[j] != 0}
                    rows.append((row, Tk - ser_inh_o.coeff(-m2 + k), "orbifold subleading %d" % k))
                    imposed.append(k)
            self.say("  orbifold at infinity: leading condition%s (%.1fs)"
                     % (" + %s subleading coefficient(s) %s" % ("vanishing (gap)" if self.orbifold.get("gap") else "conjectured", imposed)
                        if imposed else "", time.time() - t1))

        # ---------------- K-point at infinity: regularity of F_orb = z^{a1(2g-2)} w0hat^{2g-2} F^{(g)}(1/z)
        if self.kpoint is not None:
            t1 = time.time()
            pk = self.point(("kinf",), sum(FP.e) + 2 * g + 10)
            a1 = pk.a1
            mfl = int((a1 * (2 * g - 2)).floor()) if hasattr(a1 * (2 * g - 2), "floor") else int(float(a1 * (2 * g - 2)) // 1)
            pref = pk.w0 ** (2 * g - 2)
            Gk = self.eval_FP(pk, FP) * pref
            colsk = [pk.eval_rf(rf) * pref for label, rf in basis]
            self._kpoint_data = (pk, Gk, colsk, mfl)
            nk = 0
            kpole = max(g - 1, -min([Gk.val] + [S.val for S in colsk]))
            if getattr(self, "impose_kpoint", True):
                for kk in range(kpole, mfl, -1):      # coefficients of z^{-kk}, kk = g-1 ... mfl+1 must vanish
                    row = {j: colsk[j].coeff(-kk) for j in range(nunk) if colsk[j].coeff(-kk) != 0}
                    rows.append((row, -Gk.coeff(-kk), "K-point z^-%d" % kk))
                    nk += 1
            self.say("  K-point at infinity: %d regularity conditions (%.1fs)" % (nk, time.time() - t1))
            if self.kpoint.get("n") is not None and getattr(self, "impose_kleading", True):
                # conjectural leading coefficient in the frame <w0, w2>: coefficient of z^{-(g-1)} in w0hat^{2g-2} F
                pp = self.point(("kpow",), sum(FP.e) + 2 * g + 10)
                prefp = pp.w0 ** (2 * g - 2)
                Gp = self.eval_FP(pp, FP) * prefp
                colsp = [pp.eval_rf(rf) * prefp for label, rf in basis]
                nK = self.kpoint["n"]
                bfac = fmpq(self.kpoint.get("bfac", 1)); efac = fmpq(self.kpoint.get("efac", 0))
                bg = bernoulli(g) if g % 2 == 0 else fmpq(0)
                eg = fmpq(int(sympy.euler(g - 1))) if g % 2 == 1 else fmpq(0)
                # c_g = (-A)^(g-1) [ 1/(g-1) + bfac (1-n^(g-1)) B_g/(g(g-1)) - efac E_{g-1}/(g-1) ]
                mult = (-1) ** (g - 1) * (fmpq(1, g - 1) + bfac * (1 - fmpq(nK) ** (g - 1)) * bg / (g * (g - 1)) - efac * eg / (g - 1))
                row = {j: colsp[j].coeff(-(g - 1)) for j in range(nunk) if colsp[j].coeff(-(g - 1)) != 0}
                if g == 2:
                    kappa_cols["kpt"] = [len(unknowns)]
                    unknowns.append("A_K")
                    row[kappa_cols["kpt"][0]] = -mult
                    rows.append((row, -Gp.coeff(-(g - 1)), "K-point leading"))
                else:
                    rhs = (self.kappa["kpt"] ** (g - 1)) * mult
                    rows.append((row, rhs - Gp.coeff(-(g - 1)), "K-point leading"))
                self.say("  K-point leading coefficient condition imposed (n = %s)" % nK)
            else:
                pp = self.point(("kpow",), sum(FP.e) + 2 * g + 10)
                prefp = pp.w0 ** (2 * g - 2)
                self._kpow_data = (self.eval_FP(pp, FP) * prefp, [pp.eval_rf(rf) * prefp for label, rf in basis])

        # ---------------- regularity at apparent singularities
        for ap in self.data.apparent:
            t1 = time.time()
            nprec3 = sum(FP.e) + 2 * g + 10
            p3 = self.point(("apparent", ap), nprec3)
            P3 = self.eval_FP(p3, FP)
            cols3 = [p3.eval_rf(rf) for label, rf in basis]
            for kk in range(1, 2 * g - 1):
                row = {j: cols3[j].coeff(-kk) for j in range(nunk) if cols3[j].coeff(-kk) != 0}
                rows.append((row, -P3.coeff(-kk), "x=%s s^-%d" % (ap, kk)))
            assert P3.val >= -(2 * g - 2), "pole order at x=%s exceeds 2g-2" % ap
            self.say("  regularity at x=%s: %d rows (%.1fs)" % (ap, 2 * g - 2, time.time() - t1))

        # ---------------- MUM points: constant maps + vanishing GV
        if vanishing is None:
            vanishing = {}
            for side, spec in self.sides:
                prev = self.n[side][g - 1]
                dmin = min([d for d in sorted(prev) if prev[d] != 0] + [Dmax + 1])
                vanishing[side] = list(range(1, min(dmin - 1, Dmax) + 1))
        self.vanishing_used = vanishing
        qdata = {}
        for side, spec in self.sides:
            t1 = time.time()
            pt = self.point(spec, Dmax + 2 * g + 6)
            F = pt.F
            xq = self._xq[side]
            w0pow = pt.w0 ** (2 * g - 2)
            if side == "Xnc":
                w0pow = w0pow * (self._ncnorm2 ** (g - 1))      # W0^(2g-2) = N^(2g-2) z^(g-1) w0hat^(2g-2)

            def to_q(G):
                Gq = (G * w0pow)
                if side == "Xnc":
                    Gq = Gq.shift(g - 1)
                assert Gq.val >= 0, "F_g not regular at %s (val %d)" % (side, Gq.val)
                return ser_compose(F, Gq.with_prec(Dmax + 1), xq, Dmax + 1)

            inhq = to_q(self.eval_FP(pt, FP))
            colsq = [to_q(pt.eval_rf(rf)) for label, rf in basis]
            qdata[side] = (inhq, colsq)
            row = {j: colsq[j].coeff(0) for j in range(nunk) if colsq[j].coeff(0) != 0}
            cm = const_map_nc(self.nc["chi"], self.nc["ms"], g) if side == "Xnc" else const_map(self.data.chi, g)
            if side not in getattr(self, "measure_const", ()):     # opt-in: leave the constant term free and measure it
                rows.append((row, cm - inhq.coeff(0), "%s constant map" % side))
            # the multicover terms n_g(d/k) k^(2g-3) of the genus-g invariants themselves enter N_g(d): include the
            # imposed genus-g values (vanishing or known) at the proper divisors of d
            known = getattr(self, "known_values", {}).get((side, g), {})
            nl = dict(self.n[side])
            nl[g] = {dd: fmpq(v) for dd, v in known.items()}
            nzero = (lambda d: N_from_gv_zero_nc(g, d, nl, self.sdef)) if side == "Xnc" else (lambda d: N_from_gv_zero(g, d, nl))
            fitmode = side == "Xnc" and self.nc.get("sdef_fit")
            if fitmode:
                self.nc_fit_refresh(g - 1)
            for d in vanishing[side]:
                row = {j: colsq[j].coeff(d) for j in range(nunk) if colsq[j].coeff(d) != 0}
                if fitmode:
                    pred = nc_fit_predict(d, g, {h: self.N[side][h][d] for h in range(g)}, self.nc["kappa"],
                                          self.fit_d, self.fit_s)
                    if pred is None:
                        continue
                    rows.append((row, pred - inhq.coeff(d), "%s N_%d(%d) fitted" % (side, g, d)))
                    self.nc_fit_used.setdefault(g, []).append(d)
                    continue
                rhs = nzero(d) - inhq.coeff(d)
                rows.append((row, rhs, "%s n_%d(%d)=0" % (side, g, d)))
            for d, val in known.items():
                row = {j: colsq[j].coeff(d) for j in range(nunk) if colsq[j].coeff(d) != 0}
                rhs = nzero(d) + fmpq(val) - inhq.coeff(d)
                rows.append((row, rhs, "%s n_%d(%d)=%s" % (side, g, d, val)))
            self.say("  %s: constant map + %d vanishing conditions (%.1fs)" % (side, len(vanishing[side]), time.time() - t1))

        # ---------------- solve
        t1 = time.time()
        ncol = len(unknowns)
        Mb = fmpq_mat(len(rows), ncol + 1)
        A = fmpq_mat(len(rows), ncol)
        for i, (row, rhs, tag) in enumerate(rows):
            for j, v in row.items():
                Mb[i, j] = v
                A[i, j] = v
            Mb[i, ncol] = rhs
        R, rank = Mb.rref()
        rankA = A.rank()
        self.say("  linear system: %d equations, %d unknowns, rank(A) = %d, rank([A|b]) = %d (%.1fs)"
                 % (len(rows), ncol, rankA, rank, time.time() - t1))
        self.last_rank = (len(rows), ncol, rankA, rank)
        if rank != rankA:
            # diagnostic: which groups of conditions are responsible?
            groups = {}
            for i, (row, rhs, tag) in enumerate(rows):
                key = tag.split(" comp")[0] if "conifold" in tag else tag.rsplit(" ", 1)[0]
                groups.setdefault(key, []).append(i)
            for key, idx in groups.items():
                keep = [i for i in range(len(rows)) if i not in idx]
                A2 = fmpq_mat(len(keep), ncol + 1)
                A1 = fmpq_mat(len(keep), ncol)
                for ii, i in enumerate(keep):
                    for j, v in rows[i][0].items():
                        A2[ii, j] = v
                        A1[ii, j] = v
                    A2[ii, ncol] = rows[i][1]
                r2 = A2.rank(); r1 = A1.rank()
                self.say("    without '%s' (%d rows): rank(A)=%d rank([A|b])=%d %s" % (key, len(idx), r1, r2, "CONSISTENT" if r1 == r2 else ""))
            raise RuntimeError("INCONSISTENT linear system at genus %d" % g)
        if rankA < ncol:
            self.kernel_diagnostic(A, R, rank, ncol)
            raise RuntimeError("UNDERDETERMINED at genus %d: rank %d < %d unknowns" % (g, rankA, ncol))
        sol = [R[i, ncol] for i in range(ncol)]
        if g == 2:
            for ci, cols in kappa_cols.items():
                if ci == "orb":
                    self.kappa["orb"] = sol[cols[0]]
                    self.say("  kappa at orbifold = %s" % self.kappa["orb"])
                    continue
                if ci == "kpt":
                    self.kappa["kpt"] = sol[cols[0]]
                    self.say("  A at K-point = %s" % self.kappa["kpt"])
                    continue
                F = Point(M, ("conifold", ci), 4).F
                self.kappa[ci] = F.scalar_from_components([sol[j] for j in cols])
                self.say("  k_U^2 at conifold %d = %s" % (ci, self.kappa[ci]))
        self.fcoef[g] = {lab: str(v) for lab, v in zip(unknowns, sol)}
        if self.kpoint is not None and getattr(self, "_kpow_data", None) is not None:
            Gp, colsp = self._kpow_data
            tot = Gp
            for j in range(nunk):
                if sol[j] != 0:
                    tot = tot + colsp[j] * sol[j]
            self.say("  K-point (power frame): coefficients z^%d..z^%d of w0hat^(2g-2) F: %s" % (-(g - 1), -(g - 3),
                     [str(tot.coeff(k)) for k in range(-(g - 1), -(g - 4), 1)]))
            self.kpow_series = tot          # w0hat^(2g-2) F^(g) in the frame <w0, w2> (kept for kpoint_ad/)
            self._kpow_data = None
        if self.kpoint is not None:
            pk, Gk, colsk, mfl = self._kpoint_data
            tot = Gk
            for j in range(nunk):
                if sol[j] != 0:
                    tot = tot + colsk[j] * sol[j]
            self.kpoint_series = tot
            lo = -(g - 1)
            self.say("  K-point: w0hat^(2g-2) F^(g)(1/z) coefficients z^%d..z^%d (a1(2g-2) = %s):" % (lo, 3, pk.a1 * (2 * g - 2)),
                     [str(tot.coeff(k)) for k in range(lo, 4)])
        if self.orbifold is not None and getattr(self, "_orb_series", None) is not None:
            ser_inh_o, ser_cols_o, m2 = self._orb_series
            tot = ser_inh_o
            for j in range(nunk):
                if sol[j] != 0:
                    tot = tot + ser_cols_o[j] * sol[j]
            self.orb_series = tot
            if self.orbifold.get("regular"):
                o = self.orbifold
                thr = (g - 1) * (2 * fmpq(o["a1"]) + o.get("spow", 0) * (fmpq(o["a2"]) - fmpq(o["a1"])))
                self.say("  orbifold point: coefficients z^%d..z^%d of w0hat^(2g-2) F^(g) (should vanish for k < %s): %s"
                         % (-m2, -m2 + 5, str(-thr), [str(tot.coeff(k)) for k in range(-m2, -m2 + 6)]))
            else:
                self.say("  C-point: coefficients z^%d..z^%d of w0hat^(2g-2) shat^(2g-2) F^(g) divided by c_g: %s"
                         % (-m2, -m2 + 4, [str(tot.coeff(k) / lead) for k in range(-m2, -m2 + 5)]))
            self._orb_series = None
        self.lead_measured = {}
        for ci, (F, inh_m, cols_m) in self._lead_data.items():
            comps = [inh_m[c] + sum(cols_m[j][c] * sol[j] for j in range(nunk)) for c in range(F.k)]
            val = F.scalar_from_components(comps)
            self.lead_measured[ci] = val
            if g > 2 and ci in self.kappa:
                pred = (self.kappa[ci] ** (g - 1)) * lead
                if ci == "orb":
                    pred = pred * self.orbifold["mult"](g)
                ratio = val * F.scalar_inv(pred) if not F.scalar_is_zero(pred) else None
                self.say("  leading gap coefficient at point %s: measured/(c_g kappa^(g-1)) = %s" % (ci, ratio))
        fg = self.f_from_solution(g, sol[:nunk], basis)
        self.f[g] = fg
        for side, spec in self.sides:
            inhq, colsq = qdata[side]
            self.N[side][g], self.n[side][g] = {}, {}
            for d in range(0, Dmax + 1):
                val = inhq.coeff(d)
                for j in range(nunk):
                    val += colsq[j].coeff(d) * sol[j]
                if d == 0:
                    cmv = const_map_nc(self.nc["chi"], self.nc["ms"], g) if side == "Xnc" else const_map(self.data.chi, g)
                    if side in getattr(self, "measure_const", ()):
                        self.measured_const = getattr(self, "measured_const", {})
                        self.measured_const[(side, g)] = val
                        self.say("  %s: measured constant term %s (constant map with the model data %s)" % (side, val, cmv))
                    else:
                        assert val == cmv
                    continue
                self.N[side][g][d] = val
                try:
                    self.n[side][g][d] = (gv_from_N_nc(val, g, d, self.n[side], self.sdef) if side == "Xnc"
                                          else gv_from_N(val, g, d, self.n[side]))
                except KeyError:        # X_def invariant not available (nc point): refined extraction stops here
                    if side != "Xnc":
                        raise
                    if d == 1 or d - 1 in self.n[side][g]:
                        self.say("  %s: X_def invariants not available, n_%d extracted for k < %d (N_%d stored)" % (side, g, d, g))
                    continue
            if side == "Xnc":
                self.nc_refined[g] = self.refine_nc(g)
                self.say("  n_%d^{beta,0}|n_%d^{beta,1} of X_nc, beta=1..12 (stored to beta=%d):" % (g, g, max(self.nc_refined[g], default=0)),
                         ["%s|%s" % (str(a), str(b)) for a, b in list(self.nc_refined[g].values())[:12]])
                nonint = [b for b, (a, c) in self.nc_refined[g].items() if a.q != 1 or c.q != 1]
                if nonint:
                    self.say("  WARNING: non-integer refined GV invariants at beta =", nonint)
                continue
            self.say("  n_%d^%s(d), d=1..%d:" % (g, side, Dmax), [str(self.n[side][g][d]) for d in range(1, Dmax + 1)])
            nonint = [d for d in range(1, Dmax + 1) if self.n[side][g][d].q != 1]
            if nonint:
                self.say("  WARNING: non-integer GV invariants at degrees", nonint)
        self.store(g, P, fg, t0)
        return rows

    # ---------------------------------------------------------- recursion interface
    # (overridden by reduced.ReducedModel, which stores the reduced partition function instead of P1, P2)
    def particular(self, g, t0):
        """Particular solution P^{(g)} of the anomaly equations (zero ambiguity) and FP = P^{(g)} / Y^{g-1}."""
        M = self.M
        Q = self.P2[g - 1]
        for r in range(1, g):
            Q = Q + self.P1[g - r] * self.P1[r]
        Q = (Q * fmpq(1, 2)).reduce()
        P = M.integrate_Q(g, Q)
        self.P[g] = P
        self.say("  P^(%d): %d terms, denominators %s, x-degree %d, %.1fs"
                 % (g, P.nterms(), dict(zip(M.fnames, P.e)), P.N.degrees()[0], time.time() - t0))
        Yinv_g = RF.const(M, 1)
        for _ in range(g - 1):
            Yinv_g = Yinv_g * M.Yinv
        FP = (Yinv_g * P).reduce()
        return P, FP

    def point(self, spec, nprec):
        """Local data at a special point with series precision nprec (cached by the reduced driver)."""
        return Point(self.M, spec, nprec)

    def eval_FP(self, pt, FP):
        """Local series of FP at the point pt."""
        return pt.eval_rf(FP, verbose=self.verbose)

    def store(self, g, P, fg, t0):
        """Store what the next genus needs."""
        M = self.M
        t1 = time.time()
        self.P1[g] = M.P1_from_P(g, P, fg)
        self.P2[g] = M.P2_from_P1(g, self.P1[g])
        self.say("  P1, P2 for next genus: %d, %d terms (%.1fs); genus %d total %.1fs"
                 % (self.P1[g].nterms(), self.P2[g].nterms(), time.time() - t1, g, time.time() - t0))

    # ---------------------------------------------------------- checkpoint / resume
    def _rf_dump(self, rf):
        return {"d": {k: str(v) for k, v in rf.N.to_dict().items()}, "e": list(rf.e)}

    def _rf_load(self, dump):
        import engine as _engine
        ctx = getattr(self.M, "ctx", None) or _engine.ctx
        N = ctx.from_dict({tuple(k): fmpq(v) for k, v in dump["d"].items()})
        return RF(self.M, N, tuple(dump["e"]))

    def checkpoint(self, fname):
        """Store everything needed to continue the recursion (all P1^(r), the last P2, normalizations,
        invariants) in a pickle file; written atomically."""
        import pickle
        gmax = self.last_genus()
        kappa = {}
        for ci, v in self.kappa.items():
            if ci in ("orb", "kpt"):
                kappa[ci] = str(v)
            else:
                F = Point(self.M, ("conifold", ci), 4).F
                kappa[ci] = [str(c) for c in F.comps_of(v)]
        state = {"model": self.data.name, "Dmax": self.Dmax, "genus": gmax,
                 "f": {g: self._rf_dump(rf) for g, rf in self.f.items()},
                 "kappa": kappa, "fcoef": self.fcoef, "log": self.log,
                 "n": {side: {g: {d: str(v) for d, v in dd.items()} for g, dd in self.n[side].items()} for side in self.n},
                 "N": {side: {g: {d: str(v) for d, v in dd.items()} for g, dd in self.N[side].items()} for side in self.N}}
        state.update(self.recursion_state())
        tmp = fname + ".tmp"
        with open(tmp, "wb") as fh:
            pickle.dump(state, fh, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, fname)

    def resume(self, fname):
        """Load a checkpoint written by checkpoint(); returns the last completed genus."""
        import pickle
        with open(fname, "rb") as fh:
            state = pickle.load(fh)
        assert state["model"] == self.data.name, "checkpoint for model %s" % state["model"]
        if state["Dmax"] != self.Dmax:
            raise RuntimeError("checkpoint has Dmax=%d, requested %d" % (state["Dmax"], self.Dmax))
        self.load_recursion_state(state)
        for g, dump in state["f"].items():
            self.f[g] = self._rf_load(dump)
        for ci, v in state["kappa"].items():
            if ci in ("orb", "kpt"):
                self.kappa[ci] = fmpq(v)
            else:
                F = Point(self.M, ("conifold", ci), 4).F
                self.kappa[ci] = F.scalar_from_components([fmpq(c) for c in v])
        self.fcoef = state["fcoef"]
        self.log = state["log"]
        for side in state["n"]:
            for g, dd in state["n"][side].items():
                self.n[side][g] = {d: fmpq(v) for d, v in dd.items()}
                self.N[side][g] = {d: fmpq(v) for d, v in state["N"][side][g].items()}
        if self.nc is not None:
            for g in self.n["Xnc"]:
                self.nc_refined[g] = self.refine_nc(g)
        self.say("resumed from %s: genus %d completed" % (fname, state["genus"]))
        return state["genus"]

    def last_genus(self):
        return max(self.P1)

    def recursion_state(self):
        gmax = max(self.P1)
        return {"P1": {g: self._rf_dump(rf) for g, rf in self.P1.items()},
                "P2": {gmax: self._rf_dump(self.P2[gmax])}}

    def load_recursion_state(self, state):
        if "P1" not in state:
            raise RuntimeError("checkpoint was written by the reduced recursion (run_reduced.py)")
        for g, dump in state["P1"].items():
            self.P1[g] = self._rf_load(dump)
        for g, dump in state["P2"].items():
            self.P2[g] = self._rf_load(dump)

    def nc_fit_refresh(self, G):
        """refit d_h(2k), s_h(k) for all k from N_h(2k), h <= G (sdef_fit mode)."""
        self.fit_d, self.fit_s, self.fit_ok = {}, {}, {}
        if not hasattr(self, "nc_fit_used"):
            self.nc_fit_used = {}
        for k in range(1, self.Dmax + 1):
            if any(k not in self.N["Xnc"].get(h, {}) for h in range(G + 1)):
                break
            r = nc_fit_k(k, G, {h: self.N["Xnc"][h][k] for h in range(G + 1)}, self.nc["kappa"], self.fit_d, self.fit_s)
            if r is None:
                break
            self.fit_d[k], self.fit_s[k], self.fit_ok[k] = r

    def save(self, fname):
        out = {"model": self.data.name, "Dmax": self.Dmax,
               "kappa": {str(ci): str(v) for ci, v in self.kappa.items()},
               "f": self.fcoef,
               "n": {side: {str(g): {str(d): str(v) for d, v in dd.items()} for g, dd in self.n[side].items()} for side in self.n},
               "N": {side: {str(g): {str(d): str(v) for d, v in dd.items()} for g, dd in self.N[side].items()} for side in self.N},
               "log": self.log}
        if self.nc is not None and self.nc.get("sdef_fit"):
            self.nc_fit_refresh(max(self.N["Xnc"]))
            out["nc_fit"] = {"d": {str(k): {str(h): str(v) for h, v in dd.items()} for k, dd in self.fit_d.items()},
                             "s": {str(k): {str(h): str(v) for h, v in dd.items()} for k, dd in self.fit_s.items()},
                             "consistent": {str(k): v for k, v in self.fit_ok.items()},
                             "used": {str(g): v for g, v in getattr(self, "nc_fit_used", {}).items()}}
        if self.nc is not None:
            out["nc_refined"] = {str(g): {str(b): [str(a), str(c)] for b, (a, c) in dd.items()} for g, dd in self.nc_refined.items()}
        with open(fname, "w") as fh:
            json.dump(out, fh, indent=1)


def scale_series(F, ser, c):
    """ser(c * q): multiply coefficient of q^k by c^k."""
    lst = []
    ck = F.one_scalar()
    L = F.length(ser.comps)
    for i in range(L):
        lst.append(ser.coeff(i + ser.val) * (c ** (i + ser.val)))
    return Ser.from_list(F, lst, ser.val, ser.n)


if __name__ == "__main__":
    model = sys.argv[1] if len(sys.argv) > 1 else "HK"
    gmax = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    Dmax = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    out = sys.argv[4] if len(sys.argv) > 4 else "results_%s.json" % model
    m = Model(data=MODELS[model], Dmax=Dmax)
    for g in range(2, gmax + 1):
        m.run_genus(g)
        m.save(out)
