"""
Fixing the holomorphic ambiguity
    f^(g) = sum_{(i,j) in box_g} p_ij zbar1^i zbar2^j / (Delta_1 Delta_2)^(2g-2),   zbar1 = 432 z1, zbar2 = -27 z2,
box_g = { i <= 7(g-1), j <= 6(g-1) - 1, 3j - i <= 9(g-1) }  (ASYZ (4.11), from regularity at D_(0,-1), D_(-1,0)),
by the linear conditions
  * conifold gap at points of D1 and D2: in the local frame, (X^0)^(2g-2) F^(g) = c_g nu^(g-1) / tau^(2g-2) + O(tau^0),
    tau = X_c / X^0; coefficients of tau^-k a^l (k = 1 .. 2g-2, l < M) give one equation each; nu (one per point)
    is an unknown at genus 2 and known (nu^(g-1)) afterwards;
  * the constant-map term at z = 0;
  * vanishing of chosen Gopakumar-Vafa invariants.
"""
import time
from flint import fmpq, fmpq_mat, fmpq_poly
from ratfun import RF, CTX
from series2 import Ser2
from bcov import const_map, gap_coeff, gv_coeff


def box(g, ext=(0, 0, 0)):
    """ASYZ degree bounds (optionally enlarged by ext = (di, dj, dk))."""
    out = []
    for j in range(6 * (g - 1) - 1 + ext[1] + 1):
        for i in range(7 * (g - 1) + ext[0] + 1):
            if 3 * j - i <= 9 * (g - 1) + ext[2]:
                out.append((i, j))
    return out


def monomial_rf(i, j, g):
    n = CTX.from_dict({(i, j): fmpq(432) ** i * fmpq(-27) ** j})
    return RF(n, (2 * g - 2, 2 * g - 2))


class Solver:
    def __init__(self, X, points, verbose=True, nu=None):
        """X: bcov.X18 instance; points: list of ConifoldPoint / RegularPoint (fixed for all genera);
        nu: optional {point index: nu} from the integral periods (normalization.py); otherwise nu is an unknown
        at genus 2."""
        self.X = X
        self.points = points
        self.verbose = verbose
        self.nu = dict(nu) if nu else {}   # point index -> nu
        self.nu_input = bool(nu)
        self.report = {}

    def say(self, *a):
        if self.verbose:
            print(*a, flush=True)

    def gap_rows(self, g, mons, M, pidx):
        """Rows (list of (dict col->coef, rhs)) from the gap at point pidx; columns: monomial index or ('nu', pidx)."""
        cp = self.points[pidx]
        X = self.X
        t0 = time.time()
        # inhomogeneous part from P^(g)
        FP = X.P_value(cp, g)
        w = cp.X0 ** (2 * g - 2)
        TP = cp.polar_tau(FP * w)
        # common factor of the ambiguity monomials
        D = cp.ev.inv_pow((2 * g - 2, 2 * g - 2)) * w
        zb2 = cp.zb2
        zb2p = [Ser2.const(1, D.na, D.nb)]
        for j in range(max(m[1] for m in mons)):
            zb2p.append(zb2p[-1] * zb2)
        # the polar part in tau commutes with multiplication by x(a)^i: one polar_tau per power of zbar2
        U = {j: cp.polar_tau(D * zb2p[j]) for j in sorted({m[1] for m in mons})}
        cols = []
        for (i, j) in mons:
            cols.append(U[j].mul_apoly(cp.x ** i) if i else U[j])
        na = min([TP.na] + [c.na for c in cols])
        M = min(M, na)
        rows = []
        cg = gap_coeff(g)
        for k in range(1, 2 * g - 1):
            for l in range(M):
                row = {}
                for ci, T in enumerate(cols):
                    v = T.coef(l, -k)
                    if v != 0:
                        row[ci] = v
                rhs = -TP.coef(l, -k)
                if k == 2 * g - 2 and l == 0:
                    if pidx in self.nu:
                        rhs += cg * self.nu[pidx] ** (g - 1)
                    else:
                        assert g == 2, "conifold normalization unknown beyond genus 2"
                        row[("nu", pidx)] = -cg
                rows.append((row, rhs))
        self.say("    gap rows at %s x0=%s: %d (M=%d) %.1fs" % (cp.div, cp.x0, len(rows), M, time.time() - t0))
        return rows

    def reg_rows(self, g, mons, pidx):
        """Regularity at a RegularPoint: coefficients of b^n a^l, n < nmin(g), of P^(g) + f^(g) vanish."""
        rp = self.points[pidx]
        X = self.X
        t0 = time.time()
        FP = X.P_value(rp, g)
        cols = [rp.ev(monomial_rf(i, j, g)) for (i, j) in mons]
        nmin = rp.nmin(g)
        vlow = min([FP.strip().v] + [c.strip().v for c in cols if not c.is_zero()])
        na = min([FP.na] + [c.na for c in cols])
        rows = []
        for n in range(vlow, nmin):
            for l in range(na):
                row = {}
                for ci, T in enumerate(cols):
                    v = T.coef(l, n)
                    if v != 0:
                        row[ci] = v
                rows.append((row, -FP.coef(l, n)))
        self.say("    regularity rows at %s p0=%s: %d (b^%d..b^%d, a^<%d) %.1fs" % (rp.kind, rp.p0, len(rows), vlow, nmin - 1, na, time.time() - t0))
        return rows

    def gv_rows(self, g, mons, betas):
        """n^(g)_beta = 0 for beta in betas."""
        X = self.X
        nP = X.gv_from_Fq(g, X.Fq(g))
        saved = {h: X.gv[h] for h in X.gv}
        # linear part: lower-genus invariants switched off
        zero = {h: {b: fmpq(0) for b in X.gv[h]} for h in X.gv}
        X.gv = zero
        lin = []
        for (i, j) in mons:
            Fq = X.Fq(g, extra=X.ev(monomial_rf(i, j, g)), particular=False)
            lin.append(X.gv_from_Fq(g, Fq))
        X.gv = saved
        rows = []
        for b in betas:
            row = {ci: lin[ci][b] for ci in range(len(mons)) if lin[ci][b] != 0}
            rows.append((row, -nP[b]))
        return rows

    def const_row(self, g, mons):
        X = self.X
        P0 = X.P_value(X.lcs_pt, g).coef(0, 0)
        ci = mons.index((0, 0))
        return [({ci: fmpq(1)}, const_map(g) - P0)]

    def system(self, g, M=20, gv_vanish=(), use_const=True, ext=(0, 0, 0), use_points=None):
        """All condition blocks and the column keys (monomials, then nu's at genus 2)."""
        mons = box(g, ext)
        blocks = {}
        for pidx in (use_points if use_points is not None else range(len(self.points))):
            if hasattr(self.points[pidx], "nmin"):
                blocks["reg%d" % pidx] = self.reg_rows(g, mons, pidx)
            else:
                blocks["gap%d" % pidx] = self.gap_rows(g, mons, M, pidx)
        if use_const:
            blocks["const"] = self.const_row(g, mons)
        if gv_vanish:
            blocks["gv"] = self.gv_rows(g, mons, gv_vanish)
        colkeys = list(range(len(mons)))
        if g == 2:
            colkeys += [("nu", p) for p in range(len(self.points)) if any(("nu", p) in r for blk in blocks.values() for r, _ in blk)]
        return mons, blocks, colkeys

    @staticmethod
    def rank_of(blocks, names, colkeys, augmented=False):
        cidx = {k: n for n, k in enumerate(colkeys)}
        rows = [r for nm in names for r in blocks[nm]]
        A = fmpq_mat(len(rows), len(colkeys) + (1 if augmented else 0))
        for n, (row, rhs) in enumerate(rows):
            for k, v in row.items():
                A[n, cidx[k]] = v
            if augmented:
                A[n, len(colkeys)] = rhs
        return A.rank()

    def solve(self, g, M=20, gv_vanish=(), use_const=True, ext=(0, 0, 0), use_points=None):
        mons, blocks, colkeys = self.system(g, M, gv_vanish, use_const, ext, use_points)
        cidx = {k: n for n, k in enumerate(colkeys)}
        allrows = [r for name in blocks for r in blocks[name]]
        A = fmpq_mat(len(allrows), len(colkeys) + 1)
        for n, (row, rhs) in enumerate(allrows):
            for k, v in row.items():
                A[n, cidx[k]] = v
            A[n, len(colkeys)] = rhs
        R, rank = A.rref()
        # ranks of sub-blocks (diagnostics)
        info = {"unknowns": len(colkeys), "monomials": len(mons), "rows": len(allrows)}
        for name, blk in blocks.items():
            B = fmpq_mat(len(blk), len(colkeys))
            for n, (row, rhs) in enumerate(blk):
                for k, v in row.items():
                    B[n, cidx[k]] = v
            info["rank_" + name] = B.rank()
        Acoef = fmpq_mat(len(allrows), len(colkeys))
        for n, (row, rhs) in enumerate(allrows):
            for k, v in row.items():
                Acoef[n, cidx[k]] = v
        rk = Acoef.rank()
        info["rank"] = rk
        info["consistent"] = (rk == rank)
        self.report[g] = info
        self.say("  genus %d: %s" % (g, info))
        if rk < len(colkeys) or rk != rank:
            return None, info
        sol = {}
        for r in range(rank):
            c = next(c for c in range(len(colkeys)) if R[r, c] != 0)
            sol[colkeys[c]] = R[r, len(colkeys)] / R[r, c]
        num = CTX.from_dict({(i, j): sol[ci] * fmpq(432) ** i * fmpq(-27) ** j for ci, (i, j) in enumerate(mons)
                             if sol[ci] != 0})
        f = RF(num, (2 * g - 2, 2 * g - 2))
        if g == 2:
            for k in colkeys:
                if isinstance(k, tuple):
                    self.nu[k[1]] = sol[k]
        info["p"] = {mons[ci]: sol[ci] for ci in range(len(mons))}
        return f, info
