"""
D-module of the Picard-Fuchs system of X_18(1,1,1,6,9) (sympy, small rational-function linear algebra).

Operators are dicts {(a, b): coeff(z1, z2)} for coeff * theta1^a theta2^b (coefficients on the left).
Basis of the quotient by the PF left ideal:  B = [1, th1, th2, th1 th2, th2^2, th1 th2^2]   (weights 0,1,1,2,2,3).

Provides
  * reduce(op)        -> coefficients in the basis B,
  * A[i]              Gauss-Manin matrices: th_i (B_m Omega) = sum_n A[i][m][n] B_n Omega,
  * yukawa(i, j, k)   hat C_ijk = int Omega ^ th_i th_j th_k Omega  (log-coordinates x_i = log z_i),
  * pairing matrix P_mn = int B_m Omega ^ B_n Omega and Q = P^{-1}: <f, g> = w_f^T Q w_g is constant
    on solutions, w_f = (B_m f)_m.
"""
import itertools
import sympy as sp

z1, z2 = sp.symbols("z1 z2")
Z = (z1, z2)
D1 = (1 - 432 * z1) ** 3 - (432 * z1) ** 3 * 27 * z2      # Delta_1 (conifold)
D2 = 1 + 27 * z2                                           # Delta_2 (conifold)
D3 = 1 - 432 * z1                                          # Delta_3

BASIS = [(0, 0), (1, 0), (0, 1), (1, 1), (0, 2), (1, 2)]
WEIGHT = [0, 1, 1, 2, 2, 3]


def th(f, i):
    return sp.expand(Z[i] * sp.diff(f, Z[i]))


def th_multi(f, al):
    for i in range(2):
        for _ in range(al[i]):
            f = Z[i] * sp.diff(f, Z[i])
    return f


def op_add(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v != 0}


def op_scale(p, c):
    return {k: c * v for k, v in p.items()}


def op_compose(p, q):
    """p o q for theta-operators with function coefficients on the left."""
    r = {}
    for (a, b), c in p.items():
        for (e, f), d in q.items():
            # theta1^a theta2^b (d theta1^e theta2^f) = sum binom * (theta^gamma d) theta^(a-g1+e, b-g2+f)
            for g1 in range(a + 1):
                for g2 in range(b + 1):
                    co = sp.binomial(a, g1) * sp.binomial(b, g2)
                    dd = th_multi(d, (g1, g2))
                    if dd == 0:
                        continue
                    key = (a - g1 + e, b - g2 + f)
                    r[key] = r.get(key, 0) + c * co * dd
    return {k: sp.together(v) for k, v in r.items() if sp.simplify(v) != 0}


def mono(a, b):
    return {(a, b): sp.Integer(1)}


T1, T2 = mono(1, 0), mono(0, 1)

# Picard-Fuchs operators (ASYZ (2.6))
L1 = op_add(op_compose(T1, op_add(T1, op_scale(T2, -3))),
            op_scale(op_compose(op_add(op_scale(T1, 6), mono(0, 0)), op_add(op_scale(T1, 6), op_scale(mono(0, 0), 5))),
                     -12 * z1))
_u = op_add(op_scale(T2, 3), op_scale(T1, -1))   # 3 th2 - th1
L2 = op_add(op_compose(T2, op_compose(T2, T2)),
            op_scale(op_compose(_u, op_compose(op_add(_u, mono(0, 0)), op_add(_u, op_scale(mono(0, 0), 2)))), z2))


class DModule:
    def __init__(self, maxdeg=5):
        self.maxdeg = maxdeg
        monos = [(a, b) for d in range(maxdeg + 1) for a in range(d + 1) for b in [d - a]]
        self.monos = monos
        rels = []
        for L, ordL in ((L1, 2), (L2, 3)):
            for d in range(maxdeg - ordL + 1):
                for a in range(d + 1):
                    rels.append(op_compose(mono(a, d - a), L))
        idx = {m: i for i, m in enumerate(monos)}
        self.idx = idx
        M = sp.zeros(len(rels), len(monos))
        for r, op in enumerate(rels):
            for k, v in op.items():
                M[r, idx[k]] = v
        # order columns: non-basis monomials first (to be eliminated), basis last
        nonb = [m for m in monos if m not in BASIS]
        order = [idx[m] for m in nonb] + [idx[m] for m in BASIS]
        Mo = M[:, order]
        R, piv = Mo.rref(simplify=lambda e: sp.factor(sp.cancel(e)))
        self.rule = {}
        nn = len(nonb)
        for r, pc in enumerate(piv):
            if pc >= nn:
                raise RuntimeError("basis monomials are dependent")
            m = nonb[pc]
            # m = - sum_{basis} R[r, nn + j] B_j  (other non-basis entries must vanish)
            for c in range(nn):
                if c != pc and R[r, c] != 0:
                    raise RuntimeError("incomplete reduction for %s" % (m,))
            self.rule[m] = [sp.factor(sp.cancel(-R[r, nn + j])) for j in range(6)]
        for j, m in enumerate(BASIS):
            self.rule[m] = [sp.Integer(1) if i == j else sp.Integer(0) for i in range(6)]
        missing = [m for m in monos if m not in self.rule]
        if missing:
            raise RuntimeError("not reducible: %s" % missing)
        self.A = [[self.reduce(op_compose(mono(*((1, 0) if i == 0 else (0, 1))), mono(*m))) for m in BASIS]
                  for i in range(2)]

    def reduce(self, op):
        v = [sp.Integer(0)] * 6
        for k, c in op.items():
            r = self.rule[k]
            for j in range(6):
                if r[j] != 0:
                    v[j] += c * r[j]
        return [sp.factor(sp.cancel(x)) for x in v]

    # ---------------------------------------------------------------- Yukawa and pairing
    def set_Y(self, Y):
        """Y = hat C_122 = int Omega ^ th1 th2^2 Omega (determined elsewhere up to normalization)."""
        self.Y = sp.factor(Y)
        self._pair = {}

    def yukawa(self, i, j, k):
        al = [0, 0]
        for x in (i, j, k):
            al[x] += 1
        return sp.factor(self.reduce(mono(*al))[5] * self.Y)

    def th_vec(self, v, l):
        """theta_l applied to sum_n v_n B_n Omega, reduced to the basis."""
        out = [th(v[n], l) for n in range(6)]
        for m in range(6):
            if v[m] != 0:
                for n in range(6):
                    out[n] += v[m] * self.A[l][m][n]
        return [sp.cancel(x) for x in out]

    def pair(self, al, v):
        """int theta^al Omega ^ (sum_n v_n B_n Omega)."""
        if al == (0, 0):
            return sp.cancel(v[5] * self.Y)
        # int th_l D Omega ^ V = th_l int D Omega ^ V - int D Omega ^ th_l V
        l = 0 if al[0] > 0 else 1
        rest = (al[0] - 1, al[1]) if l == 0 else (al[0], al[1] - 1)
        return sp.cancel(th(self.pair(rest, v), l) - self.pair(rest, self.th_vec(v, l)))

    def P_matrix(self):
        P = sp.zeros(6, 6)
        for m in range(6):
            for n in range(6):
                e = [sp.Integer(1) if k == n else sp.Integer(0) for k in range(6)]
                P[m, n] = sp.factor(self.pair(BASIS[m], e))
        return P


# ---------------------------------------------------------------- cache of A, P, Q (dmod_cache.pkl)
_CACHE = None


def build_cache():
    """A (Gauss-Manin), P (pairing), Q = P^{-1} and the reduction rules, with Y = hat C_122 = Delta_3^2/Delta_1
    (normalization kappa_122 = 1).  About one minute with sympy."""
    dm = DModule(maxdeg=4)
    dm.set_Y(D3 ** 2 / D1)
    P = dm.P_matrix()
    Q = sp.ImmutableMatrix(P.inv().applyfunc(lambda e: sp.factor(sp.cancel(e))))
    return {"A": dm.A, "P": P, "Q": Q, "rule": dm.rule}


def load_cache():
    """The cache dict; built by build_cache() and written to dmod_cache.pkl next to this file on first use.
    The pickle is not distributed: only a file written locally by this function is loaded."""
    global _CACHE
    if _CACHE is None:
        import os, pickle
        fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dmod_cache.pkl")
        if os.path.exists(fn):
            with open(fn, "rb") as fh:
                _CACHE = pickle.load(fh)
        else:
            print("dmod: building dmod_cache.pkl (about one minute, done once)", flush=True)
            _CACHE = build_cache()
            with open(fn, "wb") as fh:
                pickle.dump(_CACHE, fh)
    return _CACHE
