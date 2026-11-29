"""
Holomorphic limits of the ring generators in a given frame.

A frame is specified by local series (Ser2) for X^0 and two flat coordinates t^1, t^2 (any normalization),
the theta-operators theta_1, theta_2 acting on local series, and an Evaluator for the rational data.
All tensors are in the log-coordinates x_i = log z_i.

  K_i       = - theta_i X^0 / X^0
  Gamma^k_ij = (J^-1)^k_a theta_i theta_j t^a,      J^a_i = theta_i t^a
  S^{kl}    from  C_{2jk} S^{kl} = d^l_2 K_j + d^l_j K_2 - Gamma^l_2j + s^l_2j   (C_{2jk} invertible; C_{1jk} is not)
  S^1, S^2  from the rules for theta_1 S^{11}, theta_2 S^{22} with chosen h^{11}_1, h^{22}_2
  S         from the rule for theta_1 S^1 with chosen h^1_1.
"""
from flint import fmpq
from ring import S2IDX


def inv2(M):
    det = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    di = det.inv()
    return [[M[1][1] * di, -M[0][1] * di], [-M[1][0] * di, M[0][0] * di]]


class Frame:
    def __init__(self, th, X0, t, ev, data):
        """th(f, i): theta_i of a local series; data: dict with C, s, h2, h1, h0, hK (RF or numbers)."""
        self.th = th
        self.ev = ev
        self.data = data
        self.X0 = X0
        self.t = t
        self._compute()

    def E(self, f):
        return self.ev(f)

    def _compute(self):
        th, E, d = self.th, self.E, self.data
        C = {k: E(v) for k, v in d["C"].items()}
        s = [[[E(d["s"][l][i][j]) for j in range(2)] for i in range(2)] for l in range(2)]
        self.Cl, self.sl = C, s
        X0inv = self.X0.inv()
        K = [-(th(self.X0, i) * X0inv) for i in range(2)]
        J = [[th(self.t[a], i) for i in range(2)] for a in range(2)]   # J[a][i]
        Ji = inv2(J)   # Ji[i][a] = (J^-1)^i_a
        G = {}
        for k in range(2):
            for i in range(2):
                for j in range(i, 2):
                    acc = None
                    for a in range(2):
                        term = Ji[k][a] * th(th(self.t[a], i), j)
                        acc = term if acc is None else acc + term
                    G[(k, i, j)] = G[(k, j, i)] = acc
        self.K, self.J, self.Jinv, self.Gamma = K, J, Ji, G
        # S^{kl}
        C2 = [[C[(1, j, k)] for k in range(2)] for j in range(2)]
        C2i = inv2(C2)
        S2 = {}
        for l in range(2):
            rhs = []
            for j in range(2):
                r = -G[(l, 1, j)] + s[l][1][j]
                if l == 1:
                    r = r + K[j]
                if l == j:
                    r = r + K[1]
                rhs.append(r)
            for k in range(2):
                S2[(k, l)] = C2i[k][0] * rhs[0] + C2i[k][1] * rhs[1]
        self.S2 = S2
        # residual of the i = 1 equations: C_1jk S^kl - (d^l_1 K_j + d^l_j K_1 - Gamma^l_1j + s^l_1j)
        self.res_s = {}
        for l in range(2):
            for j in range(2):
                r = C[(0, j, 0)] * S2[(0, l)] + C[(0, j, 1)] * S2[(1, l)] + G[(l, 0, j)] - s[l][0][j]
                if l == 0:
                    r = r - K[j]
                if l == j:
                    r = r - K[0]
                self.res_s[(l, j)] = r
        h2 = d["h2"]
        S1 = []
        for i in range(2):
            acc = th(S2[(i, i)], i) - E(h2[i][(i, i)])
            for m in range(2):
                for n in range(2):
                    acc = acc - C[(i, m, n)] * S2[(m, i)] * S2[(n, i)]
                acc = acc + (s[i][i][m] * S2[(m, i)]).scale(2)
            S1.append(acc.scale(fmpq(1, 2)))
        self.S1 = S1
        # h_ij from the K rule
        hK = [[None, None], [None, None]]
        for i in range(2):
            for j in range(2):
                r = th(K[j], i) - K[i] * K[j]
                for m in range(2):
                    for n in range(2):
                        r = r + C[(i, j, n)] * S2[(m, n)] * K[m]
                    r = r - s[m][i][j] * K[m]
                for k in range(2):
                    r = r + C[(i, j, k)] * S1[k]
                hK[i][j] = r
        self.hK_ser = hK
        hKl = [[E(d["hK"][i][j]) for j in range(2)] for i in range(2)] if d.get("hK") is not None else hK
        # S from the theta_1 S^1 rule
        i = 0
        acc = th(S1[0], 0) - E(d["h1"][0][0])
        for m in range(2):
            for n in range(2):
                acc = acc - C[(0, m, n)] * S2[(m, 0)] * S1[n]
            acc = acc + s[0][0][m] * S1[m]
        for k in range(2):
            acc = acc + hKl[0][k] * S2[(k, 0)]
        self.S0 = acc.scale(fmpq(1, 2))

    # ------------------------------------------------------------------ derived holomorphic functions
    def h2_ser(self):
        th, C, s, S2, S1 = self.th, self.Cl, self.sl, self.S2, self.S1
        out = {}
        for i in range(2):
            for (j, k) in ((0, 0), (0, 1), (1, 1)):
                r = th(S2[(j, k)], i)
                for m in range(2):
                    for n in range(2):
                        r = r - C[(i, m, n)] * S2[(m, j)] * S2[(n, k)]
                    r = r + s[j][i][m] * S2[(m, k)] + s[k][i][m] * S2[(m, j)]
                if i == j:
                    r = r - S1[k]
                if i == k:
                    r = r - S1[j]
                out[(i, j, k)] = r
        return out

    def h1_ser(self, hK):
        th, C, s, S2, S1, S0 = self.th, self.Cl, self.sl, self.S2, self.S1, self.S0
        out = {}
        for i in range(2):
            for j in range(2):
                r = th(S1[j], i)
                for m in range(2):
                    for n in range(2):
                        r = r - C[(i, m, n)] * S2[(m, j)] * S1[n]
                    r = r + s[j][i][m] * S1[m]
                for k in range(2):
                    r = r + hK[i][k] * S2[(k, j)]
                if i == j:
                    r = r - S0.scale(2)
                out[(i, j)] = r
        return out

    def h0_ser(self, hK):
        th, C, S1, S0 = self.th, self.Cl, self.S1, self.S0
        out = []
        for i in range(2):
            r = th(S0, i)
            for m in range(2):
                for n in range(2):
                    r = r - (C[(i, m, n)] * S1[m] * S1[n]).scale(fmpq(1, 2))
            for j in range(2):
                r = r + hK[i][j] * S1[j]
            out.append(r)
        return out

    def gens(self):
        """values of the 8 ring variables (S11, S12, S22, S1, S2, S, K1, K2)."""
        return [self.S2[(0, 0)], self.S2[(0, 1)], self.S2[(1, 1)], self.S1[0], self.S1[1], self.S0,
                self.K[0], self.K[1]]
