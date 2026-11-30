"""Layered wall-crossing evaluation of the four direct non-polar coefficients (0,6), (0,7), (1,6), (2,6) of h_2 on
the quintic, following S. Feyzbakhsh, 'Nonpolar coefficients of divisor class 2H on the quintic'
(quintic-2H-nonpolar-coefficients.pdf, Sections 2-4 and 6):
  J_{d,j} = A_{d,j} (two-centre walls) + B_0(d,u) (last wall), u = 10-j,
  B_0 expressed through the rank +-1 and rank-3 cores, U_{+-1} = B_{+-1}(d,u) from the rank-one reductions (1), (2),
  hyperplane invariants Y(s,p) = J_infty(0,1,s,p) from the degree-15 recursion with the inputs V_T(Q), E_T(Q).
Checks every layer against the expanded PT formulas of nonpolar.py and against h_2.
Usage: python3 nonpolar_walls.py"""
import os, sys, json
from fractions import Fraction as F
from functools import lru_cache
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import x5data as X

def DT(a, n):
    if a == 0: return X.DT(0, n) if n >= 0 else 0
    return X.DT(a, n)
def PT(a, n): return (1 if n == 0 else 0) if a == 0 else X.PT(a, n)
R, P = DT, PT
def Dm(m): return DT(0, m)
L = PT(1, 1); M = DT(1, 2)
NMIN = {0: 0, 1: 1, 2: 1, 3: 0, 4: -2, 5: -5}
CUT = {F(1, 2): 2, F(3, 2): 3, F(5, 2): 5}
def sg(k): return -1 if k % 2 else 1
def eps(k): return sg(k - 1) * k
def Dpow(e, k):                                    # [z^k] D(z)^e
    c = [Dm(i) for i in range(k + 1)]; r = [1] + [0] * k
    for _ in range(e): r = [sum(r[i] * c[n - i] for i in range(n + 1)) for n in range(k + 1)]
    return r[k] if k >= 0 else 0

def normalize(t, p):
    """(t,p) -> (t0,p0) with t0 in {1/2,3/2,5/2}: twist by lH, then charge conjugation t -> -t."""
    t, p = F(t), F(p)
    l = 0
    while abs(t + 5 * l) > F(5, 2): l += -1 if t + 5 * l > 0 else 1
    t0, p0 = t + 5 * l, p + l * t + F(5 * l * l, 2)
    return abs(t0), p0

# ---- polar-side inputs for V_3(5) = B_{-1}(3,5)
def halfbracket(r, A, labels_total):
    """H_r = 1/2 sum_{a<b, a+b=r, s+s'=u} (-1)^{as'-bs}(as'-bs) A_a(s) A_b(s')   for c=1 factors"""
    tot = F(0)
    for (a, s), x in A.items():
        for (b, s2), y in A.items():
            if a < b and a + b == r and s + s2 == labels_total:
                k = a * s2 - b * s; tot += sg(k) * k * x * y
    return tot / 2
def laurent(coef, base):     # coef * z * base(z^-1) polynomial: dict rank -> value
    return coef
A35 = {}
for a, c in zip((1, 0, -1, -2), (1, 3, 3, 1)): A35[(a, 3)] = c * L          # z L (1+z^-1)^3
for a, c in zip((1, 0, -1), (1, -2, 1)): A35[(a, 2)] = c * M               # z M (1-z^-1)^2
H35 = {r: halfbracket(r, A35, 5) for r in (-1, 0, 1)}
assert H35[0] - 5 * H35[1] == -F(45, 2) * L * M                            # check against the polar (3,5) note
Y12 = {0: F(P(13, -19), 11), 1: R(2, 2) + P(3, 1), 2: -2 * R(2, 1)}
B1_35 = R(7, -4) + 2 * Y12[0] - 3 * Dm(1) * Y12[1] + 4 * Dm(2) * Y12[2]
B2_35 = R(2, 3) - Dm(2) * R(2, 1) - F(L * M, 2)
V35 = 10 * (B1_35 - H35[1]) - 40 * B2_35 + H35[-1]

# ---- V_T(Q), E_T(Q)
def V(T, Q):
    if T == 3: return {5: V35, 6: 10 * P(2, 2) + 13 * L ** 2}.get(Q, 0) if Q >= 5 else None
    if T == 4: return {7: 35 * L}.get(Q, 0) if Q >= 7 else None
    if T == 5: return {8: 28 * R(5, -3) - 248 * Dm(2) - 110 * Dm(1) ** 2, 9: 36 * R(5, -4) - 370 * Dm(1),
                       10: 45 * P(5, -5) - 280}.get(Q, 0) if Q >= 8 else None
def E(T, Q): return -(2 * Q - 2) * Dm(8 - Q) * L if (T == 4 and Q in (7, 8)) else 0

@lru_cache(None)
def Y(t, p):
    t, p = normalize(t, p)
    if p > CUT[t]: return F(0)
    T = t + F(5, 2); T = int(T); Q = T + 5 + int(p); a = 2 * T + 5 + int(p)
    v = V(T, Q)
    if v is None: raise ValueError(f"Y({t},{p}) needs V_{T}({Q})")
    s = F(P(10 + T, -10 - 3 * T - int(p))) - v - E(T, Q)
    for k in range(1, 5):
        if not 2 * k < T + 5: break
        pp = int(p) + 2 * k + NMIN[k]
        while True:
            tt, pn = normalize(t - k, pp)
            if pn > CUT[tt]: break
            K = pp + 2 * T + 5 - 3 * k
            s -= eps(K) * Y(t - k, pp) * P(k, pp - int(p) - 2 * k)
            pp += 1
    return sg(a - 1) * s / a

def B1(d, u):
    tot = F(R(10 - d, 2 * d - u - 5)); terms = []
    a = 0
    while 2 * a < 5 - d:
        m = NMIN[a]
        while True:
            p = u - 5 + a + m; tt, pn = normalize(F(d) - F(5, 2) + a, p)
            if pn > CUT[tt]: break
            c = eps(p + 5 - d - 2 * a) * R(a, m) * Y(F(d) - F(5, 2) + a, p)
            tot -= c; terms.append((a, m, p, eps(p + 5 - d - 2 * a)))
            m += 1
        a += 1
    return tot, terms
def B_1(d, u):
    tot = F(P(10 + d, -u - 5 - 2 * d)) + (6 * Dm(4) * L if (d, u) == (4, 4) else 0); terms = []
    k = 0
    while 2 * k < 5 + d:
        n = NMIN[k]
        while True:
            p = u - 5 + k + n; tt, pn = normalize(F(d) + F(5, 2) - k, p)
            if pn > CUT[tt]: break
            c = eps(p + d + 5 - 2 * k) * Y(F(d) + F(5, 2) - k, p) * P(k, n)
            tot -= c; terms.append((k, n, p, eps(p + d + 5 - 2 * k)))
            n += 1
        k += 1
    return tot, terms
def Tr3(u): return 5 * Dpow(3, 5 - u) + Dm(1) * Dpow(3, 6 - u)

# ---- two-centre walls
def twocentre(d, j, a, z):
    K = 15 - j - a - z; s = j - a - z
    return eps(K) * sum(R(a, m) * P(z, s - m) for m in range(NMIN[a], s - NMIN[z] + 1))
WALLS2 = {(0, 6): [(0, 0), (1, 1), (2, 2)], (0, 7): [(0, 0), (1, 1), (2, 2)], (1, 6): [(0, 1), (1, 2)], (2, 6): [(0, 2), (1, 3)]}
A = {k: {az: twocentre(*k, *az) for az in v} for k, v in WALLS2.items()}
Asum = {k: sum(v.values()) for k, v in A.items()}

U = {(0, 4): {1: B1(0, 4)[0]}, (0, 3): {1: B1(0, 3)[0], -1: B_1(0, 3)[0]},
     (1, 4): {1: B1(1, 4)[0], -1: B_1(1, 4)[0]}, (2, 4): {1: B1(2, 4)[0], -1: B_1(2, 4)[0]}}
LAST = {(0, 6): 5 * Tr3(4) - F(3, 2) * U[(0, 4)][1],
        (0, 7): F(3, 4) * (U[(0, 3)][1] + U[(0, 3)][-1]) - F(5, 4) * Tr3(3),
        (1, 6): -U[(1, 4)][1] - F(1, 2) * U[(1, 4)][-1] + R(2, 1) ** 2,
        (2, 6): -U[(2, 4)][1] - F(1, 2) * U[(2, 4)][-1]}
J = {k: Asum[k] + LAST[k] for k in LAST}

if __name__ == "__main__":
    import nonpolar as NP   # prints its own comparison
    ok = all(F(J[k]) == F(NP.J[k]) for k in J)
    print("layered evaluation == expanded PT formulas of nonpolar.py:", ok)
    for k in J: print(k, "A =", Asum[k], " last =", LAST[k], " J =", J[k], " U =", U[{(0,6):(0,4),(0,7):(0,3),(1,6):(1,4),(2,6):(2,4)}[k]])
    print("T(4) =", Tr3(4), " T(3) =", Tr3(3), " V_3(5) =", V35)


# ====================================================================== LaTeX for Appendix B of h2-quintic.tex
def tf(x):
    x = F(x)
    if x.denominator == 1: return str(x.numerator)
    return ("-" if x < 0 else "") + f"\\tfrac{{{abs(x.numerator)}}}{{{x.denominator}}}"
def lab(x): return tf(x)
def sym(kind, a, n):
    if kind == "P" and a == 0: return ""
    return f"\\{'PT' if kind == 'P' else 'DT'}({a},{n})"
def coef(c, first=False):
    c = F(c)
    s = "" if (first and c > 0) else ("+" if c > 0 else "-")
    a = abs(c)
    return s + ("" if a == 1 else tf(a))
def lines_of(terms, per=4):
    out, cur = [], ""
    for i, t in enumerate(terms):
        cur += t
        if (i + 1) % per == 0: out.append(cur); cur = ""
    if cur: out.append(cur)
    return out
def Ysym(t, p):
    t0, p0 = normalize(t, p)
    return f"Y({tf(t0)},{tf(p0)})"

def tc_formula(d, j, a, z):
    K = 15 - j - a - z; s = j - a - z; c = eps(K)
    prs = [(m, s - m) for m in range(NMIN[a], s - NMIN[z] + 1) if not (z == 0 and s - m != 0)]
    def one(m, n):
        if a == 0 and z == 0: return f"\\DT(0,{m})"
        return (sym("D", a, m) if a > 0 else f"\\DT(0,{m})") + sym("P", z, n)
    if a == 0 and z > 0:
        inner = f"\\{'PT' if s == NMIN[z] else 'DT'}({z},{s})"; return f"{coef(c, True)}{inner}"
    if len(prs) == 1: return f"{coef(c, True)}{one(*prs[0])}"
    return f"{coef(c, True)}\\big(" + "+".join(one(m, n) for m, n in prs) + "\\big)"

def tc_text(d, j, a, z, b):
    h = F(5 - a - z, 10); K = 15 - j - a - z; s = j - a - z
    lo, hi = NMIN[a], s - NMIN[z]
    w = d * F(b) / 10 + h
    rng = f"$m={lo}$, $n={s - lo}$" if lo == hi else f"$m+n={s}$, ${lo}\\le m\\le {hi}$"
    new = " This wall is absent for polar classes." if (a, z) == (2, 2) else ""
    return (f"$h={tf(h)}$ ($w={tf(w)}$), two-centre wall, $(a,z)=({a},{z})$: $A=(1,1,{tf(F(5, 2) - a)},{5 - a}-m)$, "
            f"$B=(-1,1,{tf(z - F(5, 2))},{5 - z}-n)$, {rng}; $\\langle A,B\\rangle={K}$. Jump "
            f"$\\Delta J={tc_formula(d, j, a, z)}={tf(twocentre(d, j, a, z))}$.{new}")

def U_eq(d, u, sign):
    if sign == 1:
        tot, terms = B1(d, u)
        head = f"\\DT({10 - d},{2 * d - u - 5})"
        parts = [f"{coef(-e)}{('' if a else '')}\\DT({a},{m})" + Ysym(F(d) - F(5, 2) + a, p) for a, m, p, e in terms]
        parts = [x.replace("\\DT(0,0)", "") for x in parts]
    else:
        tot, terms = B_1(d, u)
        head = f"\\PT({10 + d},{-u - 5 - 2 * d})" + ("+6\\DT(0,4)\\PT(1,1)" if (d, u) == (4, 4) else "")
        parts = [f"{coef(-e)}" + Ysym(F(d) + F(5, 2) - k, p) + sym("P", k, n) for k, n, p, e in terms if not (k == 0 and n != 0)]
    lhs = f"U_{{{sign}}}=B_{{{sign}}}({d},{u})"
    body = lines_of([head] + parts, 3)
    return lhs, body, tot

def _Ycache():
    out = set()
    for t in (F(1, 2), F(3, 2), F(5, 2)):
        for p in range(-3, CUT[t] + 1):
            try: Y(t, p); out.add((t, p))
            except ValueError: pass
    return sorted(out)
VTEX = {(3, 5): "V_3(5)", (3, 6): "10\\PT(2,2)+13\\PT(1,1)^2", (4, 7): "35\\PT(1,1)",
        (5, 8): "28\\DT(5,-3)-248\\DT(0,2)-110\\DT(0,1)^2", (5, 9): "36\\DT(5,-4)-370\\DT(0,1)", (5, 10): "45\\PT(5,-5)-280"}
ETEX = {(4, 7): "-12\\DT(0,1)\\PT(1,1)", (4, 8): "-14\\PT(1,1)"}

def latex():
    o = []
    o.append("%======================================================================")
    o.append("\\section{Walls of the four non-polar classes}\\label{app:nonpolar}")
    o.append("%======================================================================")
    o.append(INTRO)
    # Y table
    o.append("\\begin{small}\\begin{longtable}{rrl>{\\raggedright\\arraybackslash}p{4.3cm}lr}")
    o.append("\\caption{The hyperplane invariants $Y(s,p)=J_\\infty(0,1,s,p)$ entering the four non-polar classes, from the "
             "recursion~\\eqref{eq:Yrec}: $T=s+\\tfrac52$, $Q=T+5+p$, $a=2T+5+p$, leading input $\\PT(10+T,-10-3T-p)$, and the "
             "small-height and extra terms $V_T(Q)$, $E_T(Q)$ (zero when not shown). $Y(s,p)=0$ for $p>2,3,5$ at "
             "$s=\\tfrac12,\\tfrac32,\\tfrac52$.}\\label{tab:Y}\\\\")
    o.append("\\toprule $s$ & $p$ & leading input & $V_T(Q)$ & $E_T(Q)$ & $Y(s,p)$\\\\\\midrule\\endfirsthead")
    o.append("\\toprule $s$ & $p$ & leading input & $V_T(Q)$ & $E_T(Q)$ & $Y(s,p)$\\\\\\midrule\\endhead")
    for t, p in _Ycache():
        T = int(t + F(5, 2)); Q = T + 5 + p; a = 2 * T + 5 + p
        vt = f"${VTEX[(T, Q)]}$" if (T, Q) in VTEX else ""; et = f"${ETEX[(T, Q)]}$" if (T, Q) in ETEX else ""
        o.append(f"${tf(t)}$ & ${p}$ & $\\PT({10 + T},{-10 - 3 * T - p})$ & {vt} & {et} & ${tf(Y(t, p))}$\\\\")
    o.append("\\bottomrule\\end{longtable}\\end{small}")
    o.append("")
    o.append("The input $V_3(5)$, needed only for $Y(\\tfrac12,-3)$ and hence only for $v_{2,6}$, is the small-height invariant of the "
             "rank $-1$ class $(-1,2,3,5)$, i.e.\\ $B_{-1}(3,5)$ of the polar class $v_{3,5}$. The rigid-ray polynomial "
             "$(1+z^{-1})^5(f_1z+f_2z^2)$ of Appendix~\\ref{app:v35} gives")
    h1 = H35[1] / (L * M); hm1 = H35[-1] / (L * M)
    o.append("\\begin{equation}\\label{eq:V35}")
    o.append(f"V_3(5)=10\\big(B_1-H_1\\big)-40B_2+H_{{-1}}={tf(V35)},")
    o.append("\\end{equation}")
    o.append("where the half-brackets of the two $c=1$ rays $z\\PT(1,1)(1+z^{-1})^3$ and $z\\DT(1,2)(1-z^{-1})^2$ are")
    o.append("\\begin{equation}\\label{eq:V35H}")
    o.append(f"H_1={tf(h1)}\\PT(1,1)\\DT(1,2),\\qquad H_{{-1}}={tf(hm1)}\\PT(1,1)\\DT(1,2),")
    o.append("\\end{equation}")
    o.append("with $B_1$, $B_2$ those of~\\eqref{eq:sub353} and~\\eqref{eq:sub354}.")
    o.append("")
    CL = {(0, 6): (4, F(-1, 16)), (0, 7): (3, F(-1, 16)), (1, 6): (4, F(1, 16)), (2, 6): (4, F(1, 16))}
    for (d, j), (u, b) in CL.items():
        qh = F(35, 6) - j - F(d * d, 20)
        o.append(f"\\subsection{{\\texorpdfstring{{$v_{{{d},{j}}}$ \\ ($\\mu={d}$, $\\hq={tf(qh)}$)}}{{v({d},{j})}}}}\\label{{app:np{d}{j}}}")
        o.append(PATHS[(d, j)] + " Walls, from the innermost:")
        o.append("\\begin{enumerate}")
        o.append("\\item " + LASTTXT[(d, j)] + f" Jump $\\Delta J=B_0({d},{u})={LASTTEX[(d, j)]}={tf(LAST[(d, j)])}$.")
        for (a, z) in sorted(WALLS2[(d, j)], key=lambda az: -(az[0] + az[1])):
            o.append("\\item " + tc_text(d, j, a, z, b))
        o.append("\\end{enumerate}")
        o.append("Subsidiary contributions:")
        rows = []
        if (d, j) in ((0, 6), (0, 7)):
            rows.append((f"T({u})", [f"5[z^{{{5 - u}}}]D(z)^3+\\DT(0,1)[z^{{{6 - u}}}]D(z)^3"], Tr3(u)))
        for sgn in ((1,) if (d, j) == (0, 6) else (1, -1)):
            lhs, body, tot = U_eq(d, u, sgn); rows.append((lhs, body, tot))
        o.append("\\begin{align}")
        rr = []
        for n_, (lhs, body, tot) in enumerate(rows):
            txt = f"{lhs}&={body[0]}"
            for ln in body[1:]: txt += "\\nonumber\\\\\n&\\quad" + ln
            if len(body) > 1 or len(body[0]) > 60: txt += "\\nonumber\\\\\n&=" + tf(tot)
            else: txt += "=" + tf(tot)
            rr.append(txt + f"\\label{{eq:np{d}{j}{n_}}}")
        o.append("\\\\\n".join(rr))
        o.append("\\end{align}")
        tcs = "".join((("+" if i and not tc_formula(d, j, a, z).startswith("-") else "") + tc_formula(d, j, a, z))
                      for i, (a, z) in enumerate(WALLS2[(d, j)]))
        o.append("Total, with the subsidiary contributions unexpanded:")
        tl = [tc_formula(d, j, a, z) for (a, z) in WALLS2[(d, j)]]
        tl = [tl[0]] + [("+" if not t.startswith("-") else "") + t for t in tl[1:]]
        lt = LASTTEX[(d, j)]; lt = ("+" if not lt.startswith("-") else "") + lt
        body = "\\\\\n&\\quad".join(tl + [lt])
        o.append(f"\\begin{{align*}}\nJ_{{{d},{j}}}&={body}\\\\\n&={tf(J[(d, j)])}.\n\\end{{align*}}")
        o.append(f"This equals the coefficient of $h_2$ in~\\eqref{{eq:h2nonpolar}}.")
        o.append("")
    return "\n".join(o)

PATHS = {
 (0, 6): "Path: $b=-\\tfrac1{16}$, $w$ decreasing to $-\\tfrac1{500}$, below the last wall $w=0$ (extended first tilt). "
         "Below $w=0$ a semistable object has $h^0(E)\\ge u-3=1$, while $\\mathrm{Hom}(\\cO_X,E)=0$: the chamber is empty.",
 (0, 7): "Path: $b=-\\tfrac1{16}$, $w$ decreasing to $-\\tfrac1{500}$, below the last wall $w=0$. Here $h^0(E)\\ge u-3=0$ gives "
         "no contradiction, and the lower rank-zero coefficient is kept in the Hall identity; the extraction below "
         "determines $B_0$ whatever its value.",
 (1, 6): "Path: $b=\\tfrac1{16}$, $w$ decreasing to $\\tfrac1{160}-\\tfrac1{500}$, below the last wall $W_1:\\ w=\\tfrac b{10}$. "
         "Below $W_1$ the section-loss bounds give $r\\ge u-3=1$: the chamber is empty.",
 (2, 6): "Path: $b=\\tfrac1{16}$, $w$ decreasing to $\\tfrac2{160}-\\tfrac1{500}$, below the last wall $W_2:\\ w=\\tfrac b5$. "
         "Below $W_2$, $r\\ge u-3=1$: the chamber is empty.",
}
LASTTXT = {
 (0, 6): "$h=0$ ($w=0$, negative branch): one positive-$c$ factor $(r,2,0,u)$, $-3\\le r\\le3$, with point modifications of "
         "trivial bundles. The rigid $\\cO_X$-ray gives $\\sum_rU_rz^r=(1-z)^4(\\alpha z^{-3}+\\beta z^{-2}+\\gamma z^{-1})$, "
         "$U_r=B_r(0,4)$, hence $B_0=-\\tfrac52U_{-3}+5U_3-\\tfrac32U_1$. The rank-three cores reach large volume: "
         "$U_{-3}=0$ (shifted duality to rank-3 pairs of Euler label $\\le4$, which do not exist) and $U_3=T(4)$ (higher-rank "
         "DT/PT with the $\\PP^4$ and $X$ families of rank-3 pairs).",
 (0, 7): "$h=0$ ($w=0$, negative branch): as for $v_{0,6}$ with $u=3$; the polynomial is "
         "$(1+z)^3(\\alpha z^{-3}+\\beta z^{-2}+\\gamma z^{-1}+\\delta)$, hence "
         "$B_0=\\tfrac34(U_{-1}+U_1)-\\tfrac54(U_{-3}+U_3)$, with $U_{-3}=0$ and $U_3=T(3)$.",
 (1, 6): "$h=0$ ($w=\\tfrac1{160}$, last wall $W_1$): factors $(r,2,1,4)$, $r=1,2$, with $S^r$, or two $c=1$ factors of label 2 "
         "and rank one. With $G_r=U_r-H_r$, $\\sum_rG_rz^r=(1-z^{-1})^4(f_1z+f_2z^2)$, so $G_0=-G_1-\\tfrac12G_{-1}$. The "
         "primitive rank series $\\DT(2,1)z(1-z^{-1})^2$ at $c=1$, $u=2$ gives $H_0=-2\\DT(2,1)^2$, $H_{\\pm1}=2\\DT(2,1)^2$, "
         "so $B_0=-U_1-\\tfrac12U_{-1}+\\DT(2,1)^2$.",
 (2, 6): "$h=0$ ($w=\\tfrac1{80}$, last wall $W_2$): a single positive-$c$ factor (odd $c$ is excluded by the lattice) with "
         "copies of $S$; no half-bracket. As for $v_{1,6}$, $B_0=-U_1-\\tfrac12U_{-1}$.",
}
LASTTEX = {(0, 6): "5T(4)-\\tfrac32U_1", (0, 7): "\\tfrac34(U_1+U_{-1})-\\tfrac54T(3)",
           (1, 6): "-U_1-\\tfrac12U_{-1}+\\DT(2,1)^2", (2, 6): "-U_1-\\tfrac12U_{-1}"}
INTRO = r"""This appendix does for the four non-polar classes of Section~\ref{sec:nonpolar} what Appendix~\ref{app:walls} does for
the polar ones, following the note \texttt{quintic-2H-nonpolar-coefficients}. The script \texttt{nonpolar\_walls.py}
evaluates every layer below and checks that the totals agree with the expanded PT formulas of that note
(\texttt{nonpolar.py}) and with $h_2$. Notation and conventions are those of Appendix~\ref{app:walls}.

\paragraph{Structure.} For $v_{d,j}$, $u=10-j$, the two-centre walls ($h>0$) are as in Appendix~\ref{app:walls}, with one
new wall at $d=0$: $h=\tfrac1{10}$, $(a,z)=(2,2)$, between a D6 and an anti-D6 each carrying a conic, present for
$j\ge6$. Below them, write $B_r(d,u)=J_{b=0,w=0^+}(r,2,d,u)$ for the invariant on the small positive vertical ray, so that
$J_{d,j}=A_{d,j}+B_0(d,u)$, with $A_{d,j}$ the sum of the two-centre jumps. The last wall ($h=0$) expresses $B_0$, through
the rigid-ray identity, in terms of the cores $U_r=B_r(d,u)$ of non-zero rank. For these four classes only $U_{\pm1}$
and the rank-three term $T(u)=5[z^{5-u}]D(z)^3+\DT(0,1)[z^{6-u}]D(z)^3$ enter.

\paragraph{Subsidiary walls of the rank $\pm1$ cores.} $U_1$ and $U_{-1}$ are followed up the ray $b=0$ to large volume,
where twisting by $\mp2H$ makes them an ideal sheaf and a stable pair. The walls they cross bind them to a D4-brane of
unit charge, of invariant $Y(s,p)$, eq.~\eqref{eq:Ydef}:
\begin{itemize}
\item $U_1$: walls at $w=\tfrac{5-d-2a}5$, factors $(1,1,\tfrac52-a,5-a-m)$ and $(0,1,d-\tfrac52+a,p)$, $p=u-5+a+m$, so
\begin{equation}\label{eq:B1np}
B_1(d,u)=\DT(10-d,2d-u-5)-\sum_{2a<5-d}\sum_m\epsilon(p+5-d-2a)\,\DT(a,m)\,Y(d-\tfrac52+a,p);
\end{equation}
\item $U_{-1}$: walls at $w=\tfrac{5+d-2k}5$, factors $(0,1,d+\tfrac52-k,p)$ and $(-1,1,k-\tfrac52,5-k-n)$, $p=u-5+k+n$, so
\begin{equation}\label{eq:Bm1np}
B_{-1}(d,u)=\PT(10+d,-u-5-2d)-\sum_{2k<5+d}\sum_n\epsilon(p+d+5-2k)\,Y(d+\tfrac52-k,p)\,\PT(k,n),
\end{equation}
\end{itemize}
with $\epsilon(k)=(-1)^{k-1}k$. Each $Y(s,p)$ is reduced, by twisting by $H$ and charge conjugation, to
$s\in\{\tfrac12,\tfrac32,\tfrac52\}$, and written below in this normalized form.

\paragraph{Subsidiary walls of the D4-branes.} $Y(s,p)$ is obtained from the auxiliary rank $-1$ class $y=(-1,2,T,Q)$
on $b=0$, $T=s+\tfrac52$, $Q=T+5+p$, whose large-volume invariant is $\PT(10+T,-10-3T-p)$ (twist by $2H$). Descending
from large volume, $y$ crosses the walls $w=\tfrac{T+5-2k}5$, $k\ge0$, with factors $(0,1,T+\tfrac52-k,p'+T-k)$ and
$(-1,1,k-\tfrac52,5+p-p'+k)$ of pairing $K=p'+2T+5-3k$. The wall $k=0$ (vacuum) gives the term $(-1)^{a-1}aY(s,p)$, the
others products $Y(s-k,p')\PT(k,p'-p-2k)$. At $T=4$ there is one more wall, $w=\tfrac1{15}$, with factors a point ideal and
$(-2,1,\tfrac32,3)$ of invariant $\PT(1,1)$, which gives $E_4(Q)$. Below the lowest wall, the invariant $V_T(Q)$ at small
height is a proper-factor invariant of the polar walls. Hence the triangular recursion
\begin{equation}\label{eq:Yrec}
\begin{aligned}
Y(s,p)=\frac{(-1)^{a-1}}a\Big[&\PT(10+T,-10-3T-p)-V_T(Q)-E_T(Q)\\
&-\sum_{k\ge1,\,2k<T+5}\ \sum_{p'}\epsilon(K)\,Y(s-k,p')\,\PT(k,p'-p-2k)\Big],
\end{aligned}
\end{equation}
$a=2T+5+p$, solved from the upper cutoffs downwards. All values used are in Table~\ref{tab:Y}. Every input is a PT or DT
invariant of degree at most 15; none of the non-polar coefficients being tested enters. The entries $Y(\tfrac12,p)$,
$0\le p\le2$, and $Y(\tfrac32,p)$, $0\le p\le3$, coincide with the values obtained for $v_{3,5}$ and $v_{4,5}$ in
Appendix~\ref{app:walls} (where the recursion reduces to its vacuum term or to the rigid-ray polynomials).
"""

if __name__ == "__main__":
    import walls as WA
    yA = {(F(1, 2), 0): F(PT(13, -19), 11), (F(1, 2), 1): DT(2, 2) + PT(3, 1), (F(1, 2), 2): -2 * DT(2, 1),
          (F(3, 2), 0): F(PT(14, -22), 13), (F(3, 2), 1): PT(4, 0) + DT(1, 3), (F(3, 2), 2): -2 * DT(1, 2), (F(3, 2), 3): 3 * L}
    assert all(Y(*k) == v for k, v in yA.items()); print("Y values agree with Appendix A")
    open(os.path.join(HERE, "results", "appendix_nonpolar.tex"), "w").write(latex())
    print("wrote results/appendix_nonpolar.tex")
