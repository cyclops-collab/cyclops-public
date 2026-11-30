"""Wall-by-wall structure of the 36 polar classes v_{d,j} = (0,2,d,10-j) (Euler coordinates) on the quintic,
following S. Feyzbakhsh, 'The polar coefficients of divisor class 2H on the quintic'
(quintic-2H-all-polar-terms.pdf): walls in tilt stability from the innermost (next to the empty chamber) to large
volume, with the jump Delta J = J(above) - J(below) of each wall.

Every formula is written once, as a Python expression in PT(d,m), DT(d,m), K5(n1,n2) (Kronecker), which is both
evaluated and converted to LaTeX, so the printed formulas are the evaluated ones.  Checks that the jumps add up to the
formal totals and to the closed formulas (results/allpolar.json), and writes the body of Appendix A of h2-quintic.tex
(table of last walls + subsections) to results/appendix_walls.tex.
Usage: python3 walls.py"""
import os, sys, re, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import x5data as X

def DT(a, n):
    if a == 0: return X.DT(0, n) if n >= 0 else 0
    return X.DT(a, n)
def PT(a, n): return (1 if n == 0 else 0) if a == 0 else X.PT(a, n)
def K5(n1, n2):
    assert (n1, n2) == (2, 2); a = 5
    return -F(a ** 3, 2) + a ** 2 - F(a, 4)                      # rational 5-Kronecker invariant, = -155/4
D2 = [sum(DT(0, i) * DT(0, k - i) for i in range(k + 1)) for k in range(12)]          # [z^k] D(z)^2
SUM45 = sum((p - 1) * PT(1, p) * D2[4 - p] for p in range(2, 5))
ENV = dict(DT=DT, PT=PT, K5=K5, F=F, SUM45=SUM45, D2=D2)
NMIN = {0: 0, 1: 1, 2: 1, 3: 0, 4: -2, 5: -5}                   # minimal Euler label of a curve of degree a

def ev(expr): return F(eval(expr, ENV))
def tf(x):
    x = F(x)
    if x.denominator == 1: return str(x.numerator)
    return ("-" if x < 0 else "") + f"\\tfrac{{{abs(x.numerator)}}}{{{x.denominator}}}"
def tex(expr):
    s = expr.replace(" ", "")
    s = re.sub(r"F\((-?\d+),(\d+)\)", lambda m: tf(F(int(m.group(1)), int(m.group(2)))), s)
    s = re.sub(r"\((-?\d+)\*D2\[(\d)\]\)", lambda m: ("-" if m.group(1) == "-1" else "") + f"[z^{m.group(2)}]D(z)^2", s)
    s = s.replace("**2", "^2").replace("*", "")
    s = s.replace("PT(", "\\PT(").replace("DT(", "\\DT(").replace("K5(", "K_5(")
    s = s.replace("SUM45", "\\sum_{p=2}^4(p-1)\\PT(1,p)\\,[z^{4-p}]D(z)^2")
    s = s.replace("+-", "-").replace("(-", "(-")
    return s
def eqv(expr, pre=None):
    """'pre = formula = value' in LaTeX (pieces omitted when identical)."""
    f, v = tex(expr), tf(ev(expr))
    parts = ([pre] if pre else []) + [f] + ([v] if v != f else [])
    return "=".join(parts)

# ---------------------------------------------------------------- positive-intercept (two-centre) walls
A1EXPR = {(0, 4): "9*PT(1,1)**2", (0, 5): "-8*PT(1,1)*(PT(1,2)+DT(1,2))", (1, 5): "7*PT(1,1)*PT(2,1)",
          (2, 5): "-6*PT(1,1)*PT(3,0)"}
def pos_wall(d, j, a, z, b):
    h = F(5 - a - z, 10); K = 15 - j - a - z; c = (-1) ** (K - 1) * K; s = j - a - z
    lo, hi = NMIN[a], s - NMIN[z]
    val = c * sum(DT(a, m) * PT(z, s - m) for m in range(lo, hi + 1))
    if a == 0 and z == 0: expr = f"{c}*DT(0,{j})" if j else f"{c}"
    elif a == 0: expr = f"{c}*{'PT' if s == NMIN[z] else 'DT'}({z},{s})"
    else: expr = A1EXPR[(d, j)]
    assert ev(expr) == val, (d, j, a, z)
    Astr = f"(1,1,{tf(F(5, 2) - a)},{5 - a}-m)"; Bstr = f"(-1,1,{tf(z - F(5, 2))},{5 - z}-n)"
    rng = f"$m={lo}$, $n={s - lo}$" if lo == hi else f"$m+n={s}$, ${lo}\\le m\\le {hi}$"
    w = d * F(b) / 10 + h
    txt = (f"$h={tf(h)}$ ($w={tf(w)}$), two-centre wall, $(a,z)=({a},{z})$: $A={Astr}$, $B={Bstr}$, {rng}; "
           f"$\\langle A,B\\rangle={K}$. Jump $\\Delta J={eqv(expr)}$.")
    return txt, expr

def path_pos(d): return (f"Path: $b=\\tfrac1{{16}}$, $w$ decreasing to $\\tfrac{{{d}}}{{160}}-\\tfrac1{{500}}$, below the last "
                         f"wall $W_{d}:\\ w=\\tfrac{{{d}}}{{10}}b$.")
P_B0 = "Path: $b=0$, $w$ decreasing to $0^+$."
P_BM = "Path: $b=-\\tfrac1{16}$, $w$ decreasing to $-\\tfrac1{500}$, below the last wall $w=0$ (extended first tilt)."
def LW(w, d=None): return f"$h=0$ ($w={w}$, last wall{'' if d is None else f' $W_{d}$'}, Table~\\ref{{tab:lastwalls}}): "

# ---------------------------------------------------------------- the 36 classes
C = {}
NOWALL = [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2), (3, 0), (3, 1), (3, 2), (4, 0), (4, 1), (5, -1)]
for j in range(4):
    C[(0, j)] = dict(path=P_B0, empty="The chamber $0<w\\ll1$ on $b=0$ is empty: there $\\chi\\le6$ for $c=2$, $t=0$ "
                     f"(zero-slope bounds $h^0\\le r+3$, $h^2\\le3-r$), while $\\chi(v_{{0,{j}}})={10 - j}$.",
                     walls=[pos_wall(0, j, 0, 0, 0)], extra="",
                     total=f"{(-1) ** j * (15 - j)}*DT(0,{j})" if j else "15")
GR36 = '\\chi(\\mathrm{Gr}(3,6))\\,\\chi(X)'
C[(0, 4)] = dict(path=P_BM, empty="Just below $w=0$ the trivial subobject destabilizes: the chamber is empty.",
    walls=[(LW("0") + "factors $F=(-3,2,0,6)$ and $\\cO_X^3$, where $F$ is the shifted dual of the evaluation kernel of "
            "$I_p(H)$, $p\\in X$. Above the wall the three extension classes in $\\mathrm{Ext}^1(F,\\cO_X)=\\mathbb C^6$ form a "
            "$\\mathrm{Gr}(3,6)$-bundle over $X$, smooth of dimension 12. Jump "
            f"$\\Delta J={eqv('-20*DT(0,1)', GR36)}$.", "-20*DT(0,1)"),
           pos_wall(0, 4, 1, 1, F(-1, 16)), pos_wall(0, 4, 0, 0, F(-1, 16))], extra="",
    total="11*DT(0,4)+9*PT(1,1)**2-20*DT(0,1)")
P4 = '20\\chi(\\PP^4)+30\\DT(0,1)^2'
C[(0, 5)] = dict(path=P_BM, empty="In $-\\tfrac1{390}<w<0$ a semistable object $E$ would have $h^0(E)\\ge2$, and a map "
    "$\\cO_X\\to E$ destabilizes it: the chamber is empty.",
    walls=[(LW("0") + "one factor $F=(r,2,0,u)$, $(r,u)=(-2,5)$, $(-3,5)$ or $(-3,6)$, with $\\cO_X^2$, $\\cO_X^3$ or "
            "$\\cO_X^2\\oplus I_p$. Conjugation by the rigid $\\cO_X$-ray gives $\\sum_rU_r(5)z^r=(1+z)^5(\\alpha z^{-3}+"
            "\\beta z^{-2})$, $U_r(u)$ being the upper invariant of $(r,2,0,u)$, so $\\Delta J=10(U_{-3}(5)+U_3(5))$. By "
            "shifted duality $U_{-3}(5)=T_3(5)$, the rank-3 pair invariant of $(3,2,0,5)$, whose moduli space is $\\PP^4$ "
            "(pairs $H^0(I_a(1))\\otimes\\cO_X(H)\\to\\cO_X(2H)$, $a\\in\\PP^4$), and $U_3(5)=T_3(5)+3\\DT(0,1)T_3(6)$ with "
            "$T_3(6)=-\\chi(X)=\\DT(0,1)$. Jump "
            f"$\\Delta J={P4}={tf(ev('100+30*DT(0,1)**2'))}$.", "100+30*DT(0,1)**2"),
           pos_wall(0, 5, 1, 1, F(-1, 16)), pos_wall(0, 5, 0, 0, F(-1, 16))], extra="",
    total="100+30*DT(0,1)**2-10*DT(0,5)-8*PT(1,1)*(PT(1,2)+DT(1,2))")
for d, js, z in [(1, [2, 3, 4], 1), (2, [3, 4], 2), (3, [3], 3), (4, [2], 4)]:
    U = {1: 5, 2: 5, 3: 6, 4: 7}[d]
    for j in js:
        pw = pos_wall(d, j, 0, z, F(1, 16))
        C[(d, j)] = dict(path=path_pos(d), empty=f"The last wall $W_{d}$ does not change the class: on it $u\\le{U}"
                         f"<{10 - j}$, so there is no semistable object and its adjacent chambers are empty.",
                         walls=[pw], extra="", total=pw[1])
C[(1, 5)] = dict(path=path_pos(1), empty="Below $W_1$ the rank-two factor destabilizes: the chamber is empty.",
    walls=[(LW("\\tfrac1{160}", 1) + "factors $F_1=(2,2,1,5)$ and $S^2$. Since $\\mathrm{Ext}^1(S,F_1)=\\mathbb C^5$, the "
            "upper extensions $F_1\\hookrightarrow E\\twoheadrightarrow S^2$ form $\\mathrm{Gr}(2,5)$, of Euler characteristic "
            "10. $F_1(-H)=\\ker(\\cO_X^2\\to I_{p,B}(H))$ for a plane quartic $B\\ni p$; duality and the spherical twist by "
            "$\\cO_X$ identify these sheaves with stable pairs, $J_\\infty(F_1)=\\PT(4,-1)$ (subsidiary argument). "
            f"Jump $\\Delta J={eqv('10*PT(4,-1)')}$.", "10*PT(4,-1)"),
           pos_wall(1, 5, 1, 2, F(1, 16)), pos_wall(1, 5, 0, 1, F(1, 16))], extra="",
    total="9*DT(1,4)+7*PT(1,1)*PT(2,1)+10*PT(4,-1)")
C[(2, 5)] = dict(path=path_pos(2), empty="Below $W_2$ the rank-two factor destabilizes: the chamber is empty.",
    walls=[(LW("\\tfrac1{80}", 2) + "factors $F_2=(2,2,2,5)$ and $S^2$, with the Grassmannian $\\mathrm{Gr}(2,5)$ as for "
            "$v_{1,5}$. $F_2(-H)=\\ker(\\cO_X^2\\to T)$ with $T$ stable of degree 3 and $\\chi=2$; Cohen--Macaulay duality "
            "identifies these with stable pairs, $J_\\infty(F_2)=\\PT(3,1)$ (subsidiary argument). "
            f"Jump $\\Delta J={eqv('10*PT(3,1)')}$.", "10*PT(3,1)"),
           pos_wall(2, 5, 1, 3, F(1, 16)), pos_wall(2, 5, 0, 2, F(1, 16))], extra="",
    total="-8*DT(2,3)-6*PT(1,1)*PT(3,0)+10*PT(3,1)")
E34 = "-F(15,2)*PT(2,2)-F(21,4)*PT(1,1)**2"
C[(3, 4)] = dict(path=path_pos(3), empty="Below $W_3$ a rank-zero object would have $u\\le r+2c=4<6$: the chamber is empty.",
    walls=[(LW("\\tfrac3{160}", 3) + "factors $(2,2,3,6)$ and $S^2$, or two copies of $(1,1,\\tfrac32,3)$ (twisted line "
            "ideals $I_\\ell(H)$) and $S^2$. Conjugation by $S$ gives the rank-zero coefficient $15T$ of $Tz^2(1-z^{-1})^6$, "
            "with $T=J_+(2,2,3,6)=-\\tfrac12\\PT(2,2)+\\tfrac14\\PT(1,1)^2$, obtained from the kernels of degree-two quotients of "
            "$\\cO_X^2$ by a subsidiary Hall calculation; the half-bracket of the two line ideals (pairing $-6$, rank "
            "polynomial $z\\PT(1,1)(1+z^{-1})^3$) gives $-9\\PT(1,1)^2$. "
            f"Jump $\\Delta J={eqv(E34, '15T-9' + chr(92) + 'PT(1,1)^2')}$.", E34),
           pos_wall(3, 4, 0, 3, F(1, 16))], extra="",
    total="-8*DT(3,1)" + E34)
for j, q, n, E, Tq in [(3, 7, 2, "21*PT(1,1)", "T_7=\\PT(1,1)"),
                       (4, 6, 3, "15*(PT(1,3)+DT(0,1)*PT(1,2))", "T_6=\\PT(1,3)+\\DT(0,1)\\PT(1,2)")]:
    pw = pos_wall(4, j, 0, 4, F(1, 16))
    C[(4, j)] = dict(path=path_pos(4), empty="Below $W_4$ there is no rank-zero (nor rank-one) object: the chamber is empty.",
        walls=[(LW("\\tfrac1{40}", 4) + f"factors $(2,2,4,{q})$ and $S^2$ (a rank-one factor is excluded by the "
                "evaluation-cone bounds). Conjugation by $S$ gives $\\binom{" + str(q) + "}2T_" + str(q) + "$ from $z^2(1-(-1)^"
                f"{{{q}}}z^{{-1}})^{{{q}}}$, where $T_{q}$ is the invariant of the rank-two sheaf; twisted by $-H$ it is "
                f"$(2,0,-1,-{n})$, the kernel of a degree-one quotient of $\\cO_X^2$, and the subsidiary flag calculation gives "
                f"$T_{q}=\\tfrac{{(-1)^{{{n - 1}}}}}2\\sum_{{p=1}}^{{{n}}}(p-1)\\PT(1,p)[z^{{{n}-p}}]D(z)^2$, i.e.\\ ${Tq}$. "
                f"Jump $\\Delta J={eqv(E)}$.", E), pw], extra="", total=pw[1] + "+" + E)
# (3,5)
B1_35 = "DT(7,-4)+F(2,11)*PT(13,-19)-3*DT(0,1)*(DT(2,2)+PT(3,1))-8*DT(0,2)*DT(2,1)"
B2_35 = "DT(2,3)-DT(0,2)*DT(2,1)-F(1,2)*PT(1,1)*DT(1,2)"
E35 = f"5*({B1_35})-15*({B2_35})-F(45,2)*PT(1,1)*DT(1,2)"
C[(3, 5)] = dict(path=path_pos(3), empty="Below $W_3$ the section bound and $\\mathrm{Hom}(E,S)=0$ give $r\\ge u-2c$, so "
    "rank zero is empty.",
    walls=[(LW("\\tfrac3{160}", 3) + "a single positive-$c$ factor $(r,2,3,5)$, $r=1,2$, with $S^r$; or $(1,1,\\tfrac32,3)$, "
            "$(1,1,\\tfrac32,2)$ and $S^2$. With $B_r=J_+(r,2,3,5)$ and the half-bracket of the two $c=1$ rays (rank "
            "polynomials $z\\PT(1,1)(1+z^{-1})^3$ and $z\\DT(1,2)(1-z^{-1})^2$), "
            f"$\\Delta J=5B_1-15B_2-\\tfrac{{45}}2\\PT(1,1)\\DT(1,2)={tf(ev(E35))}$.", E35),
           pos_wall(3, 5, 0, 3, F(1, 16))],
    extra=("\\emph{Subsidiary walls.} (i) $B_1$: on $b=0$ the rank-one core $(1,2,3,5)$ crosses one wall, $w=\\tfrac25$, with "
           "factors $(1,1,\\tfrac52,5-p)$ and $(0,1,\\tfrac12,p)$, $0\\le p\\le2$, of pairing $p+2$. Its large-volume "
           "invariant is that of a degree-seven ideal (twist by $-2H$), so "
           "$B_1=\\DT(7,-4)+2Y(\\tfrac12,0)-3\\DT(0,1)Y(\\tfrac12,1)+4\\DT(0,2)Y(\\tfrac12,2)$, with "
           "$Y(s,p)$ the D4-brane invariant~\\eqref{eq:Ydef}. (ii) The rigid-ray polynomials of the $c=1$ factor give "
           "$Y(\\tfrac12,1)=\\DT(2,2)+\\PT(3,1)$ and $Y(\\tfrac12,2)=-2\\DT(2,1)$. (iii) The primitive $Y(\\tfrac12,0)$ comes from "
           "the auxiliary rank $-1$ class $(-1,2,3,8)$ on $b=0$, of large-volume invariant $\\PT(13,-19)$: it has a single "
           "wall, $w=\\tfrac85$, with factors $(0,1,\\tfrac{11}2,3)$ and $\\cO_X(-H)[1]$ of pairing 11, and is empty below, so "
           "$Y(\\tfrac12,0)=\\tfrac1{11}\\PT(13,-19)$. (iv) $B_2$: the rank-two core reaches "
           "large volume; twisted by $-H$ it is the kernel of a degree-two quotient of $\\cO_X^2$, and the kernel Hall "
           "calculation gives $B_2$."),
    total="7*DT(3,2)+5*DT(7,-4)+F(10,11)*PT(13,-19)-15*DT(0,1)*(DT(2,2)+PT(3,1))-25*DT(0,2)*DT(2,1)-15*DT(2,3)"
          "-15*PT(1,1)*DT(1,2)")
# (4,5)
B1_45 = "DT(6,-2)-F(1,13)*PT(14,-22)+2*DT(0,1)*(PT(4,0)+DT(1,3))+6*DT(0,2)*DT(1,2)+12*DT(0,3)*PT(1,1)"
B2_45 = "-F(1,2)*SUM45"
E45 = f"5*({B1_45})-15*({B2_45})"
C[(4, 5)] = dict(path=path_pos(4), empty="Below $W_4$ a rank-zero object has $u\\le5$, with equality excluded by the dual "
    "section bound: the chamber is empty.",
    walls=[(LW("\\tfrac1{40}", 4) + "a single positive-$c$ factor $(r,2,4,5)$, $r=1,2$, with $S^r$ (a split $c=1+1$ is "
            "excluded by the lattice). The rigid $S$-ray multiplies the rank polynomial by $(1+z^{-1})^5$. With "
            f"$B_r=J_+(r,2,4,5)$, $\\Delta J=5B_1-15B_2={tf(ev(E45))}$.", E45),
           pos_wall(4, 5, 0, 4, F(1, 16))],
    extra=("\\emph{Subsidiary walls.} (i) $B_1$: on $b=0$ the rank-one core $(1,2,4,5)$ crosses one wall, $w=\\tfrac15$, with "
           "factors $(1,1,\\tfrac52,5-p)$ and $(0,1,\\tfrac32,p)$, $0\\le p\\le3$, of pairing $p+1$; twisted by $-2H$ it is an "
           "ideal of degree 6, so $B_1=\\DT(6,-2)-\\sum_{p=0}^3(-1)^p(p+1)\\DT(0,p)Y(\\tfrac32,p)$. (ii) The rigid-ray "
           "polynomials give $Y(\\tfrac32,1)=\\PT(4,0)+\\DT(1,3)$, $Y(\\tfrac32,2)=-2\\DT(1,2)$, $Y(\\tfrac32,3)=3\\PT(1,1)$. (iii) "
           "The primitive $Y(\\tfrac32,0)$ comes from the auxiliary rank $-1$ class $(-1,2,4,9)$ on $b=0$, of large-volume "
           "invariant $\\PT(14,-22)$, with a single wall $w=\\tfrac95$ (factors $(0,1,\\tfrac{13}2,4)$ and $\\cO_X(-H)[1]$, "
           "pairing 13): $Y(\\tfrac32,0)=\\tfrac1{13}\\PT(14,-22)$. (iv) $B_2$: the "
           "rank-two core reaches large volume; twisted by $-H$ it is the kernel of a degree-one quotient "
           "$\\cO_X^2\\to\\cO_\\ell(k)$, and the flag calculation gives $B_2$."),
    total="-6*DT(4,1)+5*DT(6,-2)-F(5,13)*PT(14,-22)+10*DT(0,1)*(PT(4,0)+DT(1,3))+30*DT(0,2)*DT(1,2)"
          "+60*DT(0,3)*PT(1,1)+F(15,2)*SUM45")
# d = 5
C[(5, 0)] = dict(path=path_pos(5), empty="Below $W_5$ every mixed representation is destabilized: the chamber is empty.",
    walls=[(LW("\\tfrac1{32}", 5) + "factors $\\cO_X(H)^2$ and $S^2$ (discriminant zero; the defects $5c_A-u_A$ sum to "
            "$j=0$). $\\mathrm{Ext}^1(S,\\cO_X(H))=\\mathbb C^5$ and the reverse group vanishes, so the wall category is the "
            "Kronecker quiver with 5 arrows, dimension vector $(2,2)$, of rational invariant "
            "$K_5(2,2)=\\big(-\\tfrac{a^3}2+a^2-\\tfrac a4\\big)_{a=5}$. "
            f"Jump $\\Delta J={eqv('K5(2,2)')}=-\\tfrac{{31}}8\\PT(5,-5)$.", "K5(2,2)")], extra="", total="K5(2,2)")
P8 = '-\\chi(\\PP^8)\\chi(\\mathrm{Gr}(2,4))\\chi(X)'
C[(5, 1)] = dict(path=path_pos(5), empty="Below $W_5$, $\\mathrm{Hom}(E,S)=0$ and the evaluation-cone bound give $u\\le8<9$: "
    "the chamber is empty.",
    walls=[(LW("\\tfrac1{32}", 5) + "factors $\\cO_X(H)$, $I_p(H)$ and $S^2$, $p\\in X$. The upper objects are cokernels of "
            "$\\cO_X^2\\to\\cO_X(H)\\oplus I_p(H)$; they form a $\\PP^8$-bundle over the relative $\\mathrm{Gr}(2,4)$ of planes "
            "through $p$, over $X$ (smooth of dimension 15, Behrend weight $-1$). Jump "
            f"$\\Delta J={eqv('9*PT(5,-4)', P8)}=54\\DT(0,1)$.", "9*PT(5,-4)")], extra="", total="9*PT(5,-4)")
Z = "(3*PT(1,1)**2-4*DT(0,1))"
for j in (2, 3, 4):
    q = 10 - j; k = 10 - q
    t1 = f"{-(-1) ** q * q}*DT(5,{5 - q})"
    t2 = f"-F({(q + 1) * q},8)*({(-1) ** k}*D2[{k}])"
    t3 = {8: "84*DT(0,2)+40*DT(0,1)**2", 7: "-63*DT(0,3)-56*DT(0,1)*DT(0,2)",
          6: f"48*DT(0,4)+39*DT(0,1)*DT(0,3)+18*DT(0,2)**2-3*{Z}"}[q]
    t4 = f"-3*{Z}" if q == 6 else None
    tot = {8: "-8*DT(5,-3)+66*DT(0,2)+31*DT(0,1)**2", 7: "7*DT(5,-2)-49*DT(0,3)-42*DT(0,1)*DT(0,2)",
           6: "-6*DT(5,-1)+F(75,2)*DT(0,4)+F(57,2)*DT(0,1)*DT(0,3)+F(51,4)*DT(0,2)**2+24*DT(0,1)-18*PT(1,1)**2"}[q]
    E = "+".join(x for x in (t1, t2, t3, t4) if x)
    assert ev(E) == ev(tot)
    parts = (f"(i) the rank-one core $(1,2,5,{q})$ with $S$, of invariant $B_1=J_+(1,2,5,{q})=\\DT(5,{5 - q})$ (twisted by "
             f"$-2H$ it is a degree-five ideal), contributing ${tex(t1)}={tf(ev(t1))}$; "
             f"(ii) the rank-two core $(2,2,5,{q})$ with $S^2$, of invariant $B_2=\\tfrac14[z^{{{k}}}]D(-z)^2$ (point "
             f"modifications of $\\cO_X(H)^2$), contributing $-\\binom{{{q + 1}}}2B_2={tf(ev(t2))}$; "
             f"(iii) pairs of $c=1$ factors $(a,1,\\tfrac52,u)$, through the half-brackets $H_0+(-1)^{{{q}}}{q}H_1="
             f"{tex(t3).replace(tex(Z), 'Z_*')}={tf(ev(t3))}$")
    if q == 6:
        parts += (f", and the lower ordered pair $(1,1,\\tfrac52,5)$, $(-1,1,\\tfrac52,1)$ of pairing 6, which gives $f_0=-3Z_*="
                  f"{tf(ev(t4))}$. Here $Z_*=J_\\infty(-2,1,\\tfrac52,1)=3\\PT(1,1)^2-4\\DT(0,1)$ is obtained by a subsidiary "
                  "argument: the punctual sector cancels between $u=1$ and $u=4$ by duality, and the degree-one sector, a "
                  "rank-two bundle $R$ with $R[1]$ counted by $\\PT(1,1)$, extended by $\\cO_\\ell(-3)$, gives $3\\PT(1,1)^2$; "
                  "so $Z_*=A_{-2}(4)+3\\PT(1,1)^2$, where $A_a(u)=J_+(a,1,\\tfrac52,u)$. The rigid-ray polynomial at $u=4$ gives "
                  "$A_{-2}(4)=6A_0(4)+20A_1(4)$, with $A_0(4)=-4\\DT(0,1)$ (hyperplanes through a point) and $A_1(4)=\\DT(0,1)$ "
                  "(the twisted point ideals $I_p(H)$)")
    C[(5, j)] = dict(path=path_pos(5), empty="Below $W_5$ the evaluation-cone tests leave no rank-zero object: the chamber is empty.",
        walls=[(LW("\\tfrac1{32}", 5) + "the only wall, since no curve degrees have difference 5 and sum $<5$. The factors "
                "are copies of $S$ and either one $c=2$ factor or two $c=1$ factors. The jump "
                f"$\\Delta J=H_0+f_0-(-1)^qq(B_1-H_1)-\\binom{{q+1}}2B_2$, $q={q}$, has three parts: {parts}. "
                f"Jump $\\Delta J={tf(ev(E))}$.", E)], extra="", total=tot)

# ---------------------------------------------------------------- checks
ap = json.load(open(os.path.join(HERE, "results", "allpolar.json")))
Jclosed = {(v["d"], v["j"]): F(v["J"]) for v in ap.values()}
assert len(C) + len(NOWALL) == 36 and all(Jclosed[k] == 0 for k in NOWALL)
ok = True
for key, c in C.items():
    s = sum(ev(e) for _, e in c["walls"])
    if not (s == ev(c["total"]) == Jclosed[key]): ok = False; print("MISMATCH", key, s, ev(c["total"]), Jclosed[key])
print("all 36: jumps add up to the formal totals and to the closed formulas:", ok)


# ---------------------------------------------------------------- subsidiary contributions (separate equations) and
# unexpanded totals: SUBS[key] = [(lhs, rhs LaTeX, python value expr)], JUN[key] = (LaTeX of J with subsidiary symbols,
# python expr of the same with the symbols substituted)
def Dsq(k, sign=1):   # [z^k] D(sign*z)^2 as a python expression
    return f"({sign ** k}*D2[{k}])"
SUBS, JUN = {}, {}
SUBS[(3, 4)] = [("T", "-\\tfrac12\\PT(2,2)+\\tfrac14\\PT(1,1)^2", "-F(1,2)*PT(2,2)+F(1,4)*PT(1,1)**2")]
JUN[(3, 4)] = ("-8\\DT(3,1)+15T-9\\PT(1,1)^2", "-8*DT(3,1)+15*(-F(1,2)*PT(2,2)+F(1,4)*PT(1,1)**2)-9*PT(1,1)**2")
SUBS[(4, 3)] = [("T_7", "-\\tfrac12\\PT(1,2)", "-F(1,2)*PT(1,2)")]
JUN[(4, 3)] = ("-8\\DT(4,-1)+21T_7", "-8*DT(4,-1)+21*(-F(1,2)*PT(1,2))")
SUBS[(4, 4)] = [("T_6", "\\tfrac12\\big(2\\DT(0,1)\\PT(1,2)+2\\PT(1,3)\\big)", "DT(0,1)*PT(1,2)+PT(1,3)")]
JUN[(4, 4)] = ("7\\DT(4,0)+15T_6", "7*DT(4,0)+15*(DT(0,1)*PT(1,2)+PT(1,3))")
Y35 = {0: "F(1,11)*PT(13,-19)", 1: "DT(2,2)+PT(3,1)", 2: "-2*DT(2,1)"}
B1_35u = f"DT(7,-4)+2*({Y35[0]})-3*DT(0,1)*({Y35[1]})+4*DT(0,2)*({Y35[2]})"
SUBS[(3, 5)] = [("Y(\\tfrac12,0)", "\\tfrac1{11}\\PT(13,-19)", Y35[0]),
                ("Y(\\tfrac12,1)", "\\DT(2,2)+\\PT(3,1)", Y35[1]),
                ("Y(\\tfrac12,2)", "-2\\DT(2,1)", Y35[2]),
                ("B_1", "\\DT(7,-4)+2Y(\\tfrac12,0)-3\\DT(0,1)Y(\\tfrac12,1)+4\\DT(0,2)Y(\\tfrac12,2)", B1_35u),
                ("B_2", "\\DT(2,3)-\\DT(0,2)\\DT(2,1)-\\tfrac12\\PT(1,1)\\DT(1,2)", B2_35)]
JUN[(3, 5)] = ("7\\DT(3,2)+5B_1-15B_2-\\tfrac{45}2\\PT(1,1)\\DT(1,2)",
               f"7*DT(3,2)+5*({B1_35u})-15*({B2_35})-F(45,2)*PT(1,1)*DT(1,2)")
Y45 = {0: "F(1,13)*PT(14,-22)", 1: "PT(4,0)+DT(1,3)", 2: "-2*DT(1,2)", 3: "3*PT(1,1)"}
B1_45u = f"DT(6,-2)-({Y45[0]})+2*DT(0,1)*({Y45[1]})-3*DT(0,2)*({Y45[2]})+4*DT(0,3)*({Y45[3]})"
SUBS[(4, 5)] = [("Y(\\tfrac32,0)", "\\tfrac1{13}\\PT(14,-22)", Y45[0]),
                ("Y(\\tfrac32,1)", "\\PT(4,0)+\\DT(1,3)", Y45[1]),
                ("Y(\\tfrac32,2)", "-2\\DT(1,2)", Y45[2]),
                ("Y(\\tfrac32,3)", "3\\PT(1,1)", Y45[3]),
                ("B_1", "\\DT(6,-2)-Y(\\tfrac32,0)+2\\DT(0,1)Y(\\tfrac32,1)-3\\DT(0,2)Y(\\tfrac32,2)+4\\DT(0,3)Y(\\tfrac32,3)", B1_45u),
                ("B_2", "-\\tfrac12\\big(\\PT(1,2)[z^2]D(z)^2+2\\PT(1,3)[z]D(z)^2+3\\PT(1,4)\\big)", B2_45)]
JUN[(4, 5)] = ("-6\\DT(4,1)+5B_1-15B_2", f"-6*DT(4,1)+5*({B1_45u})-15*({B2_45})")
H3 = {8: ("84\\DT(0,2)+40\\DT(0,1)^2", "84*DT(0,2)+40*DT(0,1)**2"),
      7: ("-63\\DT(0,3)-56\\DT(0,1)\\DT(0,2)", "-63*DT(0,3)-56*DT(0,1)*DT(0,2)"),
      6: ("48\\DT(0,4)+39\\DT(0,1)\\DT(0,3)+18\\DT(0,2)^2-3Z_*", "48*DT(0,4)+39*DT(0,1)*DT(0,3)+18*DT(0,2)**2-3*Zs")}
B2TEX = {8: "\\tfrac14\\big(2\\DT(0,2)+\\DT(0,1)^2\\big)", 7: "-\\tfrac14\\big(2\\DT(0,3)+2\\DT(0,1)\\DT(0,2)\\big)",
         6: "\\tfrac14\\big(2\\DT(0,4)+2\\DT(0,1)\\DT(0,3)+\\DT(0,2)^2\\big)"}
ENV["Zs"] = 3 * PT(1, 1) ** 2 - 4 * DT(0, 1)
for j in (2, 3, 4):
    q = 10 - j; k = 10 - q; b1 = f"DT(5,{5 - q})"; b2 = f"F(1,4)*{Dsq(k, -1)}"
    SUBS[(5, j)] = [("B_1", f"\\DT(5,{5 - q})", b1), ("B_2", "\\tfrac14[z^{%d}]D(-z)^2=" % k + B2TEX[q], b2)]
    if q == 6:
        SUBS[(5, j)].append(("A_{-2}(4)", "6A_0(4)+20A_1(4)=-24\\DT(0,1)+20\\DT(0,1)", "-4*DT(0,1)"))
        SUBS[(5, j)].append(("Z_*", "A_{-2}(4)+3\\PT(1,1)^2", "3*PT(1,1)**2-4*DT(0,1)"))
    c1 = -(-1) ** q * q; c2 = (q + 1) * q // 2
    jl = f"{c1}B_1-{c2}B_2+{H3[q][0]}" + ("-3Z_*" if q == 6 else "")
    je = f"{c1}*{b1}-{c2}*{b2}+{H3[q][1]}" + ("-3*Zs" if q == 6 else "")
    JUN[(5, j)] = (jl.replace("+-", "-").replace("-3Z_*-3Z_*", "-6Z_*"), je)
for key, (jl, je) in JUN.items():
    assert ev(je) == Jclosed[key], key
    for _, _, e in SUBS[key]: ev(e)
print("unexpanded totals with subsidiary contributions agree:", len(JUN))

# ---------------------------------------------------------------- LaTeX
def qhat(d, j): return F(35, 6) - j - F(d * d, 20)
out = []
LASTW = {(0, 4): ("0^*", "$(-3,2,0,6)$, $\\cO_X^3$", GR36),
         (0, 5): ("0^*", "$(r,2,0,u)$, $r=-2,-3$, with $\\cO_X^{2,3}$ or $\\cO_X^2\\oplus I_p$", P4),
         (1, 5): ("\\tfrac1{160}", "$(2,2,1,5)$, $S^2$", "10\\PT(4,-1)"),
         (2, 5): ("\\tfrac1{80}", "$(2,2,2,5)$, $S^2$", "10\\PT(3,1)"),
         (3, 4): ("\\tfrac3{160}", "$(2,2,3,6)$, $S^2$; or $(1,1,\\tfrac32,3)^2$, $S^2$",
                  "15T-9\\PT(1,1)^2"),
         (3, 5): ("\\tfrac3{160}", "$(r,2,3,5)$, $S^r$; or $(1,1,\\tfrac32,3)$, $(1,1,\\tfrac32,2)$, $S^2$",
                  "5B_1-15B_2-\\tfrac{45}2\\PT(1,1)\\DT(1,2)"),
         (4, 3): ("\\tfrac1{40}", "$(2,2,4,7)$, $S^2$", "21T_7=21\\PT(1,1)"),
         (4, 4): ("\\tfrac1{40}", "$(2,2,4,6)$, $S^2$", "15T_6=15(\\PT(1,3)+\\DT(0,1)\\PT(1,2))"),
         (4, 5): ("\\tfrac1{40}", "$(r,2,4,5)$, $S^r$", "5B_1-15B_2"),
         (5, 0): ("\\tfrac1{32}", "$\\cO_X(H)^2$, $S^2$", "K_5(2,2)"),
         (5, 1): ("\\tfrac1{32}", "$\\cO_X(H)$, $I_p(H)$, $S^2$", P8 + "=9\\PT(5,-4)")}
for j in (2, 3, 4):
    LASTW[(5, j)] = ("\\tfrac1{32}", f"$(r,2,5,{10 - j})$, $S^r$; or $(a,1,\\tfrac52,u)$, $(a',1,\\tfrac52,u')$, $S^{{a+a'}}$",
                     tex(C[(5, j)]["total"]))
out.append("\\begin{small}\\begin{longtable}{lll>{\\raggedright\\arraybackslash}p{6.3cm}r}")
out.append("\\caption{The last walls ($h=0$) of the polar classes: the factors of the objects on the wall, and the "
           "jump. $^*$On $b=-\\tfrac1{16}$, in the extended first tilt; otherwise on $b=\\tfrac1{16}$. The quantities $T$, "
           "$T_q$, $B_r$, obtained by subsidiary calculations, are given in the subsections.}\\label{tab:lastwalls}\\\\")
out.append("\\toprule $(d,j)$ & $w$ & factors & $\\Delta J$ & value\\\\\\midrule\\endfirsthead")
out.append("\\toprule $(d,j)$ & $w$ & factors & $\\Delta J$ & value\\\\\\midrule\\endhead")
for key in sorted(LASTW):
    w, fac, form = LASTW[key]; e = C[key]["walls"][0][1]
    out.append(f"$({key[0]},{key[1]})$ & ${w}$ & \\parbox[t]{{4.3cm}}{{\\raggedright {fac}}} & ${form}$ & ${tf(ev(e))}$\\\\[3pt]")
out.append("\\bottomrule\\end{longtable}\\end{small}")
out.append("")
out.append("\\subsection{The eleven classes without walls}\\label{app:nowall}")
out.append("For $(d,j)=" + ", ".join(f"({d},{j})" for d, j in NOWALL) + "$ the path crosses no wall, and the class is empty "
           "at large volume: $J_{d,j}=0$. For $1\\le d\\le4$ the first two-centre wall appears only at $j\\ge2,3,3,2$, and "
           "on the last wall $W_d$ the positive-$c$ factors obey $u\\le5,5,6,7$ for $d=1,2,3,4$ (second-character and "
           "evaluation-cone bounds), which is below $\\chi(v_{d,j})=10-j$, so there is no semistable object on $W_d$. For "
           "$v_{5,-1}$ there is no two-centre wall, and on $W_5$ the factors obey $u_A\\le5c_A$, so $u\\le10<11$. The "
           "theorem of Section~\\ref{sec:thm} confirms the vanishing of $(1,0)$, $(1,1)$, $(2,0)$, $(2,1)$, $(2,2)$, $(3,0)$ "
           "and $(5,-1)$.")
out.append("")

def split_terms(T):
    """split a LaTeX sum at top-level + and - signs"""
    terms, depth, cur = [], 0, ""
    for i, ch in enumerate(T):
        if ch in "({[": depth += 1
        if ch in ")}]": depth -= 1
        if ch in "+-" and depth == 0 and cur and cur[-1] not in "^_": terms.append(cur); cur = ch
        else: cur += ch
    terms.append(cur); return terms

for d in range(6):
    for j in sorted(jj for (dd, jj) in C if dd == d):
        c = C[(d, j)]
        out.append(f"\\subsection{{\\texorpdfstring{{$v_{{{d},{j}}}$ \\ ($\\mu={d}$, $\\hq={tf(qhat(d, j))}$)}}{{v({d},{j})}}}}"
                   f"\\label{{app:v{d}{j}}}")
        out.append(c["path"] + " " + c["empty"] + " Walls, from the innermost:")
        out.append("\\begin{enumerate}")
        for t, _ in c["walls"]: out.append("\\item " + t)
        out.append("\\end{enumerate}")
        if c["extra"]: out.append(c["extra"])
        T = tex(c["total"]); V = tf(ev(c["total"]))
        if (d, j) in JUN:
            out.append("Subsidiary contributions:")
            out.append("\\begin{align}")
            rows = []
            for n_, (lhs, rhs, e) in enumerate(SUBS[(d, j)]):
                if len(rhs) > 75:
                    rows.append(f"{lhs}&={rhs}\\nonumber\\\\\n&={tf(ev(e))}\\label{{eq:sub{d}{j}{n_}}}")
                else:
                    rows.append(f"{lhs}&={rhs}={tf(ev(e))}\\label{{eq:sub{d}{j}{n_}}}")
            out.append("\\\\\n".join(rows))
            out.append("\\end{align}")
            jl, je = JUN[(d, j)]
            out.append(f"Total, with the subsidiary contributions unexpanded:\n\\[\nJ_{{{d},{j}}}={jl}={tf(ev(je))}.\n\\]")
            out.append(""); continue
        if T == V:
            out.append(f"Total: $J_{{{d},{j}}}={V}$.")
        elif len(T) > 95:
            lines, cur = [], ""
            for t in split_terms(T):
                if len(cur) + len(t) > 85 and cur: lines.append(cur); cur = t
                else: cur += t
            lines.append(cur)
            body = "\\\\\n&\\quad".join(lines)
            out.append(f"Total:\n\\begin{{align*}}\nJ_{{{d},{j}}}&={body}\\\\\n&={V}.\n\\end{{align*}}")
        else:
            out.append(f"Total: $J_{{{d},{j}}}={T}={V}$.")
        out.append("")
open(os.path.join(HERE, "results", "appendix_walls.tex"), "w").write("\n".join(out))
print("wrote results/appendix_walls.tex")
