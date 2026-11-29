"""
Model data for one-parameter Calabi-Yau families with two MUM points (x=0 and x=infinity).

A model is specified by
  PF_C      : coefficients c_k(x) (k=0..4) of the Picard-Fuchs operator sum_k c_k(x) theta^k
  factors   : list of (name, coefficient list) irreducible polynomials dividing c_4(x)
              (apart from powers of x);  c_4 = c4_const * prod f_i^{c4_exps[i]}
  Ynum, Yexps : Y := x^3 C_xxx = Ynum(x) / prod f_i^{Yexps[i]}
  chi, h11  : Euler number and h^{1,1}
  sides     : topological data of the two large-volume geometries:
              'X' at x=0, 'Xp' at x=infinity:  H3, c2H
  c_inf     : constant in the mirror map at infinity, q~ = c_inf z exp(w1reg/w0)
  winf_norm : normalization of the regular period at infinity, w0~ = winf_norm (z + ...)
  conifolds : list of (factor index, minimal polynomial coefficients of the point(s), monic)
              each entry defines a number field Q[alpha]/(p(alpha)); the points are the roots.
  apparent  : list of rational points with exponents (0,1,3,4) (regularity imposed)
  f1_exps   : dict factor name -> exponent e_i in F^{(1)} = 1/2 log[ w0^{-(3+h11-chi/12)} (dx/dt)
              x^{-1-c2H/12} prod f_i^{e_i} ]
  pole_factors : names of factors at which f_g has poles of order 2g-2
"""
from flint import fmpq


class ModelData:
    def __init__(self, **kw):
        self.__dict__.update(kw)


# ---------------------------------------------------------------- Grassmannian / Pfaffian (HK)
HK = ModelData(
    name="GrPf",
    PF_C=[
        [0, -45, -2166, 12, -26, 1],
        [0, -306, -9546, 1350, -174, 4],
        [0, -816, -15194, 4706, -478, 6],
        [0, -1020, -10064, 5256, -608, 4],
        [9, -519, -2258, 1686, -295, 1],
    ],
    factors=[("xm3", [-3, 1]), ("dis", [1, -57, -289, 1])],
    c4_const=1, c4_exps=[2, 1],
    Ynum=[42, -14], Yexps=[0, 1],
    chi=-98, h11=1,
    sides={"X": dict(H3=42, c2H=84, label="Grassmannian X=Gr(2,7)_{1^7}"),
           "Xp": dict(H3=14, c2H=56, label="Pfaffian X'")},
    c_inf=fmpq(1), winf_norm=fmpq(1),
    conifolds=[(1, [1, -57, -289, 1])],          # roots of dis, cubic field
    apparent=[fmpq(3)],
    f1_exps={"xm3": fmpq(0), "dis": fmpq(-1, 6)},
    pole_factors=["xm3", "dis"],
)

# ---------------------------------------------------------------- Reye congruence / double symmetroid (HT)
# Picard-Fuchs operator (2.9) of Hosono-Takagi arXiv:1101.2746 (with the x^2 theta^3 coefficient 68044,
# the printed 680044 being a typo; verified against w0 = sum_N (sum_n binom(N,n)^5) x^N).
HT = ModelData(
    name="Reye",
    PF_C=[
        [0, -7 * 14, -15736, 8 * 476, -16 * 184, 512],
        [0, -7 * 91, -66094, 8 * 3759, -16 * 806, 4 * 512],
        [0, -7 * 234, -102261, 8 * 9071, -16 * 1439, 6 * 512],
        [0, -7 * 286, -68044, 8 * 8589, -16 * 1266, 4 * 512],
        [49, -7 * 155, -16105, 8 * 2625, -16 * 465, 512],
    ],
    # c4 = (4x-7)^2 (1-32x) (1+11x-x^2)
    factors=[("ap", [-7, 4]), ("c32", [1, -32]), ("dq", [1, 11, -1])],
    c4_const=1, c4_exps=[2, 1, 1],
    Ynum=[35, -20], Yexps=[0, 1, 1],              # Y = x^3 C_xxx = (35-20x)/((1-32x)(1+11x-x^2))
    chi=-50, h11=1,
    sides={"X": dict(H3=35, c2H=50, label="Reye congruence X"),
           "Xp": dict(H3=10, c2H=40, label="double quintic symmetroid Y")},
    c_inf=fmpq(1, 32),                              # fixed by integrality of n_0^Y(d)
    winf_norm=fmpq(1, 4),                           # w0~ = (1/4)(z + ...), HT's N_z = 1/4
    conifolds=[(1, [fmpq(-1, 32), 1]), (2, [-1, -11, 1])],   # x = 1/32 (over Q), roots of x^2-11x-1 (Q(sqrt5))
    apparent=[fmpq(7, 4)],
    f1_exps={"ap": fmpq(0), "c32": fmpq(-1, 3), "dq": fmpq(-1, 6)},   # fitted to the genus-1 data of HT (14 equations, 3 unknowns)
    pole_factors=["ap", "c32", "dq"],
    gap_mult={0: 2},                                # Z2-quotient conifold at x=1/32: leading gap coefficient is
                                                    # 2 |B_2g|/(2g(2g-2)) t^{2-2g} (found by measuring it at g=3..6)
)

# ---------------- hypergeometric model X_{3,2,2} in P^6 (Huang-Klemm-Quackenbush, Table 9)
# theta^4 - 108 x (3 theta+1)(3 theta+2)(2 theta+1)^2 ;  w0 = sum (3n)!((2n)!)^2/(n!)^7 x^n
# conifold at x = 1/3888, orbifold at infinity with exponents (1/3, 1/2, 1/2, 2/3)
def _hyp322():
    # expand 108 x (3t+1)(3t+2)(2t+1)^2 = x * sum_k c_k t^k
    import sympy as sp
    t = sp.symbols('t')
    poly = sp.Poly(sp.expand(108 * (3 * t + 1) * (3 * t + 2) * (2 * t + 1) ** 2), t)
    cs = [int(poly.coeff_monomial(t ** k)) for k in range(5)]
    PF = [[0, -cs[k]] for k in range(5)]
    PF[4] = [1, -cs[4]]
    return PF

X322 = ModelData(
    name="X322",
    PF_C=_hyp322(),
    factors=[("dis", [1, -3888])],
    c4_const=1, c4_exps=[1],
    Ynum=[12], Yexps=[1],                           # Y = x^3 C_xxx = 12/(1-3888x)
    chi=-144, h11=1,
    sides={"X": dict(H3=12, c2H=60, label="X_{3,2,2} in P^6")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(9),   # q = 9 x exp(w1reg/w0): 9 = 3^3 2^2 2^2 / 3888
    conifolds=[(0, [fmpq(-1, 3888), 1])],
    apparent=[],
    f1_exps={"dis": fmpq(-1, 6)},
    pole_factors=["dis"],
    orbifold=dict(a1=fmpq(1, 3), a2=fmpq(1, 2),
                  mult=lambda g: 2 * (7 * 4 ** (g - 1) - 1),    # HKQ eq. (4.100): leading coefficient
                                                                # 2(7 4^(g-1)-1) |B_2g|/(2g(2g-2)) kappa^(g-1)/s^(2g-2)
                  # conjectures (this report): coefficients of s^(8-2g) (g >= 5) and s^(14-2g) (g >= 8) in w0^(2g-2) F^(g),
                  # in units of kappa^(g-1):  e_1 = (-1)^(g-1) (g-3)/768,
                  # e_2 = (-1)^g P_3(g) + (-9)^g Q_1(g),  P_3 cubic, Q_1 = -(20g-63)/(2^24 3^10)  (fitted on g = 8..19)
                  subs={1: (5, lambda g: fmpq((-1) ** (g - 1) * (g - 3), 768)),
                        2: (8, lambda g: fmpq((-1) ** g) * fmpq(8164800 * g ** 3 - 122472000 * g ** 2 - 48151328980 * g
                                                                  + 281400425253, 57789539942400)
                                         - fmpq((-9) ** g) * fmpq(20 * g - 63, 990677827584))}),
    poly_deg=lambda g: g - 1,                        # polynomial part of f_g: degree g-1 (class 3 of HKQ)
)

def _hyper(ds, ws, a, name, chi, c2H, H3, extra):
    """theta^4 - C x prod (theta + a_i),  C = A_1 / prod a_i,  A_n = prod (d_i n)! / prod (w_i n)!"""
    import sympy as sp
    from math import factorial
    t = sp.symbols('t')
    A1 = 1
    for dd in ds: A1 *= factorial(dd)
    for ww in ws: A1 //= factorial(ww)
    pa = 1
    for ai in a: pa *= sp.Rational(ai[0], ai[1])
    C = sp.Rational(A1) / pa
    poly = sp.Poly(sp.expand(C * sp.prod([(t + sp.Rational(ai[0], ai[1])) for ai in a])), t)
    cs = [sp.Rational(poly.coeff_monomial(t ** k)) for k in range(5)]
    assert all(c.q == 1 for c in cs), cs
    cs = [int(c) for c in cs]
    PF = [[0, -cs[k]] for k in range(5)]
    PF[4] = [1, -cs[4]]
    Cint = int(C)
    return ModelData(name=name, PF_C=PF, factors=[("dis", [1, -Cint])], c4_const=1, c4_exps=[1],
                     Ynum=[H3], Yexps=[1], chi=chi, h11=1,
                     sides={"X": dict(H3=H3, c2H=c2H, label=name)},
                     c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
                     conifolds=[(0, [fmpq(-1, Cint), 1])], apparent=[],
                     f1_exps={"dis": fmpq(-1, 6)}, pole_factors=["dis"],
                     poly_deg=lambda g: g - 1, **extra)

# K-points: exponents (a1,a1,a3,a3): regularity of F_g at the K-point imposes ceil((1-2a1)(g-1)) conditions
X33 = _hyper((3, 3), (1,) * 6, [(1, 3), (1, 3), (2, 3), (2, 3)], "X33", -144, 54, 9,
             dict(kpoint=dict(a1=fmpq(1, 3), n=0)))      # conjectural leading coefficient with n=0
X44 = _hyper((4, 4), (1, 1, 1, 1, 2, 2), [(1, 4), (1, 4), (3, 4), (3, 4)], "X44", -144, 40, 4,
             dict(kpoint=dict(a1=fmpq(1, 4), n=2)))      # conjectural leading coefficient with n=2
X66 = _hyper((6, 6), (1, 1, 2, 2, 3, 3), [(1, 6), (1, 6), (5, 6), (5, 6)], "X66", -120, 22, 1,
             dict(kpoint=dict(a1=fmpq(1, 6), n=2, bfac=fmpq(1, 2), efac=fmpq(1, 4))))   # c_g with Euler numbers

# ---------------- AESZ #289 (cycluster 4.4.61), "sporadic" operator; H^3=2, c2.H=20, chi=-16 (h11=1, h21=9)
# theta^4 - 2^4 x (400 t^4+2720 t^3+1752 t^2+392 t+33) - 2^15 x^2 (4272 t^4+6288 t^3-3184 t^2-1484 t-177)
#         - 2^24 5 x^3 (4688 t^4-1536 t^3-1384 t^2-336 t-27) + 2^36 5^2 x^4 (4t+1)(2t+1)^2(4t+3)
# discriminant (1-256x)(1-16384x)(1+5120x)^2: conifolds at 1/256 and 1/16384, apparent singularity at -1/5120,
# point at infinity with exponents (1/4,1/2,1/2,3/4) (Z4-quotient of a conifold, same type as X_{3,2,2}'s)
def _aesz289():
    import sympy as sp
    t = sp.symbols('t')
    polys = [sp.Integer(0) * t + 1 * t ** 4,
             -2 ** 4 * (400 * t ** 4 + 2720 * t ** 3 + 1752 * t ** 2 + 392 * t + 33),
             -2 ** 15 * (4272 * t ** 4 + 6288 * t ** 3 - 3184 * t ** 2 - 1484 * t - 177),
             -2 ** 24 * 5 * (4688 * t ** 4 - 1536 * t ** 3 - 1384 * t ** 2 - 336 * t - 27),
             2 ** 36 * 25 * (4 * t + 1) * (2 * t + 1) ** 2 * (4 * t + 3)]
    PF = [[0] * 5 for _ in range(5)]
    for i, p in enumerate(polys):
        P = sp.Poly(sp.expand(p), t)
        for k in range(5):
            PF[k][i] = int(P.coeff_monomial(t ** k))
    return PF

A289 = ModelData(
    name="A289",
    PF_C=_aesz289(),
    factors=[("c256", [1, -256]), ("c16384", [1, -16384]), ("ap", [1, 5120])],
    c4_const=1, c4_exps=[1, 1, 2],
    Ynum=[2, 10240], Yexps=[1, 1, 0],               # Y = x^3 C_xxx = 2(1+5120x)/((1-256x)(1-16384x))
    chi=-16, h11=1,
    sides={"X": dict(H3=2, c2H=20, label="AESZ 289")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(0, [fmpq(-1, 256), 1]), (1, [fmpq(-1, 16384), 1])],
    apparent=[fmpq(-1, 5120)],
    f1_exps={"c256": fmpq(-1, 3), "c16384": fmpq(-1, 6), "ap": fmpq(0)},   # 2 hypermultiplets at 1/256, 1 at 1/16384 (monodromy + genus-1 integrality)
    pole_factors=["c256", "c16384", "ap"],
    # two states of charge gamma_v (kappa=64) and two of charge 2 gamma_v (kappa=16): L_g = 2 c_g (64^(g-1) + 16^(g-1))
    # (fixed by the genus-2 coefficient 160 and the monodromy transvection parameter 10 of T^4 at infinity)
    orbifold=dict(a1=fmpq(1, 4), a2=fmpq(1, 2), mult=lambda g: 2 * (4 ** (g - 1) + 1)),
    poly_deg=lambda g: g - 1,
    gap_mult={0: 2},                                 # two hypermultiplets at x=1/256 (monodromy content 2)
    # normalizations from continuation.py: kappa(1/256) = -3/65536 (x2 for the two hypers), kappa(1/16384) = 3/2^31,
    # kappa at infinity (primitive vanishing period (2,-1,-1,0)) = 64; H^3=2, c2H=20, chi=-16 verified (c2H/H^3=10,
    # chi/H^3=-8 from the D6 vanishing period; H^3=2 from monodromy integrality and genus-1/2 GV integrality)
    known_kappa={0: fmpq(-3, 32768), 1: fmpq(3, 2 ** 31), "orb": fmpq(16)},
)

# X_{4,2} in P^5 (HKQ class 2): same exponents (1/4,1/2,1/2,3/4) at infinity as AESZ 289, single massless state
X42 = _hyper((4, 2), (1,) * 6, [(1, 4), (1, 2), (1, 2), (3, 4)], "X42", -176, 56, 8,
             dict(orbifold=dict(a1=fmpq(1, 4), a2=fmpq(1, 2), mult=lambda g: 1)))

# ---------------- AESZ #63 (cycluster 4.2.8), Hadamard product "D*b": theta^4 - 12 z (6t+1)(6t+5)(11t^2+11t+3) - 144 z^2 (6t+1)(6t+5)(6t+7)(6t+11)
# conifold pair: roots of 186624 z^2 + 4752 z - 1 (Q(sqrt5)); exponents (1/6,5/6,7/6,11/6) at infinity; database: H^3=5, c2H=62, chi=-310
def _aesz63():
    import sympy as sp
    t = sp.symbols('t')
    polys = [t ** 4, -12 * (6 * t + 1) * (6 * t + 5) * (11 * t ** 2 + 11 * t + 3),
             -144 * (6 * t + 1) * (6 * t + 5) * (6 * t + 7) * (6 * t + 11)]
    PF = [[0] * 3 for _ in range(5)]
    for i, p in enumerate(polys):
        P = sp.Poly(sp.expand(p), t)
        for k in range(5):
            PF[k][i] = int(P.coeff_monomial(t ** k))
    return PF

A63 = ModelData(
    name="A63",
    PF_C=_aesz63(),
    factors=[("dq", [1, -4752, -186624])],
    c4_const=1, c4_exps=[1],
    Ynum=[5], Yexps=[1],                              # Y = x^3 C_xxx = 5/(1 - 4752 x - 186624 x^2)
    chi=-310, h11=1,
    sides={"X": dict(H3=5, c2H=62, label="AESZ 63")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(0, [fmpq(-1, 186624), fmpq(11, 432), 1])],   # monic: z^2 + 11/432 z - 1/186624
    apparent=[],
    f1_exps={"dq": fmpq(-1, 6)},                      # one hypermultiplet at each conjugate conifold point (monodromy content 1)
    pole_factors=["dq"],
    poly_deg=lambda g: 2 * g - 2,                    # Y ~ z^2 at infinity: the P-part of F^(g) behaves as z^{-2(g-1)}
    # point at infinity: exponents (1/6,5/6,7/6,11/6), no logarithms, finite-order monodromy, but F^(g) is SINGULAR there
    # (w0hat^2 F^(2) = -163 z^-2 - 857/144 z^-1 + ... for the integral genus-2 solution; regularity conditions are
    # inconsistent with the conifold gap): no boundary condition at infinity -> needed vanishing 2g-2 per genus.
    # To experiment with the (failing) Gepner-type regularity set orbifold=dict(a1=fmpq(1,6), a2=fmpq(5,6), regular=True).
    orbifold=None,
    # from continuation.py (D6 vanishing period at the nearest root, (5,-1,-1,-2) at the other; H^3=5, c2H=62, chi=-310 verified):
    # kappa = 41/311040 - (341/540) alpha, alpha a root of z^2 + 11/432 z - 1/186624 (components in the power basis)
    kappa_nf={0: [fmpq(41, 311040), fmpq(-341, 540)]},
)

# AESZ #63 with a bound at infinity in the frame (z^{1/6}, z^{5/6}), s = z^{2/3} shat:
# A63C4: HKQ class-4 bound w0^{2g-2} F^(g) = O(s^{2-2g}), ceil((g-1)/3) conditions (at genus 2: n_2(2) - 163 = 0);
# A63K:  K-point-type bound O(s^{1-g}) (pole order <= g-1 of w0hat^{2g-2} F^(g) in z), g-1 conditions
A63C4 = ModelData(**{**A63.__dict__, "name": "A63C4",
                     "orbifold": dict(a1=fmpq(1, 6), a2=fmpq(5, 6), regular=True, spow=2)})
A63K = ModelData(**{**A63.__dict__, "name": "A63K",
                    "orbifold": dict(a1=fmpq(1, 6), a2=fmpq(5, 6), regular=True, spow=1)})

# ---------------- AESZ #51 (cycluster 4.2.7), Hadamard product "C*b", mirror of the double cover of the del Pezzo threefold B_5:
# theta^4 - 4 z (4t+1)(4t+3)(11t^2+11t+3) - 16 z^2 (4t+1)(4t+3)(4t+5)(4t+7); conifold pair: roots of 4096 z^2 + 704 z - 1 (Q(sqrt5));
# exponents (1/4,3/4,5/4,7/4) at infinity (resonant, no logarithms); database: H^3=10, c2H=64, c3=-200
def _aesz51():
    import sympy as sp
    t = sp.symbols('t')
    polys = [t ** 4, -4 * (4 * t + 1) * (4 * t + 3) * (11 * t ** 2 + 11 * t + 3),
             -16 * (4 * t + 1) * (4 * t + 3) * (4 * t + 5) * (4 * t + 7)]
    PF = [[0] * 3 for _ in range(5)]
    for i, p in enumerate(polys):
        P = sp.Poly(sp.expand(p), t)
        for k in range(5):
            PF[k][i] = int(P.coeff_monomial(t ** k))
    return PF

A51 = ModelData(
    name="A51",
    PF_C=_aesz51(),
    factors=[("dq", [1, -704, -4096])],
    c4_const=1, c4_exps=[1],
    Ynum=[10], Yexps=[1],                             # Y = x^3 C_xxx = 10/(1 - 704 x - 4096 x^2)
    chi=-200, h11=1,
    sides={"X": dict(H3=10, c2H=64, label="AESZ 51 (double cover of B_5)")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(0, [fmpq(-1, 4096), fmpq(11, 64), 1])],     # monic: z^2 + 11/64 z - 1/4096
    apparent=[],
    f1_exps={"dq": fmpq(-1, 6)},
    pole_factors=["dq"],
    poly_deg=lambda g: 2 * g - 2,                    # Y ~ z^2 at infinity: the P-part of F^(g) behaves as z^{-2(g-1)}
    orbifold=dict(a1=fmpq(1, 4), a2=fmpq(3, 4), regular=True),   # F^(g) regular at infinity in the frame (z^{1/4}, z^{3/4})
                                                                  # (verified at genus 2 with the rigorous vanishing n_2(d)=0, d<=3)
    # continuation.py: D6 vanishing period at the nearest root, (5,-1,-1,-2) at the other; H^3=10, c2H=64, chi=-200 verified
    kappa_nf={0: [fmpq(123, 40960), fmpq(-341, 160)]},        # kappa = 123/40960 - 341/160 alpha, alpha^2 + 11/64 alpha - 1/4096 = 0
)

# ---------------- AESZ #241 (cycluster 4.4.48), "sporadic" operator; database: H^3=4, c2.H=28, c3=-60
# theta^4 - 2^4 z (152t^4+160t^3+110t^2+30t+3) + 2^10 3 z^2 (428t^4+176t^3-299t^2-170t-25)
#         - 2^17 3^2 z^3 (136t^4-216t^3-180t^2-51t-5) - 2^24 3^3 z^4 (3t+1)(2t+1)^2(3t+2)
# discriminant (1+64z)(1-1728z)(1-384z)^2: conifolds at -1/64 and 1/1728, apparent singularity at 1/384,
# point at infinity with exponents (1/3,1/2,1/2,2/3) (Z6-quotient of a conifold, same type as X_{3,2,2}'s)
def _aesz241():
    import sympy as sp
    t = sp.symbols('t')
    polys = [t ** 4,
             -2 ** 4 * (152 * t ** 4 + 160 * t ** 3 + 110 * t ** 2 + 30 * t + 3),
             2 ** 10 * 3 * (428 * t ** 4 + 176 * t ** 3 - 299 * t ** 2 - 170 * t - 25),
             -2 ** 17 * 9 * (136 * t ** 4 - 216 * t ** 3 - 180 * t ** 2 - 51 * t - 5),
             -2 ** 24 * 27 * (3 * t + 1) * (2 * t + 1) ** 2 * (3 * t + 2)]
    PF = [[0] * 5 for _ in range(5)]
    for i, p in enumerate(polys):
        P = sp.Poly(sp.expand(p), t)
        for k in range(5):
            PF[k][i] = int(P.coeff_monomial(t ** k))
    return PF

A241 = ModelData(
    name="A241",
    PF_C=_aesz241(),
    factors=[("c64", [1, 64]), ("c1728", [1, -1728]), ("ap", [1, -384])],
    c4_const=1, c4_exps=[1, 1, 2],
    Ynum=[4, -1536], Yexps=[1, 1, 0],               # Y = x^3 C_xxx = 4(1-384x)/((1+64x)(1-1728x))
    chi=-60, h11=1,
    sides={"X": dict(H3=4, c2H=28, label="AESZ 241")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(0, [fmpq(1, 64), 1]), (1, [fmpq(-1, 1728), 1])],
    apparent=[fmpq(1, 384)],
    f1_exps={"c64": fmpq(-1, 6), "c1728": fmpq(-1, 6), "ap": fmpq(0)},   # one hypermultiplet at each conifold (content of T-1)
    pole_factors=["c64", "c1728", "ap"],
    # continuation.py: vanishing periods (2,0,-1,-2) at -1/64, (0,0,0,1) at 1/1728 (D6), (0,1,0,-1) at infinity;
    # kappa = 1/4096, 1/8957952 = 1/(3 1728^2), 16; content of T^6 - 1 at infinity 48
    known_kappa={0: fmpq(1, 4096), 1: fmpq(1, 8957952), "orb": fmpq(4)},
    # leading coefficient at infinity measured at genus 2, 3, 4 (168, 2208, 33408 in units of c_g) = sum_i N_i (16/k_i^2)^(g-1)
    # with (N_1, N_2) = (8, 10) for charges (1, 2) [content of T^6 - 1: 8 + 10 * 4 = 48]:  c_g 4^(g-1) (8 4^(g-1) + 10)
    # pseudo-hybrid gap: the coefficient of s^(8-2g) (singular for g >= 5) vanishes at g = 5, 6, 7 (determined systems),
    # and with it imposed the coefficient of s^(14-2g) vanishes at g = 8, 9: conjecturally every singular subleading
    # coefficient vanishes (gap=True; IMPOSE_CSUB=n imposes the first n of them, IMPOSE_CSUB=0 the leading term only)
    orbifold=dict(a1=fmpq(1, 3), a2=fmpq(1, 2), mult=lambda g: 8 * 4 ** (g - 1) + 10, gap=True),
    poly_deg=lambda g: g - 1,
)

# ---------------- AESZ #109 (cycluster 4.4.36), "sporadic" operator; database: H^3=7, c2.H=46, c3=-120
# 7^2 theta^4 - 2 3 7 z (1272t^4+2508t^3+1779t^2+525t+56) + 2^2 3 z^2 (43704t^4+38088t^3-25757t^2-20608t-3360)
#         - 2^4 3^3 z^3 (2736t^4-1512t^3-1672t^2-357t-14) - 2^6 3^5 z^4 (3t+1)(2t+1)^2(3t+2)
# discriminant (1-1080z-432z^2)(7-36z)^2: conifold pair at z = (-45 +- 26 sqrt3)/36 (Q(sqrt3)), apparent singularity
# at 7/36, point at infinity with exponents (1/3,1/2,1/2,2/3) (Z6-quotient of a conifold, as X_{3,2,2} and AESZ #241)
def _aesz109():
    import sympy as sp
    t = sp.symbols('t')
    polys = [49 * t ** 4,
             -(53424 * t ** 4 + 105336 * t ** 3 + 74718 * t ** 2 + 22050 * t + 2352),
             524448 * t ** 4 + 457056 * t ** 3 - 309084 * t ** 2 - 247296 * t - 40320,
             -(1181952 * t ** 4 - 653184 * t ** 3 - 722304 * t ** 2 - 154224 * t - 6048),
             -15552 * (3 * t + 1) * (2 * t + 1) ** 2 * (3 * t + 2)]
    PF = [[0] * 5 for _ in range(5)]
    for i, p in enumerate(polys):
        P = sp.Poly(sp.expand(p), t)
        for k in range(5):
            PF[k][i] = int(P.coeff_monomial(t ** k))
    return PF

A109 = ModelData(
    name="A109",
    PF_C=_aesz109(),
    factors=[("dq", [1, -1080, -432]), ("ap", [7, -36])],
    c4_const=1, c4_exps=[1, 2],
    Ynum=[7, -36], Yexps=[1, 0],                    # Y = x^3 C_xxx = (7-36x)/(1-1080x-432x^2)
    chi=-120, h11=1,
    sides={"X": dict(H3=7, c2H=46, label="AESZ 109")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(0, [fmpq(-1, 432), fmpq(5, 2), 1])],      # monic: z^2 + 5/2 z - 1/432
    apparent=[fmpq(7, 36)],
    f1_exps={"dq": fmpq(-1, 6), "ap": fmpq(0)},           # one hypermultiplet at each conifold root (content of T-1)
    pole_factors=["dq", "ap"],
    # continuation.py: vanishing periods (0,0,0,1) at the root near 0.000926 (D6), (3,0,-1,-2) at the root near -2.5,
    # (0,2,0,-1) at infinity with kappa = 1 and content 18 for T^6 - 1; kappa at the conifold pair as number-field element
    kappa_nf={0: [fmpq(181, 2808), fmpq(-2716, 39)]},    # kappa = 181/2808 - 2716/39 alpha, alpha^2 + 5/2 alpha - 1/432 = 0
    known_kappa={"orb": fmpq(1, 4)},
    # leading coefficient at infinity measured at genus 2..7 (51/2, 207/8, 831/32, ... in units of c_g) = sum_i N_i (1/k_i^2)^(g-1)
    # with (N_1, N_2) = (26, -2) for charges (1, 2) [content of T^6 - 1: 26 - 2 * 4 = 18]:  c_g (1/4)^(g-1) 2 (13 4^(g-1) - 1)
    # partial pseudo-hybrid gap: e_1 = 0 (s^(8-2g), g >= 5) and e_2 = 0 (s^(14-2g), g >= 8) come out of the leading-only run
    # (genus <= 10) without being imposed; with them imposed, e_3 (s^(20-2g), singular for g >= 11) is NOT zero but
    # e_3 = (-1)^g 3 (g-7)/256 kappa^(g-1) at g = 11..14 (two checks), the analogue of X_{3,2,2}'s (g-3)/768 (9/4)^(g-1).
    # The three are imposed (IMPOSE_CSUB=n: the first n of them); e_4 (g >= 14) is left free and measured.
    orbifold=dict(a1=fmpq(1, 3), a2=fmpq(1, 2), mult=lambda g: 2 * (13 * 4 ** (g - 1) - 1),
                  subs={1: (5, lambda g: fmpq(0)), 2: (8, lambda g: fmpq(0)),
                        3: (11, lambda g: fmpq((-1) ** g * 3 * (g - 7), 256))}),
    poly_deg=lambda g: g - 1,
)

# the quintic (Gepner point at infinity, exponents (1/5,2/5,3/5,4/5)): used to validate the orbifold regularity conditions
X5 = _hyper((5,), (1,) * 5, [(1, 5), (2, 5), (3, 5), (4, 5)], "X5", -200, 50, 5,
            dict(orbifold=dict(a1=fmpq(1, 5), a2=fmpq(2, 5), regular=True)))

# HKQ class 4: X_{6,4} in P(1,1,1,2,2,3) and X_{4,3} in P(1^5,2), orbifold points at infinity with exponents
# (1/6,1/4,3/4,5/6) and (1/4,1/3,2/3,3/4).  X64 / X43 impose the class-4 bound w0^{2g-2} F^(g) = O(s^{2-2g}),
# s = z^{a2-a1}, i.e. ceil((g-1)(1-2a2)) conditions; X64R / X43R the (failing) Gepner-type regularity.
X64 = _hyper((6, 4), (1, 1, 1, 2, 2, 3), [(1, 6), (1, 4), (3, 4), (5, 6)], "X64", -156, 32, 2,
             dict(orbifold=dict(a1=fmpq(1, 6), a2=fmpq(1, 4), regular=True, spow=2)))
X64R = _hyper((6, 4), (1, 1, 1, 2, 2, 3), [(1, 6), (1, 4), (3, 4), (5, 6)], "X64R", -156, 32, 2,
              dict(orbifold=dict(a1=fmpq(1, 6), a2=fmpq(1, 4), regular=True)))
X43 = _hyper((4, 3), (1, 1, 1, 1, 1, 2), [(1, 4), (1, 3), (2, 3), (3, 4)], "X43", -156, 48, 6,
             dict(orbifold=dict(a1=fmpq(1, 4), a2=fmpq(1, 3), regular=True, spow=2)))
X43R = _hyper((4, 3), (1, 1, 1, 1, 1, 2), [(1, 4), (1, 3), (2, 3), (3, 4)], "X43R", -156, 48, 6,
              dict(orbifold=dict(a1=fmpq(1, 4), a2=fmpq(1, 3), regular=True)))

# ---------------- AESZ #99: Pfaffian Calabi-Yau Y in P^6 (H^3 = 13, c2.H = 58, chi = -120; Kanazawa, Tonoli) at x = 0, and at
# x = infinity the non-commutative MUM point (exponents (1/2)^4) of the Z_2 nc-resolution of a nodal octic double solid
# X_8 in P(1,1,1,1,4) with 88 nodes (AESZ #207, J^3 = 2, c2.J = 44, chi(Xhat) = -120), Katz-Klemm-Schimannek-Sharpe
# arXiv:2212.08655, Appendix C.  c4 = (13-16x)^2 (1-349x-256x^2): conifold pair over Q(sqrt17), apparent point x = 13/16.
# nc coordinate v = i 2^-8 x^(-1/2) (KKSS), so Q = q_nc^2 = -2^-16 z exp(w1reg/w0hat), z = 1/x.  The smooth deformation
# X_def = X_8(1,1,1,1,4) (chi = -296) supplies the even multicover terms: gv_X8.json is GVTab of
# CompactCYDT/math/X8.m (n_g(d), g = 0..64, d = 1..44).
def _load_x8():
    import json, os
    return json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gv_X8.json")))

A99 = ModelData(
    name="A99",
    PF_C=[[0, -3380, -33904, 6656, -4096], [0, -28054, -185536, 79872, -32768], [0, -86827, -286368, 279296, -98304],
          [0, -117546, -28384, 319488, -131072], [169, -59397, 102176, 17152, -65536]],
    factors=[("ap", [13, -16]), ("dq", [1, -349, -256])],
    c4_const=1, c4_exps=[2, 1],
    Ynum=[13, -16], Yexps=[0, 1],                    # Y = x^3 C_xxx = (13-16x)/(1-349x-256x^2)
    chi=-120, h11=1,
    sides={"X": dict(H3=13, c2H=58, label="Pfaffian Y in P^6 (AESZ 99)"),
           "Xnc": dict(H3=2, c2H=44, label="nc-resolution of the 88-nodal octic double solid (AESZ 207)")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(1, [fmpq(-1, 256), fmpq(349, 256), 1])],     # monic: x^2 + 349/256 x - 1/256
    apparent=[fmpq(13, 16)],
    f1_exps={"ap": fmpq(0), "dq": fmpq(-1, 6)},
    pole_factors=["ap", "dq"],
    poly_deg=lambda g: g - 1,                        # W0 ~ z^(1/2) at the nc point: f_g = O(x^(g-1))
    ncpoint=dict(a1=fmpq(1, 2), c=fmpq(-1, 65536), kappa=2, chi=-120, ms=88, sdef_table=_load_x8()),
)

# ---------------- AESZ #239 (cycluster 4.4.47; operator 4.47 of Bastian-van de Heisteeg-Schlechter arXiv:2306.01059),
# "sporadic" operator; database: H^3=4, c2.H=28, c3=-18
# theta^4 + 2^4 3 x (9t^4-198t^3-131t^2-32t-3) - 2^11 3^2 x^2 (486t^4+1215t^3+81t^2-27t-5)
#         - 2^16 3^5 x^3 (891t^4+972t^3+675t^2+216t+25) - 2^23 3^8 x^4 (3t+1)^2 (3t+2)^2
# discriminant (1+432x)(1-3456x)(1+1728x)^2: conifolds at -1/432 and 1/3456, apparent singularity at -1/1728,
# K-point at infinity with exponents (1/3,1/3,2/3,2/3), the same as X_{3,3}'s
def _aesz239():
    import sympy as sp
    t = sp.symbols('t')
    polys = [t ** 4,
             2 ** 4 * 3 * (9 * t ** 4 - 198 * t ** 3 - 131 * t ** 2 - 32 * t - 3),
             -2 ** 11 * 9 * (486 * t ** 4 + 1215 * t ** 3 + 81 * t ** 2 - 27 * t - 5),
             -2 ** 16 * 3 ** 5 * (891 * t ** 4 + 972 * t ** 3 + 675 * t ** 2 + 216 * t + 25),
             -2 ** 23 * 3 ** 8 * (3 * t + 1) ** 2 * (3 * t + 2) ** 2]
    PF = [[0] * 5 for _ in range(5)]
    for i, p in enumerate(polys):
        P = sp.Poly(sp.expand(p), t)
        for k in range(5):
            PF[k][i] = int(P.coeff_monomial(t ** k))
    return PF

A239 = ModelData(
    name="A239",
    PF_C=_aesz239(),
    factors=[("c432", [1, 432]), ("c3456", [1, -3456]), ("ap", [1, 1728])],
    c4_const=1, c4_exps=[1, 1, 2],
    Ynum=[4, 6912], Yexps=[1, 1, 0],                # Y = x^3 C_xxx = 4(1+1728x)/((1+432x)(1-3456x))
    chi=-18, h11=1,
    sides={"X": dict(H3=4, c2H=28, label="AESZ 239")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(0, [fmpq(1, 432), 1]), (1, [fmpq(-1, 3456), 1])],
    apparent=[fmpq(-1, 1728)],
    f1_exps={"c432": fmpq(-1, 6), "c3456": fmpq(-1, 6), "ap": fmpq(0)},
    pole_factors=["c432", "c3456", "ap"],
    kpoint=dict(a1=fmpq(1, 3)),                     # leading K-point coefficient not imposed (it is the prediction to test)
    poly_deg=lambda g: g - 1,
)

# ---------------- AESZ #28 (cycluster 4.2.62; operator 2.62 of arXiv:2306.01059): X(1^6) in Gr(3,6), H^3=42, c2.H=84, chi=-96
# theta^4 - x (65t^4+130t^3+105t^2+40t+6) + 4 x^2 (4t+3)(t+1)^2(4t+5);  c4 = (1-x)(1-64x): conifolds at 1 and 1/64,
# "quarter conifold" at infinity with exponents (3/4,1,1,5/4): an ordinary conifold on the 4-fold cover, s = z^(1/4) shat
A28 = ModelData(
    name="A28",
    PF_C=[[0, -6, 60], [0, -40, 248], [0, -105, 380], [0, -130, 256], [1, -65, 64]],
    factors=[("c1", [1, -1]), ("c64", [1, -64])],
    c4_const=1, c4_exps=[1, 1],
    Ynum=[42], Yexps=[1, 1],                         # Y = x^3 C_xxx = 42/((1-x)(1-64x))
    chi=-96, h11=1,
    sides={"X": dict(H3=42, c2H=84, label="X(1^6) in Gr(3,6) (AESZ 28)")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
    conifolds=[(0, [fmpq(-1), 1]), (1, [fmpq(-1, 64), 1])],
    apparent=[],
    f1_exps={"c1": fmpq(-1, 3), "c64": fmpq(-1, 6)},   # genus-1 integrality: two hypermultiplets at x = 1
    # continuation.py: x = 1 has T-1 of content 2, vanishing charge (6,0,-1,-3), kappa = -3 (times 2 for gap_mult);
    # x = 1/64 is a D6 conifold with kappa = 3/524288
    gap_mult={0: 2}, known_kappa={0: fmpq(-6), 1: fmpq(3, 524288)},
    pole_factors=["c1", "c64"],
    orbifold=dict(a1=fmpq(3, 4), a2=fmpq(1), mult=lambda g: 42),   # 42 massless hypermultiplets (measured at genus 2, 3)
)

# ---------------- AESZ #111 (cycluster 4.2.17; Picard-Fuchs operator of the double octics D.O. 8, 36, 73, 249, 258, 265)
# theta^4 - 16 x (2t+1)^2 (8t^2+8t+3) + 4096 x^2 (2t+1)^2 (2t+3)^2;  c4 = (1-256x)^2.  Formal invariants
# (H^3, c2H, chi) = (4m, 4m, 24m).  x = 1/256: half-conifold, exponents (0,1/2,1/2,1), where a D6 becomes massless:
# M^2 = 1 - (8/m) E(D0 <- D6) in the Gamma-class basis (M itself is integral only for m = 1, 2), i.e. N = 8/m hypers,
# kappa_code = -1/(1024 m^2) (kpoint_ad/a111_monodromy.py).  x = infinity: K-point with exponents (1/2,1/2,3/2,3/2).
def _aesz111(m):
    N = fmpq(8, m)
    return ModelData(
        name="A111m%d" % m,
        PF_C=[[0, -48, 36864], [0, -320, 196608], [0, -832, 360448], [0, -1024, 262144], [1, -512, 65536]],
        factors=[("c256", [1, -256])],
        c4_const=1, c4_exps=[2],
        Ynum=[4 * m], Yexps=[2],                     # Y = x^3 C_xxx = 4m/(1-256x)^2
        chi=24 * m, h11=1,
        sides={"X": dict(H3=4 * m, c2H=4 * m, label="AESZ 111, m=%d" % m)},
        c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(1),
        conifolds=[(0, [fmpq(-1, 256), 1])], hconifolds=(0,),
        apparent=[],
        # F_1 = -(N/12) log U = -(N/24) log(1-256x); the Jacobian 1/2 log(dx/dU) supplies 1/4 log(1-256x)
        f1_exps={"c256": -fmpq(1, 2) - N / 12},
        gap_mult={0: N}, known_kappa={0: N * fmpq(-1, 1024 * m * m)},
        pole_factors=["c256"],
        # the frame <w0, w1> is Lagrangian only for w0hat = 1 + z/2048 + ... (a111_monodromy.py); the results are the same
        kpoint=dict(a1=fmpq(1, 2), a3=fmpq(3, 2), w0lin=fmpq(1, 2048)),
        # Y ~ z^2 at infinity: the P-part of F^(g) behaves as z^{-2(g-1)}; regularity in the frame <w0, w1> (w0 ~ z^(1/2))
        # then removes z^{-(2g-2)} .. z^{-g}
        poly_deg=lambda g: 2 * g - 2,
    )


A111 = {m: _aesz111(m) for m in (1, 2, 3, 4, 5, 8)}     # m = 3, 4, 5: the double octics (Bastian et al.)


# ---------------- AESZ #210 / #211 (cycluster 4.4.39 / 4.4.40): Hori-Knapp arXiv:1308.6265, Sections 3.2 and 4.
# #211 at x = 0: the double cover Ytilde_S of a symmetric determinantal variety in P(1,1,2,2,2) (H^3 = 2, c2.H = 20,
# chi = -44, h21 = 23).  #211 at x = infinity is #210 at z = 0 under z = 1/(4096 x), periods multiplied by x^(1/2);
# #210 at z = 0 is Kanazawa's Pfaffian X_10 (H^3 = 10, c2.H = 52, chi = -116, h21 = 59).  For the topological string
# of Ytilde_S (chi = -44) the point at infinity is read as a Z_2 nc-resolution of a 36-nodal degeneration of X_10
# (chi(Xhat) = -116 + 2*36 = -44), with X_def = X_10 (its GV invariants from the A210 run, gv_X10K.json).
def _pf_from_polys(polys):
    import sympy as sp
    t = sp.symbols('t')
    PF = [[0] * len(polys) for _ in range(5)]
    for i, p in enumerate(polys):
        P = sp.Poly(sp.expand(p(t)), t)
        for k in range(5):
            PF[k][i] = int(P.coeff_monomial(t ** k))
    return PF


def _aesz210():
    return _pf_from_polys([lambda t: 25 * t ** 4,
                           lambda t: 20 * (688 * t ** 4 + 1352 * t ** 3 + 981 * t ** 2 + 305 * t + 35),
                           lambda t: 16 * (5856 * t ** 4 + 7008 * t ** 3 + 96 * t ** 2 - 1260 * t - 265),
                           lambda t: 1024 * (176 * t ** 4 + 120 * t ** 3 + 69 * t ** 2 + 30 * t + 5),
                           lambda t: 4096 * (2 * t + 1) ** 4])


def _aesz211():
    return _pf_from_polys([lambda t: t ** 4,
                           lambda t: 16 * (704 * t ** 4 + 928 * t ** 3 + 612 * t ** 2 + 148 * t + 13),
                           lambda t: 4096 * (5856 * t ** 4 + 4704 * t ** 3 - 1632 * t ** 2 - 972 * t - 121),
                           lambda t: 2 ** 20 * 5 * (2752 * t ** 4 + 96 * t ** 3 - 60 * t ** 2 + 24 * t + 7),
                           lambda t: 2 ** 28 * 25 * (2 * t + 1) ** 4])


A210 = ModelData(
    name="A210",
    PF_C=_aesz210(),
    factors=[("dq", [1, 544, 256]), ("ap", [5, 16])],
    c4_const=1, c4_exps=[1, 2],                       # c4 = (1+544z+256z^2)(5+16z)^2
    Ynum=[10, 32], Yexps=[1, 0],                      # Y = z^3 C_zzz = (10+32z)/(1+544z+256z^2)
    chi=-116, h11=1,
    sides={"X": dict(H3=10, c2H=52, label="Pfaffian X_10 (Kanazawa; AESZ 210)")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(-1),
    conifolds=[(0, [fmpq(1, 256), fmpq(17, 8), 1])],  # monic: z^2 + 17/8 z + 1/256 (Q(sqrt2))
    apparent=[fmpq(-5, 16)],
    f1_exps={"dq": fmpq(-1, 6), "ap": fmpq(0)},
    pole_factors=["dq", "ap"],
    poly_deg=lambda g: g - 1,                         # W0 ~ z^(1/2) at infinity (the MUM point of Ytilde_S); no condition there
    # continuation.py A210: integral monodromy with (10, 52, -116), one hypermultiplet at each root;
    # kappa = -239/3072 - 8119/192 alpha, alpha^2 + 17/8 alpha + 1/256 = 0
    kappa_nf={0: [fmpq(-239, 3072), fmpq(-8119, 192)]},
    orbifold=None,
)


def _load_x10k():
    import json, os
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gv_X10K.json")
    return json.load(open(p)) if os.path.exists(p) else []


A211 = ModelData(
    name="A211",
    PF_C=_aesz211(),
    factors=[("dq", [1, 8704, 65536]), ("ap", [1, 1280])],
    c4_const=1, c4_exps=[1, 2],                       # c4 = (1+8704x+65536x^2)(1+1280x)^2
    Ynum=[2, 2560], Yexps=[1, 0],                     # Y = x^3 C_xxx = 2(1+1280x)/(1+8704x+65536x^2)
    chi=-44, h11=1,
    sides={"X": dict(H3=2, c2H=20, label="double cover Ytilde_S (Hori-Knapp; AESZ 211)"),
           "Xnc": dict(H3=20, c2H=44, label="Z_2 nc point at infinity (X_def: kappa=20, c2.H=44, chi=-64; m_s=10)")},
    c_inf=fmpq(1), winf_norm=fmpq(1), c_zero=fmpq(-1),
    conifolds=[(0, [fmpq(1, 65536), fmpq(17, 128), 1])],     # monic: x^2 + 17/128 x + 1/65536 (Q(sqrt2))
    apparent=[fmpq(-1, 1280)],
    f1_exps={"dq": fmpq(-1, 6), "ap": fmpq(0)},
    pole_factors=["dq", "ap"],
    # continuation.py A211: integral monodromy with (2, 20, -44), one hypermultiplet at each root;
    # kappa = -41/786432 - 1393/3072 alpha, alpha^2 + 17/128 alpha + 1/65536 = 0
    kappa_nf={0: [fmpq(-41, 786432), fmpq(-1393, 3072)]},
    poly_deg=lambda g: g - 1,                         # W0 ~ z^(1/2) at the nc point: f_g = O(x^(g-1))
    # The X_10 reading (kappa=10, ms=36, X_def = X_10) fails at genus 1 (c2.H = 44 measured at infinity, non-integral
    # refined invariants).  Genus 2 is fixed by x=0 alone; its constant term at infinity, -13/(36 kappa_def) in the nc
    # normalization C_QQQ -> kappa_def/8, equals const_map(chi_hat - 6 m_s, 2) with chi_hat = -44 for kappa_def = 20, m_s = 10.
    # X_def (kappa=20, c2.H=44, chi=-44-2*10=-64) is not in the database: its invariants s_h(gamma) are fitted from the data
    # (sdef_fit): N_g(2k) at infinity is a condition once d_h(2k), h <= gC(2k), and s_h(k), h <= gC(k), are fixed by
    # lower genera, gC(beta) = floor(1 + beta/2 + beta^2/40) (Hodge-index bound of X_def for both sectors).
    ncpoint=dict(a1=fmpq(1, 2), c=fmpq(-1, 4096), kappa=20, chi=-44, ms=10, sdef_table=[], sdef_fit=True),
)

MODELS = {"HK": HK, "HT": HT, "X322": X322, "X33": X33, "X44": X44, "X66": X66, "A289": A289, "X42": X42, "A63": A63, "A63C4": A63C4, "A63K": A63K, "X5": X5, "X64": X64, "X64R": X64R, "X43": X43, "X43R": X43R, "A51": A51, "A241": A241, "A109": A109, "A99": A99, "A239": A239, "A28": A28, "A210": A210, "A211": A211,
          **{"A111m%d" % m: d for m, d in A111.items()}}
