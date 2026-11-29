"""
Predict the maximal genus reachable by the HK/BCOV procedure for a Calabi-Yau operator of the
cycluster database (https://cycluster.mpim-bonn.mpg.de), from its singularity structure alone.

usage: python3 predict_gmax.py <nn, e.g. 4.4.36>  [--h3 H3[,H3 of the second MUM point]]  [--json file]  [--csub [n] | --gap]

Counting rule (one MUM point at z=0):
  unknowns   : polynomial part of f_g of degree g-1 (degree 2g-2 if z=infinity is a second MUM point),
               plus deg(f)*(2g-2) for every irreducible factor f of the discriminant (conifold or apparent)
  conditions : (2g-2) per conifold point (gap) and per apparent singularity (regularity), one constant-map
               term per MUM point, and at z=infinity:
                 * pure orbifold / K-point / class-4 point with smallest exponent a1: ceil((1-2a1)(g-1))
                   regularity conditions (HKQ);  for a C-point (a2=a3=1/2 with a log): one leading
                   coefficient (no gap in general, as for X_{3,2,2}; a gap would add ceil((g-1)/2)-1 more)
                 * second MUM point: constant map only
  needed(g)  : unknowns - conditions, to be supplied by vanishing GV invariants n_g(d)=0,
               here taken from the Hodge-index bound g > 1 + d/2 + d^2/(2H^3).
  genus 2    : plus the number of normalization constants (components of kappa over the number field
               of each conifold factor, plus one for a C-point).
"""
import sys, json, subprocess
from math import floor, ceil
from fractions import Fraction
import sympy as sp

nn = sys.argv[1]
if "--json" in sys.argv:
    d = json.load(open(sys.argv[sys.argv.index("--json") + 1]))[0]
else:
    out = subprocess.run(["curl", "-s", "https://cycluster.mpim-bonn.mpg.de/api/operators?nn=eq." + nn],
                         capture_output=True, text=True).stdout
    d = json.loads(out)[0]
print("operator %s (AESZ %s): %s" % (nn, d.get("aesz"), d.get("description")))
print("  ", d.get("operator_tex"))
H3 = int(d["h3"]) if d.get("h3") else None
H3_list = None
if "--h3" in sys.argv:
    H3_list = [int(v) for v in sys.argv[sys.argv.index("--h3") + 1].split(",")]
    H3 = H3_list[0]
print("  database: H^3 = %s, c2.H = %s, c3 = %s;  first instanton numbers %s" % (d.get("h3"), d.get("c2h"), d.get("c3"), d.get("inst_list", [])[:4]))

z, t, rho = sp.symbols('z t rho')
X = sp.symbols('X')
import re
def _parse(p):
    p = p.replace("^", "**")
    p = re.sub(r"(\d)X", r"\1*X", p)
    p = re.sub(r"(\d|\))\(", r"\1*(", p)
    p = p.replace(")X", ")*X")
    return sp.sympify(p, locals={"X": X})
pols = [_parse(p) for p in d["pols_list"]]
c = [sp.Poly(sum(sp.expand(pols[i]).coeff(X, k) * z ** i for i in range(len(pols))), z) for k in range(5)]
c4 = c[4]
print("  discriminant:", sp.factor(c4.as_expr()))
S = [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 1, 1, 0, 0], [0, 1, 3, 1, 0], [0, 1, 7, 6, 1]]
p = [sp.expand(sum(S[k][j] * z ** j * c[k].as_expr() for k in range(5))) for j in range(5)]


def exponents_at(f):
    """local exponents at the roots of the irreducible factor f (exact multiplicities, numerical root)."""
    fp = sp.Poly(f, z)
    r0 = fp.nroots(n=40)[0]
    ords, leads = [], []
    for j in range(5):
        pj = sp.Poly(p[j], z); o = 0
        while pj.degree() >= 0 and not pj.is_zero:
            q, rem = sp.div(pj, fp)
            if not rem.is_zero:
                break
            pj = q; o += 1
        ords.append(o); leads.append(pj)
    k0 = max(j - o for j, o in enumerate(ords))
    ind = 0
    for j in range(5):
        if j - ords[j] == k0:
            ind += leads[j].as_expr().subs(z, r0) * fp.diff(z).as_expr().subs(z, r0) ** ords[j] * sp.ff(rho, j)
    rts = sp.Poly(sp.expand(ind), rho).nroots(n=30)
    ex = sorted(Fraction(str(sp.re(e))).limit_denominator(60) for e in rts)
    return [sp.Rational(e.numerator, e.denominator) for e in ex]


factors = sp.factor_list(c4.as_expr())[1]
unk_factor = 0          # sum of degrees of factors carrying poles of order 2g-2
con_cond = 0            # number of (2g-2) condition blocks from conifolds / apparent points
kappa_comp = 0
for f, mult in factors:
    fp = sp.Poly(f, z)
    deg = fp.degree()
    ex = exponents_at(f)
    kind = "conifold" if ex == [0, 1, 1, 2] else ("apparent" if ex == [0, 1, 3, 4] else "other")
    print("  factor %s (degree %d, multiplicity %d): exponents %s -> %s" % (f, deg, mult, ex, kind))
    unk_factor += deg
    con_cond += deg
    if kind == "conifold":
        kappa_comp += deg
    if kind == "other":
        print("    !! unrecognized local exponents; counting may be wrong")
# point at infinity: exponents from the leading coefficients
deg4 = c4.degree()
lead = sum(c[k].coeff_monomial(z ** deg4) * (-rho) ** k for k in range(5)) if all(c[k].degree() <= deg4 for k in range(5)) else None
exinf = []
for e, m in sp.roots(sp.Poly(sp.expand(lead), rho), rho).items():
    exinf += [sp.nsimplify(e)] * m
exinf = sorted(exinf)
print("  z=infinity: exponents", exinf)
a = [Fraction(str(e)) for e in exinf]
need_inf = None
if a == [0, 0, 0, 0] or a == [1, 1, 1, 1]:
    kind_inf = "MUM"
    poly_deg = lambda g: 2 * g - 2
    cond_inf = lambda g: 1
    kappa_inf = 0
elif a[1] == a[2] and a[1] == Fraction(1, 2) and a[0] < a[1]:
    nC = (Fraction(1, 2) - a[0]).denominator          # s = z^(1/nC): subleading terms s^(2-2g+nC k), singular for k < (2g-2)/nC
    kind_inf = "C-point (Z_%d quotient of a conifold; leading coefficient only, no gap assumed)" % nC
    poly_deg = lambda g: g - 1
    cond_inf = lambda g: 1
    if "--gap" in sys.argv:
        # pseudo-hybrid gap (AESZ #241): every singular subleading coefficient vanishes, ceil((2g-2)/nC) - 1 conditions
        kind_inf = "C-point (Z_%d) with a pseudo-hybrid gap (--gap): conditions 1 + ceil((2g-2)/%d) - 1" % (nC, nC)
        cond_inf = lambda g: ceil(Fraction(2 * g - 2, nC))
    elif "--csub" in sys.argv:
        # conjectured subleading coefficients of s^(8-2g) (g >= 5) and s^(14-2g) (g >= 8), established for X_{3,2,2}:
        # --csub [n] imposes the first n of them (default 2)
        nxt = sys.argv[sys.argv.index("--csub") + 1] if sys.argv.index("--csub") + 1 < len(sys.argv) else ""
        ncs = int(nxt) if nxt.isdigit() else 2
        kind_inf += " + %d conjectured subleading coefficient(s) (--csub): conditions 1%s%s" % (ncs, " + [g>=5]" if ncs >= 1 else "", " + [g>=8]" if ncs >= 2 else "")
        cond_inf = lambda g: 1 + (1 if (ncs >= 1 and g >= 5) else 0) + (1 if (ncs >= 2 and g >= 8) else 0)
    kappa_inf = 1
elif a[0] == a[1] and a[2] == a[3]:
    kind_inf = "K-point (a1=%s): regularity imposes ceil((1-2a1)(g-1))" % a[0]
    poly_deg = lambda g: g - 1
    cond_inf = lambda g: ceil((1 - 2 * a[0]) * (g - 1) - Fraction(1, 10 ** 9))
    kappa_inf = 0
elif any((a[j] - a[i]).denominator == 1 for i in range(4) for j in range(i + 1, 4)):
    # exponents differing by integers (e.g. (1/6,5/6,7/6,11/6) of AESZ #63): semisimple monodromy but F^(g)
    # singular in every adapted frame (verified for AESZ #63 at genus 2): no boundary condition at infinity
    # Two behaviours have been observed: F^(g) regular in the frame of the two smallest exponents (AESZ #51, Gepner-type
    # count with a1) or singular in every frame (AESZ #63, no condition). Report both; "--resonant regular|singular" selects.
    if "--resonant" in sys.argv and sys.argv[sys.argv.index("--resonant") + 1] == "regular":
        # the Yukawa coupling has a double pole at infinity here (quadratic discriminant), so G ~ z^{-2(g-1)} and the polynomial
        # part has degree 2g-2; regularity kills the coefficients of z^k, -2(g-1) <= k < -a1(2g-2): 2(g-1) - floor(a1(2g-2)) of them
        kind_inf = "resonant orbifold point, ASSUMED regular (as AESZ #51): 2(g-1) - floor(a1(2g-2)) regularity conditions, a1=%s" % a[0]
        cond_inf = lambda g: 2 * (g - 1) - floor(a[0] * (2 * g - 2))
    elif "--resonant" in sys.argv and sys.argv[sys.argv.index("--resonant") + 1] == "class4":
        # AESZ #63: only the HKQ class-4 bound w0^{2g-2} F = O(s^{2-2g}) in the frame (z^a1, z^a2), s = z^(a2-a1): the
        # coefficients of z^k, -2(g-1) <= k < -a2(2g-2), vanish: 2(g-1) - floor(a2(2g-2)) = ceil((2-2a2)(g-1)) conditions
        kind_inf = "resonant orbifold point with the class-4 bound s^(2-2g) (as AESZ #63 at genus 2): 2(g-1) - floor(a2(2g-2)) conditions, a2=%s" % a[1]
        cond_inf = lambda g: 2 * (g - 1) - floor(a[1] * (2 * g - 2))
    else:
        kind_inf = ("resonant orbifold point (exponents differ by integers): behaviour not determined by the exponents "
                    "(regular as AESZ #51 -> pass --resonant regular; singular as AESZ #63 -> no condition, assumed here; "
                    "--resonant class4 for the class-4 bound s^(2-2g))")
        cond_inf = lambda g: 0
    poly_deg = lambda g: 2 * g - 2
    kappa_inf = 0
elif a[0] < a[1] <= a[2] < a[3]:
    if a[1] == a[2]:
        kind_inf = "class-4 point (a2=a3=%s): regularity imposes ceil((1-2a2)(g-1))" % a[1]
        cond_inf = lambda g: ceil((1 - 2 * a[1]) * (g - 1) - Fraction(1, 10 ** 9))
    else:
        kind_inf = "pure orbifold (a1=%s): regularity imposes ceil((1-2a1)(g-1))" % a[0]
        cond_inf = lambda g: ceil((1 - 2 * a[0]) * (g - 1) - Fraction(1, 10 ** 9))
    poly_deg = lambda g: g - 1
    kappa_inf = 0
else:
    kind_inf = "conifold-type at infinity? exponents %s (not handled)" % a
    poly_deg = lambda g: g - 1
    cond_inf = lambda g: 0
    kappa_inf = 0
print("  type at infinity:", kind_inf)
sides = 2 if kind_inf == "MUM" else 1
if sides == 2:
    if H3_list is None or len(H3_list) < 2:
        import re as _re
        m = _re.search(r"AESZ\s*(\d+)", d.get("description") or "")
        H3b = None
        if m:
            out2 = subprocess.run(["curl", "-s", "https://cycluster.mpim-bonn.mpg.de/api/operators?select=nn,h3&aesz=eq." + m.group(1)],
                                  capture_output=True, text=True).stdout
            try:
                d2 = json.loads(out2)[0]
                H3b = int(d2["h3"]) if d2.get("h3") else None
                print("  second MUM point: database entry AESZ %s (%s) with H^3 = %s" % (m.group(1), d2["nn"], d2.get("h3")))
            except Exception:
                pass
        H3_list = [H3, H3b]
    print("  !! for two-MUM operators the database H^3 values are often not the geometric ones; pass --h3 H3a,H3b to override")
else:
    H3_list = [H3]


def unknowns(g): return poly_deg(g) + 1 + unk_factor * (2 * g - 2)
def conditions(g): return con_cond * (2 * g - 2) + 1 + cond_inf(g)
def need(g): return unknowns(g) - conditions(g) + ((kappa_comp + kappa_inf) if g == 2 else 0)
def avail(g):
    tot = 0
    for h in H3_list:
        if h is None:
            return 0
        tot += sum(1 for dd in range(1, 400) if floor(1 + dd / 2 + dd * dd / (2 * h)) < g)
    return tot


print("  unknowns(g) = %d + %d(2g-2) [+1 for g-1 -> 2g-2 if second MUM];  conditions: %d(2g-2) + 1 + inf(g);  kappa components at g=2: %d"
      % (poly_deg(2) - 1, unk_factor, con_cond, kappa_comp + kappa_inf))
print("  needed(g) = unknowns - conditions:", [need(g) for g in range(2, 12)], "...")
if H3 is None:
    sys.exit()
print("  Hodge-index bound (H^3=%s, %d side(s)): available" % (H3_list, sides), [avail(g) for g in range(2, 12)], "...")
first = None
for g in range(2, 400):
    n, av = need(g), avail(g)
    if n > av:
        if g == 2:
            print("  genus 2: %d conditions needed (normalizations) but only %d available -> extra input needed at genus 2" % (n, av))
            continue
        first = g
        break
last_ok = None
later_ok = [g for g in range(first, first + 10) if need(g) <= avail(g)] if first else []
print("  -> count fails first at genus %s: g_max = %s%s" % (first, first - 1 if first else None,
      ("  (recovers at %s)" % later_ok if later_ok else "")))
