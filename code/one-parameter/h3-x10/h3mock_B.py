"""Second prescription of Alexandrov-Bendriss (arXiv:2411.17699, AB) for h_3 of X_10: the anomalous coefficients
obtained from indefinite theta series (AB Section 5, eqs. (5.71) and (5.99)), instead of the Hecke-like / Vafa-Witten
ones of AB Section 4 used in h3mock.py.

For kappa = 1 and r = 3, AB Theorem 3.1 (3.2) gives, with ht_{2,nu}^(0) the modular part of ht_2 in the SAME prescription,
    ht_{3,mu} = ht^(0)_{3,mu} + sum_{(r1,r2)=(1,2),(2,1)} r0 Gc^{(kappa;r1,r2)}_{mu12} ht^(0)_{r1} ht^(0)_{r2}
                + g^{(1;1,1,1)}_mu h_1^3,
    ht^(0)_{2,nu} = ht_{2,nu} - Gc^{(1;1,1)}_nu h_1^2 .
The index mu12 of AB (D.24) is 2mu - 3nu for (1,2) and 3nu - 2mu for (2,1); Gc_{-x} = Gc_x (AB App. I), so the two
orderings give equal terms, as in the first prescription.  For r = 2, mu12 = mu.
Coefficients transcribed from AB Appendix I, eqs. (I.1) [Gc^(1;1,1)], (I.2) [Gc^(1;2,1)], (I.10) [g^(1;1,1,1)]:
nine terms each, i.e. known up to q^8 beyond the leading power.  AB list (2,1) only; we use the same function for
(1,2) (any choice with the right anomaly gives a valid solution).

The anomalous coefficients of this prescription have deeper poles (e.g. Gc^(1;1,1)_0 ~ q^-1 instead of H_0 ~ q^0), so the
modular part ht^(0)_3 has poles beyond the Bogomolov bound: ht^(0)_3 = eta^{-162}(A vt + B D vt), A, B of weights 78, 76
(14 parameters), fixed by the 11 polar terms of h_3 and the vanishing of its coefficients of q^{-51/8} (mu = 0) and
q^{-161/24}, q^{-137/24} (mu = +-1).  Since both prescriptions solve the same anomaly equation, h_3 must coincide with the first
prescription (h3mock.py) wherever the truncated series allow a comparison.

Usage: python3 h3mock_B.py        Output: results/h3mock_B.json and printout (reads results/h3mock.json).
"""
import sys, os, json
from fractions import Fraction as Fr
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.argv = [sys.argv[0], "14"]
import h3mock as A                                # series tools, h_1, h_2, G3, Hser, frak_g3, POLAR
NX = A.NX
K = 9                                             # number of known coefficients of the AB App. I series

def ser(off, num_den, signs=None):
    return (Fr(off), [Fr(n, d) for n, d in num_den])

# AB (I.1): Gc^{(1;1,1)}_mu, mu = 0, 1
GC11 = {
 0: ser(-1, [(7, 497664), (-7573, 82944), (-11993, 3456), (-6147187, 15552), (-417892013, 20736), (-2669990303, 4608),
             (-3236466331, 288), (-141840373163, 864), (-106915932005927, 55296)]),
 1: ser(Fr(-1, 4), [(247, 62208), (2441, 2592), (-685847, 6912), (-60354863, 7776), (-1794183169, 6912),
             (-4761308023, 864), (-890009700749, 10368), (-688179765559, 648), (-25273195362785, 2304)]),
}
# AB (I.2): Gc^{(1;2,1)}_x, x = 0..3 (Gc_{6-x} = Gc_x)
GC21 = {
 0: ser(-1, [(23, 248832), (-588457, 2903040), (-4374197, 181440), (-1405439843, 435456), (-45080954077, 241920),
             (-18356399752001, 2903040), (-326985343617523, 2177280), (-1998756778032397, 725760),
             (-13340225185984769, 322560)]),
 1: ser(Fr(-13, 12), [(7, 559872), (254521, 19595520), (21208469, 19595520), (-2141274337, 3265920),
             (-436455080941, 9797760), (-8043883306813, 6531840), (-70596332554177, 3919104),
             (-289466108764979, 2799360), (307669392722141, 181440)]),
 2: ser(Fr(-4, 3), [(5, 4478976), (12343, 2612736), (20174263, 39191040), (-22053267949, 78382080),
             (-578517733229, 39191040), (-678670136857, 2449440), (-223277357377, 1632960),
             (754932817919599, 6531840), (2198602487769755, 653184)]),
 3: ser(Fr(-3, 4), [(221, 725760), (12463, 72576), (-37963483, 2177280), (-863218933, 362880), (-3226760741, 20160),
             (-6663319581967, 1088640), (-38738609259101, 241920), (-115345074567433, 36288),
             (-110739444675550361, 2177280)]),
}
# AB (I.10): g^{(1;1,1,1)}_mu, mu = 0, 1
G111 = {
 0: ser(-1, [(-307, 53084160), (248189, 10616832), (19861423, 8847360), (53650187, 737280), (1952990383, 8847360),
             (-1384556270653, 17694720), (-5992150958009, 1769472), (-36863885478071, 442368),
             (-428314732091503585, 286654464)]),
 1: ser(Fr(-4, 3), [(-67, 8599633920), (621023, 4299816960), (145699391, 1074954240), (-9013190993, 859963392),
             (-4987262966201, 4299816960), (-29007521629433, 537477120), (-779386701680657, 537477120),
             (-56215493359702901, 2149908480), (-49271213570980177, 143327232)]),
}

def pad(s, junk):
    """Extend a 9-term series to NX terms with zeros (junk=0) or with arbitrary values (junk=1): coefficients of
    the final result that change between the two are not determined by the known terms."""
    c = list(s[1]) + [Fr(junk * (7 + 3 * i), 11) for i in range(NX - len(s[1]))]
    return (s[0], c[:NX])

def gc21(x): x %= 6; return min(x, 6 - x)

def anomalous(junk):
    h1 = A.h1; h13 = A.power(h1, 3); h12 = A.power(h1, 2)
    ht20 = {nu: A.add(A.ht2[nu], A.scal(-1, A.mul(pad(GC11[nu], junk), h12))) for nu in (0, 1)}
    an = {}
    for mu in (0, 1):
        terms = [A.scal(2, A.mul(h1, A.mul(pad(GC21[gc21(2 * mu - 3 * nu)], junk), ht20[nu]))) for nu in (0, 1)]
        terms.append(A.mul(pad(G111[mu], junk), h13))
        an[mu] = A.add(*terms)
    return an

def check_I1():
    """AB (H.3a): sum_l (H_l - Gc^{(1;1,1)}_l) theta_l(tau,z) is the weak Jacobi form
    7 E4 E6 (E4 phi01 + E6 phi-21)/(5971968 Delta) - 11/3456 E4 phi-21  (weight 2, index 1).
    Check at z = 0, where phi01 -> 12, phi-21 -> 0:  sum_l (H_l - Gc_l) theta_l(tau,0) = 7*12 E4^2 E6/(5971968 Delta)."""
    th = {}
    for l in (0, 1):                                 # theta_l(tau,0) = sum_{k in Z + l/2} q^{k^2}
        terms = {}
        for j in range(-2 * NX, 2 * NX + 1):
            k = Fr(j, 2)
            if (k - Fr(l, 2)).denominator == 1 and k * k < NX: terms[k * k] = terms.get(k * k, 0) + 1
        off = min(terms); c = [0] * NX
        for e, v in terms.items(): c[int(e - off)] += v
        th[l] = (off, c)
    lhs = A.add(*[A.mul(A.add(A.Hser(l), A.scal(-1, pad(GC11[l], 0))), th[l]) for l in (0, 1)])
    rhs = A.scal(Fr(84, 5971968), A.mul(A.mul(A.power(A.E4, 2), A.E6), A.eta_power(-24)))
    n = 8                                            # orders q^-1 .. q^7 are determined by the 9 known terms
    # equal up to an overall sign (sign convention of AB (H.2))
    ok = all(A.coeff(lhs, -1 + i) == -A.coeff(rhs, -1 + i) for i in range(n))
    return ok, [str(A.coeff(lhs, -1 + i)) for i in range(4)], [str(A.coeff(rhs, -1 + i)) for i in range(4)]

def solve(an, m=1):
    """Same modular basis and polar conditions as h3mock.main(); returns {mu: [(exponent, coefficient(t))]} and the
    modular part as a dict of parameters."""
    vt = {}
    for mu in (0, 1):
        terms = {}
        for j in range(-12 * NX, 12 * NX + 1):
            n = Fr(j, 6)
            if (n - Fr(3, 2) - Fr(mu, 3)).denominator != 1: continue
            e = Fr(3, 2) * n * n
            ph = sp.exp(sp.I * sp.pi * 9 * sp.Rational(n.numerator, n.denominator))
            terms[e] = terms.get(e, 0) + (-sp.I) * ph * sp.Rational(n.numerator, n.denominator)
        off = min(terms); c = [0] * NX
        for e, v in terms.items():
            if e - off < NX: c[int(e - off)] += sp.nsimplify(sp.expand_complex(v))
        vt[mu] = (off, [Fr(int(sp.numer(x)), int(sp.denom(x))) for x in c])
    dvt = {mu: A.serre(vt[mu], Fr(3, 2)) for mu in (0, 1)}
    def Mbasis(w):
        return [A.mul(A.power(A.E4, a), A.power(A.E6, (w - 4 * a) // 6)) for a in range(w // 4 + 1) if (w - 4 * a) % 6 == 0]
    BA, BB = Mbasis(66 + 12 * m), Mbasis(64 + 12 * m)   # eta^{-138-24m}: poles deeper than the Bogomolov bound
    eta = A.eta_power(-138 - 24 * m)
    params = sp.symbols(f"a0:{len(BA)}") + sp.symbols(f"b0:{len(BB)}")
    mod = {}
    for mu in (0, 1):
        pieces = [A.mul(eta, A.mul(f, vt[mu])) for f in BA] + [A.mul(eta, A.mul(f, dvt[mu])) for f in BB]
        off = min(p[0] for p in pieces)
        mod[mu] = (off, [sum(sp.Rational(p[1][int(k - (p[0] - off))].numerator, p[1][int(k - (p[0] - off))].denominator) * c
                             if 0 <= k - (p[0] - off) < NX else 0 for p, c in zip(pieces, params)) for k in range(NX)])
    def h3coef(mu, e):
        m = A.coeff(mod[mu], e); a = A.coeff(an[mu], e)
        return (m if m is not None else 0) + sp.Rational(Fr(a).numerator, Fr(a).denominator)
    eqs = []
    for mu in (0, 1):
        e = min(mod[mu][0], an[mu][0])
        while e < 0:
            eqs.append(sp.Eq(h3coef(mu, e), A.POLAR[mu].get(-e, 0))); e += 1
    sol = sp.solve(eqs, list(params), dict=True)
    assert len(sol) == 1, sol
    sol = sol[0]
    res = {}
    for mu in (0, 1):
        o = min(mod[mu][0], an[mu][0])
        res[mu] = [(o + k, sp.expand(h3coef(mu, o + k).subs(sol))) for k in range(NX - 2)]
    return res, sol, params

def main():
    ok, l, r = check_I1()
    print("check of (I.1) against (H.3a) at z=0:", ok, l, r)
    resB0, solB, params = solve(anomalous(0))
    resB1, _, _ = solve(anomalous(1))
    # first prescription, from h3mock.json
    Ajson = json.load(open(os.path.join(HERE, "results", "h3mock.json")))
    t = A.t
    out = {"note": "h_{3,mu} in the second AB prescription; compared with h3mock.json (first prescription)",
           "check_I1_H3a": ok, "compare": {}, "modular_part_params": {str(k): str(v) for k, v in solB.items()}}
    allok = True
    for mu in (0, 1):
        Amap = {Fr(q0): sp.sympify(v) for q0, v in Ajson["h3"][str(mu)]}
        out["compare"][mu] = []
        for (e, v0), (_, v1) in zip(resB0[mu], resB1[mu]):
            determined = sp.simplify(v0 - v1) == 0
            q0 = -e
            a = Amap.get(q0)
            same = None if (a is None or not determined) else sp.simplify(v0 - a) == 0
            if same is False: allok = False
            out["compare"][mu].append([str(q0), str(v0) if determined else "undetermined", same])
            print(f"mu={mu} qhat0={q0}: B = {v0 if determined else 'undetermined'}   same as first prescription: {same}")
    print("all determined coefficients agree with the first prescription:", allok)
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    json.dump(out, open(os.path.join(HERE, "results", "h3mock_B.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
