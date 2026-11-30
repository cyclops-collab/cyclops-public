"""Extend h_1 of the quintic beyond the 30 stored coefficients: evaluate h1fun of GVTables_X5.m (AFKPS) with the
weight-3/2 theta series of its header, check against h1Tab, write data/x5_h1_ext.json (N terms per component)."""
import re, sys, os, json
from fractions import Fraction as Fr
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr, standard_transformations, implicit_multiplication, convert_xor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import mockk
t = open(os.path.join(HERE, '..', '..', '..', 'data', 'one-parameter', 'GVTables_X5.m')).read()
h1fun = re.search(r'h1fun = (.*?);\n', t, re.S).group(1).replace('DTh[0]', 'D0').replace('DTh[1]', 'D1').replace('DTh[2]', 'D2')
_b = t[t.find("h1Tab = {"):]; _b = _b[:_b.find("};")]
H1 = [[int(x) for x in row.replace("\n", "").split(",")] for row in re.findall(r"\{([^{}]*)\}", _b)]
E1 = [Fr(x) for x in re.search(r"h1Delta = \{([^}]*)\}", t).group(1).split(",")]
N = int(sys.argv[1]) if len(sys.argv) > 1 else 90
S = mockk.Series(N + 6)
def theta32(mu, kap=5):
    n0 = Fr(mu, kap) + Fr(1, 2); terms = {}
    K = int(2 * (S.N + 2) ** 0.5) + 4
    for k in range(-K, K + 1):
        n = n0 + k; e = Fr(kap, 2) * n * n; s = kap * n - Fr(1, 2)
        terms[e] = terms.get(e, 0) + kap * n * (-1) ** (int(s) % 2)
    off = min(terms); c = [Fr(0)] * S.N
    for e, v in terms.items():
        if e - off < S.N: c[int(e - off)] += v
    return (off, c)
ex = sp.expand(parse_expr(h1fun, transformations=standard_transformations + (implicit_multiplication, convert_xor)))
e4, e6, Eta = sp.symbols('e4 e6 Eta')
out = []
for mu in range(3):
    th = [theta32(mu)]
    for l in (1, 2): th.append(S.serre(th[-1], Fr(3, 2) + 2 * (l - 1)))
    tot = None
    for term in sp.Add.make_args(ex):
        c, rest = term.as_coeff_Mul(); pw = rest.as_powers_dict()
        l = [int(str(k)[1]) for k in pw if str(k).startswith('D')][0]
        f = S.mul(S.mul(S.power(S.E4, int(pw.get(e4, 0))), S.power(S.E6, int(pw.get(e6, 0)))), th[l])
        f = S.mul(f, S.eta_power(int(pw.get(Eta, 0)))); f = S.scal(Fr(int(c.p), int(c.q)), f)
        tot = f if tot is None else S.add(tot, f)
    off, c = tot
    k = -E1[mu] - off; assert k.denominator == 1 and k >= 0; k = int(k)
    assert all(x == 0 for x in c[:k]) and all(x.denominator == 1 for x in c[k:k + N])
    cc = [int(x) for x in c[k:k + N]]
    assert cc[:len(H1[mu])] == H1[mu], mu
    out.append(cc)
json.dump(out, open(os.path.join(HERE, 'data', 'x5_h1_ext.json'), 'w'))
print("h1fun reproduces h1Tab (30 terms per component); stored", [len(x) for x in out], "terms")
