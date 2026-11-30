"""Enumerative input for the quintic X_5 (H^3 = 5, c2.H = 50, chi = -200).

* GV invariants: data/x5_gv.json (make_gv.py), complete for degree <= 29 (genus <= 99, from data/one-parameter/GVTables_X5.m of the repository),
  and genus <= 83 for degrees 30..44 (exact HAE table data/quintic_gv_g83_d44.csv).
* PT(Q,m), DT(Q,m): from the GV invariants (cydata.py, msw1.py).
* Omega1(mu, qhat0): rank-1 MSW invariants, h1fun / h1Tab of GVTables_X5.m (AFKPS, arXiv:2301.08066): 90 terms per component
  from h1fun (h1ext.py, data/x5_h1_ext.json), checked against the 30 of h1Tab; Omega1(mu, h1Delta[mu] - n) = h1Tab[mu][n].
* Omega2bar: rank-2 rational MSW invariants -- unknown here (raises Unknown); the theorem script treats them as symbols.
"""
import json, os, sys, re
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cydata

DLO, DHI = 30, int(os.environ.get("DHI", 44))
cydata.CYData(5, 50, -200, os.path.join(HERE, "data", "x5_gv.json"), DLO, DHI, amax=int(os.environ.get("AMAX", 420))).export(globals())
NAME = "X5"
CHID = Fr(KAPPA, 6) + Fr(C2, 12)          # chi(O_D) = 5

_t = open(os.path.join(HERE, "..", "..", "..", "data", "one-parameter", "GVTables_X5.m")).read()
_b = _t[_t.find("h1Tab = {"):]
_b = _b[:_b.find("};")]
H1 = [[int(x) for x in row.replace("\n", "").split(",")] for row in re.findall(r"\{([^{}]*)\}", _b)]
E1 = tuple(Fr(x) for x in re.search(r"h1Delta = \{([^}]*)\}", _t).group(1).split(","))
assert len(H1) == 3 and E1 == (Fr(55, 24), Fr(203, 120), Fr(227, 120))
_ext = os.path.join(HERE, "data", "x5_h1_ext.json")          # h1fun evaluated to 90 terms (h1ext.py), equal to h1Tab on its 30
if os.path.exists(_ext):
    _H = json.load(open(_ext))
    assert all(_H[mu][:len(H1[mu])] == H1[mu] for mu in range(3))
    H1 = _H


def Omega1(mu, qhat0):
    mu %= 5; mu = min(mu, 5 - mu)
    n = E1[mu] - Fr(qhat0)
    assert n.denominator == 1, ("Om1", mu, qhat0)
    n = int(n)
    if n < 0: return 0
    if n >= len(H1[mu]): raise Unknown((f"Om1[qh={qhat0},mu={mu}]",))
    return H1[mu][n]


def Omega2bar(mu, qhat0):
    raise Unknown((f"Om2[qh={qhat0},mu={mu}]",))


def castelnuovo_(Q): return castelnuovo(Q)


if __name__ == "__main__":
    print("PT(1,m):", [PT(1, m) for m in range(-1, 4)])
    print("Omega1:", [[Omega1(mu, E1[mu] - k) for k in range(4)] for mu in range(3)])
