"""Enumerative input common to the one-parameter threefolds (here x10data.py): PT and DT invariants from the GV
invariants, Castelnuovo bound, and generating series of rank-0 (D4-D2-D0) invariants given by their q-expansion.

CYData(kappa, c2, chi, gvfile, dlo, dhi) exposes castelnuovo, model, PT, PT_from_GV, macmahon_chi, DT, PT_EXTRA;
the data modules re-export them as module attributes (the engine only uses those names).
"""
import json, math, os, sys
from fractions import Fraction as Fr
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


class Unknown(Exception):
    pass


class CYData:
    def __init__(self, kappa, c2, chi, gvfile, dlo, dhi, amax=260, gv_extra=None):
        self.KAPPA, self.C2, self.CHI = kappa, c2, chi
        self.gv_extra = gv_extra    # json file with {"gv": {"Q,g": n}}: further GV invariants of degree DLO..DHI (not used here)
        self.gvfile, self.DLO, self.DHI = gvfile, dlo, dhi
        self.AMAX = amax            # largest power of q kept in the plethystic exponential (PT(Q,m) for m <~ amax-110)
        self.PT_EXTRA = {}          # PT(Q,m) for Q >= DLO determined by wall-crossing, filled at run time
        self._model = None
        self.PT = lru_cache(None)(self._PT)
        self.DT = lru_cache(None)(self._DT)
        self.macmahon_chi = lru_cache(None)(self._macmahon_chi)

    def castelnuovo(self, Q):
        """C(Q): PT(Q,m) = DT(Q,m) = 0 unless m >= -C(Q) (AFKPS Theorem 2)."""
        K = self.KAPPA
        if Q <= 0: return 0
        if Q < K: return math.floor(Fr(2 * Q * Q, 3 * K) + Fr(Q, 3))
        return math.floor(Fr(Q * Q, 2 * K) + Fr(Q, 2))

    def model(self):
        if self._model is None:
            from msw1 import Model
            T = json.load(open(self.gvfile))
            DLO, DHI = self.DLO, self.DHI
            GV = [[(T[g][d] if T[g][d] is not None else 0) for d in range(DLO - 1)] + [0] * 80 for g in range(len(T))]
            self._model = Model(GV, self.KAPPA, self.C2, self.CHI, DLO=DLO, DZ=DHI, AMAX=self.AMAX)
            # known GV invariants of degree DLO..DHI (the table is incomplete there)
            for d in range(DLO, DHI + 1):
                for g in range(len(T)):
                    if T[g][d - 1] is not None: self._model.hv[(d, g)] = T[g][d - 1]
            # further GV invariants determined by wall-crossing (gv_extra; not used here), unless NO_GV_EXTRA is set
            if self.gv_extra and os.path.exists(self.gv_extra) and not os.environ.get("NO_GV_EXTRA"):
                for k, v in json.load(open(self.gv_extra)).get("gv", {}).items():
                    Q, g = map(int, k.split(","))
                    if (Q, g) not in self._model.hv and Fr(v).denominator == 1: self._model.hv[(Q, g)] = int(v)
        return self._model

    def _PT(self, Q, m):
        if Q < 0: return 0
        if Q == 0: return 1 if m == 0 else 0
        if m < -self.castelnuovo(Q): return 0
        if Q >= self.DLO:
            if (Q, m) in self.PT_EXTRA: return self.PT_EXTRA[(Q, m)]
            if Q <= self.DHI:
                try:
                    return int(self.model().PT_GV(Q, m))
                except KeyError:
                    pass
            raise Unknown(("PT", Q, m))
        return int(self.model().PT_GV(Q, m))

    def PT_from_GV(self, Q, m):
        """PT from the GV table only (None if it needs an unknown GV invariant)."""
        try:
            return int(self.model().PT_GV(Q, m))
        except KeyError:
            return None

    def _macmahon_chi(self, N):
        """coefficients of M(-q)^chi up to q^N."""
        c = [Fr(0)] * (N + 1); c[0] = Fr(1)
        # log M(-q)^chi = chi * sum_n n * (-log(1-(-q)^n)) = chi sum_n n sum_k (-q)^{nk}/k
        lg = [Fr(0)] * (N + 1)
        for n in range(1, N + 1):
            for k in range(1, N // n + 1):
                lg[n * k] += Fr(self.CHI * n * (-1) ** (n * k), k)
        for j in range(1, N + 1):
            c[j] = sum(i * lg[i] * c[j - i] for i in range(1, j + 1)) / j
        assert all(x.denominator == 1 for x in c)
        return tuple(int(x) for x in c)

    def _DT(self, Q, m):
        if Q < 0: return 0
        lo = -self.castelnuovo(Q)
        if m < lo: return 0
        M = self.macmahon_chi(m - lo)
        try:
            return sum(M[k] * self.PT(Q, m - k) for k in range(0, m - lo + 1))
        except Unknown:
            raise Unknown(("DT", Q, m))

    def export(self, ns):
        """copy the public interface into a module namespace."""
        for k in ("KAPPA", "C2", "CHI", "DLO", "DHI", "PT_EXTRA", "castelnuovo", "model", "PT", "PT_from_GV",
                  "macmahon_chi", "DT"):
            ns[k] = getattr(self, k)
        ns["Unknown"] = Unknown


def parse_qseries(text):
    """'a0 + a1 q + a2 q^2 + ...' (Mathematica InputForm) -> list of integer coefficients."""
    import re
    t = text.replace("\n", "").replace(" ", "")
    out = {}
    for m in re.finditer(r'([+-]?\d+)(?:\*?q(?:\^(\d+))?)?(?=[+-]|$)', t):
        coef = int(m.group(1))
        tail = t[m.end(1):m.end()]
        k = 0 if "q" not in tail else (int(m.group(2)) if m.group(2) else 1)
        out[k] = coef
    return [out.get(k, 0) for k in range(max(out) + 1)]
