"""
Pandharipande-Thomas invariants from Gopakumar-Vafa invariants, via the plethystic form of the PT/GV
(MNOP) relation, eq. (3.6) of Alexandrov, Feyzbakhsh, Klemm, Pioline, Schimannek, "Quantum geometry,
stability and modularity" (arXiv:2301.08066):

    Z_PT(y, q) = sum_{Q, m} PT(Q, m) y^Q q^m = PE[ f ](-q, y),
    f(x, y)    = sum_{Q>0} sum_{g>=0} (-1)^(g+1) GV_g(Q) (1 - x)^(2g-2) x^(1-g) y^Q,
    PE[f](x, y) = exp( sum_{k>=1} f(x^k, y^k) / k ).

PT(Q, m) vanishes unless m >= -C(Q), C(Q) = floor(Q^2/(2 kappa) + Q/2) (eq. (2.65) there; for 0 < Q < kappa the
bound is even stronger, C(Q) = floor(2Q^2/(3 kappa) + Q/3), eq. (2.66)), i.e. m >= 1 - g_C(Q) where
g_C(Q) = floor(1 + Q/2 + Q^2/(2 kappa)) is the Castelnuovo (Hodge) bound on the genus of GV_g(Q).

The script reads the GV table of a GVTables_*.m file (GVTab[[g+1, d]] = GV_g(d); one geometry per file) and appends
to the file the table

    PTTab[[i, 1]] = C(d),   PTTab[[i, j]] = PT(d, m)   with   d = i - 1,   m = j - 2 - C(d)   (j >= 2),

where C(d) = floor(d^2/(2 kappa) + d/2): row i = 1 is the degree d = 0 (PT(0, 0) = 1), the first column holds the
Castelnuovo bound C(d) and the second column the invariant at the bound, PT(d, -C(d)).  Only degrees d with
g_C(d) <= gmax (the highest genus in the GV table) are included: for these all GV invariants entering PT(d, m)
are known, so that every entry is exact.  For larger d the first columns PT(d, -C(d)), ... are controlled by the
unknown GV_g(d), g > gmax.  The rank-one Donaldson-Thomas invariants follow from the DT/PT relation, eq. (2.68),

    Z_DT(y, q) = M(-q)^chi Z_PT(y, q),      M(q) = prod_{k>0} (1 - q^k)^(-k),

i.e. DT(d, m) = sum_{m'} PT(d, m') [q^(m-m')] M(-q)^chi; they are appended as DTTab in the same layout,
with accessors PTwrap[d, m], DTwrap[d, m].
A previously appended PT/DT block is replaced.  The classical data are read from the definitions
"chi = ...; kappa = ...; c2 = ...;" preceding GVTab in the file (older files with two tables GVTabNAME are still
read, with kappaNAME, c2NAME and the outputs PTTabNAME, DTTabNAME); --classical writes/updates these definitions, export_mathematica.py writes
them from models.py.

usage: python3 gv_to_pt.py GVTables_X.m [--classical chi:kappa,c2[:kappa,c2]] [--cols J] [--no-append] [--check]
   --classical  write the definitions of chi, kappa (= H^3) and c2 (= c2.H) before the GV tables (one kappa,c2 pair
             per table, in order)
   --cols J  number of columns (default: C(dfull) + 3, so that m reaches 1 at the largest degree dfull)
   --no-append  only print a summary (and the checks), do not modify the file
   --check   also recompute PT from the product formula (3.5) at low degree and compare
   --selftest   check the quintic values PT(1,1) = 2875, PT(1,2) = -5750, PT(2,1) = 609250
"""
import sys, re, ast, os
from math import comb
from flint import fmpq_poly, fmpq

PT_BEGIN = "(* ---- Pandharipande-Thomas invariants (appended by gv_to_pt.py) ---- *)"
PT_END = "(* ---- end of PT invariants ---- *)"
CLASSICAL_TAG = "(* Euler number chi, H^3 = kappa, c2.H = c2 *)"


# ---------------------------------------------------------------- bounds
def castelnuovo_C(Q, kappa, strong=True):
    """PT(Q, m) = 0 unless m >= -C(Q): C(Q) = floor(Q^2/(2k) + Q/2); for 0 < Q < k the stronger (2.66)."""
    if strong and 0 < Q < kappa:
        return (2 * Q * Q * 3 + Q * 3 * kappa) // (9 * kappa)      # floor(2Q^2/(3k) + Q/3)
    return (Q * Q + Q * kappa) // (2 * kappa)                      # floor(Q^2/(2k) + Q/2)


def gC(Q, kappa):
    """Castelnuovo bound on the genus: GV_g(Q) = 0 unless g <= g_C(Q) = floor(1 + Q/2 + Q^2/(2 kappa))."""
    return 1 + castelnuovo_C(Q, kappa, strong=False)


# ---------------------------------------------------------------- Laurent polynomials in x, truncated at x^N
INF = 10 ** 9


class Laur:
    """x^lo * P(x), P an fmpq_poly; all terms of degree > N are dropped.  prec = the largest degree up to which
    the coefficients are guaranteed exact (INF for a polynomial); products with negative powers lose precision."""
    __slots__ = ("lo", "P", "N", "prec")

    def __init__(self, lo, P, N, prec=None):
        self.lo, self.P, self.N = lo, P, N
        self.prec = N if prec is None else min(prec, N) if prec < INF else prec
        self._trim()

    def _trim(self):
        c = self.P.coeffs()
        top = self.N - self.lo
        if len(c) - 1 > top:
            c = c[:top + 1]
        i = 0
        while i < len(c) and c[i] == 0:
            i += 1
        if i == len(c):
            self.lo, self.P = 0, fmpq_poly([])
        elif i:
            self.lo, self.P = self.lo + i, fmpq_poly(c[i:])
        else:
            self.P = fmpq_poly(c)

    @staticmethod
    def zero(N):
        return Laur(0, fmpq_poly([]), N, INF)

    @staticmethod
    def one(N):
        return Laur(0, fmpq_poly([1]), N, INF)

    def __add__(self, o):
        lo = min(self.lo, o.lo)
        a = self.P * fmpq_poly([0] * (self.lo - lo) + [1])
        b = o.P * fmpq_poly([0] * (o.lo - lo) + [1])
        return Laur(lo, a + b, self.N, min(self.prec, o.prec))

    def __mul__(self, o):
        # coefficient n of the product needs self up to n - o.lo and o up to n - self.lo
        if self.P.degree() < 0 or o.P.degree() < 0:
            return Laur.zero(self.N)
        prec = min(self.prec + o.lo if self.prec < INF else INF, o.prec + self.lo if o.prec < INF else INF)
        return Laur(self.lo + o.lo, self.P * o.P, self.N, prec)

    def scale(self, c):
        return Laur(self.lo, self.P * fmpq(c), self.N, self.prec)

    def subs_power(self, k):
        """x -> x^k."""
        c = self.P.coeffs()
        new = []
        for a in c:
            new.append(a)
            new.extend([0] * (k - 1))
        return Laur(self.lo * k, fmpq_poly(new), self.N, INF if self.prec >= INF else k * self.prec + k - 1)

    def coeff(self, n):
        i = n - self.lo
        c = self.P.coeffs()
        return c[i] if 0 <= i < len(c) else fmpq(0)

    def lowest(self):
        return None if self.P.degree() < 0 else self.lo


# ---------------------------------------------------------------- the PT/GV relation
def gv_term(g, N):
    """(1 - x)^(2g-2) x^(1-g) as a Laurent polynomial truncated at x^N (for g = 0: sum_{j>=1} j x^j)."""
    if g == 0:
        return Laur(1, fmpq_poly([j for j in range(1, N + 1)]), N)
    return Laur(1 - g, fmpq_poly([(-1) ** l * comb(2 * g - 2, l) for l in range(2 * g - 1)]), N, INF)


def pt_from_gv(gv, kappa, dmax, N):
    """gv[g][d] (g = 0..gT, d = 1..D), D >= dmax.  Returns {Q: {m: PT(Q, m)}} for Q <= dmax and m <= N
    (all PT(Q, m), m <= N, are returned; they are exact if all GV_g(Q') with Q' <= Q, g <= g_C(Q') are in gv)."""
    gT = len(gv) - 1
    Nout = N
    # the x-powers of all intermediate series are >= -Cmax; products with negative powers cost precision,
    # so work at a higher truncation and verify the tracked precision at the end
    N = Nout + max(castelnuovo_C(Q, kappa, strong=False) for Q in range(1, dmax + 1)) + 2
    terms = {g: gv_term(g, N) for g in range(gT + 1)}
    # f_Q(x) = sum_g (-1)^(g+1) GV_g(Q) (1-x)^(2g-2) x^(1-g)
    f = {}
    for Q in range(1, dmax + 1):
        s = Laur.zero(N)
        for g in range(gT + 1):
            c = gv[g][Q - 1]
            if c:
                s = s + terms[g].scale((-1) ** (g + 1) * c)
        f[Q] = s
    # F = sum_k f(x^k, y^k)/k, coefficient of y^Q
    F = {}
    for Q in range(1, dmax + 1):
        s = Laur.zero(N)
        for k in range(1, Q + 1):
            if Q % k == 0:
                s = s + f[Q // k].subs_power(k).scale(fmpq(1, k))
        F[Q] = s
    # Z = exp(F):  Q Z_Q = sum_{j=1}^{Q} j F_j Z_{Q-j}
    Z = {0: Laur.one(N)}
    for Q in range(1, dmax + 1):
        s = Laur.zero(N)
        for j in range(1, Q + 1):
            s = s + (F[j] * Z[Q - j]).scale(j)
        Z[Q] = s.scale(fmpq(1, Q))
    # PT(Q, m) = (-1)^m [x^m] Z_Q
    PT = {}
    for Q in range(1, dmax + 1):
        z = Z[Q]
        if z.prec < Nout:
            raise RuntimeError("internal precision loss: Z_%d exact only up to x^%d < %d" % (Q, z.prec, Nout))
        PT[Q] = {}
        if z.lowest() is None:
            continue
        for i, c in enumerate(z.P.coeffs()):
            m = z.lo + i
            if c != 0 and m <= Nout:
                assert c.q == 1, "non-integer PT(%d, %d) = %s" % (Q, m, c)
                PT[Q][m] = int(c.p) * (-1 if m % 2 else 1)
    return PT


def pt_product_formula(gv, kappa, dmax, N):
    """Independent (slow) evaluation from the product form (3.5), with x = -q; for checking only."""
    gT = len(gv) - 1
    Nout = N
    L = -max(castelnuovo_C(Q, kappa, strong=False) for Q in range(1, dmax + 1)) - 2   # lowest power expected
    N = Nout - 2 * L
    Zy = [Laur.one(N)] + [Laur.zero(N) for _ in range(dmax)]

    def mul_factor(a, Q, e):
        """multiply Zy by (1 - x^a y^Q)^e  (a any integer, e any integer; series in y truncated at dmax)."""
        nonlocal Zy
        new = [Laur.zero(N) for _ in range(dmax + 1)]
        jmax = dmax // Q
        for j in range(jmax + 1):
            # binom(e, j) (-1)^j x^(a j) y^(Q j)
            b = 1
            for i in range(j):
                b = b * (e - i) // (i + 1)
            coef = b * (-1) ** j
            if coef == 0:
                continue
            mono = Laur(a * j, fmpq_poly([coef]), N, INF)
            for d in range(dmax + 1 - Q * j):
                if Zy[d].lowest() is not None:
                    new[d + Q * j] = new[d + Q * j] + Zy[d] * mono
        Zy = new

    for Q in range(1, dmax + 1):
        g0 = gv[0][Q - 1]
        if g0:
            for k in range(1, N - L + 1):
                mul_factor(k, Q, k * g0)
        for g in range(1, gT + 1):
            c = gv[g][Q - 1]
            if not c:
                continue
            for l in range(2 * g - 1):
                mul_factor(g - l - 1, Q, (-1) ** (g + l) * comb(2 * g - 2, l) * c)
    PT = {}
    for Q in range(1, dmax + 1):
        z = Zy[Q]
        PT[Q] = {}
        if z.lowest() is None:
            continue
        for i, c in enumerate(z.P.coeffs()):
            m = z.lo + i
            if c != 0 and m <= Nout:
                PT[Q][m] = int(c.p) * (-1 if m % 2 else 1)
    return PT


# ---------------------------------------------------------------- DT/PT relation
def macmahon_coeffs(chi, N):
    """[q^n] M(-q)^chi for n = 0..N, M(q) = prod_{k>0} (1 - q^k)^(-k)."""
    c = [0] * (N + 1)
    c[0] = 1
    for k in range(1, N + 1):
        e = -k * chi                              # (1 - (-q)^k)^e
        # multiply c by sum_j binom(e, j) (-1)^j (-q)^(k j) = sum_j binom(e, j) (-1)^(j + k j) q^(k j)
        new = c[:]
        b = 1
        j = 0
        while True:
            j += 1
            b = b * (e - j + 1) // j
            if k * j > N:
                break
            coef = b * (-1) ** (j + k * j)
            if coef:
                for n in range(k * j, N + 1):
                    new[n] += coef * c[n - k * j]
        c = new
    return c


def dt_from_pt(PT, chi, N):
    """DT(d, m) = sum_{m'} PT(d, m') M_chi(m - m') for m <= N."""
    M = macmahon_coeffs(chi, N - min(min(p) for p in PT.values() if p))
    DT = {}
    for d, p in PT.items():
        DT[d] = {}
        for m in range(min(p) if p else 0, N + 1):
            v = sum(c * M[m - mp] for mp, c in p.items() if mp <= m)
            if v:
                DT[d][m] = v
    return DT


# ---------------------------------------------------------------- tables
def pt_table(gv, kappa, cols=None, verbose=True, name=""):
    """Table T[d][0] = C(d), T[d][j-1] = PT(d, j - 2 - C(d)) for d = 0..dfull and j = 2..cols."""
    gT = len(gv) - 1
    D = len(gv[0])
    dfull = max([d for d in range(1, D + 1) if gC(d, kappa) <= gT] or [0])
    if dfull == 0:
        raise RuntimeError("%s: no degree d with g_C(d) <= gmax = %d" % (name, gT))
    C = lambda d: castelnuovo_C(d, kappa, strong=False)
    if cols is None:
        cols = C(dfull) + 3
    N = max(cols - 2 - C(d) for d in range(0, dfull + 1))
    PT = pt_from_gv(gv, kappa, dfull, N)
    PT[0] = {0: 1}
    # Castelnuovo bounds (a consistency check of the GV data)
    for Q in range(1, dfull + 1):
        if PT[Q]:
            mlow = min(PT[Q])
            for strong in (False, True):
                if mlow < -castelnuovo_C(Q, kappa, strong):
                    print("WARNING %s: PT(%d, %d) != 0 violates the %s Castelnuovo bound m >= %d"
                          % (name, Q, mlow, "strong" if strong else "", -castelnuovo_C(Q, kappa, strong)))
    T = layout(PT, kappa, dfull, cols)
    if verbose:
        print("%s: kappa = %d, GV known for g <= %d, d <= %d; PT table for d <= %d (g_C(%d) = %d), %d columns"
              % (name, kappa, gT, D, dfull, dfull, gC(dfull, kappa), cols))
    return T, dfull, cols, PT


def layout(inv, kappa, dfull, cols):
    """[[C(d), inv(d, -C(d)), inv(d, 1 - C(d)), ...] for d = 0..dfull]."""
    C = lambda d: castelnuovo_C(d, kappa, strong=False)
    return [[C(d)] + [inv[d].get(j - 2 - C(d), 0) for j in range(2, cols + 1)] for d in range(0, dfull + 1)]


def format_block(name, kappa, T, dfull, cols, gT, D, chi=None, TD=None):
    pname = name.replace("GVTab", "PTTab", 1)
    fname = name.replace("GVTab", "PTwrap", 1)
    lines = [
        "(* Pandharipande-Thomas invariants PT(d, m) computed from %s via the PT/GV (MNOP) relation" % name,
        "   Z_PT(y,q) = Sum PT(d,m) y^d q^m = PE[ Sum_{d,g} (-1)^(g+1) GV_g(d) (1-x)^(2g-2) x^(1-g) y^d ](x -> -q, y),",
        "   PE[f](x,y) = Exp[Sum_{k>=1} f(x^k,y^k)/k]  (eq. (3.6) of Alexandrov-Feyzbakhsh-Klemm-Pioline-Schimannek,",
        "   \"Quantum geometry, stability and modularity\", arXiv:2301.08066).",
        "   Rows: degree d = 0, 1, ..., %d (row index i = d + 1);  columns: j = 1, ..., %d;  kappa = H^3 = %d;" % (dfull, cols, kappa),
        "   %s[[i, 1]] = C(d) = Floor[d^2/(2 kappa) + d/2]  (PT(d, m) = 0 unless m >= -C(d), eq. (2.65) there)," % pname,
        "   %s[[i, j]] = PT(d, m)  with  m = j - 2 - C(d)  for j >= 2  (the second column is the value at the bound)." % pname,
        "   Degrees are restricted to gC(d) = 1 + C(d) <= %d (the highest genus in %s), for which all GV invariants" % (gT, name),
        "   entering PT(d, m) are known; every entry is then exact.  %s[d, m] gives PT(d, m) (0 below the bound). *)" % fname,
    ]
    body = ",\n  ".join("{" + ", ".join(str(v) for v in row) + "}" for row in T)
    lines.append("%s = {\n  %s\n};" % (pname, body))
    lines.append("%s[d_Integer, m_Integer] := With[{j = m + 2 + Floor[d^2/(2*%d) + d/2]}, If[j < 2, 0, %s[[d + 1, j]]]];"
                 % (fname, kappa, pname))
    lines.append("(* %s: degree 0..%d, columns 1..%d (m = -C(d) .. %d - C(d)) *)" % (pname, dfull, cols, cols - 2))
    if TD is not None:
        dname = name.replace("GVTab", "DTTab", 1)
        dfname = name.replace("GVTab", "DTwrap", 1)
        lines += [
            "(* Rank-one Donaldson-Thomas invariants DT(d, m) from the DT/PT relation Z_DT(y,q) = M(-q)^chi Z_PT(y,q),",
            "   M(q) = Product[(1 - q^k)^(-k), k >= 1], chi = %d (eq. (2.68) of the same paper): same layout as %s," % (chi, pname),
            "   %s[[i, 1]] = C(d), %s[[i, j]] = DT(d, m) with d = i - 1, m = j - 2 - C(d);  %s[d, m] gives DT(d, m). *)"
            % (dname, dname, dfname),
        ]
        body = ",\n  ".join("{" + ", ".join(str(v) for v in row) + "}" for row in TD)
        lines.append("%s = {\n  %s\n};" % (dname, body))
        lines.append("%s[d_Integer, m_Integer] := With[{j = m + 2 + Floor[d^2/(2*%d) + d/2]}, If[j < 2, 0, %s[[d + 1, j]]]];"
                     % (dfname, kappa, dname))
        lines.append("(* %s: degree 0..%d, columns 1..%d (m = -C(d) .. %d - C(d)) *)" % (dname, dfull, cols, cols - 2))
    return "\n".join(lines)


def parse_gv_file(path):
    txt = open(path).read()
    head = txt.split("\n", 1)[0]
    kappas = [int(k) for k in re.findall(r"H\^3\s*=\s*(\d+)", head)]
    tabs = []
    for mo in re.finditer(r"^(GVTab\w*)\s*=\s*(\{.*?^\});", txt, re.S | re.M):
        name = mo.group(1)
        data = ast.literal_eval(mo.group(2).replace("{", "[").replace("}", "]"))
        tabs.append((name, data))
    return txt, kappas, tabs


def classical_data(txt, name):
    """(chi, kappa, c2) for the table GVTabNAME from the definitions preceding it (None when absent)."""
    head = txt[:txt.find(name)] if name in txt else txt
    defs = {k: int(v) for k, v in re.findall(r"\b(chi\w*|kappa\w*|c2\w*)\s*=\s*(-?\d+)\s*;", head)}
    suf = name.replace("GVTab", "", 1)
    pick = lambda base: defs.get(base + suf, defs.get(base))
    return pick("chi"), pick("kappa"), pick("c2")


def classical_line(chi, items):
    """items = [(suffix, kappa, c2)]; plain names for a single table, suffixed names otherwise."""
    parts = ["chi = %d;" % chi]
    for suf, kappa, c2 in items:
        sfx = suf if len(items) > 1 else ""
        parts.append("kappa%s = %d; c2%s = %d;" % (sfx, kappa, sfx, c2))
    return " ".join(parts) + "  " + CLASSICAL_TAG


def write_classical(path, chi, items):
    """Insert (or replace) the definitions line right before the first GV table."""
    txt = open(path).read()
    lines = txt.split("\n")
    lines = [l for l in lines if CLASSICAL_TAG not in l]
    for i, l in enumerate(lines):
        if re.match(r"^GVTab\w*\s*=", l):
            lines.insert(i, classical_line(chi, items))
            break
    else:
        raise RuntimeError("no GVTab* table in %s" % path)
    open(path, "w").write("\n".join(lines))


def append_pt_tables(path, cols=None, append=True, check=False, verbose=True):
    txt, kfile, tabs = parse_gv_file(path)
    if not tabs:
        raise RuntimeError("no GVTab* table found in %s" % path)
    blocks = []
    for it, (name, gv) in enumerate(tabs):
        chi, kappa, c2 = classical_data(txt, name)
        if kappa is None:
            if len(kfile) != len(tabs):
                raise RuntimeError("%s: no definition of kappa for %s (use --classical)" % (path, name))
            kappa = kfile[it]
        T, dfull, ncols, PT = pt_table(gv, kappa, cols, verbose, name)
        TD = None
        if chi is None:
            print("  no definition of chi for %s: DT table skipped (use --classical)" % name)
        else:
            N = max(ncols - 2 - castelnuovo_C(d, kappa, strong=False) for d in range(0, dfull + 1))
            TD = layout(dt_from_pt(PT, chi, N), kappa, dfull, ncols)
        if check:
            dchk = min(dfull, 8)
            N = max(ncols - 2 - castelnuovo_C(d, kappa, strong=False) for d in range(1, dchk + 1))
            PT2 = pt_product_formula(gv, kappa, dchk, N)
            bad = [(Q, m) for Q in range(1, dchk + 1) for m in set(PT[Q]) | set(PT2[Q])
                   if m <= N and PT[Q].get(m, 0) != PT2[Q].get(m, 0)]
            print("  check against the product formula (3.5) for d <= %d, m <= %d: %s"
                  % (dchk, N, "OK" if not bad else "MISMATCH at %s" % bad[:10]))
            if bad:
                raise RuntimeError("PT/GV cross-check failed")
        blocks.append(format_block(name, kappa, T, dfull, ncols, len(gv) - 1, len(gv[0]), chi, TD))
    if append:
        i = txt.find(PT_BEGIN)
        if i >= 0:
            j = txt.find(PT_END, i)
            txt = txt[:i].rstrip("\n") + "\n" + (txt[j + len(PT_END):].lstrip("\n") if j >= 0 else "")
        txt = txt.rstrip("\n") + "\n" + PT_BEGIN + "\n" + "\n".join(blocks) + "\n" + PT_END + "\n"
        open(path, "w").write(txt)
        if verbose:
            print("appended %s to %s" % (", ".join(t[0].replace("GVTab", "PTTab", 1) + (", " + t[0].replace("GVTab", "DTTab", 1) if TD is not None else "") for t in tabs), path))
    return blocks


def selftest():
    gv = [[2875, 609250, 317206375], [0, 0, 609250], [0, 0, 0]]        # quintic, g = 0..2, d = 1..3
    PT = pt_from_gv(gv, 5, 3, 6)
    exp = {(1, 1): 2875, (1, 2): -5750, (1, 3): 8625, (2, 1): 609250, (3, 0): 609250}
    for (Q, m), v in exp.items():
        assert PT[Q].get(m, 0) == v, ((Q, m), PT[Q].get(m, 0), v)
    PT2 = pt_product_formula(gv, 5, 3, 6)
    for Q in PT:
        for m in set(PT[Q]) | set(PT2[Q]):
            if m <= 6:
                assert PT[Q].get(m, 0) == PT2[Q].get(m, 0), (Q, m, PT[Q].get(m), PT2[Q].get(m))
    print("selftest OK:", {k: PT[k[0]][k[1]] for k in exp})


if __name__ == "__main__":
    args = sys.argv[1:]
    if "--selftest" in args:
        selftest()
        args.remove("--selftest")
        if not args:
            sys.exit(0)
    classical = cols = None
    if "--classical" in args:
        i = args.index("--classical")
        f = args[i + 1].split(":")
        classical = (int(f[0]), [tuple(int(v) for v in p.split(",")) for p in f[1:]])
        del args[i:i + 2]
    if "--cols" in args:
        i = args.index("--cols")
        cols = int(args[i + 1])
        del args[i:i + 2]
    append = "--no-append" not in args
    check = "--check" in args
    files = [a for a in args if not a.startswith("--")]
    if not files:
        print(__doc__)
        sys.exit(1)
    for path in files:
        if classical is not None:
            txt, _, tabs = parse_gv_file(path)
            chi, pairs = classical
            if len(pairs) != len(tabs):
                raise RuntimeError("--classical: %d (kappa, c2) pairs for %d tables" % (len(pairs), len(tabs)))
            write_classical(path, chi, [(t[0].replace("GVTab", "", 1), k, c) for t, (k, c) in zip(tabs, pairs)])
        append_pt_tables(path, cols, append, check)
