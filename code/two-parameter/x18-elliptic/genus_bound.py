"""Conjectured genus bound ("Castelnuovo/Hodge" analogue) for X_18(1,1,1,6,9) -> P^2, checked on GVTables_X18.m.

A curve of class beta = (d1, d2) (d1 = J1.C fiber degree, d2 = J2.C base degree), d2 >= 1, maps with degree a onto a
plane curve B of degree b, d2 = a b, and lies in the elliptic surface S = pi^-1(B), with sigma = E|_S, f the fiber:
  sigma^2 = -3b, sigma.f = 1, f^2 = 0, K_S = b^2 f, C = a sigma + d1 f + C_perp (C_perp^2 <= 0, Hodge index), so
  2g - 2 <= C^2 + K_S.C = -3 a^2 b + 2 a d1 + a b^2:
      g_max(d1, d2) = max_{a | d2} [ 1 + a d1 + a b (b - 3a)/2 ],  b = d2/a;   g_max(d1, 0) = 1 (elliptic fibers).
Conjecture: n^g_beta = 0 for g > g_max(beta), and n^{g_max}_beta = (-1)^dim e(M) when M = (linear system on S) x
(space of base curves) is the full moduli space.
"""
import json, subprocess, os, sys, tempfile
TAB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "data", "two-parameter", "GVTables_X18.m")


def gmax(d1, d2):
    if d2 == 0:
        return 1 if d1 > 0 else None
    return max(1 + a * d1 + (a * (d2 // a) * (d2 // a - 3 * a)) // 2 for a in range(1, d2 + 1) if d2 % a == 0)


def load():
    js = os.path.join(tempfile.gettempdir(), "x18_gv_%d.json" % os.getpid())
    code = 'Get["%s"]; Export["%s", Map[ToString, GVTab, {3}], "JSON"];' % (TAB, js)
    subprocess.run(["wolframscript", "-code", code], check=True, capture_output=True)
    T = json.load(open(js)); os.remove(js)
    return T


if __name__ == "__main__":
    T = load()
    G, N = len(T), len(T[0])
    bad = []
    for d1 in range(N):
        for d2 in range(N):
            if (d1, d2) == (0, 0):
                continue
            gs = [g for g in range(G) if T[g][d1][d2] != "0"]
            go, gc = max(gs), gmax(d1, d2)
            if (go < G - 1 and go != gc) or (go == G - 1 and gc < G - 1):
                bad.append(((d1, d2), go, gc))
    print("classes checked: %d, genera 0..%d; disagreements: %s" % (N * N - 1, G - 1, bad))
    print("KKV top-genus check, base degree 1 (lines x P^d1): n^{d1}_(d1,1) = (-1)^d1 3(d1+1):",
          all(int(T[d1][d1][1]) == (-1) ** d1 * 3 * (d1 + 1) for d1 in range(1, G)))
    print("bisections over a line, (5,2): predicted -18, table", T[6][5][2])
