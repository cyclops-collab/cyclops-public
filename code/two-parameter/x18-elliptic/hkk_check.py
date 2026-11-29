"""
Comparison with the modular (Jacobi form) description of Huang-Katz-Klemm, arXiv:1501.04891, for base degree 1:
    Z_{d_B=1}(tau, lambda) = E4 (31 E4^3 + 113 E6^2) / (48 eta^36 phi_{-2,1}(tau, lambda))   (up to q^(3/2) shift)
with phi_{-2,1} = -theta_1(tau, lambda)^2 / eta^6.  Writing s = (2 sin(lambda/2))^2, so that y + 1/y = 2 - s,
    1/phi_{-2,1} = -(1/s) prod_n (1 - q^n)^4 / ((1 - q^n)^2 + s q^n)^2 ,
and the GV form at base degree one (no multicovers in the base) is
    Z_1 = sum_{d, g} n^(g)_(d, 1) s^(g-1) q^d .
Prints n^(g)_(d,1) for g <= gmax, d <= dmax and compares with results_X18.json.
"""
import sys, json
from flint import fmpq, fmpq_poly


def eisenstein(k, N):
    c = {4: 240, 6: -504}[k]
    a = [fmpq(0)] * N
    a[0] = fmpq(1)
    for n in range(1, N):
        a[n] = fmpq(c * sum(d ** (k - 1) for d in range(1, n + 1) if n % d == 0))
    return fmpq_poly(a)


def main(gmax=4, dmax=7, path="results_X18.json"):
    N = dmax + 1
    E4, E6 = eisenstein(4, N), eisenstein(6, N)
    A = E4.mul_low(E4.mul_low(E4, N).mul_low(E4, N) * 31 + E6.mul_low(E6, N) * 113, N) * fmpq(1, 48)
    P = fmpq_poly([1])
    for n in range(1, N):
        P = P.mul_low(fmpq_poly([1] + [0] * (n - 1) + [-1]) ** 36, N)   # prod (1 - q^n)^36
    A = A.mul_low(_inv(P, N), N)
    # prod_n (1 + s q^n/(1-q^n)^2)^(-2) as a polynomial in s with q-series coefficients, s-degree <= gmax
    S = [fmpq_poly([1])] + [fmpq_poly() for _ in range(gmax)]
    for n in range(1, N):
        u = fmpq_poly([0] * n + [1]).mul_low(_inv(fmpq_poly([1] + [0] * (n - 1) + [-1]) ** 2, N), N)  # q^n/(1-q^n)^2
        # multiply S by (1 + s u)^(-2) = sum_k (k+1) (-s u)^k
        new = [fmpq_poly() for _ in range(gmax + 1)]
        uk = [fmpq_poly([1])]
        for k in range(1, gmax + 1):
            uk.append(uk[-1].mul_low(u, N))
        for i in range(gmax + 1):
            for k in range(gmax + 1 - i):
                new[i + k] += S[i].mul_low(uk[k], N) * ((k + 1) * (-1) ** k)
        S = new
    # Z_1 = A * (1/s) * S  ->  n^(g)_(d,1) = coefficient of s^(g-1) = S[g]
    hkk = {}
    for g in range(gmax + 1):
        c = A.mul_low(S[g], N)
        for d in range(N):
            hkk[(g, d)] = c[d] if d < c.length() else fmpq(0)
    try:
        res = json.load(open(path))
    except FileNotFoundError:
        res = None
    print("n^(g)_(d,1) from the HKK base-degree-one formula:")
    allok = True
    for g in range(gmax + 1):
        row = [hkk[(g, d)] for d in range(N)]
        line = "  g=%d: %s" % (g, [str(x) for x in row])
        if res and str(g) in res["gv"]:
            ours = [fmpq(int(res["gv"][str(g)]["%d,1" % d].split("/")[0]), int(res["gv"][str(g)]["%d,1" % d].split("/")[1]) if "/" in res["gv"][str(g)]["%d,1" % d] else 1) for d in range(N)]
            ok = ours == row
            allok &= ok
            line += "   agrees with direct integration: %s" % ok
        print(line)
    return allok


def _inv(p, n):
    from series2 import poly_inv
    return poly_inv(p, n)


if __name__ == "__main__":
    args = dict(a.split("=") for a in sys.argv[1:])
    main(int(args.get("gmax", 4)), int(args.get("dmax", 7)), args.get("path", "results_X18.json"))
