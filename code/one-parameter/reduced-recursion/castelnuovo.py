"""
Castelnuovo-type genus bounds for curves in
   X  = Gr(2,7) cap P^13  subset P^13   (degree 42, cut out by quadrics),
   X' = Pf(7)   cap P^6   subset P^6    (degree 14, cut out by cubics),
and counting of the vanishing conditions n_g(d) = 0 available at each genus.

pi(d,k): Castelnuovo bound for a non-degenerate curve of degree d in P^k:
   m = floor((d-1)/(k-1)), eps = d-1-m(k-1),  pi = m(m-1)(k-1)/2 + m eps.

Span constraints (rigorous, see the report):
  X : a curve of degree d spanning P^k lies in X cap P^k, which for k<=11 is a curve cut out
      by quadrics, hence contained in a complete intersection of k-1 quadrics: d <= 2^{k-1}.
      So k=2 => d<=2, k=3 => d<=4, in general k >= 1 + ceil(log2 d) for d >= 3 (and k>=2).
  X': cut out by cubics: k=2 => d<=3, k=3 => d<=9, k=4 => d<=27 (X' cap P^k is a curve for k<=4),
      k >= 5 unconstrained.
Since pi(d,k) decreases with k, g_max(d) = pi(d, k_min(d)).

'hodge' variant: curves lie on a hyperplane section S with K_S = H|_S, so by the Hodge index
theorem g <= 1 + d/2 + d^2/(2 H^3)  (valid for smooth S; used as a refined, less rigorous bound).
"""
from math import floor, ceil, log2


def pi(d, k):
    if d <= k:
        return 0
    m = (d - 1) // (k - 1)
    eps = d - 1 - m * (k - 1)
    return m * (m - 1) * (k - 1) // 2 + m * eps


def kmin_X(d):
    if d <= 2:
        return 2
    if d <= 4:
        return 3
    k = 1 + ceil(log2(d))
    return min(k, 13)


def kmin_Xp(d):
    if d <= 3:
        return 2
    if d <= 9:
        return 3
    if d <= 27:
        return 4
    return 5


def gmax_castelnuovo(side, d):
    k = kmin_X(d) if side == "X" else kmin_Xp(d)
    N = 13 if side == "X" else 6
    return max(pi(d, kk) for kk in range(k, N + 1)) if k <= N else 0


def gmax_hodge(side, d):
    H3 = 42 if side == "X" else 14
    return floor(1 + d / 2 + d * d / (2 * H3))


def available(side, g, bound):
    """degrees d >= 1 with gmax(d) < g (so n_g(d) = 0 is implied)."""
    f = gmax_castelnuovo if bound == "castelnuovo" else gmax_hodge
    return [d for d in range(1, 400) if f(side, d) < g]


def needed(g):
    """vanishing conditions needed beyond gap (3(2g-2)), x=3 regularity (2g-2) and 2 constant maps."""
    return 10 * g - 9 - (6 * g - 6) - (2 * g - 2) - 2


def table(bound, gmax=60):
    rows = []
    for g in range(2, gmax + 1):
        aX = len(available("X", g, bound))
        aXp = len(available("Xp", g, bound))
        rows.append((g, needed(g), aX, aXp, aX + aXp, aX + aXp >= needed(g)))
    return rows


if __name__ == "__main__":
    for bound in ("castelnuovo", "hodge"):
        print("bound:", bound)
        print("  gmax X :", [gmax_castelnuovo("X", d) if bound == "castelnuovo" else gmax_hodge("X", d) for d in range(1, 25)])
        print("  gmax X':", [gmax_castelnuovo("Xp", d) if bound == "castelnuovo" else gmax_hodge("Xp", d) for d in range(1, 25)])
        last_ok = None
        for (g, need, aX, aXp, tot, ok) in table(bound, 80):
            if g <= 16 or not ok:
                print("  g=%2d need=%3d  avail X=%3d X'=%3d total=%3d  %s" % (g, need, aX, aXp, tot, "ok" if ok else "FAIL"))
            if not ok:
                print("  -> first failure at genus", g)
                break
