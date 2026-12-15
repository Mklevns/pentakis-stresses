"""Exact characteristic-0 upper bounds for the counterexample (README, Theorem 2).

Independent of archive/: the geometry comes from geometry.py, and ranks are computed over Q(sqrt5).
In the physical convention, cap i sits at h_i p_i, with h_i = 1 on the caps (0, 1, -phi), (1, -phi, 0),
(-phi, 0, 1) and h_i = phi on the other nine.
  - The fixed system sum_j W_ij (x_j, 1) = 0 (128 x 90) has rank 90, so dim H4 = 0.
  - The projected system sum_j W_ij (x_j - c) = 0 (96 x 90) at c = (1, 2, 3) has rank 89, so
    dim H3(c) = 1 there. The rank at one centre is at most the generic rank, so dim H3^gen <= 1.
The certificate in archive/counterexample.py gives dim H3(c) >= 1 for every c, hence dim H3^gen = 1.
"""
from sympy.polys.matrices import DomainMatrix as DM

from geometry import DUAL, K, ONE, P, PENTAKIS_EDGES, PHI, ZERO, CheckFailed, require

MARKED = [(ZERO, ONE, -PHI), (ONE, -PHI, ZERO), (-PHI, ZERO, ONE)]


def coordinates():
    h = [ONE if p in MARKED else PHI for p in P]
    require(sum(x == ONE for x in h) == 3, "three marked caps")
    return [tuple(hi * t for t in p) for hi, p in zip(h, P)] + list(DUAL)


def rank(rows_of):
    """Rank of the stress system whose vertex rows are rows_of(vertex)."""
    k = len(rows_of(0))
    A = [[ZERO] * 90 for _ in range(32 * k)]
    for e, (u, v) in enumerate(PENTAKIS_EDGES):
        ru, rv = rows_of(u), rows_of(v)
        for t in range(k):
            A[k * u + t][e] += rv[t]
            A[k * v + t][e] -= ru[t]
    return DM(A, (32 * k, 90), K).rank()


def main():
    X = coordinates()
    r4 = rank(lambda v: X[v] + (ONE,))
    require(r4 == 90, f"fixed rank {r4}")
    print("fixed system: exact rank 90 of 90, so dim H4 = 0")
    c = (K(1), K(2), K(3))
    r3 = rank(lambda v: tuple(X[v][t] - c[t] for t in range(3)))
    require(r3 == 89, f"projected rank {r3}")
    print("projected system at c = (1, 2, 3): exact rank 89, so dim H3^gen <= 1")
    print("COUNTEREXAMPLE RANKS CHECKED (characteristic 0)")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        raise SystemExit(f"FAILED: {e}")
