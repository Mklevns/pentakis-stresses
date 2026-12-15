"""Independent verification of stress.csv using only Python integer arithmetic.

Numbers are pairs (a,b) representing a+b*phi with phi^2=phi+1.
All edge orientations come from the CSV and are checked against the graph.
"""

import csv
from itertools import combinations, product
from pathlib import Path

ZERO = (0, 0)
ONE = (1, 0)
PHI = (0, 1)


def require(ok, description):
    if not ok:
        raise ValueError(description)


def mul(x, y):
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * c + b * d


def times(n, x):
    return n * x[0], n * x[1]


def total(xs):
    a = b = 0
    for c, d in xs:
        a += c
        b += d
    return a, b


def graph():
    P = []
    for a, b in product((-1, 1), repeat=2):
        p = (ZERO, (a, 0), (0, b))
        P.extend(p[j:] + p[:j] for j in range(3))
    triangles = []
    for f in combinations(range(12), 3):
        if all(
            total(mul(P[i][l], P[j][l]) for l in range(3)) == PHI
            for i, j in combinations(f, 2)
        ):
            triangles.append(set(f))
            P.append(tuple(mul((2, -1), total(P[i][l] for i in f)) for l in range(3)))
    edges = {(i, j) for j, f in enumerate(triangles, 12) for i in f}
    edges.update(
        (i + 12, j + 12)
        for i, j in combinations(range(20), 2)
        if len(triangles[i] & triangles[j]) == 2
    )
    require(len(P) == 32 and len(edges) == 90, "wrong graph")
    return P, edges


def reciprocals(P):
    # Exactly the cyclic shifts of (0,1,-phi) get h=1.
    r = [ONE if total(p) == (1, -1) else (-1, 1) for p in P[:12]] + [ONE] * 20
    require([i for i in range(12) if r[i] == ONE] == [6, 7, 8], "wrong caps")
    for p, ri in zip(P[:12], r):
        a, b = total(p)
        q = (a + b, -b)
        # Multiply the proposed mixed parametrization by 40.
        calc = total(
            [(0, 15), mul((-5, 5), mul(q, q)), mul((22, -14), (a, b)), mul((-2, 4), q)]
        )
        require(calc == times(40, ri), "parameter mismatch")
    return r


def read_stress(edges):
    with Path(__file__).with_name("stress.csv").open() as f:
        rows = csv.reader(f)
        next(rows)
        W = {}
        for row in rows:
            i, j, *data = map(int, row)
            require(len(data) == 8, "coefficient count")
            W[i, j] = list(zip(data[::2], data[1::2]))
    require(len(W) == 90 and {tuple(sorted(e)) for e in W} == edges, "edge support")
    return W


def apply(W, k, x):
    terms = [[] for _ in range(32)]
    for (i, j), coeff in W.items():
        terms[i].append(mul(coeff[k], x[j]))
        terms[j].append(mul(times(-1, coeff[k]), x[i]))
    return [total(t) for t in terms]


def modular_rank(edges, rows):
    # 23^2 = 23+1 mod 101, so nonzero minors lift to Z[phi].
    n = len(rows[0])
    A = [[0] * 90 for _ in range(32 * n)]
    for k, (i, j) in enumerate(sorted(edges)):
        for v, w, sign in [(i, j, 1), (j, i, -1)]:
            for l, (a, b) in enumerate(rows[w]):
                A[n * v + l][k] = sign * (a + 23 * b) % 101
    rank = 0
    for col in range(90):
        piv = next((i for i in range(rank, len(A)) if A[i][col]), None)
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, 101)
        for i in range(rank + 1, len(A)):
            if A[i][col]:
                c = A[i][col] * inv % 101
                A[i] = [(x - c * y) % 101 for x, y in zip(A[i], A[rank])]
        rank += 1
    return rank


def main():
    P, edges = graph()
    r = reciprocals(P)
    W = read_stress(edges)
    m = apply(W, 0, r)
    null = [ZERO] * 32
    require(m != null, "trivial row sums")
    for k in range(4):
        for j, x in enumerate(zip(*P), 1):
            require(apply(W, k, x) == (m if k == j else null), "linear stress identity")
        if k:
            require(apply(W, k, r) == null, "quadratic stress identity")
    print("Exact stress identities hold over Z[phi]. W(c)r is constant and nonzero.")
    aff = [p + (a,) for p, a in zip(P, r)]
    proj = [
        tuple(total([x, times(-k, a)]) for k, x in enumerate(p, 1))
        for p, a in zip(P, r)
    ]
    m4 = modular_rank(edges, aff)
    m3 = modular_rank(edges, proj)
    require((m4, m3) == (90, 89), "modular ranks")
    print("Ranks modulo 101 with phi=23: fixed 90, projected at (1,2,3) 89.")
    print("COUNTEREXAMPLE PASSED")


if __name__ == "__main__":
    main()
