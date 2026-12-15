"""Exact geometry of the icosahedron, its Galois conjugate and the pentakis graph over Q(sqrt5).

Shared by the exact checks in this folder. Conventions (the same as archive/):
  p_i   the twelve cyclic shifts of (0, +-1, +-phi), phi = (1 + sqrt5)/2;
  q_i   their Galois conjugates (sqrt5 -> -sqrt5, so phi -> 1 - phi);
  faces the 20 triangles of the icosahedron, oriented so that det(p_i, p_j, p_k) > 0;
  d_f   = (p_i + p_j + p_k)/phi^2, the dodecahedron vertex dual to face f (circumradius sqrt3).
The pentakis graph has the 12 caps (indices 0..11) and the 20 dual vertices (12..31), with
60 spokes (cap i to d_f for i in f) and 30 dodecahedron edges (faces sharing an edge).
"""
from itertools import combinations, product

from sympy import QQ, sqrt

K = QQ.algebraic_field(sqrt(5))
S5 = K.unit  # sqrt5
PHI = (1 + S5) / 2
ZERO, ONE = K.zero, K.one


class CheckFailed(Exception):
    pass


def require(ok, what):
    if not ok:
        raise CheckFailed(what)


def parts(z):
    """z = a + b*sqrt5 -> (a, b) as rationals."""
    c = z.to_list()
    b, a = ([QQ(0)] * 2 + c)[-2:]
    return a, b


def conj(z):
    a, b = parts(z)
    return K(a) - K(b) * S5


def sign(z):
    """Exact sign of a + b*sqrt5."""
    a, b = parts(z)
    if b == 0:
        return (a > 0) - (a < 0)
    if a == 0:
        return (b > 0) - (b < 0)
    if (a > 0) == (b > 0):
        return 1 if a > 0 else -1
    # opposite signs: compare a^2 with 5 b^2
    big = a * a - 5 * b * b
    s = (big > 0) - (big < 0)
    return s if a > 0 else -s


def dot(u, v):
    return sum((x * y for x, y in zip(u, v)), ZERO)


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


P = []
for s1, s2 in product((-1, 1), repeat=2):
    v = (ZERO, s1 * ONE, s2 * PHI)
    P += [v[k:] + v[:k] for k in range(3)]
Q = [tuple(conj(t) for t in p) for p in P]
N = 12
EDGES = sorted((i, j) for i, j in combinations(range(N), 2) if dot(P[i], P[j]) == PHI)
NBRS = {i: [j for j in range(N) if (min(i, j), max(i, j)) in set(EDGES)] for i in range(N)}
ANTI = {i: next(j for j in range(N) if P[j] == tuple(-t for t in P[i])) for i in range(N)}

FACES = []
for f in combinations(range(N), 3):
    if all((min(a, b), max(a, b)) in set(EDGES) for a, b in combinations(f, 2)):
        i, j, k = f
        FACES.append((i, j, k) if sign(det3(P[i], P[j], P[k])) > 0 else (i, k, j))
DUAL = [tuple((P[i][t] + P[j][t] + P[k][t]) * (2 - PHI) for t in range(3)) for i, j, k in FACES]  # 2 - phi = 1/phi^2
X = P + DUAL  # 32 pentakis vertices with all caps at height 1
DUAL_EDGES = [(a, b) for a, b in combinations(range(20), 2) if len(set(FACES[a]) & set(FACES[b])) == 2]
SPOKES = [(12 + f, i) for f, face in enumerate(FACES) for i in face]
PENTAKIS_EDGES = SPOKES + [(12 + a, 12 + b) for a, b in DUAL_EDGES]

require(len(EDGES) == 30 and len(FACES) == 20, "icosahedron")
require(len(DUAL_EDGES) == 30 and len(PENTAKIS_EDGES) == 90, "pentakis graph")
require(all(dot(d, d) == K(3) for d in DUAL), "dual vertices at circumradius sqrt3")
