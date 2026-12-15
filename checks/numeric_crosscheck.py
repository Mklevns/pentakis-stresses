"""Floating-point cross-check of the main claims with an independently built stress system (numpy).

Physical convention: vertices at h_i p_i (caps) and d_f (dodecahedron). H4 = skew W on the 90 edges
with sum_j W_ij (x_j, 1) = 0 at every vertex; H3(c) = skew W with sum_j W_ij (x_j - c) = 0.
This does not use the reduced matrix M(r) to compute dimensions; it compares against it.
"""
import itertools
from collections import Counter

import numpy as np

from geometry import DUAL, FACES, P, PENTAKIS_EDGES, Q, K

f = lambda zz: float(K.to_sympy(zz))
Pf = np.array([[f(t) for t in p] for p in P])
Qf = np.array([[f(t) for t in q] for q in Q])
Df = np.array([[f(t) for t in d] for d in DUAL])
phi = (1 + 5 ** 0.5) / 2


def system(h, c=None):
    Xp = np.vstack([h[:, None] * Pf, Df])
    V = np.hstack([Xp, np.ones((32, 1))]) if c is None else Xp - c
    k = V.shape[1]
    M = np.zeros((32 * k, 90))
    for e, (u, v) in enumerate(PENTAKIS_EDGES):
        M[u * k:(u + 1) * k, e] += V[v]
        M[v * k:(v + 1) * k, e] -= V[u]
    return M


def nullity(M):
    s = np.linalg.svd(M, compute_uv=False)
    return int(M.shape[1] - (s > 1e-8 * s[0]).sum())


def rankM(r):
    M = np.array([r[i] * (Qf[j] - Qf[k]) + r[j] * (Qf[k] - Qf[i]) + r[k] * (Qf[i] - Qf[j]) for i, j, k in FACES])
    return np.linalg.matrix_rank(M, 1e-9)


def h3(h, rng, n=4):
    return [nullity(system(h, rng.normal(size=3) * 0.7)) for _ in range(n)]


def main():
    rng = np.random.default_rng(0)
    cnt, bad = Counter(), 0
    for m in range(4096):
        r = np.array([1 + 0.3 * ((m >> i) & 1) for i in range(12)])
        d = nullity(system(1 / r))
        cnt[d] += 1
        bad += d != 3 - rankM(r)
    print(f"4096 two-height assignments: dim H4 counts {dict(sorted(cnt.items()))}, mismatches with 3 - rank M(r): {bad}")
    bad = 0
    for _ in range(100):
        r = 1 + rng.random(12) * 0.5
        bad += nullity(system(1 / r)) != 3 - rankM(r)
    print(f"100 random assignments: mismatches {bad}")
    print("uniform: H4", nullity(system(np.ones(12))), " H3 at random centres", h3(np.ones(12), rng))
    r = 1.2 + Qf @ np.array([1, 2, 4]) / 50
    print("Galois family: H4", nullity(system(1 / r)), " H3", h3(1 / r, rng))
    # the counterexample: h = 1 on the caps (0,1,-phi), (1,-phi,0), (-phi,0,1), h = phi elsewhere
    marked = [i for i in range(12) if any(np.allclose(Pf[i], t) for t in
                                          [(0, 1, -phi), (1, -phi, 0), (-phi, 0, 1)])]
    h = np.full(12, phi)
    h[marked] = 1.0
    print("counterexample: H4", nullity(system(h)), " H3 at random centres", h3(h, rng, 6))
    h2 = h.copy()
    h2[marked[0]] = 1.02
    print("  control, one height moved by 2%: H4", nullity(system(h2)), " H3", h3(h2, rng))
    face = list(FACES[0])
    h3_ = np.full(12, phi)
    h3_[face] = 1.0
    print("  control, a face triple instead: H4", nullity(system(h3_)), " H3", h3(h3_, rng))


if __name__ == "__main__":
    main()
