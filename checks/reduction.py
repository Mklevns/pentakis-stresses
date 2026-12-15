"""Exact proof of the reduction  dim H4(r) = 3 - rank M(r)  (README, Theorem 1, step 1).

Convention (README section 2): H4(r) = { skew W on the 90 edges : W X = 0 and W r = 0 }, where X is the
unscaled coordinate matrix (all caps at p_i) and r is 1/h_i on caps and 1 on dual vertices.

Checks, in exact arithmetic over Q(sqrt5):
  1. the reference space { W : W X = 0 } has dimension exactly 3 (rank 87 of 90);
  2. for each b in R^3 there is W_b in it whose spoke weights are w_{f,i} = x_j - x_k on every
     oriented face (i, j, k), with x = q . b, and which has zero row sums;
  3. W_{e1}, W_{e2}, W_{e3} are independent, so they span the reference space;
  4. with symbolic r_1..r_12, (W_b r) vanishes at every cap and equals the face row M_f(r) . b at
     every dual vertex.
Hence H4(r) = { W_b : M(r) b = 0 }.
"""
from sympy import Matrix, symbols
from sympy.polys.matrices import DomainMatrix as DM

from geometry import (DUAL_EDGES, FACES, K, ONE, PENTAKIS_EDGES, Q, X, ZERO, CheckFailed, dot,
                      require)


def reference_rank():
    rows = [[ZERO] * 90 for _ in range(96)]
    for e, (u, v) in enumerate(PENTAKIS_EDGES):
        for t in range(3):
            rows[3 * u + t][e] += X[v][t]
            rows[3 * v + t][e] -= X[u][t]
    return DM(rows, (96, 90), K).rank()


def stress_for(b):
    """Solve for the 30 dodecahedron-edge weights given the prescribed spokes. Returns {edge: weight}."""
    x = [dot(q, b) for q in Q]
    spoke = {}
    for f, (i, j, k) in enumerate(FACES):
        spoke[(12 + f, i)] = x[j] - x[k]
        spoke[(12 + f, j)] = x[k] - x[i]
        spoke[(12 + f, k)] = x[i] - x[j]
    eqs, rhs = [], []
    for v in range(32):
        for comp in range(4):  # three coordinates and the row sum
            val = (lambda u: X[u][comp]) if comp < 3 else (lambda u: ONE)
            row, r = [ZERO] * 30, ZERO
            for (a, c), w in spoke.items():  # W[a, c] = w, W[c, a] = -w
                if a == v:
                    r += w * val(c)
                if c == v:
                    r -= w * val(a)
            if v >= 12:
                f = v - 12
                for e, (a, c) in enumerate(DUAL_EDGES):
                    if a == f:
                        row[e] += val(12 + c)
                    if c == f:
                        row[e] -= val(12 + a)
            eqs.append(row)
            rhs.append(-r)
    A = DM(eqs, (128, 30), K)
    bvec = DM([[t] for t in rhs], (128, 1), K)
    require(A.rank() == A.hstack(bvec).rank(), "spoke weights extend to a stress")
    sol = A.to_Matrix().gauss_jordan_solve(bvec.to_Matrix())[0]
    sol = sol.subs({s: 0 for s in sol.free_symbols})  # any particular solution
    W = dict(spoke)
    for e, (a, c) in enumerate(DUAL_EDGES):
        W[(12 + a, 12 + c)] = K.from_sympy(sol[e])
    return W, x


def main():
    rk = reference_rank()
    require(rk == 87, f"reference rank {rk}")
    print("1. {W : W X = 0} has exact rank 87 of 90: dimension 3")
    basis = [(ONE, ZERO, ZERO), (ZERO, ONE, ZERO), (ZERO, ZERO, ONE)]
    stresses = [stress_for(b) for b in basis]
    for W, _ in stresses:  # re-verify W X = 0 and zero row sums directly
        for v in range(32):
            for comp in range(4):
                tot = ZERO
                for (a, c), w in W.items():
                    val = (lambda u: X[u][comp]) if comp < 3 else (lambda u: ONE)
                    if a == v:
                        tot += w * val(c)
                    if c == v:
                        tot -= w * val(a)
                require(tot == ZERO, "stress identity")
    print("2. for b = e1, e2, e3 the spokes x_j - x_k extend to stresses with W X = 0 and W 1 = 0")
    spk = [[W[e] for e in sorted(W) if e[1] < 12] for W, _ in stresses]
    require(DM(spk, (3, 60), K).rank() == 3, "independence")
    print("3. the three stresses are independent, so they span the reference space")
    r = symbols("r0:12")
    rr = list(r) + [1] * 20
    for (W, x), b in zip(stresses, range(3)):
        for v in range(32):
            tot = 0
            for (a, c), w in W.items():
                if a == v:
                    tot += K.to_sympy(w) * rr[c]
                if c == v:
                    tot -= K.to_sympy(w) * rr[a]
            if v < 12:
                target = 0
            else:
                i, j, k = FACES[v - 12]
                X_ = [K.to_sympy(t) for t in x]
                target = r[i] * (X_[j] - X_[k]) + r[j] * (X_[k] - X_[i]) + r[k] * (X_[i] - X_[j])
            require((Matrix([tot - target]).applyfunc(lambda e: e.expand()))[0] == 0, "row reduction")
    print("4. (W_b r) is 0 at caps and M_f(r).b at dual vertices, for symbolic r")
    print("REDUCTION PROVED: dim H4(r) = 3 - rank M(r)")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        raise SystemExit(f"FAILED: {e}")
