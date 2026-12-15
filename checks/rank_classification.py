"""Exact classification of rank M(r) (README, Theorem 1, step 2). Needs sympy and Singular 4.x.

M(r) is the 20 x 3 matrix with row r_i(q_j - q_k) + r_j(q_k - q_i) + r_k(q_i - q_j) for each oriented
face (i, j, k). For c in R^3 write M(r) c = A(c) r, with A(c) a 20 x 12 matrix linear in c. Then
rank M(r) <= 2 iff A(c) r = 0 for some c != 0, i.e. r lies in K(c) = ker A(c).

  1. A(c) 1 = 0 and A(c) (c.q) = 0 identically, so K(c) contains span{1, c.q} and rank A(c) <= 10.
  2. Some 10 x 10 minors of A(c) are computed in Singular over Q(phi)[x,y,z] and factored. One of
     them is a product of linear forms. Every common zero lies on one of its lines; restricting the
     other minors to each line and taking gcds leaves finitely many candidate points.
  3. At each candidate, the exact rank of A(c) is computed. Rank < 10 happens exactly at the six
     conjugate fivefold axes q_j, with rank 8. Elsewhere rank A(c) = 10 and K(c) = span{1, c.q}.
  4. At each axis q_j, K(q_j) is the 4-dimensional space of r constant on the four levels of p_i . p_j.
     Two axis spaces meet only in the constants, and B1 = span{1, q} meets each in dimension 2.
Conclusion: rank M(r) = 0 iff r is constant; rank M(r) = 2 iff r is non-constant and in
B1 = {alpha + b.q} or in one of the six four-level spaces; rank 1 never occurs; otherwise rank 3.
"""
import random
import re
import subprocess
import tempfile
from itertools import combinations
from pathlib import Path

import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM

from geometry import ANTI, FACES, K, ONE, P, Q, S5, ZERO, CheckFailed, dot, parts, require

x, y, z, t = sp.symbols("x y z t")
SQ5 = sp.sqrt(5)


def A_entries():
    """A(c)[f][i] as a triple of K-coefficients of (x, y, z)."""
    A = [[[ZERO] * 3 for _ in range(12)] for _ in range(20)]
    for f, (i, j, k) in enumerate(FACES):
        for a, b, c in ((i, j, k), (j, k, i), (k, i, j)):
            for m in range(3):
                A[f][a][m] += Q[b][m] - Q[c][m]
    return A


A = A_entries()


def A_sym():
    return sp.Matrix(20, 12, lambda f, i: sum(K.to_sympy(A[f][i][m]) * v for m, v in enumerate((x, y, z))))


def A_at(c):
    return DM([[sum((A[f][i][m] * c[m] for m in range(3)), ZERO) for i in range(12)] for f in range(20)],
              (20, 12), K)


def singular_number(zz):
    """a + b*sqrt5 written with Singular's parameter a = phi (sqrt5 = 2a - 1)."""
    c0, c1 = parts(zz)
    return f"(({c0 - c1})+({2 * c1})*a)"


def step1():
    As = A_sym()
    one = sp.Matrix([1] * 12)
    cq = sp.Matrix([sum(K.to_sympy(Q[i][m]) * v for m, v in enumerate((x, y, z))) for i in range(12)])
    require((As * one).expand() == sp.zeros(20, 1), "A(c) 1 = 0")
    require((As * cq).expand() == sp.zeros(20, 1), "A(c) (c.q) = 0")
    print("1. A(c) 1 = 0 and A(c)(c.q) = 0 identically, so K(c) contains span{1, c.q}")


def step2_minors():
    entries = ",".join(
        "+".join(f"{singular_number(A[f][i][m])}*{'xyz'[m]}" for m in range(3)) for f in range(20) for i in range(12))
    rnd = random.Random(11)
    lines = ['LIB "matrix.lib";', "ring R=(0,a),(x,y,z),dp; minpoly=a2-a-1; short=0;",
             f"matrix A[20][12]={entries};", "poly d; list f; int u; poly g;"]
    for _ in range(12):
        rows = sorted(rnd.sample(range(1, 21), 10))
        cols = sorted(rnd.sample(range(1, 12), 10))  # column 12 is dependent on the others (A(c) 1 = 0)
        lines.append(f"d=det(submat(A,intvec({','.join(map(str, rows))}),intvec({','.join(map(str, cols))})));")
        lines.append('if(d!=0){f=factorize(d); g=1; "BEGIN"; for(u=2;u<=size(f[1]);u++)'
                     '{g=g*f[1][u]; print(deg(f[1][u]));} "RADICAL"; print(g); "END";}')
    lines.append("quit;")
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "minors.sing"
        path.write_text("\n".join(lines))
        out = subprocess.run(["Singular", "-q", str(path)], capture_output=True, text=True, check=True).stdout
    require("?" not in out, "Singular error:\n" + out[:500])
    blocks = re.findall(r"BEGIN\n(.*?)\nRADICAL\n(.*?)\nEND", out, re.S)
    polys = []
    for degs, poly in blocks:
        expr = sp.sympify(poly.strip().replace("^", "**"), locals={"a": (1 + SQ5) / 2, "x": x, "y": y, "z": z})
        polys.append((sp.expand(expr), [int(d) for d in degs.split()]))
    require(len(polys) >= 3, "too few nonzero minors")
    return polys


def to_K(e):
    return K.from_sympy(sp.radsimp(sp.nsimplify(sp.simplify(e), [SQ5])))


def normalise(v):
    k = next(c for c in v if c != ZERO)
    return tuple(c / k for c in v)


def step2_candidates(polys):
    linear = [p for p, degs in polys if all(d == 1 for d in degs)]
    require(linear, "no minor splits into linear forms")
    line_poly = linear[0]
    lines = [f for f, _ in sp.factor_list(line_poly, x, y, z, extension=SQ5)[1]]
    require(all(sp.Poly(f, x, y, z).total_degree() == 1 for f in lines), "line minor not linear")
    KS = sp.QQ.algebraic_field(SQ5)
    points = set()
    for L in lines:
        co = [L.coeff(v) for v in (x, y, z)]
        u, w = sp.Matrix([co]).nullspace()
        sub = {x: u[0] + t * w[0], y: u[1] + t * w[1], z: u[2] + t * w[2]}
        g = None
        for p, _ in polys:
            r = sp.Poly(sp.expand(p.subs(sub)), t, domain=KS)
            g = r if g is None else sp.gcd(g, r)
        require(not g.is_zero, f"all minors vanish on the line {L}")
        for fac, _ in sp.factor_list(g.as_expr(), t, extension=SQ5)[1]:
            require(sp.degree(fac, t) == 1, "non-rational candidate on a line")
            t0 = sp.solve(fac, t)[0]
            points.add(normalise(tuple(to_K(u[m] + t0 * w[m]) for m in range(3))))
        if all(sp.simplify(p.subs({x: w[0], y: w[1], z: w[2]})) == 0 for p, _ in polys):
            points.add(normalise(tuple(to_K(w[m]) for m in range(3))))
    return points


def main():
    step1()
    polys = step2_minors()
    points = step2_candidates(polys)
    print(f"2. {len(polys)} nonzero minors; their common zeros are {len(points)} projective points")
    reps = [i for i in range(12) if i < ANTI[i]]
    axes = {normalise(Q[j]) for j in reps}
    drops = set()
    for pt in points:
        rk = A_at(pt).rank()
        require(rk in (8, 10), f"unexpected rank {rk}")
        if rk < 10:
            drops.add(pt)
            require(rk == 8, "rank at a drop")
    require(drops == axes, "rank drops exactly at the six conjugate axes")
    print("3. rank A(c) = 10 except at the six conjugate fivefold axes, where it is 8")
    spaces = []
    for j in reps:
        lv = [dot(P[i], P[j]) for i in range(12)]
        levels = []
        for v in lv:
            if v not in levels:
                levels.append(v)
        require(len(levels) == 4, "four levels")
        ind = DM([[ONE if lv[i] == L else ZERO for L in levels] for i in range(12)], (12, 4), K)
        require((A_at(Q[j]) * ind).is_zero_matrix, "four-level space in K(q_j)")
        require(12 - A_at(Q[j]).rank() == 4, "dim K(q_j) = 4")
        spaces.append(ind)
    for a, b in combinations(range(6), 2):
        require(8 - spaces[a].hstack(-spaces[b]).rank() == 1, "axis spaces meet in the constants")
    B1 = DM([[ONE] + list(Q[i]) for i in range(12)], (12, 4), K)
    require(B1.rank() == 4, "1, q independent")
    for sp_ in spaces:
        require(8 - B1.hstack(-sp_).rank() == 2, "B1 meets an axis space in dimension 2")
    print("4. K(q_j) = four-level space; axis spaces meet in the constants; B1 meets each in dimension 2")
    print("RANK CLASSIFICATION PROVED: rank M(r) is 0 (constant), 2 (B1 or a four-level space), else 3; never 1")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        raise SystemExit(f"FAILED: {e}")
