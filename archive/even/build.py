"""Construct the two exact parity blocks of the Pentakis equilibrium matrix."""

from itertools import combinations, product

from sympy import QQ, sqrt
from sympy.polys.matrices import DomainMatrix as DM

K = QQ.algebraic_field(sqrt(5))
s = K.unit
phi = (1 + s) / 2
zero, one = K.zero, K.one


def check(condition, description):
    if not condition:
        raise ValueError(description)


def graph():
    """Number the 12 caps first, then the 20 faces of the icosahedron."""
    P = []
    for i, j in product((-1, 1), repeat=2):
        p = (zero, i * one, j * phi)
        P.extend(p[k:] + p[:k] for k in range(3))
    edges = {
        (i, j)
        for i, j in combinations(range(12), 2)
        if sum(x * y for x, y in zip(P[i], P[j])) == phi
    }
    faces = [
        f
        for f in combinations(range(12), 3)
        if all(e in edges for e in combinations(f, 2))
    ]
    P.extend(
        tuple(sum(P[i][k] for i in f) * (2 - phi) for k in range(3)) for f in faces
    )
    E = [(i, j) for j, f in enumerate(faces, 12) for i in f]
    E += [
        (i + 12, j + 12)
        for i, j in combinations(range(20), 2)
        if len(set(faces[i]) & set(faces[j])) == 2
    ]
    check(len(P) == 32 and len(E) == 90, "wrong graph size")
    # Geometric checks used to distinguish a convex boundary from a fixed graph.
    for f, g in E:
        if f >= 12:
            i, j = sorted(set(faces[f - 12]) & set(faces[g - 12]))
            check(
                all(P[f][k] + P[g][k] == P[i][k] + P[j][k] for k in range(3)),
                "original edge midpoint",
            )
    for i in range(12):
        adjacent = [j for cap, j in E if cap == i]
        check(
            len(adjacent) == 5
            and all(
                (phi + 2) * sum(P[j][k] for j in adjacent) == 5 * phi**2 * P[i][k]
                for k in range(3)
            ),
            "pentagon centroid",
        )
    opp = [P.index(tuple(-x for x in p)) for p in P]
    V = [i for i in range(32) if i < opp[i]]
    H = [(i, j) for i, j in E if (i, j) < tuple(sorted((opp[i], opp[j])))]
    check(len(V) == 16 and len(H) == 45, "wrong orbit size")
    return P, opp, V, H


def mat(data):
    return DM(data, (len(data), len(data[0])), K)


def blocks(P, opp, V, H, sign):
    # W[opp(i),opp(j)] = sign * W[i,j]. C stores the single signed
    # neighbour in each Wr entry as +(j+1) or -(j+1), with 0 for no edge.
    T = [[zero] * 45 for _ in range(48)]
    C = [[0] * 45 for _ in range(16)]
    for e, (i, j) in enumerate(H):
        for a, b, w in [(i, j, 1), (opp[i], opp[j], sign)]:
            for vertex, m, d in [(a, b, w), (b, a, -w)]:
                if vertex in V:
                    r = V.index(vertex)
                    C[r][e] = d * (m + 1)
                    for k in range(3):
                        T[3 * r + k][e] = d * P[m][k]
    return mat(T), C


def splitting(T, rank):
    """Inverse on an independent submatrix, padded by zero."""
    _, cols = T.rref()
    _, rows = T.transpose().rref()
    check(len(cols) == len(rows) == rank, "parity rank")
    inv = T.extract(rows, cols).inv().to_list()
    S = [[zero] * 48 for _ in range(45)]
    for i, r in enumerate(cols):
        for j, c in enumerate(rows):
            S[r][c] = inv[i][j]
    S = mat(S)
    check(T * S * T == T, "generalized inverse")
    return S


def num(z):
    b, a = ([QQ.zero] * 2 + z.to_list())[-2:]
    return str(a) if not b else f"({a}+({b})*s)"


def conjugate(z):
    b, a = ([QQ.zero] * 2 + z.to_list())[-2:]
    return K(a) - K(b) * s


def to_singular(name, data):
    lines = [f"matrix {name}[{len(data)}][{len(data[0])}];"]
    for i, row in enumerate(data, 1):
        for j, val in enumerate(row, 1):
            if val:
                lines.append(f"{name}[{i},{j}]={val};")
    return "\n".join(lines)


def generate():
    P, opp, V, H = graph()
    Tplus, Cplus = blocks(P, opp, V, H, 1)
    Tminus, Cminus = blocks(P, opp, V, H, -1)
    Sp = splitting(Tplus, 42)
    Sm = splitting(Tminus, 45)
    X = Tplus.nullspace().rref()[0].transpose()
    Y = Tminus.transpose().nullspace().rref()[0]
    check(X.shape == (45, 3) and Y.shape == (3, 48), "kernel shape")
    check((Tplus * X).is_zero_matrix and (Y * Tminus).is_zero_matrix, "kernels")
    out = []
    for name, M in [("Sp", Sp), ("Sm", Sm), ("X", X), ("Y", Y)]:
        out.append(to_singular(name, [[num(z) for z in row] for row in M.to_list()]))
    r = []
    for p in P[:12]:
        dot = "+".join(
            "(" + num(conjugate(z)) + ")*" + x for z, x in zip(p, "xyz") if z
        )
        r.append(f"(a+L*({dot})^2)")
    r.extend(["1"] * 20)
    for name, C in [("Cp", Cplus), ("Cm", Cminus)]:
        out.append(
            to_singular(
                name,
                [
                    [("" if j > 0 else "-") + r[abs(j) - 1] if j else 0 for j in row]
                    for row in C
                ],
            )
        )
    # The six even reciprocal heights consist of a mean and a traceless form.
    coeff = []
    for p in P[:12]:
        x, y, z = map(conjugate, p)
        coeff.append(
            [one, x * x - z * z, y * y - z * z, 2 * x * y, 2 * x * z, 2 * y * z]
        )
    check(mat([coeff[i] for i in V[:6]]).rank() == 6, "even parametrization")
    heights = [
        "("
        + "+".join(
            f"({num(t)})*{var}"
            for t, var in zip(row, ["a", "d1", "d2", "d3", "d4", "d5"])
            if t
        )
        + ")"
        for row in coeff
    ] + ["1"] * 20
    out.append(
        to_singular(
            "Ce",
            [
                [("" if j > 0 else "-") + heights[abs(j) - 1] if j else 0 for j in row]
                for row in Cplus
            ],
        )
    )
    return "\n".join(out) + "\n"


def axes():
    P, opp, V, _ = graph()
    rows = []
    for i, j in combinations(range(12), 2):
        if (i, j) < tuple(sorted((opp[i], opp[j]))) and sum(
            x * y for x, y in zip(P[i], P[j])
        ) == phi:
            rows.append((tuple((x + y) / (2 * phi) for x, y in zip(P[i], P[j])), 2))
    rows += [(P[i], 3) for i in V[6:]] + [(P[i], 5) for i in V[:6]]
    check([kind for _, kind in rows] == [2] * 15 + [3] * 10 + [5] * 6, "axis counts")
    distinct = set()
    out = []
    for p, kind in rows:
        q = tuple(conjugate(t) for t in p)
        norm = {2: one, 3: 3 * one, 5: 3 - phi}[kind]
        check(sum(t * t for t in q) == norm, "axis normalization")
        pivot = next(t for t in q if t)
        distinct.add(tuple(t / pivot for t in q))
        out.append([num(t) for t in q] + [str(kind)])
    check(len(distinct) == 31, "axes coincide")
    return to_singular("ax", out) + "\n"
