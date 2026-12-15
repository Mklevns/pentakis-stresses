"""Rebuild and verify the classification, including both exceptional odd means."""

import csv
import io
import subprocess
import sys
from itertools import combinations
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "even"))

from build import (
    axes,
    blocks,
    check,
    conjugate,
    generate,
    graph,
    mat,
    num,
    one,
    phi,
    to_singular,
    zero,
)

from even.verify import scalar


def odd():
    P, opp, V, H = graph()
    coeff = [list(p) + [conjugate(t) for t in p] for p in P[:12]]
    check(mat([coeff[i] for i in V[:6]]).rank() == 6, "odd parametrization")
    vals = [
        "("
        + "+".join(
            f"({num(t)})*{var}"
            for t, var in zip(row, ["i1", "i2", "i3", "b1", "b2", "b3"])
            if t
        )
        + ")"
        for row in coeff
    ] + ["0"] * 20
    out = []
    for name, sg in [("Op", 1), ("Om", -1)]:
        _, c = blocks(P, opp, V, H, sg)
        out.append(
            to_singular(
                name,
                [
                    [("" if j > 0 else "-") + vals[abs(j) - 1] if j else 0 for j in row]
                    for row in c
                ],
            )
        )
    return "\n".join(out) + "\n"


def symmetries():
    """Verify the orbit reductions used in the proof over Q(sqrt(5))."""
    P, _, _, _ = graph()
    caps = P[:12]
    c5 = [[phi - 1, -phi, one], [phi, one, phi - 1], [-one, phi - 1, phi]]

    def rotate(p):
        return tuple(sum(x * y for x, y in zip(row, p)) / 2 for row in c5)

    def cyc(p):
        return p[1:] + p[:1]

    def conj(p):
        return tuple(map(conjugate, p))

    def orbit(start, action):
        todo = [start]
        seen = set(todo)
        while todo:
            p = todo.pop()
            for g in (rotate, cyc):
                q = action(g, p)
                if q not in seen:
                    seen.add(q)
                    todo.append(q)
        return seen

    for g in (rotate, cyc):
        check(set(map(g, caps)) == set(caps), "rotation on the graph")
        for p, q in combinations(caps, 2):
            check(
                sum(x * y for x, y in zip(p, q))
                == sum(x * y for x, y in zip(g(p), g(q))),
                "orthogonality",
            )
    edges = {
        (i, j)
        for i, j in combinations(range(12), 2)
        if sum(x * y for x, y in zip(P[i], P[j])) == phi
    }
    midpoints = {
        tuple((a + b) / (2 * phi) for a, b in zip(P[i], P[j])) for i, j in edges
    }

    def dual(g, p):
        return conj(g(conj(p)))

    for start, points in [
        ((one, zero, zero), midpoints),
        ((zero, one, zero), midpoints),
        ((one, one, one), P[12:]),
        ((zero, one, 1 - phi), caps),
    ]:
        check(orbit(start, dual) == set(map(conj, points)), "axis orbit")

    def project(p):
        t = next(x for x in p if x)
        return tuple(x / t for x in p)

    axis_set = {project(conj(p)) for p in [*caps, *midpoints, *P[12:]]}
    special = {project((one, zero, z)) for z in (zero, phi, -phi, 2 - phi, phi - 2)} | {
        (zero, zero, one)
    }
    check({p for p in axis_set if not p[1]} == special, "mirror intersections")
    faces = {
        frozenset(caps[i] for i in tri)
        for tri in combinations(range(12), 3)
        if all(
            sum(x * y for x, y in zip(caps[i], caps[j])) == -phi
            for i, j in combinations(tri, 2)
        )
    }
    marked = frozenset(caps[i] for i in (6, 7, 8))
    check(
        len(faces) == 20
        and orbit(marked, lambda g, pts: frozenset(map(g, pts))) == faces,
        "marked triples",
    )
    # The negative branch has reciprocal height (phi-3)/5 on the all-negative sign pair.
    first = (
        phi / 4
        + (1 + 3 * phi) / 20 * (phi - 2) ** 2
        - phi**2 / 10 * (1 + phi)
        + (phi - 2) / 10
    )
    check(first == (phi - 3) / 5, "negative branch")
    print(
        "Verified all symmetry reductions and the orbit of 20 exceptional triples.",
        flush=True,
    )


def coefficients(path):
    output = io.StringIO()
    out = csv.writer(output, lineterminator="\n")
    out.writerow(
        [
            "v1",
            "v2",
            "v3",
            "u1",
            "u2",
            "u3",
            "s1",
            "s2",
            "s3",
            "b1",
            "b2",
            "b3",
            "R",
            "T",
            "rational",
            "sqrt5",
        ]
    )
    seen = set()
    with path.open() as file:
        rows = csv.reader(file)
        next(rows)
        for *powers, c in rows:
            v = tuple(map(int, powers))
            check(len(v) == 14 and min(v) >= 0 and v not in seen, "mixed monomial")
            check(
                sum(v[3:6]) == 4 and sum(v[6:12]) == 1 and sum(v[12:]) <= 1,
                "mixed degrees",
            )
            check(sum(v[:3]) + 2 * sum(v[12:]) == 6, "axis homogeneity")
            check(
                not (v[12] * sum(v[9:12]) + v[13] * sum(v[6:9])), "parameter separation"
            )
            seen.add(v)
            out.writerow([*v, *scalar(c)])
    check(len(seen) == 906, "term count")
    return output.getvalue()


def main():
    subprocess.run([sys.executable, "-B", str(HERE / "counterexample.py")], check=True)
    subprocess.run([sys.executable, "-B", str(HERE / "even" / "verify.py")], check=True)
    symmetries()
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        for name, fn in [("blocks", generate), ("axes", axes), ("odd", odd)]:
            (d / (name + ".inc")).write_text(fn())
        copyfile(HERE / "base.inc", d / "base.inc")
        for task, marker in [
            ("odd", "ODD"),
            ("mixed", "MIXED"),
            ("plane", "PLANE"),
            ("plane3", "PLANE THIRD"),
            ("axes", "AXES"),
        ]:
            proc = subprocess.run(
                ["Singular", "-q", str(HERE / (task + ".sing"))],
                cwd=d,
                capture_output=True,
                text=True,
                check=True,
            )
            print(proc.stdout, end="", flush=True)
            check(
                not proc.stderr
                and "?" not in proc.stdout
                and proc.stdout.strip().endswith(marker + " PASSED"),
                proc.stderr or task,
            )
        check(
            coefficients(d / "mixed.terms") == (HERE / "mixed.csv").read_text(),
            "mixed coefficient table",
        )
    print("All checks passed, including the 906 mixed coefficients.")


if __name__ == "__main__":
    main()
