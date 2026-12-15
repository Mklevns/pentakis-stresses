"""Exact support of the row-sum vector m = W_0 r of the counterexample certificate (README, section 2).

Reads archive/stress.csv through the standard-library reader in archive/counterexample.py, which also
re-checks the certificate. Checks that m vanishes on all 12 caps and is nonzero on exactly 12 of the
20 dodecahedral vertices. The three marked caps lie in 15 faces; m is nonzero at the duals of 12 of them,
and the 3 exceptions are the faces whose two unmarked vertices are adjacent one to each of the other
two marked caps.
"""
import sys
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "archive"))
import counterexample as C  # noqa: E402


def require(ok, what):
    if not ok:
        raise SystemExit("FAILED: " + what)


def main():
    P, edges = C.graph()
    r = C.reciprocals(P)  # also checks the marked caps are 6, 7, 8
    W = C.read_stress(edges)
    m = C.apply(W, 0, r)
    require(all(x == C.ZERO for x in m[:12]), "m vanishes on the caps")
    faces = [set(f) for f in combinations(range(12), 3)
             if all(C.total(C.mul(P[i][l], P[j][l]) for l in range(3)) == C.PHI for i, j in combinations(f, 2))]
    support = [k for k in range(20) if m[12 + k] != C.ZERO]
    require(len(support) == 12, f"support size {len(support)}")
    marked = {6, 7, 8}
    adj = lambda i, j: C.total(C.mul(P[i][l], P[j][l]) for l in range(3)) == C.PHI
    touching = [k for k in range(20) if faces[k] & marked]
    require(len(touching) == 15 and all(len(faces[k] & marked) == 1 for k in touching), "15 faces, one marked cap each")

    def exceptional(k):
        (c,) = faces[k] & marked
        a, b = sorted(faces[k] - marked)
        o1, o2 = sorted(marked - {c})
        return (adj(a, o1) and adj(b, o2)) or (adj(a, o2) and adj(b, o1))

    require(set(support) == {k for k in touching if not exceptional(k)}, "support description")
    require(sum(exceptional(k) for k in touching) == 3, "three exceptional faces")
    print("m = W_0 r: zero on all 12 caps; nonzero at the duals of 12 of the 15 faces containing a marked cap,")
    print("the 3 exceptions being the faces whose unmarked vertices are adjacent one to each other marked cap")
    print("ROW SUMS CHECKED")


if __name__ == "__main__":
    main()
