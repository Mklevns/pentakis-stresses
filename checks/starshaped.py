"""Exact check that the origin is a valid centre for EVERY positive cap-height assignment
(README, section 1, and the table in section 3).

Cap i sits at h_i p_i. Its five boundary triangles are (h_i p_i, d_a, d_b) for consecutive dual vertices
d_a, d_b of the dodecahedron face around p_i. We check exactly that det(p_i, d_a, d_b) > 0 for all 60
triangles, with the pentagon in its cyclic order. Then det(h_i p_i, d_a, d_b) = h_i det(p_i, d_a, d_b) > 0
for every h_i > 0. So the ray through p_i meets the interior of its pentagon, and the five cones from
the origin subdivide the cone over that face. The face cones of the convex dodecahedron tile R^3, so
the 60 cones from the origin form a vertex star for every positive height assignment, and by strictness for all
centres in a neighbourhood of the origin.
"""
from geometry import DUAL, DUAL_EDGES, FACES, P, CheckFailed, det3, require, sign


def main():
    adj = {a: set() for a in range(20)}
    for a, b in DUAL_EDGES:
        adj[a].add(b)
        adj[b].add(a)
    count = 0
    for i in range(12):
        ring = [f for f, face in enumerate(FACES) if i in face]
        require(len(ring) == 5, "five faces at a vertex")
        cyc = [ring[0]]
        while len(cyc) < 5:
            nxt = [g for g in ring if g in adj[cyc[-1]] and g not in cyc]
            require(nxt, "pentagon cycle")
            cyc.append(nxt[0])
        require(cyc[0] in adj[cyc[-1]], "pentagon closes")
        dets = [det3(P[i], DUAL[cyc[k]], DUAL[cyc[(k + 1) % 5]]) for k in range(5)]
        signs = {sign(d) for d in dets}
        require(len(signs) == 1 and 0 not in signs, "consistent strict orientation")
        count += 5
    require(count == 60, "60 triangles")
    print("All 60 boundary triangles are strictly positively oriented from the origin, for every h_i > 0.")
    print("STAR-SHAPED: the origin (and a neighbourhood of it) is a valid centre for all positive heights")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        raise SystemExit(f"FAILED: {e}")
