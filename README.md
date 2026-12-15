# Stresses on the pentakis dodecahedron with independent cap heights

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25247517.svg)](https://doi.org/10.5281/zenodo.25247517)

*Mklevns, December 2026. Archived at Zenodo, [doi:10.5281/zenodo.25247517](https://doi.org/10.5281/zenodo.25247517). Draft, not peer-reviewed. A follow-up to [icosahedral-splines](https://github.com/Mklevns/icosahedral-splines). Each result below is labelled with how it is verified: exact proof, exact certificate, computer-assisted, or floating point.*

## 1. Setting

Let p_i (i = 1, …, 12) be the cyclic shifts of (0, ±1, ±φ), with φ = (1 + √5)/2, and let q_i be their Galois conjugates (√5 ↦ −√5). For each triangle f = (i, j, k) of the icosahedron, d_f = (p_i + p_j + p_k)/φ² is a vertex of the regular dodecahedron with circumradius √3.

The **pentakis graph** has the 20 vertices d_f and 12 caps. Cap i sits at h_i p_i, with height h_i > 0. There are 90 edges: the 30 dodecahedron edges, and 60 spokes from each cap to the five d_f around it. Write r_i = 1/h_i.

A **stress** is a skew-symmetric weighting W of the 90 edges.
- **H₃(c)**, the stresses for projection centre c: Σ_j W_ij (x_j − c) = 0 at every vertex x_i.
- **H₄**, the fixed stresses: Σ_j W_ij (x_j, 1) = 0. These lie in H₃(c) for every c.
- **H₃^gen**: the dimension of H₃(c) at a generic centre.

The graph has 90 = 3·32 − 6 edges, so for generic positions all these spaces are zero.

**Spline meaning.** Cone the 60 boundary triangles to a centre c. Whiteley's reduction [W90, §1], as in the icosahedral note, identifies the homogeneous quadratic C¹ splines on this vertex star, modulo global quadratics, with H₃(c). So dim S¹₂ = 10 + dim H₃(c). The origin is a valid centre for **every** positive height assignment: every boundary triangle is strictly positively oriented from it (`checks/starshaped.py`). The same then holds for all centres near the origin.

## 2. Results

**Theorem 1 (fixed stresses; exact proof).** Let M(r) be the 20 × 3 matrix with one row r_i(q_j − q_k) + r_j(q_k − q_i) + r_k(q_i − q_j) for each oriented face (i, j, k). Then dim H₄ = 3 − rank M(r), and

| Reciprocal heights r | dim H₄ |
|---|---:|
| all equal | 3 |
| not all equal, and r_i = α + b·q_i (the Galois family), or r is constant on the four levels of p_i·p_j for some j (six axis families) | 1 |
| every other positive assignment | 0 |

Dimension 2 never occurs.

**Theorem 2 (a moving stress with no fixed counterpart; exact certificate).** Put h_i = 1 on the three caps (0, 1, −φ), (1, −φ, 0), (−φ, 0, 1), whose pairwise dot products are −φ, and h_i = φ on the other nine. Then dim H₄ = 0, but dim H₃(c) ≥ 1 for **every** centre c, with equality for generic c. On the vertex star this gives dim S¹₂ = 11 at generic centres near the origin, and at least 11 at every valid centre, against 10 generically. The extra spline exists at every centre without coming from a fixed stress. The three marked caps conjugate to a face of the conjugate icosahedron, and the 20 such triples form one symmetry orbit.

**Theorem 3 (the full table; computer-assisted, not independently rederived).**

| Reciprocal heights r | dim H₄ | dim H₃^gen |
|---|---:|---:|
| all equal | 3 | 3 |
| the families of Theorem 1 | 1 | 1 |
| one of the 20 exceptional triples, as in Theorem 2 | 0 | 1 |
| every other positive assignment | 0 | 0 |

The surface in Theorem 2 is not convex, and no exceptional assignment can be. So **for convex realisations, dim H₃^gen = dim H₄.**

**Summary.** In the cap-height family of the pentakis graph, dim H₃^gen = dim H₄ for every convex realisation. Among positive heights it fails exactly on one orbit of 20 non-convex, star-shaped assignments (computer-assisted). For these, W(c) = W₀ + Σ c_j W_j is a nonzero stress at every centre, with a constant row-sum vector m = W(c) r ≠ 0. That vector is supported on 12 dodecahedral vertices. The three marked caps lie in 15 faces, and m is nonzero at the duals of 12 of them. The 3 exceptions are the faces whose two unmarked vertices are adjacent one to each of the other two marked caps. Since dim H₄ is projectively invariant, no projective image has a fixed stress.

Here the cap-height family means the dodecahedron fixed, with caps on the face-centre rays at heights h_i > 0; other realisations of the graph are not covered. Every reference stress has zero row sums at the caps, so the vanishing of m there is automatic. Its support on the dodecahedral vertices is particular to the counterexample.

**Mechanism.** The conjugate icosahedron is the Gale dual of the original: Σ_i p_i q_iᵀ = 0, and an antipodally odd x has Σ x_i p_i = 0 exactly when x_i = q_i·b. In the reference stresses, the spoke from cap i to face (i, j, k) carries x_j − x_k, with x = q·b. So the fixed-stress condition at that face says that the points (x_i, r_i), (x_j, r_j), (x_k, r_k) are collinear. The Galois family puts all twelve points on one line. An axis family gives every face two points at the same level. The same identities explain the three stresses of the icosahedral vertex star; see §2a of the icosahedral note.

## 3. Verification status

| Claim | Status | Where |
|---|---|---|
| Reduction dim H₄ = 3 − rank M(r) | **Exact proof**: reference stress space of dimension 3 (rank 87 of 90), spanned by the spoke formula x_j − x_k; the remaining equations reduce to M(r)·b | `checks/reduction.py` |
| Classification of rank M(r): 0, 2 or 3, never 1 | **Exact proof** over ℚ(√5): rank A(c) drops only at the six conjugate fivefold axes, where the kernel is the four-level space | `checks/rank_classification.py` (Singular + SymPy) |
| Theorem 1 | Follows from the two rows above | |
| Theorem 2, lower bound: a stress W(c) ≠ 0 for every c | **Exact certificate** over ℤ[φ]: W(c) = W₀ + Σ c_j W_j with W(c)(P − r cᵀ) = 0 and W(c) r ≠ 0 | `archive/counterexample.py` (standard library only) |
| Theorem 2, upper bounds dim H₄ = 0 and dim H₃^gen ≤ 1 | Exact ranks modulo 101, which lift to characteristic 0; also **exact** ranks over ℚ(√5) (90, and 89 at c = (1, 2, 3)) with independent code | `archive/counterexample.py`, `checks/counterexample_ranks.py` |
| Row-sum vector m = W₀ r: zero on the caps, nonzero at the duals of exactly 12 of the 15 faces containing a marked cap | **Exact** | `checks/row_sums.py` |
| Projective invariance of dim H₄ | Paper argument: H₄ is the stress space of the homogeneous coordinates (x_i, 1), which an admissible projective map changes only by a linear map and positive vertex rescaling | |
| Origin is a valid centre for every positive height assignment | **Exact** | `checks/starshaped.py` |
| Theorem 3, heights equal on opposite caps | **Computer-assisted** (perturbation to fifth order; Gröbner bases); the verifier passes | `archive/even/` |
| Theorem 3, all heights | **Computer-assisted** (odd and mixed sectors, mirror planes, axes); the verifier passes. Not independently rederived. The series recursion and the symmetry reduction are argued in prose and need review | `archive/`, `archive/PROOF.md` |
| Floating-point cross-check of Theorems 1–3 with an independently built stress system | All 4096 two-height assignments, 100 random ones, and every class of Theorem 3 agree | `checks/numeric_crosscheck.py` |

## 4. Running the checks

Requirements: Python 3.10+, SymPy, NumPy (for the cross-check only), and Singular 4.x. Tested with Python 3.15, SymPy 1.14.0, NumPy and Singular 4.4.1.

```sh
cd checks
python3 reduction.py            # exact, about 1 s
python3 rank_classification.py  # exact, about 5 s (calls Singular)
python3 starshaped.py           # exact, instant
python3 row_sums.py             # exact, instant (reads archive/stress.csv)
python3 counterexample_ranks.py # exact, about 1 s
python3 numeric_crosscheck.py   # floating point, about 3 s
cd ../archive
python3 counterexample.py       # exact certificate, standard library only
python3 verify_all.py           # the full computer-assisted classification, about 16 s
```

The scripts in `checks/` fail through explicit errors, not assert statements, so they also check under `python -O`.

## 5. Layout

| Path | Contents |
|---|---|
| `checks/` | Independent checks: the exact proofs of Theorem 1, the star-shapedness check, and the floating-point cross-check. `geometry.py` defines the vertices, faces and graph used by all of them. |
| `archive/` | The computer-assisted classification and the counterexample certificate, as received. `archive/README.md` and `archive/PROOF.md` give its own account. `archive/even/` is the even-heights part. |

## 6. Authorship and AI assistance

Author: Mklevns. The work was done with two AI systems.
- **OpenAI's ChatGPT** produced the reports that found these results, and both archives:
  - the uniform and independent-height experiments, and the 20 × 3 reduction as a claim;
  - the counterexample and its certificate;
  - the computer-assisted classification;
  - the Gale-duality explanation.

  `archive/` is the content of `pentakis-universal.zip` as received, apart from removed `__pycache__` folders; its `even/` folder is identical to the separately received `pentakis-even.zip`. SHA-256 of the received files: `pentakis-universal.zip` 31c99bc9149f45877fa5ad9750eb4658905e499ff9ec8c50ae4a359211b0cb77, `pentakis-even.zip` 9cd41760e0e0dcf418ab50c0f2b3016418f2b8b68780fcec3518836487f29b26.
- **Anthropic's Claude** wrote `checks/`, which shares no code with `archive/`:
  - the exact proofs of the reduction and of the rank classification (Theorem 1), using the spoke formula from the Gale-duality explanation;
  - the exact star-shapedness check;
  - the floating-point cross-checks;
  - the observation that the counterexample is a genuine vertex star.

Claims are labelled by how they are verified. The computer-assisted parts still need expert review; please open an issue.

## 7. Licence and citation

Code (Python, Singular): Apache-2.0 (`LICENSE`). Text (`*.md`): CC-BY-4.0 (`LICENSE-docs`). Cite as: Mklevns, *Stresses on the pentakis dodecahedron with independent cap heights*, Zenodo, [doi:10.5281/zenodo.25247517](https://doi.org/10.5281/zenodo.25247517) (concept DOI, all versions; v0.1.1 is [doi:10.5281/zenodo.25248057](https://doi.org/10.5281/zenodo.25248057), v0.1.0 is [doi:10.5281/zenodo.25247518](https://doi.org/10.5281/zenodo.25247518)). See `CITATION.cff` for details.

## References

- [W90] W. Whiteley, *The geometry of bivariate C¹₂-splines*, unpublished draft, 23 Feb 1990, §1 (reduction of trivariate vertex cones to the projected plane problem).
- Mklevns, *C¹ splines on the icosahedral vertex star with a displaced centre*, Zenodo, [doi:10.5281/zenodo.25240992](https://doi.org/10.5281/zenodo.25240992).
