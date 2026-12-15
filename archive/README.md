# A moving stress on the Pentakis graph with no fixed stress

The proposed equality $\dim H_3^{\rm gen}(h)=\dim H_4(h)$ fails for positive cap scales on the fixed graph. The counterexample has an affine stress that is nonzero at **every** center. The equality holds if the prescribed triangles must form the boundary of a convex polyhedron.

## A counterexample in two heights

Let $\varphi=(1+\sqrt5)/2$. Use the twelve cap directions $p_i$ given by the cyclic shifts of $(0,\pm1,\pm\varphi)$. For each triangle $f$ of these directions, characterized by pairwise dot products $\varphi$, put
$$
d_f=\varphi^{-2}\sum_{i\in f}p_i.
$$
The 20 vertices $d_f$ form the original dodecahedron. Connect two of them when their triangles share an edge. Connect cap $i$ to $d_f$ when $i\in f$. This gives 90 edges on 32 vertices.

Place cap $i$ at $h_i p_i$, with
$$
h_i=\begin{cases}
1 & p_i\in\{(0,1,-\varphi),(1,-\varphi,0),(-\varphi,0,1)\},\\
\varphi & \text{on the other nine caps}.
\end{cases}
$$
All three distinguished directions have pairwise dot products $-\varphi$. Their Galois conjugates form a face of the conjugate icosahedron. For $q_i=\sigma(p_i)$, $\sigma(\varphi)=1-\varphi$, the proposed mixed parametrization is exact. Take
$$
v=(1,1,1),\qquad
\alpha=\frac{3\varphi}{8},\quad
\lambda=\frac{\varphi-1}{8},\quad
s=\frac{11-7\varphi}{20}v,\quad
b=\frac{\sqrt5}{20}v.
$$
Then $1/h_i=\alpha+\lambda(q_i\cdot v)^2+p_i\cdot s+q_i\cdot b$.

## An independently checkable proof

Write $P$ for the unscaled coordinate matrix with rows $p_i,d_f$. Let $L$ be diagonal with entries $h_i$ on caps and 1 on the other vertices. Let $r=L^{-1}\mathbf1$. A stress is a skew matrix supported on the graph. The substitution $W_{\rm physical}=L^{-1}WL^{-1}$ gives
$$
W_{\rm physical}(LP-\mathbf1 c^\top)=L^{-1}W(P-r c^\top).
$$
The fixed kernel $H_4$ is thus defined by $WP=0$ and $Wr=0$. The moving kernel $H_3(c)$ is defined by $W(P-r c^\top)=0$.

The file [stress.csv](stress.csv) gives four exact skew matrices $W_0,W_1,W_2,W_3$. For an oriented edge $(i,j)$ each pair of columns $a,b$ means $a+b\varphi$ in entry $(i,j)$ and its negative in $(j,i)$. The first 12 vertices are the four sign pairs in lexicographic order with $-1$ before $1$, each followed by its two left cyclic shifts. The remaining vertices use the lexicographic order of their increasing face triples. Indices start at zero.

Set $m=W_0r$. The verifier checks by integer arithmetic that
$$
m\ne0,\quad W_0P=0,\quad
W_jP=m e_j^\top,\quad W_j r=0\quad(1\le j\le3).
$$
Consequently
$$
W(c)=W_0+\sum_{j=1}^3 c_j W_j,\qquad
W(c)(P-r c^\top)=0,\qquad W(c)r=m\ne0.
$$
This directly proves persistence. The certificate was obtained by choosing the first-order surviving origin stress and solving the three linear systems for $W_j$ above.

To bound dimensions from above, the verifier reduces $\varphi$ to 23 modulo 101. This respects $\varphi^2=\varphi+1$. The equilibrium matrix of the fixed problem has rank 90 there, while the projected matrix at $c=(1,2,3)$ has rank 89. Nonzero minors lift to characteristic zero. The projected minor is a nonzero polynomial in $c$, so the rank bound holds generically, including on a dense subset of every open neighborhood of the origin. The affine stress supplies the opposite bound. Thus
$$
\boxed{\dim H_4=0,\qquad \dim H_3^{\rm gen}=1.}
$$

Run the standalone verifier with Python 3.9 or later. It reads only the accompanying CSV and uses the standard library.

~~~sh
python3 counterexample.py
~~~

## The corrected theorem

The [classification proof](PROOF.md) gives a computer-assisted argument for all positive cap scales on this fixed graph. Rows of the table are disjoint after excluding the uniform case from the two fixed families. A direction $p_j$ defines four levels by the values of $p_i\cdot p_j$.

| Reciprocal cap heights $r_i=1/h_i$ | $\dim H_4$ | $\dim H_3^{\rm gen}$ |
|---|---:|---:|
| Uniform | 3 | 3 |
| Nonuniform $\alpha+q_i\cdot b$, or constant on each of four levels around some $p_j$ | 1 | 1 |
| $1$ on a triple with pairwise dot products $-\varphi$, $\varphi-1$ on its complement | 0 | 1 |
| Every other positive assignment | 0 | 0 |

There are exactly 20 exceptional labeled triples, one symmetry orbit. The specified two heights are absolute in the stated normalization of the dodecahedron.

**Convexity.** Choose an original edge $d_f d_g$ with incident caps $i,j$. If $f\cap g=\{i,j\}$, the coordinates give $d_f+d_g=p_i+p_j$. The midpoint has the convex representation
$$
\frac{d_f+d_g}{2}=\frac{r_i}{2}h_i p_i+\frac{r_j}{2}h_j p_j+
\left(1-\frac{r_i+r_j}{2}\right)0.
$$
In an exceptional assignment every adjacent pair has at least one cap with $r_i<1$, since the three distinguished directions are pairwise nonadjacent. All $r_i\le1$. The origin lies strictly inside the cap hull because the directions come in opposite pairs spanning space and all scales are positive. The last weight is positive, so every original edge midpoint lies inside the hull. This rules out the prescribed convex boundary. The fixed graph and positive scales alone still permit the counterexample.

## Reproduction

The full calculation uses Python, SymPy and the Singular executable. It was tested with Python 3.15, SymPy 1.14.0 and Singular 4.4.1.

~~~sh
python3 verify_all.py
~~~

The script starts with the independent counterexample check, runs the [even calculation](even/README.md), then rebuilds all matrices, tests the odd means and verifies the mixed classification. Generated intermediates go into temporary directories. See [verification.txt](verification.txt) for a complete run and [mixed.csv](mixed.csv) for all 906 terms of the normalized mixed scalar. The classification is an exact symbolic computation and has not been formalized in a proof assistant.
