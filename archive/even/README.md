# The third-order Pentakis obstruction on the entire projective plane

For the fixed Pentakis graph with positive antipodal-even cap scales, the third-order test has **ten exceptional threefold directions** in addition to the six fivefold axes. Each threefold direction works at just two parameter pairs. Both fail at fifth order, and neither gives the specified convex boundary.

The resulting dimensions are

$$
\dim H_3^{\rm gen}=\dim H_4=
\begin{cases}
3 & \text{all heights equal},\\
1 & \text{one opposite pair distinguished, the other ten heights equal},\\
0 & \text{otherwise}.
\end{cases}
$$

This is a computer-assisted proof over $\mathbb Q(\sqrt5)$ for **even** heights. It leaves mixed and purely odd perturbations outside its scope.

## Coordinates and stress equation

Put $s=\sqrt5$ and $\varphi=(1+s)/2$. The twelve cap directions $p_i$ are the cyclic shifts of $(0,\pm1,\pm\varphi)$. Write $q_i$ for their conjugates under $s\mapsto-s$. A face $f=(i,j,k)$ of this icosahedron has all three pairwise dot products $\varphi$. Its dual vertex is $d_f=(p_i+p_j+p_k)/\varphi^2$. The 90 edges consist of 60 cap-face incidences and 30 pairs of neighboring faces. The reference matrix $P$ has the $p_i,d_f$ as rows.

Let $P_h$ scale the first twelve rows by $h_i>0$. Write $r_i=1/h_i$ on caps and $r_f=1$ on the dual vertices. Multiplication on both sides of a skew edge stress by the diagonal matrix of scales gives the equivalent projected equation

$$
W(P-t r u^\top)=0.
$$

Here $W$ is skew and supported on the graph. The dimension for generic projection centers $tu$ is $\dim H_3^{\rm gen}$. The fixed space $H_4$ also satisfies $WP=0$ and $Wr=0$. In particular fixed stresses work for every center.

A generic projected kernel of dimension $k$ yields $k$ formal solutions along a generic ray with independent constant terms. Indeed, over the field of rational functions in $u$, use the power series ring in $t$. The kernel is a direct summand since its quotient is the image, a free submodule of a free module over a principal ideal domain. Reduction modulo $t$ therefore preserves independence. An obstruction that is a nonzero polynomial in $u$ suffices to exclude a generic lift.

## Parity reduction and first order

Take one representative from each antipodal vertex and edge pair. On edges with $W_{-i,-j}=\pm W_{ij}$ define

$$
T_\pm W=WP,\qquad C_\pm W=Wr,\qquad U b=b u^\top
$$

on the representative vertices, flattening the coordinate rows. The ranks of the $48\times45$ matrices $T_+,T_-$ are respectively 42 and 45. Let $X$ be a basis matrix of $\ker T_+$, let the rows of $Y$ span the left kernel of $T_-$, and choose $S_\pm$ by inverting independent square submatrices and padding with zeros. The checker verifies $T_\pm S_\pm T_\pm=T_\pm$.

All initial stresses are even. Projecting a lift onto its alternating-parity part preserves the initial term, since $T$ reverses parity and $C$ preserves it. For $W_jP=(W_{j-1}r)u^\top$ the even-order equations have automatic compatibility. The six omitted conditions are pairing with $PA$ for symmetric $A$, independent because $P$ has rank three. They vanish because $P^\top W_{j-1}r=0$ by the previous equation and skew symmetry, also at order zero.

Set $G=YU$, $B_0=C_+X$, $K=C_+S_+U C_-S_-U$. The successive odd-order compatibility matrices are

$$
F_1=G B_0,\qquad F_3=G K B_0,\qquad F_5=G K^2 B_0.
$$

Indeed an odd correction is unique when solvable. At every even order one can add another $X b$. Thus through order five the equations are

$$
F_1 a_0=0,\quad F_3 a_0+F_1 a_2=0,\quad
F_5 a_0+F_3 a_2+F_1 a_4=0.
$$

Every even reciprocal height vector is uniquely $\mu+q_i^\top Dq_i$ on the caps, with $D$ real symmetric and traceless. The checker verifies the invertibility of the six evaluation rows and equality of the following two polynomial ideals in the five entries of $D$ and the mean $\mu$.

* The coefficients in $u$ of $\det F_1$.
* The $2\times2$ minors of the two rows $D,(D^2)_0$ written in traceless coordinates.

For $D\ne0$ this means $D^2$ is a linear combination of $D$ and the identity. The real spectral theorem gives at most two distinct eigenvalues. Absorbing the scalar part into the constant leaves

$$
r_i=\alpha+\lambda(q_i\cdot v)^2.
$$

The parameters $(v,\lambda)$ and $(c v,\lambda/c^2)$ describe the same heights for $c\ne0$. The uniform case $\lambda=0$ has $C_+X=0$ and hence three fixed stresses.

## Exact polynomial

Write $v=(x,y,z)$. In the bases constructed in build.py put

$$
n=(-\varphi x+(\varphi-1)y+z,\;(\varphi-1)x+y-\varphi z,\;2x)^\top.
$$

The code verifies the polynomial identities

$$
F_1n=0,\quad \ell^\top F_1=0,\quad
\operatorname{adj}(F_1)=\lambda^2 n\ell^\top .
$$

The row $\ell^\top$ is the exact polynomial quotient of the third adjugate row by $2x\lambda^2$. The factorization holds also on $x=0$. The ideal of its $u$-coefficients contains $x^3,y^3,z^3$, and $n$ is an invertible linear change of coordinates. Thus for every nonzero $v,\lambda$, the rank is two for generic $u$.

With $\kappa=(9960-4440s)/11$, the scalar in this normalization is

$$
\frac{\ell^\top F_3 n}{\kappa}=
\lambda\big[A f(\alpha)+\lambda B+\alpha\lambda C+\lambda^2 D_*\big],
\qquad
f(\alpha)=(1-\alpha/\varphi^2)(1-2\alpha/\varphi).
$$

Equivalently $\operatorname{tr}(\operatorname{adj}(F_1)F_3)=\lambda^2\ell^\top F_3 n$. The extra factor depends on normalization. The four blocks have respective degrees $6,8,8,10$ in $v$, all quintic in $u$. The CSV gives every nonzero coefficient. A row labeled D belongs to $D_*$. The six exponent columns refer to $v_1,v_2,v_3,u_1,u_2,u_3$, and the final two entries $a,b$ give the scalar $a+b\sqrt5$.

## Why the axis search is exhaustive

Let $H$ have 21 columns, one for each monomial of degree five in $u$. Each column contains the four coefficients from $A,B,C,D_*$. For $\lambda\ne0$ the test is

$$
H(v)^\top (f(\alpha),\lambda,\alpha\lambda,\lambda^2)^\top=0.
$$

The vector on the left of the pairing has nonzero last component, so a solution requires rank below four. The rank is projectively well defined by the four homogeneous row degrees.

On each affine chart, let $y,z$ denote the remaining two coordinates and $N$ the polynomial module generated by the columns of $H$ there. Define

$$
g(t)=t(t^2-1)(t^4-3t^2+1)(t^4-7t^2+1).
$$

The script classify.sing verifies by exact Gröbner reduction in all three charts that

$$
g(y)^3 e_j,\;g(z)^3 e_j\in N\qquad(1\le j\le4).
$$

If either value of $g$ is nonzero, specialization gives all four basis vectors. Hence both coordinates must belong to the eleven roots
$0,\pm1,\pm\varphi,\pm\varphi^{-1},\pm\varphi^2,\pm\varphi^{-2}$.
Taking the first nonzero projective coordinate to be one leaves exactly $121+11+1=133$ candidates. Their ranks are as follows.

| Rank | Count | Geometry |
|---|---:|---|
| 4 | 102 | Excluded |
| 3 | 15 | Opposite edges |
| 2 | 10 | Opposite faces |
| 1 | 0 | |
| 0 | 6 | Opposite vertices |

The axes are constructed separately from the conjugates of edge midpoints, face centers and vertices. The checker verifies distinctness, rank and the equations below for every one of the 31 axes. This accounts for all 31 rank drops, even over the algebraic closure.

## Parameters on each orbit

**Twofold.** Take $\|v\|=1$. The column space of $H$ is spanned by the columns of

$$
\begin{pmatrix}I_3\\ (761-349s,\;-77-75s,\;11-69s)/124\end{pmatrix}.
$$

The three resulting equations together with $b\lambda=1$ have Gröbner basis $\{1\}$.

**Threefold.** Take $\|v\|^2=3$, for example $v=(1,1,1)$. The column space has basis

$$
\begin{pmatrix}
1&0\\0&1\\-25+11s&-3+s\\-61+21s&-12+2s
\end{pmatrix}.
$$

Dividing the second equation by $\lambda$ and reducing yields

$$
4\alpha+(26+6s)\lambda=3+s,\qquad
320\lambda^2+(20+4s)\lambda+s-5=0.
$$

In particular $\lambda=(-5-s\pm\sqrt{430-70s})/160$. The two pairs are approximately $(0.736184567,0.058131368)$ and $(2.773161318,-0.148582218)$. For an arbitrary representative of this projective axis replace $\lambda$ in the two equations by $\lambda\|v\|^2/3$. Neither pair has $f(\alpha)=0$. The roots $\varphi^2,\varphi/2$ of $f$ therefore yield no new directions.

**Fivefold.** For $v=q_i$ the two possible values of $(q_j\cdot v)^2$ are $(3-\varphi)^2$ on the distinguished pair and $(1-\varphi)^2$ elsewhere. These are unequal, so this family describes every choice of two such heights. The direct identity $C_+Xn=0$ verifies that its initial stress is fixed. The generic first-order rank gives an upper bound of one for any nonuniform choice.

## The two threefold branches at fifth order

Write $\tau=t^2$. A lift through fifth order requires

$$
(F_1+\tau F_3+\tau^2F_5)(a_0+\tau a_2+\tau^2 a_4)=0\bmod \tau^3,\qquad a_0\ne0.
$$

Multiplying by the adjugate shows that the determinant must vanish modulo $\tau^3$, because some coordinate of the vector is a unit. For each of the ten axes, fifth.sing works modulo the two parameter equations above. At $u=(1,2,3)$ the determinant has zero constant and linear terms and an invertible quadratic coefficient. Invertibility is checked by adjoining this coefficient to the parameter ideal and reducing 1 to zero. Thus it is nonzero on **both** branches. A single evaluation suffices to prove that this coefficient is not the zero polynomial in $u$ for either branch. This excludes generic lifts, completing the dimension argument.

## Which configurations can be convex?

All threefold axes above have $\|v\|^2=3$. The Cauchy–Schwarz bound gives $0\le(q_i\cdot v)^2\le3(3-\varphi)<4.15$. For the positive root $0.058<\lambda<0.059$ and $0.72<\alpha<0.74$. For the negative root $-0.149<\lambda<-0.148$ and $2.76<\alpha<2.78$. These rational bounds follow by bracketing the two roots of the quadratic and using the linear equation.

* On the positive branch, $0<r_i<1$ for every cap. Across an original edge $d_f d_g$ whose two incident caps are $i,j$, the midpoint is $(p_i+p_j)/2$. This is a convex combination of $h_i p_i,h_j p_j$ and the origin with weights $r_i/2,r_j/2,1-(r_i+r_j)/2$. The origin lies in the interior of the antipodal cap hull. Thus the edge midpoint is interior and the original edge cannot be a boundary edge.
* On the negative branch, $r_i>2$ for every cap. The centroid of the five original vertices adjacent to cap $i$ is $\varphi^2 p_i/(\varphi+2)$. Since $h_i<1/2<\varphi^2/(\varphi+2)$, the cap lies strictly inside the original dodecahedron.

The graph construction verifies both geometric identities exactly. For a convex realization with this boundary, third order alone thus leaves only the admissible fivefold cases among nonuniform even heights.

## Reproduction

Run `python verify.py` in this directory with SymPy and the Singular executable available. Tested with Python 3.15, SymPy 1.14.0 and Singular 4.4.1. The verifier regenerates all matrices and polynomials in a temporary directory, checks the three projective charts and all exceptional axes, and compares the regenerated CSV with coefficients.csv. Use `python verify.py --export fresh.csv` to save a second copy. The run log is in verification.txt.

The scripts use $x,y,z$ for the axis, $u,v,w$ for the displacement, and $a,L$ for $\alpha,\lambda$. In fifth.sing the variable named t represents $\tau$. The proof uses exact symbolic calculations and has not been formalized in a proof assistant.
