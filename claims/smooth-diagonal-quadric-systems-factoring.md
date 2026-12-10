---
id: smooth-diagonal-quadric-systems-factoring
title: Factoring from any unprescribed point on a smooth intersection of s diagonal quadrics in 4s variables
kind: theorem
status: proved
quantifier: "every fixed s>=1 and every integer to factor; the challenge supplies a common rational 3-space section which is a split quadric surface without its parametrization"
assumes: []
depends_on: [fixed-witt-space-factoring-hardness, prescribed-square-prime-pair-compression]
superseded_by: null
tags: [factoring, quadrics, smooth-complete-intersections, diagonal, rational-points]
---

Finding **any** rational point on the promised intersections is factoring-hard under expected-polynomial-time randomized reductions. No congruence, integrality, height, approximation or distribution is demanded of the point. Even the location of a three-dimensional projective linear subspace cutting out a rationally split quadric surface is public. For two equations the eight-variable pencil has a nonsingular member with an explicitly supplied complete hyperbolic decomposition. This differs from [[singular-liftable-quadrics-factoring]], where a prescribed residue was essential. On the promised subclass with the exhibited split surface section, there is a reverse polynomial-time reduction to integer factoring: solve the split quaternary restriction by [integral-lattice saturation and reduction](../log/2026-12-06-small-quadratic-pencils.md#computing-a-soluble-quaternary-zero-with-a-factoring-oracle-without-grh).

**The masked form.** Strip $2$ and the primes $\le s$, recognize primes and perfect powers, and take a surviving odd modulus $N$ with at least two distinct prime divisors. The first stage of [[prescribed-square-prime-pair-compression]], at $t=1$, gives either an actual factor or public $k\in\{1,2\},M=P_1P_2$ and a private $v$ uniform on the roots of $M$ modulo $N$, even conditional on all the published data. The primes $P_i\equiv3\bmod8$ satisfy $(-kN/P_i)=1$. By the local checks and Hasse–Minkowski argument in [[fixed-witt-space-factoring-hardness]], $\langle1,-M,kN\rangle$ is rationally isotropic. Thus $Q=\langle1,-M,kN,-kNM\rangle$ is split: its determinant is a square, so its binary complement to a hyperbolic plane is split too. Write $c_i$ for its four diagonal coefficients.

**Two equations.** For $1\le i\le4$ put $a_i=iN^2$. Publish the diagonal forms
\[
 F=\sum_i c_i((1-a_i)x_i^2+a_i y_i^2),\qquad
 G=\sum_i c_i(a_i x_i^2+(1-a_i)y_i^2).
\]
On $x=y$ they both restrict to $Q$. Their eight coefficient ratios are $a_i/(1-a_i)$ and its reciprocals: four distinct numbers below $-1$ and four distinct numbers between $-1$ and $0$. Hence the intersection is smooth over the algebraic closure. Also $F-G=\sum_i c_i(1-2a_i)(x_i^2-y_i^2)$, four explicit, mutually orthogonal hyperbolic planes. A hidden change of basis to exhibit this member is not part of the hardness. Over $\mathbb Q$ the intersection even contains lines, since the split surface does. It is consequently rational, but we do **not** exhibit a birational map: evaluating such a map at a general rational argument would give a point.

**Extraction, including prime powers.** More generally suppose that, in $s$ blocks of four variables $u_{ji}$, equation $F_j$ reduces to $Q(u_j)$ modulo $N^2$. Normalize a returned point to primitive integral coordinates. Check each coordinate's gcd with $N$ and return any proper gcd. Every coordinate is now either a unit or zero modulo $N$. If the first pair in any block is not both zero, $u_{j1}^2=M u_{j2}^2\bmod N$ gives a root $u_{j1}/u_{j2}$; their unit status agrees. Otherwise $N$ divides every coordinate of these pairs. Removing their square terms and dividing each congruence by $kN$ (with $k$ a unit at $N$) yields $u_{j3}^2=M u_{j4}^2\bmod N$. Some such pair must be units or all coordinates would have the common factor $N$. Compare the public root with $v$; the probability of a proper gcd is exactly $1-2^{1-\omega(N)}$. No hypothesis on the oracle's choice beyond independence from the private root given the challenge is needed. Repetition and recursion give complete factorization.

**The general smooth construction.** Work in $R=\mathbb Z_{(N)}$ (denominators coprime to $N$), clearing unit denominators at the end. Put $r_j=j$, $1\le j\le s$, and let $L_j$ be their Lagrange basis of degree $<s$. For each $1\le i\le4$ use nodes $t_{ij}=r_j+iN^2$ with Lagrange basis $L^{(i)}_j$. Define
\[
 w_{ij}=\sum_{h=1}^s L^{(i)}_j(r_h),\qquad
 F_k=\sum_{i,j} c_i w_{ij} L_k(t_{ij}) u_{ji}^2.
\]
Since $s<N$ and its small primes were stripped, all interpolation denominators are units. We have $w_{ij}\equiv1\bmod N^2$ and $L_k(t_{ij})\equiv\delta_{kj}\bmod N^2$. Thus all weights are nonzero and the extraction hypotheses hold. Interpolating $L_k$ at the shifted nodes and summing over $h$ gives $\sum_j w_{ij}L_k(t_{ij})=1$. On the public diagonal $u_{ji}=x_i$ all restrictions therefore equal $Q$.

Any $s$ coefficient columns are independent over $\mathbb Q$: after removing the nonzero scalars they are evaluations of a polynomial basis at distinct nodes, hence a Vandermonde minor. Over the algebraic closure no nonzero common zero can use $\le s$ coordinates, since then its squared coordinates would give a forbidden column dependence. At larger support some $s$ nonzero coordinates multiply an invertible minor of the coefficient matrix, so the Jacobian has rank $s$. The planted quadric makes the intersection nonempty. These are integral diagonal smooth complete intersections, not a padding by cones or disconnected varieties. All parameters have polynomial bit length. For $s=2$ the simpler symmetric formula above supplies the extra split-member promise.

[Finite interpolation, smoothness, prime-power and extractor controls](../checks/diagonal_block_mask.py). Neither the reverse reduction on this promised class nor the existence of points evaluates a hidden root in polynomial time without a factoring oracle.