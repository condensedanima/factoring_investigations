---
id: singular-liftable-quadrics-factoring
title: Prescribing a liftable singular CRT class on two smooth diagonal quadrics can encode factoring
kind: theorem
status: proved
quantifier: "every odd N with at least two distinct prime factors, including prime powers times coprime factors; two quadrics in thirteen variables"
assumes: []
depends_on: [effective-weak-approximation-quadrics]
superseded_by: null
tags: [factoring, quadrics, CRT, weak-approximation, local-obstructions]
---

A polynomial-time algorithm returning *any* rational point in a specified projective residue class, given only the promise that the class lifts locally and globally, would put complete integer factoring in randomized polynomial time. The challenge consists of a geometrically smooth pair of diagonal quadrics in 13 variables. Their **specified reduction**, not their characteristic-zero intersection, is singular.

Draw a uniform unit $v\bmod N$, release $M=v^2\bmod N$, but not $v$. Use coordinates $(X,Z,W_1,\ldots,W_{11})$ and the equations
\[
 X^2-MZ^2+N^3\sum_i W_i^2=0,\qquad 2X^2-MZ^2+\sum_i b_iW_i^2=0,
 \quad b=(1,-1,2,3,4,5,6,7,8,9,10).
\]
Specify $[0:0:1:1:0:\cdots:0]\pmod N$. Distinct diagonal coefficient ratios show geometric smoothness; the real choice $W_1=1$, other $W_i=0$, $X^2=N^3-1$, $MZ^2=2N^3-1$ shows real solubility. At $p^e\Vert N$ set $X=Nx,Z=N,W_1=1,W_2=w$, other $W_i=0$. Divide the first equation by $N^2$: the two equations in $x,w$ vanish modulo $p^e$ at $(v,1)$ with unit Jacobian determinant. They lift to exact local points. The unfactored published residue does *not* include the chart slopes. Arbitrarily deep truncations of these smooth characteristic-zero points satisfy the stronger Newton certificate in [[effective-weak-approximation-quadrics]] and therefore give existence of a rational point in the public residue.

For any returned point take primitive integral coordinates and set $x=X/N,z=Z/N$. Then $x^2-Mz^2=-N\sum W_i^2$, and $\sum W_i^2$ is a unit modulo $N$ (it equals $2u^2$ there for some unit $u$). Test the gcds of $z,x$ with $N$. Unless one is proper, $z$ is a unit: if $N\mid z$, then $N\mid x^2$, so the other gcd forces $N\mid x$, contradicting the exact identity modulo $N^2$. Hence $x/z$ is a root of $M$. The public challenge and the answer depend on the private root only through $M$. Comparing their root with $v$ returns a proper verified gcd with probability $1-2^{1-\omega(N)}$, at least $1/2$. This uses two roots per *odd prime power*, not squarefreeness. Handle primes, powers and the factor two separately and recurse.

Without the residue constraint the same equations admit bad answers; with a sufficiently accurate prescribed local slope the answer can merely echo the private root. Neither change is a factoring algorithm. [Full proof including the bad unrestricted chart](../log/2026-12-06-local-quadric-points.md#a-liftable-residue-that-conceals-a-square-root) · [finite controls](../checks/local_quadric_approximation.py).