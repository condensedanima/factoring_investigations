---
id: cubic-square-class-quartic-compression
title: A conic compresses a cubic torus square class to one quartic root test
kind: theorem
status: proved
quantifier: "every product of two distinct primes greater than 29, every unramified oriented cyclic cubic algebra, every norm-one input"
assumes: []
depends_on: [shanks-cubic-probe-rerandomization]
superseded_by: null
tags: [cubic-tori, factoring, modular-conics, quartics, Frobenius]
---

Let $A$ be the supplied cyclic cubic étale algebra over $R=\mathbb Z/N$, with deck generator $\sigma$ and norm-one torus $T$. There is a *single*, randomized expected-polynomial-time map from an individual $u\in T$ to a scalar $t\in R$. It does not use the factors, a quadratic selector, a square root of $u$, or a label saying how $u$ was sampled. Define

$$Q_t(Y)=(Y^2-t)^2-8Y+4t+12.$$

Then $u\in T^2$ **if and only if** $Q_t$ has a root modulo $N$. Under the map, the local roots are in bijection with the norm-one square roots of the original input, including an explicit inverse below. For uniform $T^2$ versus uniform $T$ on a mixed split/inert algebra the laws of the scalar alone are **exactly $3/4$ apart**. This is not the assertion that the root test is computable in polynomial time. The nontrivial compression is making its coefficients depend on just one scalar in a fixed family, while preserving the full gap on *every* mixed modulus.

The [earlier elliptic halving quartic](../log/2026-12-08-cubic-descent.md) already recovers witnesses from a quartic with independently varying trace and second coefficient. Here the conic forces their relation $e_2=-t-3$ on an arbitrary input **without changing its square class**. The resulting scalar family also has a direct all-semiprime search consequence, [[fixed-conic-image-inversion-factors]].

**Construction.** Write $u=b/\sigma b$. Obtain a unit solution by trying uniform $a\in A$ and taking $b=a+u\sigma a+u\sigma u\,\sigma^2a$. Locally the ratio map on units is onto $T$ (kernel the scalars; compare orders). Relative to any unit solution $b_0$, this linear map on $a=b_0 x$ gives $b_0\operatorname{Tr}x$; thus a trial succeeds with probability $(1-1/p)(1-1/q)$. The quadratic form $H(w)=\operatorname{Tr}(bw^2)$ is nonsingular by the perfect étale trace pairing. Choose a uniform projective point on the conic $H=0$. Keep unit $w$, put

$$b'=bw^2,\qquad x=b'/\sigma b'=u(w/\sigma w)^2,\qquad t=\operatorname{Tr}x,$$

and keep only $t^2+3t+9$ a unit. Retry failed conic samples for the **same** $u$; silently resampling $u$ could change its law. A proper gcd can of course be reported separately. Scaling $w$ by a scalar unit changes neither $x$ nor $t$.

Here is how to sample the conic without the prime factors or a uniform-solver assumption. In a coefficient chart with one coordinate set to 1 the bivariate equation has unit homogenized discriminant. [Adleman–Estes–McCurley, *Solving bivariate quadratic congruences in random polynomial time*](https://doi.org/10.1090/S0025-5718-1987-0866095-8) supplies one affine point $P$ in expected polynomial time. Choose a uniform projective direction through $P$ by sampling two coordinates until their pair is unimodular. Take their combination $v$ of a complementary basis to $P$. The second intersection is $H(v)P-B(P,v)v$, with $B$ the polar form; the tangent gives $P$ itself. Nonsingularity makes this a bijection from the pencil to the conic in each residue field, so it is exactly uniform, also under CRT. Neither the particular initial point nor the solver's output distribution matters. Over the algebraic closure the map $[w]\mapsto[bw^2]$ has degree four on the open torus and takes the conic to the trace-zero projective line. At most six points are lost to the three coordinate lines; outside them the branch exclusion removes at most eight more (the two fixed ratios of the deck map below, each with at most four preimages). Thus the retry probability is bounded away from one at both primes in the quantifier.

**Quartic and witnesses.** Since $\operatorname{Tr} b'=0$, $\sigma x=-1/(1+x)$. By [[shanks-cubic-probe-rerandomization]] the three geometric values $x_i$ are distinct roots of $X^3-tX^2-(t+3)X-1$. The four triples $v_i^2=x_i$, $v_1v_2v_3=1$ give the four values $y=v_1+v_2+v_3$. Expanding over the four even sign changes gives $Q_t(Y)$: the elementary symmetric sums of the $x_i$ are $t,-t-3,1$. The values are distinct: a difference is $2(\pm v_i\pm v_j)$, nonzero because $x_i\ne x_j$. The bijection is Frobenius equivariant on both fibers. It descends to the asserted bijection of roots over $R$. Explicitly recover the square root of $x$ from $y$ by

$$v=\frac{2(1+yx)}{y^2+2x-t}.$$

At coordinate $i$ the denominator is $2(v_i+v_j)(v_i+v_k)$, a unit. Multiplication by $\sigma w/w$ gives the original root of $u$. Conversely from a norm-one root of $u$ multiply by $w/\sigma w$ and take its trace. In particular on a mixed square input, two different returned quartic roots agree at the inert prime (the local torus has odd order), and disagree at the split prime. Their difference gives a proper gcd. This last statement does not produce the second root.

**Exact gap.** In the target with a split prime, $T_r=(\mathbb F_r^\times)^2$ has four square classes. There are four local quartic roots on the trivial class and none on the other three. At an inert prime $|T_r|=r^2+r+1$ is odd, so there is always exactly one. The event “there is a root modulo $N$” has probabilities $1$ and $1/4$ under the two mixed sources. Conversely the latter source is the former with mixture weight $1/4$ plus a law supported on rootless parameters. This proves equality, not just a lower bound, for TV. There is no gap if both primes are inert. The output uses no choices distinguishing the two primes.

There is an explicit scalar image formulation as well: completing the square shows that $Q_t(y)=0$ is equivalent to $(y-1)^2+z^2=-1$ with $t=y^2-2+2z$. Thus the unsolved recognition problem is the image of **one fixed quadratic function on one fixed conic**, not a general cubic-algebra sign or a data-dependent family of high-degree power maps. Sampling the conic is easy; prescribing its image is the extra equation. The polynomial support test here is not a list of bounded-degree Jacobi signs as in [[joint-jacobi-factor-or-indistinguishability]]. [Exact local and composite controls](../checks/cubic_quartic_compression.py).