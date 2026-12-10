---
id: singleton-projective-extractor-degree
title: Singleton extraction on fixed progression blocks requires nearly quadratic rational degree
kind: obstruction
status: proved
quantifier: "some length-M balanced semiprime blocks and suitable public fields; also some length-M small-factor blocks with a contiguous length-O(M log M) cofactor interval"
assumes: []
depends_on: ["marked-orbit-resultant-jets"]
superseded_by: null
tags: ["factoring","interpolation","degree-lower-bound"]
---

Fix both blocks and the field. One rational expression $U(N)/V(N)$ returning the isolated small divisor on all the chosen balanced semiprime targets requires $\max(\deg U,\deg V)=\Omega(M^2/\log^2 M)$ for some length-$M$ progression blocks. If the second block must instead be contiguous, there are length-$M$ first blocks and contiguous cofactor intervals of length $O(M\log M)$ where degree at least $M(M-1)/2$ is necessary; those targets need not be semiprime.

For the first assertion partition $[H,2H]$, $H=M^4$, into length-$M$ blocks at a step $r\asymp\log M$. Some block contains $u\gg M/\log M$ primes. Do the same on $[8H,16H]$ with step $16rM$, obtaining $v\gg M/\log M$ primes $b_j$. The product clusters indexed by $b_j$ are disjoint. On each cluster $XV/U=b_j$ must hold at the $u$ nodes. Over $\mathbb R$, cancel the gcd of numerator and denominator, losing at most its degree in nodes. Each gap with equal endpoint values must contain a pole or a zero of the derivative. The derivative numerator has degree at most twice the rational degree, so the original degree is $\Omega(v(u-1))$; a constant pair can interpolate only by losing whole clusters. Applying the argument to homogeneous interpolation constraints shows a maximal integer minor is nonzero. Its logarithmic size is $O(M^4\log M)$ by Hadamard, so a prime in $[100H^2,200H^2]$ avoids it and transfers the rank.

For the contiguous variant put $H=M^6$, choose a cofactor interval with $M$ primes $b_j$ in $[8H,16H]$ by pigeonholing, and use symbolic $a_i=1+it$ over $\mathbb F_\ell(t)$ for $\ell\asymp H^2$. Specialize a hypothetical nonzero pair at $t=0$ after removing its common $t$-power. Monic divisibility gives $(X-b_j)^M\mid XV_0-b_jU_0$. The Wronskian of $(XV_0,U_0)$ has degree at most $2d$ and vanishes to order at least $M-1$ at each node. For $2d<M(M-1)$ it is identically zero. Since the degrees are below the characteristic, a nonzero quotient is constant, incompatible with the nodes unless at least $M-1$ of those powers divide $U_0$. The case $U_0=0$ is also incompatible by divisibility. A nonzero interpolation minor has degree $O(M^4)$ in $t$; specialize at $t=r/A$ for some $H\le A\le2H$ away from its roots, and rescale to the integer block $A+ir$. Its entries lie below $\sqrt N$ and within a factor of two of one another, so each prescribed divisor really is isolated.

These bounds constrain one field-rational function with blocks fixed, not field-operation complexity, a branching extractor, or an algorithm changing blocks. [Full proof](../log/2026-12-09-subresultant-orbit-doubling.md#degree-obstructions-on-the-promise); [finite controls](../checks/subresultant_orbit_doubling.py).

The rational-function model abstracts the singleton request in [[marked-orbit-resultant-jets]].
