---
id: small-degree-congruence-targets
title: Sublinear degree suffices for the congruence decision reduction
kind: theorem
status: proved
quantifier: "all binary integers N with n=ceil(log_2(2N)); oriented full-character target-prime construction"
assumes: []
depends_on: [separable-root-decision-factoring, two-primary-public-character-rows]
superseded_by: null
tags: [factoring, polynomial-congruences, Bombieri-Vinogradov, degree, primorial]
---

Put $\beta_0=15/(32\sqrt e)$. For every fixed $\gamma>\beta_0$, the queries in [[separable-root-decision-factoring]] have degree $O_\gamma(n^\gamma)$. In particular $O(n^{0.2844})$ suffices, with $n$ the input bit length, **not the integer**. A simpler square-root-scale proof below uses only targets $3\bmod4$.

**Choice of targets.** For large dyadic $x$ choose $R\asymp\sqrt x/(\log x)^B$ with $B$ a sufficiently large fixed integer. Use odd auxiliary primes $r\in[R,2R]$. Count pairs $(r,\ell)$ with $x<\ell\le2x$ prime, $\ell\equiv3\bmod4$ and $\ell\equiv1\bmod r$. At each $r$ these conditions select one reduced class modulo $4r$. The ordinary [Bombieri–Vinogradov theorem](https://kskedlaya.org/ant/chap-bombieri.html), at both endpoints and by partial summation, gives total absolute error $O(x/\log^3 x)$ in comparison with $(\operatorname{Li}(2x)-\operatorname{Li}(x))/\varphi(4r)$. Its square-root range contains $8R$ on choosing $B$ large enough. Summing the main terms gives $\gg x/\log^2 x$ by the prime number theorem on $[R,2R]$. Pairs with $r^2\mid\ell-1$ cost $O(x/R+R)$ even counting all integers in the progressions. At most two retained $r$ divide the same $\ell-1$ since $R^3>2x$. Thus $\gg x/\log^2 x$ distinct targets remain. For each of them every full prime-power factor of $\ell-1$ is at most $\max(2R,2x/R)$: the distinguished $r$ occurs once, and all other prime powers divide its cofactor. Bounding just the largest *prime* factor would not justify this step.

Take $x$ a power of two comparable to $n\log^2(2n)$. The product of the retained primes exceeds $N$ for large $n$, since its log is $\gg x/\log x$. The algorithm can simply sort the $3\bmod4$ primes of the octave by their largest full prime-power divisor of $\ell-1$ and take the shortest prefix with product exceeding $N$, doubling $x$ if the whole list is insufficient. This needs no Bombieri–Vinogradov constants. Every degree is $O(\sqrt n\,\log^{B+1}(2n))$, including the $O(\log n)$ masking overhead. Trial division of the candidate small $\ell-1$ and stripping the target primes from the cofactor are public polynomial work.

**Smaller targets without a progression condition.** Fix a rational $\beta\in(\beta_0,\min(\gamma,1))$, or take any such $\beta<1$ if $\gamma\ge1$. [Lichtman, Theorem 1.1](../papers/lichtman-shifted-primes.pdf#page=1), at shift $1$, gives $\gg_\beta x/\log^{C_\beta}x$ primes $x<\ell\le2x$ with largest *prime* factor of $\ell-1$ at most $x^\beta$. Among all integers in the octave, those with $r^j\mid\ell-1$, $j\ge2$, $r^j>x^\beta$, cost $O((x^{1-\beta/2}+\sqrt x)\log x)$: sum $2x/r^j+1$ for $x^{\beta/j}<r\le(2x)^{1/j}$, bounding the reciprocal sum for each $j$ by $O(x^{-\beta(1-1/j)})$. This is negligible. Thus there are enough targets with **every full prime power** at most $x^\beta$. No assertion that these primes lie in $3\bmod4$ follows from Lichtman's theorem. Instead use [[two-primary-public-character-rows]] also at $d=2^f>2$. The same congruence tests and weighted-column decoding then apply at all target primes.

Starting at a dyadic $x$ comparable to $n$, double until the product of the accepted targets exceeds $N$. No value of $C_\beta$ is input. The successful octave has $x=O_\beta(n\log^{C_\beta+1}(2n))$ by the preceding count. Enumeration, primality tests and complete factorizations of $\ell-1$ are polynomial in $n$; the rational power comparison can use integer powers. The maximal degree $O(x^\beta+\log n)$ is $O_\gamma(n^\gamma)$, as asserted.

**Why this technique cannot reach constant degree.** Suppose the method still reads every full prime-power character of each target $\ell$ and CRTs residues across distinct target primes until their product exceeds $N$. With degree cap $D$ on those characters, $\ell-1\mid M_D=\mathrm{lcm}(1,\ldots,D)$ for each target. Hence $\log N<\tau(M_D)\log(M_D+1)$. Now $\log M_D=O(D)$ and $\log\tau(M_D)=O(D/\log D)$: each prime $\sqrt D<p\le D$ contributes $\log2$ and the rest contribute at most $O(\sqrt D\log\log(3D))$. Inversion gives $D=\Omega(\log n\,\log\log n)$ as $n\to\infty$. This is a constraint on the *full-character CRT decoder*. It does not preclude a different bounded-degree decision reduction, adaptive decoding, or combining incomplete residues. Nor does the upper bound provide a decider for the new degrees.

[Exact finite target and CRT controls](../checks/small_degree_targets.py). Finite counts check the filtration and the distinction between primes and prime powers; the distribution estimate is analytic.
