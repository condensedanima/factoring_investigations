---
id: prime-pair-compression-height-floor
title: Prescribed-square compression gives many independent small classes but does not contract twice by resampling
kind: theorem
status: proved
quantifier: "every sufficiently large N=pq with X<p<q<=2X, uniformly in each prescribed unit square and all preceding public history"
assumes: []
depends_on: [prescribed-square-prime-pair-compression]
superseded_by: null
tags: [factoring, square-congruences, min-entropy, adaptive-descent]
---

Use [[prescribed-square-prime-pair-compression]] with fresh randomness. On a balanced semiprime, for each candidate integer $a\le H=(2/\sqrt3)\sqrt{2N}$ the accepted prime-pair step satisfies

$$\Pr(A=a)\ll \frac{\tau(a)(\log N)^2}{\sqrt N}.$$

This holds even if the algorithm chooses the CRT orientation and the tied shortest vector *after* seeing both primes. In particular for $B_0\le H$,

$$\Pr(A\le B_0)\ll B_0(1+\log B_0)(\log N)^2/\sqrt N.$$

Thus the first step reduces an arbitrary square to an integer of at most about half the input bit length. On the **same modulus** a second call cannot be relied on to halve the bit length again: a cofactor at most $N^{1/4}$ occurs with probability at most $N^{-1/4}(\log N)^{O(1)}$ per call, even for adaptively chosen public square targets. Nor does choosing the best of polynomially many fresh pairs overcome this bound. It is not a lower bound for other constructions.

**Counting pairs, not assuming equidistribution of reduced forms.** Keep $Z=8N^4$ and $B=N^3$ as in the construction. On a balanced semiprime $|G/G^2|=4$ and $\varphi(N)\asymp N$. Each ordered pair of raw integer candidates has mass at most $4/(B\varphi(N))^2=O(Z^{-2})$. Acceptance costs a factor $O((\log N)^2)$. A product $M$ of two *distinct primes* determines at most two ordered pairs, so each possible $M$ has conditional mass $O((\log N)^2/Z^2)$, also as an upper bound when a particular $k$ is required (joint probability). Distinctness is important here.

If $X^2+kNY^2=aM$, $M\in[Z^2,4Z^2)$, then $|X|\le 2Z\sqrt a$ and $|Y|\le 2Z\sqrt{a/(kN)}$. For $a\le H$ the latter bound is $<Z$ for large $N$. Neither coordinate can vanish: the lattice would force the other to be a multiple of $M$ (its slope is a unit), too long. The coordinates are coprime: a common prime outside $M$ can be divided out inside the lattice, contradicting shortest length; a prime of $M$ is at least $Z>|Y|$. It follows that $Y$ is a unit modulo $a$, since any prime dividing $Y$ and $a$ also divides $X$. Thus $X/Y$ is a root of $-kN$ modulo $a$. There are at most $4\tau(a)$ such roots. Indeed $kN$ is squarefree, so at a prime dividing $kN$ only a first power is possible and has one root; at the other odd prime powers there are at most two roots and at 2 at most four. The assertion includes $a=1$.

There are $O(Z\sqrt{a/N})$ possible $Y$. For each, the roots give $O(\tau(a)(Z/\sqrt a+1))$ possible $X$. Each pair determines $M$. Summing over $k=1,2$ bounds the number of eligible products by $O(\tau(a)Z^2/\sqrt N)$. Multiply by the mass per product. The cumulative bound uses $\sum_{a\le B_0}\tau(a)\le B_0(1+\log B_0)$. The only nonunit $a$ in the allowed range are bounded integer multiples of $p$ or $q$, of bounded divisor count. The chance the accepted row exposes a proper gcd is therefore $O((\log N)^2/\sqrt N)$. Sampling the initial units by gcd, or the trial-division fallback, can of course return a factor directly. On this balanced family their probabilities before a successful round are respectively $O((\log N)^2/\sqrt N)$ and exponentially small in $\sqrt N/(\log N)^2$.

**A constructive consequence.** For every fixed $C>0$ there is a polynomial-time randomized procedure which on *each* balanced semiprime splits it or outputs $\lceil(\log N)^C\rceil$ independent, positive rational square classes with representatives at most $H$ and roots at $N$, except with probability $N^{-c_C}$ for some $c_C>0$. Independent here means in $\mathbb Q^\times/\mathbb Q^{\times2}$; all the representatives are squares modulo $N$. These are actual roots, not oracle queries: prescribe $t=1$. The earlier [[crt-oriented-norm-square-classes]] supplies a deterministic implication from certain collisions to a divisor; this sampler does **not** inherit that implication. Its stronger supply applies to every balanced input and to any fixed polynomial output count.

To see independence, condition on any previous list. All its prime factors belong to a set $S$ of at most $O((\log N)^{C+1})$ primes; they need not be computed. If a new $a$ is dependent, its squarefree part is supported on $S$. Write $a=d u^2$ with $d$ squarefree and choose $\sigma=1-1/(4(C+2))>1/2$. Rankin's bound gives at most

$$H^\sigma\zeta(2\sigma)\prod_{l\in S}(1+l^{-\sigma})\le H^{\sigma+o(1)}$$

eligible integers. Indeed the log product is $O(|S|^{1-\sigma}/(1-\sigma))=o(\log N)$. The classical elementary divisor bound $\max_{a\le H}\tau(a)=H^{o(1)}$ in the pointwise estimate gives dependence probability at most $N^{-(1-\sigma)/2+o(1)}$, uniformly in the history. A union bound covers the requested polynomial number of rows. For a strict polynomial running-time cutoff allow $O_C((\log N)^3)$ candidate pairs per row, with a sufficiently large constant, using the uniform acceptance bound; the extra failure can be made $N^{-\Omega(1)}$. One may cap individual unit draws too, or return a proper gcd on a nonunit and reject zero. The independence certificate can be checked without factoring the representatives, by gcd refinement and exact square tests as in [[crt-oriented-norm-square-classes]]. The probability and height bounds are actual finite counting estimates followed by the fixed-progression prime theorem, not a smoothness or rank heuristic.

[Finite check of the norm certificates and coset coupling](../checks/prescribed_square_compression.py). No finite rank sample is used for the asymptotic assertion.
