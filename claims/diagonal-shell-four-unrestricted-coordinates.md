---
id: diagonal-shell-four-unrestricted-coordinates
title: Exact sampling of weighted integer shells with four unrestricted unit coordinates
kind: theorem
status: proved
quantifier: "every dimension k >= 4, nonnegative target m, positive integer diagonal coefficients and specified coordinate residue classes, with at least four unrestricted coefficient-one coordinates"
assumes: []
depends_on: [uniform-integral-four-square-shell]
superseded_by: null
tags: [quadratic-forms, exact-sampling, four-squares, variable-dimension]
---

Given binary $m,a_i,q_i,r_i$, sample exactly uniformly from all signed ordered solutions of $\sum a_i x_i^2=m$, $x_i\equiv r_i\pmod {q_i}$, or report that there are none. Assume $a_i,q_i>0$ and four of the pairs $(a_i,q_i)$ equal $(1,1)$. The expected bit cost is polynomial **jointly** in dimension and binary input length, with no bound on coefficient ratios. There is no factorization input or asymptotic solubility threshold.

**Prefix and suffix.** Reserve four free squares; write the other $s=k-4$ coordinates as $r_i+q_i t_i$, now taking nearest-to-zero representatives $r_i$. Subtract their minimum energies from $m$, obtaining $B$. Negative $B$ means empty by positivity; zero $B$ means independent tied minima and four zeros. Any positive $B$ is represented because the four reserved squares are free. When $s=0$ use [[uniform-integral-four-square-shell]]. Otherwise the residual is $n(t)=B-\sum_i f_i(t_i)$. On a signed ray $t_i=\eta d$, $d\ge0$,
\[
 f_i(\eta d)=bd+c\tbinom d2,\qquad b=a_i(q_i^2+2\eta q_i r_i)\ge0,\quad c=2a_i q_i^2.
\]
For $0<B<16s$ exact energy DP through $B$ and integer unranking suffice.

**Prefix tables.** The unrestricted table has budget $M=B$ and tag coefficient $g=B$. For each signed coordinate ray use up to two further tables: require $d\ge j$ and set $M=B-f_i(\eta j)$, with $g=b$ for $j=1$, $g=c$ for $j=2$. Skip $M\le0$ or $g=0$. Subtract the compulsory energy $f_i(\eta j)$ on the tagged coordinate. With nonnegative remaining energies $E_i$, let $C_T$ be the set in the tag for which $\sum_i\lfloor K E_i/M\rfloor\le K$, $K=\min(M,8s^2)$. This includes every feasible prefix satisfying the tag and its energy overshoot is at most $M/(8s)$ (zero if $K=M$). Bucket multiplicities are differences of interval lengths obtained by integer square root and intersection with the prescribed progression/ray. Convolution of the bucket counts through $K$ computes $|C_T|$ exactly, and integer unranking gives an exact uniform element. No array has length proportional to the numerical $m$ in the large-target branch.

Give a tag weight $w_T=M/2^{v_2(g)}$. Choose the tag in proportion to $w_T|C_T|$ and a uniform member; reject infeasible prefixes. For a feasible $t$ the mass is $W(t)/Z$, where $Z=\sum_T w_T|C_T|$ and $W(t)$ sums the weights of its active tags. Define $h(n)$ to be the odd part for positive $n$, and $h(0)=1$. Then $W(t)\ge h(n(t))$: take the least valuation among $B$ and the nonzero active Newton coefficients in the displayed formula. Its power of two divides $n$ and its tag has $M\ge n$ whenever $n>0$. At zero use the unrestricted tag.

**Equal mass.** For positive $n$, divide by 4 repeatedly while $8\mid n$: four squares summing to $0\bmod8$ are all even, so each division is bijective after rescaling. The reduced target $n_*\le4h(n)$; put $n_*=0$ for $n=0$. Write $A=\max(1,n_*)$ and $L=\operatorname{bitlen}B$. With probability $A\operatorname{bitlen}(A)/(4LW(t))$ run one raw four-square proposal from [[uniform-integral-four-square-shell]] at target $n_*$ and bound $A$, rescaling on success. Thus **each individual full solution has raw mass $1/(96LZ)$**, including a zero suffix. Retry the entire prefix-and-suffix trial, not just the suffix.

**Cost.** For each table map a prefix into one with residual $n\ge M/(8s)$. If needed, halve the distance above the compulsory minimum on a largest-energy coordinate, rounding down: discrete convexity drops at least half its energy, which was $>7M/(8s)$. This absorbs the overshoot and has at most $1+3s$ preimages. On a level-two tagged ray one of $d,d-1,d-2$ gives a residual of valuation at most $v_2(c)$ by the second difference. On a level-one ray at $d=1$ use the first difference $b$; at $d\ge2$ use $b+(d-1)c$ when $v_2(c)>v_2(b)$, otherwise use the second difference. Moving toward the minimum increases the residual. On the unrestricted tag either the residual already has valuation at most $v_2(B)$ or $B-n$ shows that some active coefficient does; use the same operation there. The second map has at most three preimages for a signed tag and at most $1+4s$ for the unrestricted tag. Consequently $w_T\le8s\,h(n')$ at the resulting positive residual $n'$. Summing over all tables and preimages gives $Z\le8s(1+3s)(1+16s)\sum_{t:\,n(t)\ge0}h(n(t))$. Since $r_4(n)\ge h(n)$ even at zero by Jacobi, the expected number of trials is $O((1+s)^3L)$. There are $O(s)$ tables with $O(sK^2)$ integer operations each and polynomial bit length throughout. This proof uses no measured acceptance rates.

[Full derivation, ordinary-sphere optimization and factoring comparison](../log/2026-12-08-many-square-sampler.md). [Implementation and exact finite controls](../checks/many_square_sampler.py). Contrast [[one-free-coordinate-shell-factors]]: changing the conditions on the four reserved axes is not supported by this algorithm.
