---
id: tetrahedral-class-pair-entropy
title: Support size and one cubic symbol recover the unordered tetrahedral Frobenius pair in SZK
kind: theorem
status: proved
quantifier: "all distinct prime factors p,q>29 of N=pq and every t for which t^2+3t+9 is a unit"
assumes: []
depends_on: [tetrahedral-frobenius-rerandomization, shanks-cubic-explicit-aggregate]
superseded_by: null
tags: [tetrahedral, Frobenius, statistical-zero-knowledge, entropy, quantum-measurement]
---

Let $S=S(N,t)$ be the output set of [[tetrahedral-frobenius-rerandomization]]. Its local conjugacy classes at the two primes have four possibilities: identity $I$, double transposition $V$, and oriented cycles $C_1,C_2$. **Every predicate of their unordered pair is in SZK**, on the stated promise. In particular one can distinguish the two possibilities “four local quartic roots” and “no local quartic roots” inside the split cubic block, without giving the reduction either prime. This is a decision-class result. If both primes are already promised inert, deciding equality of the two orientations is in deterministic P by the cubic symbol alone.

For $g$ in these classes let $z_g=|Z_{A_4}(g)|$, respectively $12,4,3,3$. At each $r=p,q$ the pencil parametrizes $r+1$ projective directions, $e_r$ of them excluded with $0\le e_r\le14$. Each admissible scalar of the prescribed class has **exactly $z_g$ preimages**. These are the fiber counts in [[tetrahedral-frobenius-rerandomization]], not an equidistribution approximation. Consequently, writing $Z=z_{g_p}z_{g_q}$,
\[
 |S|=\frac{(p+1-e_p)(q+1-e_q)}{Z}.
\]
For $p,q>4096$ this gives $|Z\,|S|/N-1|<1/100$. The six products $9,12,16,36,48,144$ identify the unordered pair of **centralizer sizes**, since the three individual sizes are $3,4,12$. Distinct products have ratio at least $4/3$. If one prime is at most 4096, bounded trial division yields both; at either prime compute $X^r$ in the Shanks algebra for the cubic translation, and the degree of $\gcd(Q_t(Y),Y^r-Y)$ for the quartic root count. This takes polynomial time, including at the large second prime.

The sampler is exactly uniform on $S$, so its output entropy is $\log_2 |S|$. For each consecutive pair of candidate densities $a<b$ among $1/Z$, compare it to the entropy of the uniform distribution on $[0,\lfloor N(a+b)/2\rfloor)$. On opposite sides the support sizes differ by a factor greater than $1.1$: use $b/a\ge4/3$, the one-percent relative bound, and $N>4096^2$. Sixteen independent copies give an entropy gap greater than two bits. To implement fixed-size sampling circuits, truncate the bounded-rejection samplers so their TV error is at most $2^{-20}/(1+\lceil\log_2(2N)\rceil)^2$ per copy. Entropy continuity costs less than $1/4$ bit over the sixteen copies on either side. Thus each of the five nonadaptive comparisons is a promised [Goldreich–Vadhan Entropy Difference instance](../papers/goldreich-vadhan-entropy-difference.md). Boolean combinations of these comparisons stay in SZK by [Sahai–Vadhan, Corollary 4.14](../papers/sahai-vadhan-statistical-difference.md).

The polynomial-time Eisenstein symbol in [[shanks-cubic-explicit-aggregate]] returns $i_p+i_q\pmod3$, where $i=0$ for $I,V$ and $i=j$ for $C_j$. With one 3-cycle, this gives its orientation. With two, sums $2,0,1$ mean $\{C_1,C_1\},\{C_1,C_2\},\{C_2,C_2\}$ respectively. Thus even the mixed orientation case is unambiguous up to exchanging the primes. Under the two-inert promise, the symbol is nontrivial exactly when the orientations agree, without a size comparison.

**What the quantum measurement would require.** If given the *pure* state $|S\rangle=|S|^{-1/2}\sum_{u\in S}|u\rangle$, its additive Fourier zero probability is $|S|/N$. The six candidate densities have minimum separation $1/144$; the relative error above contributes less than $1/900$ in absolute value. Constant additive precision (for example $1/1000$) therefore identifies $Z$. This is a test of **state preparation**, not a claimed quantum implementation of that preparation. Retaining and tracing out the seed of the classical sampler gives instead the diagonal mixture of $|u\rangle$ over $S$, whose Fourier zero probability is exactly $1/N$ for every $S$. The ordinary sampler alone also supplies no BPP entropy estimator.

[Exact root counts, density decisions, cubic orientations and zero-mode controls](../checks/tetrahedral_class_pair_readout.py).
