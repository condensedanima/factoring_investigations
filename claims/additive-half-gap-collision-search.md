---
id: additive-half-gap-collision-search
title: A hidden local collision tests an additive list of prime gaps in near-linear list time
kind: theorem
status: proved
quantifier: "all odd distinct semiprimes p<q with (q-p)/2 in the sum of the two explicitly generated lists; deterministic on the 3,7-mod-8 subclass"
assumes: []
depends_on: []
superseded_by: null
tags: [integer-factoring, structured-gaps, product-trees, local-orders]
---

Let $\delta=(q-p)/2$, $E=(N-1)/2$. Take finite integer lists $U,V$ generated from $N$, with $\delta\in U+V$ and polynomial-bit entries. There is a Las Vegas factorer costing $\widetilde O((|U|+|V|)\operatorname{poly}(\log N))$ expected bit operations after list construction. For a concrete unconditional class: if the half-gap has binary weight at most $h$ in $n=\lceil\log_2 N\rceil$ bits, cost is $\widetilde O(\sqrt{\sum_{i\le h}\binom ni}\operatorname{poly}(n))$. Both primes may be far apart. This saves a square root over testing every structured candidate; it is not a general factoring-time improvement.

Draw $g$ uniformly from $1,\ldots,N-1$, split on a nonunit, then test the gcd of $g^{N-1}-1$ with $N$. On a global identity skip this base. Its conditional probability among units is $D^2/[(p-1)(q-1)]\le1/2$ with $D=\gcd(p-1,q-1)$; the two coprime quotients of the neighbors are distinct. Otherwise either a factor was obtained or $g^{N-1}$ differs from 1 at both primes. Since

$$E+\delta=(p+1)(q-1)/2\equiv0\bmod(q-1),\qquad E+\delta\equiv N-1\bmod(p-1),$$

a true representation $\delta=u+v$ produces equality of $g^{E+u},g^{-v}$ at $q$ only. Form the set $V'=\{g^{-v}:v\in V\}$ with global duplicates removed, and $F(T)=\prod_{z\in V'}(T-z)$. At each $s=g^{E+u}$ gcd-test $F(s)$ if $s\notin V'$, but **$F'(s)$ if $s\in V'$**. This omits the globally identical point, not the entire row. A nontrivial gcd yields a factor; at the first gcd equal to $N$ scan this row skipping $z=s$. Every remaining difference is nonzero mod $N$, and at least one has a proper gcd. The true pair survives deletion. Monic product/remainder trees work over $\mathbb Z/N$ without division by nonunits; [Harvey–Hittmeir](../papers/harvey-hittmeir.md) use related local collision searches. On the $3,7\bmod8$ prime-pair class use $g=2$: a global Fermat identity gives a split with the ordinary squaring chain of $N-1$, since the local 2-heights of 2 are 1 and 0. Thus no randomness is needed there.

**Constructing the sparse lists.** Pad to an even number of positions with a leading zero. Divide the cycle of positions into two equal contiguous semicircles, trying every rotation. For a support of size $s\le h$, a rotation puts exactly $\lfloor s/2\rfloor$ support positions in the first half: rotating by one changes its count by at most one and the opposite rotation complements it. List all first-half subsets up to weight $\lfloor h/2\rfloor$ and second-half subsets up to $\lceil h/2\rceil$. Their cardinality product is bounded by the total number of subsets of weight at most $h$; their ratio is at most polynomial in $n$. Padding changes the total by at most two as a multiplicative factor. The $O(n)$ deterministic rotations therefore cost only the displayed polynomial overhead. On a list pair that does not contain the gap, check the rows just once on a usable base and advance if no split occurs; cycle through all rotations in the successful base trial. A supplied high-order generator, or a separate factoring oracle to exclude false global collisions, is not needed. [Finite collision and duplicate-row checks](../checks/balanced_order_buckets.py).