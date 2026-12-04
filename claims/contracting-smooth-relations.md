---
id: contracting-smooth-relations
title: Short multiplicative rewritings force a computable nonzero annihilator
kind: lemma
status: audited
quantifier: "every modulus, finite list of units, and certified rewritings satisfying the stated column bounds"
assumes: []
depends_on: []
superseded_by: null
tags: [order-finding, index-calculus, deterministic-factoring]
---

Let $b_1,\ldots,b_r$ be units modulo $m$. For each $j$ suppose we have verified a rewriting

$$b_j^{d_j}=\prod_{i=1}^r b_i^{a_{ij}}\pmod m,\qquad d_j>\sum_i |a_{ij}|.$$

Then $E=|\det(\operatorname{diag}(d_j)-A)|$ is a positive common multiple of their orders. No independence, randomness, generation of the unit group, or prime factorization of $E$ is required. Indeed the columns of $D=\operatorname{diag}(d_j)-A$ lie in the kernel of the evaluation homomorphism $\mathbb Z^r\to(\mathbb Z/m)^\times$. The induced column-sum norm of $A\operatorname{diag}(d_j)^{-1}$ is strictly less than one, so $D$ is nonsingular. The columns of $D\operatorname{adj}D=(\det D)I$ prove the assertion. Hadamard gives $E\le\prod_j 2d_j$.

Two ways to **make** the rewritings, neither requiring an order: use a small smooth representative of $b_j^Q$, or start from a smooth unit $z$ and find a positive $k_j$ for which $z b_j^{Qk_j}$ again has a small smooth representative $w_j$. In the second case take $d_j=Qk_j$ and subtract the prime valuations of $z$ from those of $w_j$. If $z,w_j\le X$ and $Q>2\log_2 X$, this is a strict contraction even for $k_j=1$. A return to $z$ is useful: it gives a zero right-hand column and a nonzero exponent. See [[friable-progression-factorer]] and [[one-seed-smooth-return-factorer]].

[Stange, §1 and Theorems 1.1, 3.2](../papers/stange-multiplicative-relations.md) already uses multiplicative relations and rational linear algebra for factoring. Here the inequalities force nonzero determinant before one inspects any lattice index. [Finite checks](../checks/contracting_smooth_returns.py).

**Priority.** [Cinna Davis, October–November 2026](https://github.com/1337isnot1337/integer-factoring/blob/e878786/research/direct-discriminant-short-norms.md#single-target-relation-rows) previously used strict diagonal dominance for one relation per generator in a class group of discriminant $-4N$, with an [adjugate annihilator](https://github.com/1337isnot1337/integer-factoring/blob/87123e1/research/polynomial-ambiguous-extraction.md). The overlap is the determinant device; it is not a prior polynomial-time construction of the smooth modular returns in this claim.
