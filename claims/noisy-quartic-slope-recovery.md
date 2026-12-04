---
id: noisy-quartic-slope-recovery
title: Sparse correct predictions of a quartic slope at word-sized primes suffice to split
kind: lemma
status: proved
quantifier: "each fixed positive integer c, all sufficiently large N=pq with distinct p,q both 1 mod 4, a Jacobi-negative unit, and predictions meeting the agreement bound"
assumes: []
depends_on: [quartic-trace-ratio]
superseded_by: null
tags: [quartic-interference, list-decoding, lattices, partial-information]
---

Put $n=\lceil\log_2 N\rceil$ and fix a unit $a$ with $(a/N)=-1$. Let $r$ be the unknown prime where $a$ is a nonsquare. Write $r=U^2+W^2$ with $U$ odd and $W$ even, and put $u=W^2$, $v=U^2$. The pair is positive, coprime, and $u+v=r$. For $Q=n^{2c+2}$, take all primes $Q<\ell\le2Q$. Suppose we get one proposed residue $b_\ell\in\mathbb F_\ell$ per prime. It suffices that **at least an $n^{-c}$ fraction** satisfy $\ell\nmid v$ and $v b_\ell\equiv u\pmod\ell$. Errors may take arbitrary values, and we do not need to locate a single good prime in advance. Deterministic polynomial bit time suffices to recover a factor. Here $c$ is fixed, not input, and the work to generate the predictions is separate.

**Connection to the traces.** By [[quartic-trace-ratio]], the exact rational number $(T_N(a)/T_N(1))^2$ equals $u/v$. Squaring removes signs across the auxiliary primes. An exact squared trace quotient at a prime not dividing $T_N(1)$ supplies a correct prediction, but the lemma does not require computing either trace. The exceptional primes dividing $T_N(1)$ have product at most $4\sqrt N$. A Jacobi-negative $a$ can be found in polynomial time under quadratic Dirichlet GRH; for $N\equiv5\bmod8$ in this family take $a=2$ without a search. This result targets the same factoring promise as [[untwisted-interference-decoding]] without the real-intensity precision requirement. It does not compute the untwisted intensity by itself.

**Interpolation over the integers.** Let $P=\prod\ell$ and let $G$ be the product over correct primes, used only in the proof. For an integer $d\ge1$, form the lattice of $d+1$ coefficients satisfying $\sum_{j=0}^d c_j b_\ell^j=0\pmod\ell$ for every $\ell$. It has determinant $P$: its constant-coordinate column maps onto $\prod_\ell\mathbb F_\ell$ by CRT. Explicit row basis: $(P,0,\ldots,0)$ and, for $1\le j\le d$, $(-b^j\bmod P,e_j)$, where $b$ is the CRT of all predictions. LLL (parameter $3/4$) yields a nonzero row with Euclidean norm at most $2^{d/4}P^{1/(d+1)}$. Write $H(X,Y)=\sum c_jX^jY^{d-j}$. For every good prime $H(u,v)\equiv0$. Thus $H(u,v)=0$ over the integers whenever

$$ G>(d+1)\,2^{d/4}P^{1/(d+1)}N^d. $$

The right side bounds $|H(u,v)|$. Find all rational roots of the nonzero polynomial $H(X,1)$ by deterministic polynomial factorization over $\mathbb Q$. For each reduced positive root $s/t$, test whether $s+t$ is a proper divisor of $N$ (one may also check that $s,t$ are squares). The true root gives $r$. Extraneous roots cannot give a wrong factor because we test divisibility.

**Cost and agreement.** $\log P=(1+o(1))Q$ by the prime number theorem. All primes are in one dyadic interval, so $\log G\ge(1-o(1))n^{-c}\log P$. With $d=\lceil4n^c\rceil$, the term $\log P/(d+1)$ uses at most one quarter of $n^{-c}\log P$; $d\log N+O(d+\log d)=O(n^{c+1})=o(n^{-c}\log P)$. Everything has polynomial size in $n$, including the prime list. The same proof works with other agreements when the displayed product inequality holds. This is an application of the [Chinese-remaindering-with-errors](https://eprint.iacr.org/1999/002) interpolation idea, not a new lattice decoding algorithm.

**Missing prediction.** One uniform residue per prime has hit probability only $1/\ell$, much smaller than the required fraction in this schedule. A correct-on-average assertion must fix $N,a$ and average over the **auxiliary primes**, not over semiprimes. Existence of a polynomial predictor on every input is a sufficient target, not independent evidence for a factoring algorithm: knowing the factors would supply it. [Finite check with deliberately corrupted trace residues](../checks/quartic_noisy_slope.py).
