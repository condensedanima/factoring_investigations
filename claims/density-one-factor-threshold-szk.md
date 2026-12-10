---
id: density-one-factor-threshold-szk
title: An unconditional statistical zero-knowledge threshold problem covers almost all balanced fixed-support inputs
kind: theorem
status: proved
quantifier: "each fixed k>=2; all but O_k(X^{-delta_k}) of ordered distinct-prime k-tuples in [X,2X] for some delta_k>0, all thresholds simultaneously"
assumes: []
depends_on: [cyclic-frobenius-square-subgroup-probe]
superseded_by: null
tags: [factoring, statistical-zero-knowledge, density-one, CRT, Linnik]
---

Fix $k\ge2$. There is one unconditional promise problem in SZK that decides the least-prime-divisor threshold, for **all thresholds simultaneously**, on a set containing all but $O_k(X^{-\delta_k})$ of the distinct-prime products $N=r_1\cdots r_k$, $X\le r_i\le2X$, for a fixed $\delta_k>0$. Equivalently, an explicit deterministic transformation gives SD sampling circuits that have the right far/close answer on that proportion of these inputs. The exceptional moduli need not be recognizable in P. This does not assert worst-case membership without the small-anchor hypothesis or an average-case polynomial-time factorer.

Use the following promise, independent of the threshold: the product is squarefree with at most $k$ prime factors, and the singleton selectors and individual anchors used in [[bounded-prime-factor-threshold-szk]] exist below a fixed polynomial in the bit length (small factors are handled directly). Its nonadaptive decoder uses the unconditional [[cyclic-frobenius-square-subgroup-probe]]. GRH was used in the other note only to show the promise holds everywhere at bounded $k$. Here we prove a power-saving unconditional exception bound. It suffices to use the true exponent guess $e=1$.

Write $n_0=\lceil\log(3X)\rceil$ and fix a prime power $d=h^f\le C_k n_0^2$; this includes all required target degrees. For a chosen slot $i$, an anchor $t\equiv1\bmod d$ must have discrete log not divisible by $h$ at $r_i$, and divisible by $d$ at every other $r_j$. On independent uniform residues modulo any prime $t\ge3$ of that progression, this event has probability

$$p_t=(1-1/t)^k(1-1/h)d^{-(k-1)}\gg_k n_0^{-2(k-1)}.$$

This includes rejection of nonunits. For quadratic selectors take $t\equiv1\bmod4$ and prescribe a positive Legendre sign for $r_i\bmod t$ and negative signs at every other slot. The success probability is $(1-1/t)^k2^{-k}$. At prime inputs reciprocity gives the required signs at $r_j$. We use positive integers in place of the $r_j$ for the counting argument, without interpreting those integers as primes.

**Enough small places, unconditionally.** Fix $A=2k+8$. For each $d$, obtain at least $M=\lceil n_0^A\rceil$ different primes $t\equiv1\bmod d$ below $n_0^{B_k}$, for a constant $B_k$: choose a prime $m$ between $2M$ and $4M$, then for each $1\le b<m$ apply [Linnik's least-prime theorem, e.g. Xylouris, §1](https://www.impan.pl/shop/publication/transaction/download/product/83078) to the reduced class $1\bmod d, b\bmod m$. Distinct $b$ give distinct primes and the modulus $dm$ is polynomial in $n_0$. The selector case uses $d=4$ for this prime supply. The actual reduction scans its polynomial grid; it does not need to identify this subcollection. A polynomial in $\log N$ with fixed enlarged constants contains all these grids.

**Simultaneous control on an integer box.** Take any $M$ of the indicated primes and draw each of the $k$ input coordinates uniformly and independently from the integers in $[X,2X]$. Compare with a reference experiment having independent uniform residue vectors at all the $t$. Let $Z=\sum_t(1_{E_t}-p_t)$, $\mu=\sum_t p_t\gg_k n_0^{A-2(k-1)}$. In the independent experiment, for integers $s\le\mu$, the elementary Bernstein tail inequality and tail integration give $\mathbb E Z^{2s}\le(C s\mu)^s+(Cs)^{2s}$ with an absolute $C$ after increasing it. The integer-box and reference expectations of any monomial of $2s$ centered terms differ by at most $O_k(n_0^{2B_k s}/X)$: it uses residues at at most $2s$ distinct primes, which CRT combines into a single modulus at most $n_0^{2B_k s}$, and on each interval the incomplete last residue block costs at most the modulus divided by its length. Each monomial is bounded by one, including repeated indices. Expanding the moment costs at most $M^{2s}$ such errors. Missing every event forces $Z=-\mu$, hence

$$\Pr(\text{no witness})\le (Cs/\mu)^s+(Cs/\mu)^{2s}+O_k\big(X^{-1}(M/\mu)^{2s}n_0^{2B_k s}\big).$$

Choose $s=\lfloor\log X/(8(B_k+2k+2)\log n_0)\rfloor$. The final term is $O_k(X^{-2/3})$ for large $X$, and each of the others is $O_k(X^{-c_k})$ for some $c_k>0$, since $\mu\gg n_0^{10}$ whereas $s<n_0$. Union bound over slots and the $O_k(n_0^2)$ degrees. Conditioning the integer coordinates to be distinct primes costs $O_k((\log X)^k)$ by the ordinary prime number theorem, absorbed by decreasing the power saving. All conditions concern the primes of $N$, never the requested threshold. Unique factorization gives the same fraction for unordered products. No uniform prime distribution in progressions of modulus involving $N$ was used.

[Exact finite local-profile and decision checks](../checks/bounded_prime_threshold_szk.py); [CRT moment comparison over a complete period and incomplete box](../checks/anchor_box_moments.py). These verify arithmetic identities, not the asymptotic density theorem.
