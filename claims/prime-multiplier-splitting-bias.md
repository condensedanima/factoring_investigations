---
id: prime-multiplier-splitting-bias
title: Small prime multipliers remove splitting bias in mean over a square-root window
kind: lemma
status: audited
quantifier: "every sufficiently large odd semiprime N; every fixed J > 0"
assumes: []
depends_on: []
superseded_by: null
tags: [large-sieve, quadratic-characters, sampling]
---

Set $n=\lceil\log_2(3N)\rceil$, $H=\lfloor\sqrt N\rfloor$, $K=n^{12}$, and let $S$ be the $s\asymp K/\log K$ primes in $[K,2K]$ with $k\equiv -N\pmod4$, omitting divisors of $N$. For odd $a\le H$ prime to $N$, set $R_k(a)=0$ when $k\mid a$; otherwise set $R_k(a)=\prod_{\ell\mid a}(1+( {-kN}/\ell))$, with the empty product one and Legendre symbols at the primes dividing $a$. For every fixed $J$,

$$\sum_{a\le H,\ (a,2N)=1}\left|s^{-1}\sum_{k\in S}R_k(a)-1\right|\ll_J H(\log n)^{-J}.$$

This is an $L^1$ bound, **not pointwise**. Omitting $O(1)$ more primes from the sum while retaining the same denominator changes its left side by $O(H\log(2H)/s)$, since $R_k(a)\le 2^{\omega(a)}\le\tau(a)$.

**Proof.** First retain the product also for $k\mid a$. The correction on setting it to zero costs at most $s^{-1}\sum_k\sum_{a\le H:k\mid a}2^{\omega(a)}\ll H\log(2H)/K$, using $2^{\omega(kb)}\le2\tau(b)$. Expand the product into divisors of $\operatorname{rad}(a)$. Taking absolute values *after* averaging over $k$ bounds the rest, divided by $H$, by

$$\sum_{1<d\le H\atop d\ {\rm odd,\ squarefree}} d^{-1}\left|s^{-1}\sum_{k\in S}(k/d)\right|.$$

Here $(k/d)$ is a primitive quadratic character of the numerator modulo $d$. The exclusion of the at most two prime divisors of $N$ can be put back for this estimate at cost $O(\log(2H)/s)$. Write $L=\log K$, and split dyadically into $d\asymp U$.

* For $d\le W=L^{4J+16}$, Siegel–Walfisz in the progressions modulo $4d$ gives $s^{-1}|\sum_k(k/d)|\ll_{J,B}L^{-B}$ for any fixed $B$; the character on either permitted parity class modulo 4 is nonprincipal. Sum with weight $1/d$.
* For $W\ll U\le K^{1/4}$, the multiplicative large sieve for primitive Dirichlet characters and Cauchy–Schwarz give a dyadic contribution $\ll\sqrt{(K+U^2)/(sU)}\ll\sqrt{L/U}$. Sum the geometric series starting at $W$.
* For $K^{1/4}\ll U\le K^2$, [Heath-Brown's quadratic large sieve, Theorem 1](../papers/heath-brown-quadratic-large-sieve.pdf), gives $\ll_\epsilon(KU)^\epsilon\sqrt{(K+U)/(sU)}$ per block. Both variables are odd squarefree and the coefficients are indicators of the allowed primes. Reversing $(k/d)$ by reciprocity changes at most a sign depending on $d$, since all $k$ have the same residue modulo 4; the absolute value is unchanged. For example $\epsilon=1/200$ gives a power saving in $K$ across this range.
* For $U\gg K^2$, Cauchy–Schwarz and expanding the second moment over **all** odd $d$ give $\ll s^{-1/2}+\sqrt{K\log K/U}$. The diagonal contributes $O(Us)$ before normalization; off the diagonal $(kk'/d)=(d/kk')$ since $kk'\equiv1\pmod4$, and Pólya–Vinogradov on an interval of odd integers gives $O(K\log K)$ for each pair. Summing costs $O(n/\sqrt s+\sqrt{L/K})$.

These four bounds prove the estimate; the implicit constants need not be effective. If quadratic Dirichlet GRH is granted, the explicit formula gives $|\sum_k(k/d)|/s\ll K^{-1/2}\log^2(4HK)\log K$ uniformly for $1<d\le H$. Choosing $K=n^{2J+12}$ then gives $O_J(Hn^{-J})$ by the same divisor sum. Used in [[square-root-window-modular-square-sampling]]. [Finite orientation and divisor-expansion fixtures](../checks/square_window_sampling.py).

Verified by [analytic review](../log/2026-12-05-square-window-discovery.md#review-record).