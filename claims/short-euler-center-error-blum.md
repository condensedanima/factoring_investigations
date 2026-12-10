---
id: short-euler-center-error-blum
title: Short Euler products miss the prescribed real period on balanced Blum inputs
kind: obstruction
status: proved
quantifier: "every fixed A>0, all sufficiently large bit lengths, all prescribed blockwise weights in [0,1]"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, quadratic-characters, Euler-product, precision, Blum]
---

Let $L$ be a bit length, $X=2^{(L-1)/2}$, $y=\lfloor L^A\rfloor$, $A>0$ fixed. Choose two distinct primes $p,q\equiv3\pmod4$ uniformly without replacement from $[X,5X/4]$. Their product $N$ has $L$ bits. Put $Z_n=(n/N)$, $F=L(1,\chi_N)$ with $\chi_N(n)=Z_n$. Consider any approximation
\[
 E=\exp\!\left(\sum_{r\le y\ {\rm prime}}\sum_{k\ge1}\frac{w_{r,k} Z_{r^k}}{k r^k}\right),\qquad 0\le w_{r,k}\le1,
\]
with weights fixed on this bit-length block, not selected using the individual $N$. Then
\[
 \|F-E\|_2\gg_A (y\log y)^{-1/2}.
\]
With probability $\gg_A (L^2 y\log y)^{-1}$, the absolute error is at least $c_A/\sqrt{y\log y}$. In particular $\sqrt N E/2$ misses the [prescribed cyclotomic-unit distance](../log/2026-12-08-blum-period-unit-residue.md) by more than **any fixed power of $L$** on some inputs at every sufficiently large bit length. The cutoff exponent $A$ can be arbitrarily large and fixed. This applies to the usual sharp product and the smoothed prime-power product; it says nothing about another odd winding, $N$-dependent weights or an arbitrary algorithm using the digits of $N$.

**Proof.** Let $M\asymp X/\log X$ be the number of primes in the band in the stated progression. For every integer $t$, if $u_p=(t/p)$ then
\[
 \mathbb E Z_t=\frac{(\sum_p u_p)^2-\sum_p u_p^2}{M(M-1)}\ge-\frac1{M-1}.
\]
This uniform lower bound, including for large $t$ and nonunits, is where sampling *two* primes matters. For distinct primes $d,e\in(y,2y]$, $|\mathbb E Z_{de}|\ll_{A,B}L^{-B}$ for each fixed $B$: quadratic reciprocity expresses $(de/p)$ as a nonprincipal real Dirichlet character of the prime variable. Its product with the progression character mod 4 is still nonprincipal (it is ramified at $d,e$). Siegel–Walfisz applies at the resulting polylogarithmic moduli, then the displayed two-prime identity removes the diagonal. Also $Z_d^2=1$ throughout the sample. The Gram matrix of these $Z_d$ has operator norm $1+o(1)$ by the row-sum bound.

Expand $E=\sum_{j\ge1}c_j Z_j/j$. Each local exponential series is coefficientwise dominated by $(1-z)^{-1}$, so $0\le c_j\le1$ and $c_j=0$ for $j$ with a prime divisor above $y$. Truncate at $H=\lfloor X^6\rfloor$: the absolute tail of $E$ is at most $H^{-s}\prod_{r\le y}(1-r^{-1+s})^{-1}$, $s=1/(2(A+1))$. The log product is $O_A(y^s)=o(L)$, giving $O_A(X^{-c})$ for some $c=c_A>0$. The tail of the ordinary series for $F$ is $O(N/H)$ by periodic partial summation. For each prime $d\in(y,2y]$ the $j=d$ term in $\mathbb E[(F-E)Z_d]$ is $1/d$. All remaining terms have nonnegative coefficient $(1-c_j)/j$ times an expectation at least $-1/(M-1)$. Their possible loss is $O(\log H/M+N/H+X^{-c})=o(1/y)$. Hence every one of the $\gg y/\log y$ omitted directions has correlation $\gg 1/y$. The Gram upper bound and Bessel's inequality give the asserted norm bound. Finally $|F|+|E|=O_A(L)$ from the same harmonic truncations, so splitting the second moment at a sufficiently small constant times $(y\log y)^{-1/2}$ gives the asserted probability. No finite example is used in the argument.

See the [analytic selector and related bounds](../log/2026-12-08-analytic-odd-winding.md#how-far-short-character-data-miss-the-prescribed-center) for the linear-estimator variant and the separate GRH bound for a power-sized prime cutoff. [Finite check](../checks/analytic_odd_winding.py): the two-prime moment identity is checked including zero symbols; it is not a numerical test of the asymptotic theorem.
