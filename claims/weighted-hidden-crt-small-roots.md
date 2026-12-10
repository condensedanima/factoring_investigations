---
id: weighted-hidden-crt-small-roots
title: Linear and quadratic congruences at complementary hidden primes have a three-eighths small-root radius
kind: theorem
status: proved
quantifier: "every product N of distinct odd primes within a factor of two, all monic linear f and quadratic g and every public integer center"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, lattices, small-roots, CRT]
---

Given $N$, public monic $f,g\in\mathbb Z[Y]$ of degrees $1,2$, respectively, a center $v$, and a radius $T$, list all integers $u\in[v-T,v+T]$ such that, in **either** ordering of the primes, $p\mid f(u)$ and $q\mid g(u)$. The deterministic cost is $(1+T/N^{3/8})\operatorname{poly}(\log N,\log(2+|v|+T),\text{coefficient bits})$. Neither prime, its assignment, nor a root of either polynomial is supplied. Multiplying $fg$ and applying the usual monic cubic bound instead gives exponent $1/3$.

Translate by the cell center and lift coefficients modulo $N$ while preserving monicity. Write $F(Z)=f(v+Z)$ and $G(Z)=g(v+Z)$ for the resulting integer lifts. Set $D=4m$. For each degree $0\le k<D$, choose the *least* $w\ge0$ for which $a+2b\le k$, where $a=(2m-w)_+$ and $b=(m-w)_+$. Use the coefficient row of
\[
 N^w Z^{k-a-2b}F^aG^b,
\]
scaling column $j$ by $X^j$ for an integral cell radius $X\ge1$. At any wanted solution all unscaled row polynomials are divisible by $p^{2m}q^m$. This need not be a power of the public modulus. The coefficient rows are triangular with scaled diagonal $N^w X^k$. Counting degrees below $(2m-i)_++2(m-i)_+$ gives $\sum_k w=\sum_{i\ge0}[(2m-i)_++2(m-i)_+]=3m^2+2m$. Thus the determinant is $N^{3m^2+2m}X^{D(D-1)/2}$.

LLL gives a nonzero vector of norm at most $2^{(D-1)/4}\det^{1/D}$. At any $|Z|\le X$ the absolute value of its unscaled polynomial is at most $\sqrt D$ times this norm, by Cauchy–Schwarz. Balance gives $p^{2m}q^m=N^mp^m\ge N^{3m/2}2^{-m/2}$ whichever prime is assigned the linear polynomial. The strict inequality needed to force the evaluation to vanish **over the integers** is implied by the public test
\[
 (4m)^2 2^{6m-1} X^{8m-2}<N^{3m-2}.
\]
For $X=\lfloor N^{3/8}/16\rfloor\ge1$ the left/right ratio is at most $(4m)^2 2^{7-26m}N^{5/4}$, so $m=O(1+\log N)$ suffices. Bounded $N$ or a singleton is directly enumerable. All row entries have polynomial bit length; one integer polynomial suffices, so no multivariate independence or heuristic LLL assumption enters. Factor the univariate row over $\mathbb Q$ and keep its integer roots in the cell. The factor-free filter is $a_0=\gcd(f(u),N)>1$, $b_0=\gcd(g(u),N)>1$, $N\mid a_0 b_0$. This also covers a polynomial vanishing at both places or both polynomials sharing a local root. Tiling gives the claimed radius, including endpoints and larger constant multiples.

Related methods: [Coppersmith, Thm. 1 and Cor. 1](../papers/coppersmith-small-solutions.md) treats a monic polynomial at a known modulus. [May–Ritzenhofen, §3](https://informatik.rub.de/wp-content/uploads/2022/01/pkc2008.pdf) weight differing degrees when the *separate moduli* are given and can be used for CRT interpolation. No CRT idempotent is available here. No priority claim for weighted lattices is intended. Applications: [[reciprocal-quadratic-factor-search]], [[weighted-square-fourier-progression]]. [Algorithm](../checks/weighted_hidden_crt.py) and [endpoint, overlapping-root and end-to-end controls](../checks/weighted_hidden_crt_controls.py).
