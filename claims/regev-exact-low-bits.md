---
id: regev-exact-low-bits
title: Joint low QFT bits of squared prime powers are exactly uniform on short boxes over Blum semiprimes
kind: lemma
status: proved
quantifier: "all distinct odd primes p,q both 3 mod 4, all distinct positive unit prime bases satisfying the stated product bound, all normalized input amplitudes"
assumes: []
depends_on: []
superseded_by: null
tags: [Regev, Fourier-sampling, low-bits, Blum-integers]
---

Write $N=pq$, $D=mT$ a power of two, and $h(z)=\prod_i b_i^{2z_i}\bmod N$. Start with $\sum_{z\in[0,D)^d}\alpha(z)|z,h(z)\rangle$, discard the work output, apply a positive-sign QFT in each coordinate, and retain $Y\bmod m$. Summing the squared amplitudes over the frequencies $y+mv$ forces the input indices to agree modulo $T$ coordinatewise. In particular, with $e_m(t)=\exp(2\pi i t/m)$,

$$\Pr(Y\equiv y)=m^{-d}\sum_{r\in[0,T)^d}\sum_{s,t\in[0,m)^d}\alpha(r+Ts)\overline{\alpha(r+Tt)}e_m((s-t)\cdot y)\,\mathbf1_{h(s-t)^T=1}.$$

The square subgroup has odd order on a Blum pair, so the indicator tests $h(s-t)=1$. If the $b_i$ are distinct primes and $\prod_i b_i^{2(m-1)}<N$, clear negative exponents. The two positive integers are then less than $N$; congruence forces equality and unique factorization forces $s=t$. Normalization gives exactly $m^{-d}$, with no independence assumption on $\alpha$. For $T$ even on a Blum pair, even without the height bound, the retained bits cannot distinguish squared work from work labels modulo *global* sign: an input pair selected by the congruence has unsquared ratio a square, and an element of the square subgroup with order dividing two is the identity.

This is a statement about the **low register bits** of [Regev's finite experiment](../papers/regev-character-sample-access.md). It does not say that high angular bits from the same dual character at successive squared bases contain no information. [Construction, three-bit comparison and conditional classical rank proposal](../log/2026-12-04-regev-compressed-dual.md). [Exact small QFT check](../checks/regev_low_bits.py) with a nonuniform entangled exponent envelope and a repeated-base negative control.