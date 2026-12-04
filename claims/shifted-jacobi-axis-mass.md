---
id: shifted-jacobi-axis-mass
title: Short patterns of public Jacobi shifts lose Fourier mass at factor-revealing frequencies
kind: obstruction
status: proved
quantifier: "balanced odd semiprimes N=pq with distinct primes; every bounded function of at most (3/4-epsilon)log_2 N distinct shifts, for each fixed epsilon>0"
assumes: []
depends_on: []
superseded_by: null
tags: [hidden-shift, jacobi-symbol, Weil-bound, Fourier-sampling]
---

Put $p\asymp q$, $k\ge1$, and let $t_i$ be any $k$ public shifts, distinct modulo each prime. Equality modulo just one prime gives a factor by gcd; duplicates modulo $N$ can be merged. Let $f(x)=H(((x+t_i)/N)_{i=1}^k)$ for any complex-valued table on $\{-1,0,1\}^k$ with $|H|\le1$. With the uniform-mean Fourier normalization, the sum of $|\widehat f(s)|^2$ over $1<\gcd(s,N)<N$ is

$$O\!\left(k(1/p+1/q)+k^2\left[\frac{1+2^k k/\sqrt p}{q}+\frac{1+2^k k/\sqrt q}{p}\right]\right).$$

For $k\le(3/4-\epsilon)\log_2 N$ and $\mathbb E|f|^2\ge1/\operatorname{poly}(\log N)$, a Fourier sample of the normalized state therefore reveals a prime with probability at most $\operatorname{poly}(\log N)(N^{-1/2}+N^{-\epsilon})$. The shift set and the table may depend arbitrarily on $N$; they must be fixed across $x$. The conclusion is about this representation of the signal, not about arbitrary adaptive evaluations or circuits.

**Proof.** Expand the restriction of $H$ to $\{-1,1\}^k$ in Walsh characters with coefficients $a_S$; $\sum_S|a_S|^2\le1$. Its multilinear extension at a tuple containing zeros is the average over independent unbiased replacements of those zeros, so has modulus at most 1. Denote the signal using this extension by $f_0$. Then $\|f-f_0\|_2^2\le4k(1/p+1/q)$; the claim accommodates any treatment of zero Jacobi symbols, not just their deletion.

In CRT coordinates $(u,v)$, $f_0=\sum_S a_S X_{p,S}(u)X_{q,S}(v)$ with $X_{r,S}(u)=\prod_{i\in S}((u+t_i)/r)$. Write $\mu_{r,S}=\mathbb E_u X_{r,S}(u)$. For nonempty $S$ the polynomial is squarefree, so the [Weil character-sum bound](https://doi.org/10.1073/pnas.34.5.204) gives $|\mu_{r,S}|\le(|S|-1)/\sqrt r$. For $S\ne T$, the off-diagonal Gram entry $\mathbb E X_{r,S}X_{r,T}$ is the mean for the nonempty symmetric difference, with at most $|S\cap T|$ exceptional roots replaced by zeros. Its absolute value is at most $k/\sqrt r+k/r$. Diagonal entries are at most 1, so the operator norm of the Gram matrix is at most $1+2^k(k/\sqrt r+k/r)$ by the row-sum bound.

The nonconstant projection onto functions of $u$ alone is obtained by averaging over $v$ and subtracting the overall mean. Its squared norm is at most that of $\sum_{S\ne\emptyset} a_S\mu_{q,S}X_{p,S}$: subtracting a mean is an orthogonal projection and the empty set gives a constant. The coefficient vector here has squared norm at most $k^2/q$, so the Gram bound gives the first cross term. Exchange $p$ and $q$ for the other. These two projections are orthogonal and consist exactly of the proper-gcd additive frequencies. Apply the contraction bound to $f-f_0$ and $(a+b)^2\le2a^2+2b^2$. This proves the estimate.

For comparison, [[quartic-fourier-factor-mass]] puts constant mass on the same frequencies but has no known public pointwise evaluator. The elementary nonunit indicator at $k=1$ has small mean square on balanced inputs and is excluded from the normalized conclusion. Its unnormalized DFT is $q\mathbf1_{q\mid s}+p\mathbf1_{p\mid s}-1$: the off-axis coefficients are $-1$, not zero. The concentration after conditioning on nonunits does not remove their small density.