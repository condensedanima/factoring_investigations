---
id: regev-sign-control-bias
title: A Fourier test distinguishing Regev's squared work from global-sign erasure exposes a proper divisor
kind: theorem
status: proved
quantifier: "every odd N, all public unit bases, any number of registers or independent copies, every explicit bounded Fourier proposal"
assumes: []
depends_on: [multiregister-shift-overlap]
superseded_by: null
tags: [Regev, useful-relations, factoring, Fourier-sampling, sign-quotient]
---

Let $u(z)=\prod_{i=1}^d b_i^{z_i}\bmod N$ for public units on a fixed integer box. Compare otherwise identical quantum experiments with work labels

$$G_2(z)=u(z)^2\bmod N,\qquad G_\pm(z)=\min(u(z),N-u(z)),$$

using representatives of units in $[1,N-1]$. Both functions are public and efficiently computable. The first is [Regev's work map](../papers/regev.pdf#page=2); the second identifies **only** the two global signs. Constant shifts applied to the exponents in the published work map do not change either equality partition. The two underlying integer lattices are precisely Regev's $L$ and $L_0$ in and below (1).

Take any real test of the Fourier readouts with a public spectral sampler $(K,C)$ of bound $B$ as in [[multiregister-shift-overlap]]. If its expectations in these two experiments differ by $\eta$ in absolute value, the following **classical** trial returns a proper divisor with probability at least $\eta/B$. Its cost is polynomial in the register description for uniform boxes and Regev's ideal product Gaussian, and in the public proposal cost, with no $2^d$ enumeration. It does not have to measure the bias or run either quantum experiment. For exact samplers this is the exact probability bound; TV error $\xi$ in the classical proposal reduces it by at most $\xi$.

Draw $k,z,z'$ by the mixed shift proposal of the lemma and compute $v=u(z)u(z')^{-1}\bmod N$. If $v^2=1$ but $v\notin\{1,-1\}$, return $\gcd(v-1,N)$. Indeed

$$1_{G_2(z)=G_2(z')}-1_{G_\pm(z)=G_\pm(z')}=1_{v^2=1,\;v\notin\{1,-1\}}.$$

By the lemma the signed expectation gap is the expectation of $\operatorname{Re}(CW)$ times this last indicator. Since $|CW|\le B$, the event has probability at least $\eta/B$; phases can cancel, but cannot invalidate this one-sided implication. On the event, the gcd is neither $N$ nor one: in the latter case $N\mid(v-1)(v+1)$ would force $v=-1\bmod N$. Ordinary nonzero relations with $v=1$ and global-sign relations with $v=-1$ have been removed exactly. Only the proposal for $K$ and the sampler of $|\alpha|^2$ are needed for the divisor trial, not $C$ or the amplitude ratio.

For a uniform box and the single harmonic $f(y)=\operatorname{Re}\overline{\chi_k(y)}$, $W=1$ and the contrast is **exactly** the probability that a uniformly chosen $z$ gives a useful root with $z'=z-k$. This specialization has $B=1$, including when different coordinates wrap independently. It does not select a useful $k$.

For $s$ independent copies, a test can depend jointly on all $sd$ frequency coordinates. Use the concatenated index vector, the product amplitude, and the tuple of work labels. The difference of the two equality indicators is one precisely when every copy agrees after squaring and at least one disagrees after sign erasure. On that event one of the $s$ ratios supplies a divisor, so scanning them retains the same probability lower bound, not $\eta/(sB)$. Complexity still includes the cost of realizing a spectral sampler for the **whole joint test**. The theorem does not assume or establish that the lattice decoder has a low-cost spectral representation, or that any particular strip has inverse-polynomial contrast. It isolates exactly which part of a proposed observable would yield a useful rather than merely verifiable relation. [Exact finite work-partition and Fourier checks](../checks/multiregister_work_contrast.py).