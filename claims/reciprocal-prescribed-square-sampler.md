---
id: reciprocal-prescribed-square-sampler
title: A reciprocal coordinate simulates Fourier frequencies at every prescribed unit square
kind: theorem
status: proved
quantifier: "all products of two distinct odd primes, all prescribed unit squares, and arbitrary unit phases of their four roots"
assumes: []
depends_on: []
superseded_by: null
tags: [Kloosterman, Fourier-sampling, square-roots, classical-simulation]
---

Let the four roots of a publicly assigned unit square $a\bmod N=pq$ have arbitrary unit phases $c_x$. Fourier-measure $\tfrac12\sum_{x^2=a}c_x|x\rangle$ at $K$. Let $I_N$ invert a residue at each of its nonzero prime coordinates and fix zero at each zero coordinate. This permutation is publicly computable: a proper gcd of the input with $N$ gives the decomposition immediately, units use the extended Euclidean algorithm, and zero stays zero. No root or phase is supplied to the sampler.

For bins of width $H$, with a possible shorter last bin, report $\lfloor I_N(K)/H\rfloor$. The report is within $15(9+4\log_2H)/(2\sqrt H)$ TV of binning an ordinary uniform residue. Thus a classical sampler works at every assigned center, losing only $O(1+\log(1/\epsilon))$ bits of this invertible coordinate. It does not require an average over centers or a factor-size condition. Discarding literal low bits of the *native* word is different: already at $a=1$ with constant phases the native bins can stay a constant distance from uniform.

**Proof.** At a prime $r$ the kernel $r^{-1}\sum_k e_r(tk+b I_r(k))$ equals one at $(0,0)$ and zero on either punctured axis, by permutation. Otherwise the zero input contributes $1/r$ and the nonzero inputs give a Kloosterman sum bounded by $2/\sqrt r$ after normalization ([Weil](https://doi.org/10.1073/pnas.34.5.204), or [Katz, Theorem 1.3](https://web.math.princeton.edu/~nmk/charsum15.pdf)). Multiplying local kernels shows an off-diagonal root difference $t=x-x'$ can contribute at $b$ only when $t,b$ have identical local supports. For each nonempty support there are exactly four ordered pairs, each coefficient of modulus $1/4$. At a frequency of additive order $d\in\{p,q,N\}$ the reciprocal law therefore has characteristic function bounded by $3^{\omega(d)}/\sqrt d$.

A bin-constant test $|f|\le1$ has at most $\lceil N/H\rceil$ boundaries. Its average $f_d$ over fibers modulo $d$ satisfies $\|f_d(\cdot+j)-f_d\|_2^2\le8j/H$. On the Fourier octave $T\le|b|_d<2T$, average this over $1\le j\le\lceil d/T\rceil$ and apply Parseval and Cauchy–Schwarz. The octave's normalized Fourier $\ell^1$ mass is at most $\min(\sqrt{2T},4\sqrt{d/H})$; summing the octaves gives at most $(9+4\log_2H)\sqrt{d/H}$. Multiply by the corresponding characteristic-function bounds, sum $3+3+9$, and divide by two for TV. The uniform distribution has no nonconstant Fourier coefficient. The result is an actual sampler because the analytic theorem bounds the discrepancy of an explicitly generable law; it does not require computing an individual trace from $N$.

[Full proof, further two-register application and normalization checks](../log/modern-arithmetic-transfer-wave.md). [Executable sampler and direct finite QFT controls](../checks/modern_arithmetic_transfer.py). See also [[sparse-fiber-masked-fourier-records]], which handles programmable tags but starts with a forward witness and need not accommodate an externally prescribed center.
