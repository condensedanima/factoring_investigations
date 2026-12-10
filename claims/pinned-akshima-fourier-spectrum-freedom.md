---
id: pinned-akshima-fourier-spectrum-freedom
title: Pinning N in Akshima Fourier multiplication fixes one spectral bin while leaving exponentially many valid spectra
kind: obstruction
status: proved
quantifier: "Akshima et al. two-stage Schonhage-Strassen multiplication network with transform length L_f>=8 and arbitrary n-bit integer N (prime or composite)"
assumes: []
depends_on: []
superseded_by: null
tags: ["tensor-networks","FFT-multiplication","carry-freedom"]
---

In the linear-size multiplication network of [Akshima et al., §2.3](../papers/shunia-subexponential.md) over $R=\mathbb Z/(2^J+1)$ with radix $B=2^k$ ($k=J/4$), limb count $h=\lfloor(n-1)/k\rfloor$, and root $\omega=2^{2J/L_f}$:
1. Pinning the product word to $N=Z(B)$ fixes **only one** spectral coordinate once $8\mid L_f$, namely bin $t=L_f/8$ (whose value is $N\bmod(2^J+1)$), and fixes none when $L_f<8$.
2. The inverse-transform and carry layers alone admit at least $(B/2)^{h-1}=2^{n-O(\sqrt n)}$ distinct canonical pointwise-product DFT vectors—uniformly for primes as well as semiprimes—and the affine $R$-span of all carry-compatible degree-$\le h$ convolution polynomials is exactly $Z+(B-X)R[X]_{<h}$.

Every nonnegative carry-compatible convolution polynomial $P$ has $P(B)=N$, hence $P(X)=Z(X)+(B-X)\sum_{j=1}^h\kappa_j X^{j-1}$. Setting $\kappa_h=1$ and choosing $\kappa_1,\ldots,\kappa_{h-1}\in[1,B/2]\cap\mathbb Z$ independently gives $0\le P_j\le(B-1)^2<2^J$ for $B\ge 16$, so all $(B/2)^{h-1}$ choices are canonical and map to distinct DFT vectors by invertibility of the DFT over $R$. Single-carry differences span $(B-X)R[X]_{<h}$, and division by monic $X-B$ gives the exact affine span. For every prime $q\mid 2^J+1$, $\operatorname{ord}_q(2)=2J$, so $B-\omega^t=2^{J/4}-2^{2Jt/L_f}$ is a unit in $R$ except when $t=L_f/8$ (where it vanishes). Thus all other bins vary freely across the carry box.

[Full proof](../log/2026-12-09-nonlinear-mul-tensor-contraction.md#what-pinning-actually-fixes-in-the-fourier-multiplication-network-proof); [script](../checks/nonlinear_mul_tensor_contraction.py).
