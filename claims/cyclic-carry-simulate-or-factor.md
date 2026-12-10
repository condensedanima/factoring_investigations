---
id: cyclic-carry-simulate-or-factor
title: Harmonic importance sampling simulates cyclic carry circuits or returns a factor
kind: theorem
status: proved
quantifier: "odd semiprimes; Gaussian circuits over Z/(2N) with k diagonal quotient-parity or fixed-frequency remainder gates"
assumes: []
depends_on: []
superseded_by: null
tags: ["classical-simulation","Gaussian-circuits","factoring"]
---

Given a polynomial-size Gaussian circuit built from cyclic Fourier transforms, quadratic phases and affine permutations, with a Gaussian input and $k$ specified diagonal gates, one can estimate a specified output amplitude or the mean of an efficient bounded classical test of the output. The randomized algorithm gives additive error $\epsilon$ with failure probability at most $\delta$, or returns a verified divisor, using $\operatorname{poly}(\text{input size},1/\epsilon,\log(1/\delta))(C\log(2N))^{4k}$ time. This is polynomial for constant $k$. It does not cover an arbitrary coherent cast or an unmeasured Fourier label of a multiplication gate.

For $e_M(x)=e^{2\pi i x/M}$, the coefficients of $(-1)^{\lfloor t/N\rfloor}$ on $M=2N$ vanish for even $h$ and are $2/[N(1-e_M(-h))]$ for odd $h$. For $e_Q(j[t]_N)$ with **fixed** $j,Q$, expand on the $N$-cycle; the coefficients are the geometric sum $N^{-1}\sum_{u<N} e^{2\pi i u(j/Q-h/N)}$. These are at most $\min(1,1/(2|h-Nj/Q|_N))$ away from the coincident center. Composition with a bilinear $t$ gives Gaussian phases. In both cases a dyadic envelope dominates the coefficients and has computable mass $O(\log(2N))$: separate the nearest center(s), then divide circular distance into doubling blocks with constant dyadic upper weights. Choose a block proportional to its weight times cardinality, then a uniform label in it. The parity gate has coefficient norm $\Theta(\log N)$ and every nonzero coefficient has magnitude at least $1/N$; retaining all but a fixed small amount of its absolute weight requires linearly many branches. This does not obstruct importance sampling.

A sampled branch factors into odd and parity components by CRT. Its point amplitudes are normalized quadratic path sums. On the odd component diagonalize by unit congruence pivots (if necessary use a sum of two basis vectors to turn a unit off-diagonal into a unit diagonal). A nonzero nonunit encountered in the computation gives a proper gcd; otherwise the residual zero block gives elementary linear delta constraints. Unit Gauss sums use the public factor $\varepsilon_N\sqrt N$, $\varepsilon_N=1$ or $i$ according as $N=1$ or $3\bmod4$, and Jacobi symbols. The parity component is a quadratic sum over $\mathbb F_2$, eliminated in pairs, not by listing all parity words. For sampling, Gaussian output is uniform on an affine support: conjugate output characters to Weyls, and on a computational start retain exactly the characters with zero total translation. Their residual affine phases give the support equations by Fourier inversion. Solve these using CRT at 2 and unit elimination at $N$, or return a factor on a proper pivot gcd.

For diagonal $T$ and independent sampled branches with amplitudes $v,w$, estimate the cross term by drawing $x$ from $(|v|^2+|w|^2)/2$ and scoring $2T(x)v(x)\overline{w(x)}/(|v(x)|^2+|w(x)|^2)$. Its modulus is at most 1 for $|T|\le1$. Multiply by the two importance ratios, bounded in product by $(C\log(2N))^{2k}$. For an amplitude a single branch suffices. Hoeffding on real and imaginary parts proves the cost; path sums and weights may be rounded with polynomially many guard bits. If the total absolute weight of factor-revealing branches is $W$, a single envelope draw reveals a factor with probability at least $W/(C\log(2N))^k$. There is no uniform small bound on $W$ for arbitrary chirps.

[Corrected source](../log/2026-12-09-constant-carry-gaussian.md); [finite checks](../checks/constant_carry_gaussian.py).
