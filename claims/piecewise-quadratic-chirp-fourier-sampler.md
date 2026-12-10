---
id: piecewise-quadratic-chirp-fourier-sampler
title: Factor-free full-word double-Fourier sampling for piecewise-quadratic arithmetic graphs
kind: theorem
status: proved
quantifier: "all odd moduli N >= 3, any partition of Z/N into K public cyclic intervals with specified quadratic polynomials mod N on each interval, and accuracy 0 < epsilon < 1"
assumes: []
depends_on: ["billed-mixed-casts-operator-simulation"]
superseded_by: null
tags: ["quantum-simulation","Gauss-sums","Jacobi-symbol","Fourier-sampling"]
---

Let $N$ be any odd modulus, partitioned into $K$ public disjoint cyclic intervals $I_a$ on each of which $F(x)\equiv \alpha_a x^2+\beta_a x+\gamma_a\pmod N$ is a given quadratic polynomial (or vector of such polynomials). Then the **full, unrounded** double-QFT measurement outcome $(j,t)\in(\mathbb Z/N)^2$ of the flat graph state $N^{-1/2}\sum_{x\bmod N}|x,F(x)\rangle$—retaining coherent interference across all $K$ intervals—can be sampled classically to total variation error $\epsilon$ in time $\operatorname{poly}(K,\log N,1/\epsilon)$ **without factoring $N$**.

Conditional on the uniform work frequency $t$, the clock ket is the additive QFT of $N^{-1/2}e_N(tF(x))$. Expand each interval indicator $\mathbf 1_{I_a}$ in its centered Fourier series truncated to $|h|\le L$: since $|\widehat{\mathbf 1_{I_a}}(h)|\le 1/(2|h|)$, Parseval gives $\ell^2$ error $\le 1/\sqrt{2L}$ per patch, hence ket error $\le K/\sqrt{2L}$ and measurement TV $\le 2K/\sqrt{2L}$ by the triangle inequality. Each retained term is a complete quadratic chirp $A_{a,b}(j)=N^{-1}\sum_x e_N(ax^2+(b+j)x)$, which vanishes unless $v=\gcd(a,N)\mid b+j$ and otherwise evaluates in closed form via completion of the square and the odd quadratic Gauss sum as $(n')^{-1/2}\epsilon_{n'}(\frac{a/v}{n'})e_{n'}(-s^2(4a/v)^{-1})$ ($n'=N/v$, $s=(b+j)/v$)—requiring only $\gcd$, modular inversion, and the Jacobi symbol. Rejection sampling from the mixture of the $s_0\le K(2L+1)$ chirps with acceptance $|\sum c_i A_j^{(i)}|^2/\sum|A_j^{(i)}|^2$ preserves cross-interval interference and runs in polynomial time. In particular, full double-Fourier readout of modular squaring ($K=1$) is classically easy even though preparing its graph state requires $\Omega(\log N/\log\log N)$ billed casts. By contrast, an exact piecewise-quadratic dictionary for $g^x\bmod N$ ($g,g-1$ units) needs at least $\lceil Q/3\rceil$ intervals because its third finite difference $(g-1)^3 g^x$ never vanishes.

[Full proof and Mellin/tensor comparisons](../log/2026-12-09-non-weyl-quantum-sim.md#a-full-word-chirp-sampler-across-a-nonlinear-arithmetic-graph); [standalone verifier](../checks/non_weyl_quantum_sim.py).
