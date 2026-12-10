---
id: regev-small-prime-graph-cast-lower-bound
title: Preparing Pilatte randomized small-prime Regev graph states requires Omega(n/log n) billed casts
kind: theorem
status: proved
quantifier: "balanced odd distinct-prime semiprimes N=pq, Pilatte randomized small-prime multiregister exponentiation d=ceil(sqrt(log N))>20 with Gaussian widths D_0 >= 2 e^{10d}, and constant fidelity"
assumes: []
depends_on: ["shor-graph-cast-lower-bound","billed-mixed-casts-operator-simulation"]
superseded_by: null
tags: ["lower-bound","Regev","Pilatte","mixed-modulus","Weyl-norm"]
---

Extending [[shor-graph-cast-lower-bound]] via a weighted graph witness, let $F(z)=\prod_{i=1}^s b_i^{z_i}\bmod N$ on $s$ cyclic clocks with normalized amplitudes $\alpha_z$ ($P_z=|\alpha_z|^2$), maximum tag mass $\mu=\max_y\Pr_P[F=y]$, and unit-difference collision probability $\gamma=\Pr_{z,z'\sim P}[\gcd(F(z)-F(z'),N)=1]$. Preparing $|g\rangle=\sum_z\alpha_z|z,F(z)\rangle$ to reduced squared fidelity $\ge 1-\eta^2$ in the Gaussian-plus-billed-cast model of [[billed-mixed-casts-operator-simulation]] requires
$$[C(1+\log D_{\max})]^k\,2^s\mu\ge\gamma-2\eta.$$
Indeed, restricting the rank-one projector $|g\rangle\langle g|$ to unit-difference pairs yields a Hermitian witness $J$ of operator norm $\le 1$ and expectation $\gamma$. Fixing a Weyl operator's clock lag and tag difference, each of at most $2^s$ clock-wrap patterns fixes the ratio $R=F(z')/F(z)$; on retained pairs $R-1$ is a unit, so the tag difference determines both $F(z)$ and $F(z')$, bounding $|\operatorname{Tr}(JW)|\le 2^s\mu$ by Cauchy–Schwarz.

For Pilatte's randomized small-prime Regev construction ([Pilatte, Lemmas 3.4, 3.11, Prop. 3.14](../papers/pilatte.pdf#page=11)) on balanced semiprimes $N=pq$ with $d=\lceil\sqrt{\log N}\rceil>20$, $s=d+O(1)$, $X=d^{1000d}$, and uniform primes $b_i<X$ coprime to $N$: the rank-two group $G=(\mathbb Z/N)^\times$ satisfies $|G[h]|\le h^2<h^{d/10}$ ($M_*=1$). Proposition 3.14 bounds the summed high-order character box amplitudes by $O(d^{-2d}H_0^d)$, while at most $e^{O(d)}$ low-order characters exist. Fourier inversion yields maximum flat-box mass $\le e^{O(d)}/\varphi(N)$ outside seed probability $O(d^{-2d})$. Comparing the centered product Gaussian to the box costs $(C'\sqrt s)^d=e^{O(d\log d)}$, giving $\mu\le N^{-1+o(1)}$ and $\gamma=1-N^{-\Omega(1)}$. Since $2^s=N^{o(1)}$, preparing these literal Regev graph states requires $k=\Omega(n/\log n)$ billed casts w.h.p. This bounds literal graph-state preparation in the billed-cast model, not output-only simulators or arbitrary non-graph circuits.

[Full proof](../log/2026-12-09-non-weyl-quantum-sim.md#the-multiregister-cast-question); [witness checks](../checks/non_weyl_quantum_sim.py).
