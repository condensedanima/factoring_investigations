---
id: shor-graph-cast-lower-bound
title: Preparing approximate squaring or Shor graph states requires Omega(log N / log log M) billed casts
kind: theorem
status: proved
quantifier: "all odd composite N, public clock orders Q>=N, Gaussian+QFT+cast circuits with arbitrary discarded workspace and constant fidelity"
assumes: []
depends_on: ["billed-mixed-casts-operator-simulation","free-bidirectional-casts-boolean-arithmetic","public-period-all-clock-fourier-tests"]
superseded_by: null
tags: ["lower-bound","Shor","mixed-modulus","Weyl-norm"]
---

In the Gaussian-plus-billed-cast model of [[billed-mixed-casts-operator-simulation]] (put $D=\max(Q,N)$ and $L_0=C(1+\log D)$), preparing a state whose reduced density on the graph registers has fidelity $\ge 1-\eta^2$ to the pure graph state $|g\rangle=M^{-1/2}\sum_{x<M}|x,F(x)\rangle$—even with arbitrary intermediate QFTs and discarded workspace—requires:
- $L_0^k\ge (1-2\eta)\varphi(N)/(e-1)^2$ for $M=N$ and $F(x)=x^e\bmod N$, $e=2^d\ge 2$ (hence $k=\Omega(\log N/\log\log D)$ for squaring and for $d=O(\log\log N)$ iterated squarings);
- $L_0^k=\Omega(\operatorname{ord}_N(a))$ for $M=Q\ge N$, $F(x)=a^x\bmod N$ with $a,a-1$ units and $\eta\le 1/128$ (hence $k=\Omega(\log\operatorname{ord}_N(a)/\log\log D)$ for Shor's graph state).

For basis-input evaluation reading $F(x)$ on $U|x,0\rangle$ with error $\epsilon<1/2$, $L_0^k\ge(\sqrt{1-\epsilon}-\sqrt\epsilon)|\operatorname{im}\Delta_d F|$ (and $2^k\ge|\operatorname{im}\Delta_d F|$ for purely basis-permuting affine-plus-cast circuits). These are **unconditional** lower bounds for preparing the arithmetic graphs, not lower bounds for factoring by other circuits; compare [[free-bidirectional-casts-boolean-arithmetic]] for unbilled casts and [[public-period-all-clock-fourier-tests]] for Fourier testing a given bounded-fiber graph.

Ordinary Weyl operators $W=X^u Z^v$ satisfy the same two-interval $xj$-cancellation under a cast: $e_L(\sigma([x+u]_M[j+s]_L-xj))=e_L(\sigma cs)e_L(\sigma cj)e_L(\sigma sx)$ with $c=u-M\mathbf 1_{x\ge M-u}$, so each cast increases the unnormalized unitary Weyl $\ell^1$ mass of a density matrix by at most $L_0$. A pure stabilizer input has initial Weyl mass $1$, preserved by all Gaussians, so the full output density $|\Psi\rangle\langle\Psi|$ has Weyl mass at most $L_0^k$.

For a symmetric edge set $E$, define the Hermitian witness $J=M^{-1}\sum_{(x,x')\in E}|x',F(x')\rangle\langle x,F(x)|$. Then $\langle g|J|g\rangle=|E|/M^2$, $\|J\|\le d_{\max}/M$, and $|\operatorname{Tr}(JW)|\le n_E/M$, where $n_E$ is the maximum number of edges sharing a clock-and-tag difference pair. Given reduced fidelity $\ge 1-\eta^2$, projecting the joint ket $|\Psi\rangle$ onto $\langle g|$ gives a unit workspace state $|w\rangle$ with $|\langle g,w|\Psi\rangle|\ge\sqrt{1-\eta^2}$, so $\||\Psi\rangle\langle\Psi|-|g,w\rangle\langle g,w|\|_1\le 2\eta$. Testing with $J\otimes|w\rangle\langle w|$ avoids any workspace-dimension blowup because $|\langle w|W_{\mathrm{junk}}|w\rangle|\le 1$, giving $L_0^k n_E/M\ge |E|/M^2-2\eta\|J\|$. For $x^e\bmod N$, take unit differences $h$: $(x+h)^e-x^e=b$ has degree $e-1$ and unit leading coefficient $eh$ at each prime, so $n_E\le(e-1)^2$. For Shor's graph, take nonwrapping signed differences $1\le|h|\le\lfloor Q/4\rfloor$ divisible by neither local order of $a$: at least $1/6$ of shifts survive ($|E|/Q^2\ge 1/32$, $\|J\|\le 1$) and $(a^h-1)a^x=b$ fixes $a^x$, so $n_E\le\lceil Q/\operatorname{ord}_N(a)\rceil$.

[Full proof and basis-oracle bound](../log/2026-12-09-billed-casts-and-ancilla.md#3-how-many-casts-does-arithmetic-itself-need-proof); [witness checks](../checks/billed_casts_and_ancilla.py).
