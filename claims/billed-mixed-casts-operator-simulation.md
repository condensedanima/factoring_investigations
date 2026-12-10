---
id: billed-mixed-casts-operator-simulation
title: Billed bidirectional mixed-modulus casts admit operator-basis classical simulation
kind: theorem
status: proved
quantifier: "all public cyclic register orders (including even clocks Q and odd moduli N), supplied pure stabilizer inputs, Gaussian gates, k billed directed canonical casts, and efficient bounded full-word tests"
assumes: []
depends_on: ["cyclic-carry-simulate-or-factor"]
superseded_by: null
tags: ["classical-simulation","mixed-modulus","Wigner","factoring"]
---

Given a polynomial-size circuit of cyclic Fourier transforms, affine automorphisms/translations, and diagonal quadratic phases interleaved with $k$ billed directed canonical casts $|x\rangle_M|y\rangle_L\mapsto|x\rangle_M|y\pm[x]_M\bmod L\rangle_L$ (in either direction, with arbitrary public orders $M,L$ up to $D=\max(Q,N)$), and a supplied pure stabilizer input tableau, the expectation of **any** efficient bounded classical test $T$ of the entire measurement word can be estimated to additive error $\epsilon$ with failure probability at most $\delta$ in randomized time
$$\operatorname{poly}(\text{input size},1/\epsilon,\log(1/\delta))\,[C(1+\log D)]^{2k}.$$
In particular $k=O(1)$ is in BPP, $k=O(\log\log N)$ is quasipolynomial, and a verified-factor decoder succeeding on the quantum output with probability $\eta$ succeeds on a single polynomial-time classical proposal with probability at least $\eta/[C(1+\log D)]^k$. This is a different gate model from uncomputed bilinear product carries in [[cyclic-carry-simulate-or-factor]], where a ket branch expansion was used; in the ket basis a single forward cast already has Schmidt rank $\Omega(\sqrt N)$.

Conjugate a directed cast by Fourier on its target to $D_\sigma|x,j\rangle=e_L(\sigma xj)|x,j\rangle$. In the orthogonal reflected operator basis $P=X^u Z^v R$ ($R|g\rangle=|-g\rangle$, valid in both odd and even orders and permuted up to known phases by every Gaussian gate), the right multiplier in $D_\sigma P D_\sigma^\dagger$ is $e_L(\sigma([u-x]_M[s-j]_L-xj))=e_L(\sigma cs)e_L(-\sigma cj)e_L(-\sigma sx)$, where $c=u$ for $x\le u$ and $c=u+M$ for $x>u$. The bilinear $xj$ term cancels identically on both intervals. Each interval's restricted $M$-Fourier transform has coefficients bounded by $\min(1,1/(2\,\mathrm{dist}(h,-M\sigma s/L)))$, giving a dyadically samplable envelope of total mass $L_0=C(1+\log M)$ whose center depends only on the sampled operator label $s$.

To eliminate any register-count blowup on even clocks, move all Gaussians to one final $V$ and let $K\le S$ be the stabilizer subgroup commuting with all $\le 2k$ transported cast character generators. Write $\Pi_S=|S/K|^{-1}\sum_{s\in S/K}D_s P_0\Pi_K$ where $P_0=W_0 R$ fixes the input ket (computed via Smith linear algebra without factoring). Then $\Pi_K$ commutes straight through all $k$ casts, leaving a sampled term $P'\Pi_{K'}$ after $V$. For $T$ the translation group of $K'$ and $B$ the annihilator of its diagonal kernel $K'_0$, the diagonal entries have modulus $|T|^{-1}$ on the $f$ cosets of $T$ solving $x\in x_*+B$ and $u-2x\in T$, with $f=0$ or $|(B/T)[2]|$. Since $S/K$ embeds into the dual of the $\le 2k$ cyclic port groups, $K^\perp/K$ is an extension of $S/K$ by $\widehat{S/K}$ and has 2-rank at most $4k$; $B/T$ is a quotient of $(K')^\perp/K'$, so $f\le 2^{4k}$ uniformly in the register count. Smith solves sample a uniform word $x$ and evaluate the exact lift phase; Hoeffding yields the stated cost.

[Full proof and finite checks](../log/2026-12-09-billed-casts-and-ancilla.md#1-two-interval-expansion-for-both-directed-casts-proof); [script](../checks/billed_casts_and_ancilla.py).
