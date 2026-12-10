---
id: paired-shear-short-log-blind-boundary
title: Blind paired-shear short-log sampling up to the capacity threshold and unconditional simulate-or-factor repair
kind: theorem
status: proved
quantifier: "Ekerå-Håstad short-log rectangles A=MB with r=ord_N(g)>=A, known parity of d, T shots sharing canonical primary orbit [J], and both fixed-offset shears c, c+2 at resolution m=B/H"
assumes: []
depends_on: ["common-scale-short-log-sampling"]
superseded_by: null
tags: ["quantum-simulation","short-log","Ekera-Hastad","Fourier-analysis","dequantization"]
---

Consider $T$ independent shots of the Ekerå–Håstad short-log circuit ($F(a,b)=g^a x^b\bmod N$, $x=g^d$, $0\le d<M$, $r\ge A=MB$) reporting all work labels $\mathbf Y$, the shared canonical primary orbit $[\mathbf J]$ under one common odd scalar mod $A$, and both binned shears $\lfloor((K_i+\lfloor c'BJ_i/A\rfloor)\bmod B)/H\rfloor$ for $c'=c, c+2$ ($w=d+c$ odd, $m=B/H$).

1. **Exact phase transition on the 212-bit factoring fixture:** Using orthogonal odd-scalar Fourier expansion and exact 2-D Euclidean floor sums over nested dyadic frequency layers (with Jackson-fourth-power dithering $K_f$), the blind independent-bin proposal (retaining $\mathbf Y$ and $[\mathbf J]$) has certified Born TV error **$<0.000834$ at $T=2$ shared-orbit shots** (all 32 bits of both shears on the 212-bit fixture $p=6\cdot 3^{64}+1, q=177\cdot 2^{100}+1, A=2^{159}, B=2^{52}, H=2^{20}$). At **$T=3$ shots**, the same independent-bin proposal has Born TV error **$>0.99929$** because the ideal bin support has cardinality at most $A/2=2^{158}$ inside $m^6=2^{192}$ cells. For a publicly reported uniformly randomized offset $c'$ in its parity coset, the same independent-bin rule achieves inverse-polynomial TV whenever $2T\le k+1$ ($M=B^k$).
2. **Unconditional simulate-or-factor dichotomy for all fixed offsets and slopes:** On arbitrary promised short-log inputs (no genericity assumption on $d$), draw $\mathbf X$ and enumerate all frequency pairs $|k_i|,|l_i|\le L=O(Tm/\epsilon)$ with $k+l\ne 0$. Solve the linear congruence $(d'+c)\sum(k_i+l_i)X_i\equiv -2\sum l_i X_i\pmod{A/2}$ in $0\le d'<M$ and test candidates by $g^{d'}\equiv x\pmod N$ (expected candidate count $1+O(L\log A/B)$ per mode). If any candidate verifies, output the exact ideal record (and the short logarithm $d$ is found). If none verifies, draw independent uniform $V_i$ and one common odd $u$ and output the bins of $(V_i, V_i+2uX_i/A)_i$: every low mode with $k+l\ne 0$ vanishes identically, and all $k+l=0$ modes match the true law identically. Expected runtime is $(2L+1)^{2T}\operatorname{poly}(\log A, 1+L/B)$, polynomial for fixed $T$ and $\operatorname{poly}(\log N)$ bins (and subexponential when $T\log(2Tm/\epsilon)=o(\log N)$), still superpolynomial at the 7-shot 32-bit factoring regime.

[Full proofs and 212-bit certificate](../log/2026-12-09-non-weyl-quantum-sim.md); [standalone verifier](../checks/non_weyl_quantum_sim.py).
