---
id: salie-normalized-coefficient-simulator
title: Deterministic additive simulation of every chosen normalized Salié coefficient
kind: lemma
status: proved
quantifier: "every odd squarefree semiprime N=pq, every input frequency k, every additive accuracy 0<epsilon<1"
assumes: []
depends_on: [salie-squarefree-all-scale-spectrum]
superseded_by: null
tags: [Salie-sums, simulation, phase-measurement]
---

Let a measurement draw $t$ with probability proportional to the Salié intensity $I_N(t)$ of [[salie-squarefree-all-scale-spectrum]]. The mean of its cosine test is $A_N(k)=R_N(k)/R_N(0)$; the sine mean is zero. A deterministic classical procedure given $N,k,\epsilon$ approximates $A_N(k)$ with absolute error $\le\epsilon$ in time polynomial in $\log N$ and $1/\epsilon$. It does not prepare an intensity state or first factor the input. In particular any fresh-shot real Hadamard-test bit with this mean can be simulated classically to the same additive accuracy. This is a pointwise statement even if $k$ is chosen adaptively from earlier, independent test results.

**Construction.** Take gcds with $k,k-4,k+4$; if any is proper, both primes are now known on this promise. Also trial divide up to $B=\lceil4/\epsilon\rceil+4$. If a divisor was found, evaluate the exact rational product of the two local factors below. Otherwise both primes exceed $B$. The three exceptional residues $0,\pm4$ are distinct at each odd prime. Since there was no proper gcd, either $k$ is the *same* exceptional residue at both primes, or it is ordinary at both. Output 1 at $k=0\pmod N$, $1/4$ at $k=\pm4\pmod N$, and zero elsewhere.

Indeed a local normalized factor is $1$ at zero, $1/2-1/(p-2)$ at $\pm4$, and $-2/(p-2)$ otherwise. In the second branch the error in the product at $\pm4$ is at most $1/(B-2)$ and at an ordinary frequency at most $4/(B-2)^2$. This also explains why an oracle for a chosen normalized coefficient is unhelpful for locating the unknown *mixed* exceptional frequencies: any such argument $k$ is already independently recognized and split by a gcd. The result neither evaluates $I_N(t)$ at a specified $t$ nor recovers the exact normalizer $R_N(0)$; those are the hard directions of the Fourier transform, not outputs of this simulator.

[Comparison to direct Salié graph sums and all-frequency DFTs, including $p=3$ and mixed frequencies](../checks/salie_normalized_simulator.py).
