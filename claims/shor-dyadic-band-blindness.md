---
id: shor-dyadic-band-blindness
title: The high Fourier bits are uniform when the period is divisible by the number of bands
kind: obstruction
status: proved
quantifier: "every order r, window Q = 2^m and integer 1 <= b <= m with 2^b dividing r"
assumes: []
depends_on: []
superseded_by: null
tags: [shor, fourier-sampling, reduced-observables]
---

In [Shor's first register](../papers/shor.md), ignoring the value register, if $2^b\mid r$ then the $b$ most significant bits of the Fourier outcome are jointly uniform. In particular the upper-half probability is exactly $1/2$ for every even order. This concerns the named **output bits**, independently of the order in which a circuit measures qubits.

**Proof.** Write $Q=2^m$, $W=Q/2^b$, and $e_Q(t)=\exp(2\pi i t/Q)$. For $0\le j<2^b$, the probability of band $jW\le y<(j+1)W$ is

$$Q^{-2}\sum_{0\le x,x'<Q}{\bf1}_{r\mid(x-x')}\sum_{y=jW}^{(j+1)W-1}e_Q(y(x-x')).$$

For $d=x-x'\ne0$ contributing to this sum, $2^b\mid d$ and $|d|<Q$. The inner geometric sum has ratio $e_Q(d)\ne1$ but $e_Q(d)^W=1$, so it vanishes. For each of the $Q$ diagonal pairs the inner sum is $W$. The band therefore has mass $W/Q=2^{-b}$.

This excludes recovering a compatible hidden period from those high-bit marginals alone. It does not imply that the lower bits, a different observable, or the full sampling distribution are blind. Conversely the zero-outcome probability at sufficiently high precision *does* determine the order: [[shor-one-collision-decoder]] ([decoder](shor-one-collision-decoder.md)). Knowing what $v_2(r)$ means does not provide an algorithm for computing it from $N,a$.