---
id: one-reused-qubit-gaussian-shor
title: One reusable qubit with controlled native Gaussians implements Shor at zero native multiplications
kind: theorem
status: proved
quantifier: "all odd integers N and uniform Clifford+T circuits of polynomial size s"
assumes: []
depends_on: ["pure-odd-circuit-gcd-rigidity"]
superseded_by: null
tags: ["quantum-universality","Shor","Gaussian-circuits"]
---

A single reusable qubit ancilla initialized to $|+\rangle$, allowed unrestricted single-qubit Hadamards and qubit-controlled native Gaussian gates (affine maps and quadratic phases) on polynomially many odd $\mathbb Z/N$ registers, simulates any uniform Clifford+$T$ circuit of size $s$ to operator-norm error $O(s/N)$ using **zero** native multiply-add or square-add gates. In particular, it implements Shor's order-finding algorithm on arbitrary odd $N$ with trace error $\operatorname{poly}(\log N)/N$. Thus bounding physical ancilla width to one qubit (without bounding Hadamard history count) breaks the rigidity of [[pure-odd-circuit-gcd-rigidity]] already at $t=0$.

Encode each logical qubit in the native computational states $|0\rangle,|1\rangle\subset\mathbb C^N$. Bus-controlled native affine reflection $x\mapsto 1-x\bmod N$ is an exact bus-to-data CNOT preserving the code. On the code, the native character $Z_N^{(N-1)/2}$ acts as $\operatorname{diag}(1,-e^{-\pi i/N})$, so the bus-controlled character approximates encoded CZ within $\eta_N=2\sin(\pi/(2N))$ in operator norm without leakage. Conjugating the bus by $H$ yields data-to-bus CNOT within $\eta_N$, and two exact forward CNOTs bracketing this reverse CNOT yield SWAP within $\eta_N$. Routing any logical bit through the bus applies exact $H$ and $T$ (using $Z_N^{\lfloor N/8\rfloor}$ or bus phase), and native quadratic phase $e_N(\frac{N-1}{2}xy)$ gives two-data-bit CZ within $\eta_N$. Telescoping operator-norm error over $s=\operatorname{poly}(\log N)$ Clifford+$T$ gates yields $O(s/N)$, with finitely many tiny $N$ hardwired.

[Full proof](../log/2026-12-09-billed-casts-and-ancilla.md#4-unrestricted-use-of-one-qubit-shor-at-zero-native-multiplications-proof); [encoded circuit check](../checks/billed_casts_and_ancilla.py).
