# Van Kirk and Gidney: Streaming Regev's Quantum Factoring Algorithm

Katherine Van Kirk and Craig Gidney, Google Quantum AI, [arXiv:2610.06733](https://arxiv.org/abs/2610.06733), Oct. 2026 · [PDF](van-kirk-gidney.pdf).

§§3–4 stream the phase-estimation qubits using modular multiplication and Fibonacci phase probes. The space estimate is $n+M(n)+O(\sqrt n)$ qubits, or $4n+O(\sqrt n)$ with the particular multiplier in the abstract. Theorem 4.3 controls probe accuracy; Theorem 4.1 states the relation-recovery guarantee **assuming Conjecture 2.1**. Do not transfer [Pilatte](pilatte.md)'s change of bases to every circuit variant without checking its input promises.

Streaming changes how many qubits are live at once. The circuit still estimates phases to sample dual-lattice points. No classical method of producing those samples is part of the space bound.
