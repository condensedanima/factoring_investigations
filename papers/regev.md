# Oded Regev: An Efficient Quantum Factoring Algorithm

[arXiv:2308.06572](https://arxiv.org/abs/2308.06572) (2023); [JACM](https://doi.org/10.1145/3708471) (2025) · [PDF](regev.pdf).

Theorem 1.1 assumes the existence of a short useful relation in dimension about $\sqrt n$, where $n$ is the number of input bits. The resulting algorithm runs a quantum circuit of $\widetilde O(n^{3/2})$ gates about $\sqrt n$ times and then applies classical polynomial-time postprocessing. The useful relations correspond to products of the chosen bases that square to 1 modulo $N$ but are not $\pm1$ modulo $N$. Recovering **any** such relation suffices; short relations giving only the two trivial signs do not.

§4, particularly Lemmas 4.3–4.4, analyzes near-uniform samples near the points of the **dual** lattice modulo $\mathbb Z^d$ and how they constrain the primal relations. Verifying a proposed relation by modular exponentiation does not produce those dual samples. See [Pilatte's modified choices](pilatte.md) for an unconditional quantum theorem.

Even a partial collection of verified relations on the squared bases can be processed without a dual sample: double their exponent rows to get exact relations on the unsquared bases. [[partial-relations-primary-split]] ([lemma](../claims/partial-relations-primary-split.md)) exhausts the splitting information at one specified small prime in the image of their rational span. It does not discover additional rational directions.
