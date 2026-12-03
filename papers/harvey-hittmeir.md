# Harvey and Hittmeir: A log-log speedup for exponent one-fifth deterministic integer factorisation

David Harvey and Markus Hittmeir, *Mathematics of Computation* 91 (2022), 1367–1379. [DOI](https://doi.org/10.1090/mcom/3708) · [arXiv:2105.11105](https://arxiv.org/abs/2105.11105) · [PDF](harvey-hittmeir.pdf).

Theorem 1.1 gives $O(N^{1/5}(\log N)^{16/5}/(\log\log N)^{3/5})$ deterministic bit operations for general $N$. It refines [Harvey's Theorem 1.1](https://arxiv.org/abs/2010.05450) by restricting possible residues in a search for linear forms in two prime factors. This is a refereed baseline, not a description of every later preprint. With $n$ input bits, $N^{1/5}$ is still exponential in $n$.

Two later variants answer different questions. [Gao–Feng–Hu–Pan, Theorem 1.1](https://arxiv.org/abs/2512.19076) improves a log factor for **balanced semiprimes** using the second vector of a rank-three lattice. [Stănică, Theorem 3.13](stanica.md) targets general inputs by sieving quadratic images. Neither improvement establishes a fixed smaller main exponent, let alone FP.
