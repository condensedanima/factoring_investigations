# Anthropic: Galactic quasi-polynomial quantum algorithms for integral and module lattices

Nov. 2026. [First-party collection and formalization notes](https://github.com/anthropics/formal-math/tree/main/lattices) · [paper 1](https://github.com/anthropics/formal-math/blob/main/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) · [PDF](anthropic-quantum-lattices.pdf). The team identifies an internal Claude model as the source of the results. We did not check the Lean files.

Theorem 1.1 recovers an orthonormal basis for a lattice *promised* isometric to $\mathbb Z^m$, from a Gram matrix, with a Las Vegas quantum algorithm. Theorem 1.4 concerns integral lattices and short vectors of their duals; distinguish its inputs in parts (a) and (b)–(d). Later module results use power-of-two cyclotomic structure and explicit rank restrictions. The cost is quasipolynomial in the relevant regime and the sampling step is quantum.

Nothing in these statements gives an explicit basis or Gram matrix for the *hidden* relation lattice in a factoring instance. A quantum algorithm that samples from an explicit lattice is not a classical algorithm for finding that hidden lattice. This public result does not verify or disprove a separate claim about an unpublished classical factoring proof. Compare [Regev](regev.md) and [Pilatte](pilatte.md).
