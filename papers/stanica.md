# Pantelimon Stănică: Improved deterministic integer factorization by quadratic-image sieving

[arXiv:2611.06580](https://arxiv.org/abs/2611.06580), Nov. 2026 · [PDF](stanica.pdf).

Theorem 3.13 states a deterministic bit bound of $N^{1/5}\exp(-(\log(4/3)/50+o(1))\log N/\log\log N)$ for **every positive integer**. The proof reduces the search to distinct semiprimes; that is not an input promise of the theorem. It sieves on the possible values of a quadratic expression for the baby-step index. §2's GRH-conditional trace-selection result is separate from Theorem 3.13.

The secondary factor beats fixed inverse powers of $\log N$ but leaves the main exponent $1/5+o(1)$ in $N$. The paper uses the [Harvey–Hittmeir large-order primitive](https://arxiv.org/abs/2601.11131). A reduction in the number of surviving residues at this rate does not make their enumeration polynomial in the bit length.
