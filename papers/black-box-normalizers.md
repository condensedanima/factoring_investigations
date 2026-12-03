# Bermejo-Vega, Lin and Van den Nest: The computational power of normalizer circuits over black-box groups

Juan Bermejo-Vega, Cedric Yen-Yu Lin and Maarten Van den Nest, [arXiv:1409.4800](https://arxiv.org/abs/1409.4800), 2014 · [PDF](black-box-normalizers.pdf).

Theorem 3 identifies Shor's order finding with an efficient discretization of a hybrid normalizer algorithm. Theorem 6 gives an efficient classical simulation **with a group-decomposition oracle**; Corollary 1 makes decomposition complete for the black-box normalizer class under classical polynomial-time Turing reductions. The [earlier explicit-group result](https://arxiv.org/abs/1201.4867) starts with cyclic coordinates available.

Modular multiplication is easy given $N$, but that representation does not supply the decomposition and coordinate data used by the simulation. Even knowing merely the orders of all cyclic factors of $(\mathbb Z/N\mathbb Z)^\times$ yields their product $\varphi(N)$. For $N=pq$ with distinct primes this gives $p+q=N+1-\varphi(N)$. Theorem 6 is thus a useful way to identify what the simulator demands; invoking the oracle for free would hide a factoring-hard computation on these inputs.
