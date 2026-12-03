# Peter W. Shor: Polynomial-Time Algorithms for Prime Factorization and Discrete Logarithms on a Quantum Computer

[arXiv:quant-ph/9508027](https://arxiv.org/abs/quant-ph/9508027) · [PDF](shor.pdf). Conference version 1994; expanded journal article, *SIAM Journal on Computing* 26 (1997).

§5 reduces factoring to multiplicative order finding and uses a quantum Fourier transform to obtain order information. The algorithm runs in time polynomial in the number of input digits, with bounded error after repetition. It is not a classical deterministic algorithm.

For the decision/function distinction, use the language $D=\{(N,k):N\ge2,\ \exists d\mid N,\ 2\le d\le k\}$. Quantum factorization decides $D$ with bounded error: compare the smallest prime factor with $k$. If $\mathrm P=\mathrm{BQP}$, then $D\in\mathrm P$; binary search for the smallest feasible $k$, divide, and repeat. This gives deterministic full factorization with polynomially many adaptive decisions. Conversely, putting this one function in FP is not known to put every language in BQP in P. The conjecture about the classes is the stronger project goal.
