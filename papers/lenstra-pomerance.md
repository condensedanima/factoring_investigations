# Lenstra and Pomerance: A rigorous time bound for factoring integers

H. W. Lenstra, Jr., and Carl Pomerance, *Journal of the American Mathematical Society* 5 (1992), 483–516. [Author-hosted paper](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf) · [archived scan](lenstra-pomerance.pdf).

Theorem 10.5 (p. 510) gives complete factorization of a positive integer $N$ in expected time $\exp((1+o(1))\sqrt{\log N\log\log N})$. This is a rigorous **randomized** bound via class groups of binary quadratic forms; it is neither a smoothness heuristic for GNFS nor a deterministic theorem. It is the $L_N[1/2,1]$ baseline cited by [Cogentic's randomized paper](cogentic-randomized.md). The $1/3$ claim there improves an exponent of the time bound, not the computational model or the distinction between subexponential and polynomial time.
