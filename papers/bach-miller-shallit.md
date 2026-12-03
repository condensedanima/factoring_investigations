# Bach, Miller and Shallit: Sums of Divisors, Perfect Numbers and Factoring

Eric Bach, Gary L. Miller and Jeffrey Shallit, *SIAM Journal on Computing* 15 (1986). [Author-hosted original](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf) · [PDF](bach-miller-shallit.pdf).

Theorems 1–2: the prime factorization of $N$ gives $\sigma(N)$ in polynomial time, and **given both** $N$ and the exact integer $\sigma(N)$, a randomized polynomial-time procedure recovers the factorization. Given $N=pq$ for distinct primes, even a deterministic quadratic reconstruction works: $p+q=\sigma(N)-N-1$. Neither implication computes the sum on a composite binary index from scratch. Shunia's [Theorem 3.1](abundance-decisions.md) changes both the supplied values and the randomness requirement for general integers.
