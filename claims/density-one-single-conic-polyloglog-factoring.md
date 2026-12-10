---
id: density-one-single-conic-polyloglog-factoring
title: On a density-one class of integers, complete factoring reduces to splitting one fixed rational conic per batch at degree O_eps((log log N)^{1+eps})
kind: theorem
status: proved
quantifier: "every fixed C > 1, eps > 0; all positive integers N whose cofactor A above n^K has odd prime exponents and omega(A) <= C log_2 n (natural density 1 on [X, 2X] with failure density O((log X)^{1-C} + (log X)^{-K}))"
assumes: []
depends_on: ["sublinear-degree-conic-decision-factoring","polylog-degree-congruence-and-conic-factoring"]
superseded_by: null
tags: ["integer-factoring","conic-splitting","density-one","single-conic","polyloglog-degree"]
---

Fix constants $C > 1$ and $\varepsilon > 0$. On every integer $N$ whose cofactor $A$ after polynomial trial division up to $n^K$ has only odd prime exponents and at most $C \log_2 n$ distinct prime factors ($n = \lceil \log_2(2N) \rceil$, $b = \lceil \log_2(2n) \rceil$), complete integer factorization reduces in unconditional randomized polynomial time to splitting a **single fixed rational conic** $(a, A)$ per batch over explicitly presented number fields of degree
$$O_\varepsilon(b^{1+\varepsilon}) = O_\varepsilon((\log\log N)^{1+\varepsilon}).$$

**Proof.** Draw one uniform unit $a \bmod A$ (positive lift) and fix the single rational quaternion $(a, A)$ together with the nuisance cleanup $S \equiv 1 \pmod A$, $S \equiv A \pmod{8a}$ for the entire batch. Condition in the proof on $(a/p) = -1$ at all $k = \omega(A)$ primes, which occurs with probability $2^{-k} \ge n^{-C}$. Fresh degree-$2$ quadratic selectors $\sqrt v$ isolate each prime $p_i$ with probability $2^{-k} \ge n^{-C}$. Occupancy tests and individual $\sqrt z, \sqrt{az}$ probes read the full Legendre bank using the *same* conic $(a, A)$ at degree $O(1)$. Solving the resulting $\mathbb F_2$ linear system yields per-prime quadratic selectors $V_i$ (square at $p_i$, nonsquare at all $p_j \ne p_i$), after which AGP order-$r$ characters ($r = O_\varepsilon(b^{1+\varepsilon})$) are read using the same fixed conic $(a, A)$ over fields of degree $O_\varepsilon(b^{1+\varepsilon})$, and [[polylog-degree-congruence-and-conic-factoring]] recovers all factors.

**Density-one bound on $[X, 2X]$.** Since $2^{\omega(N)} \le \tau(N)$ and $\sum_{N \le 2X} \tau(N) = O(X \log X)$, Markov's inequality bounds the count with $\omega(N) > C \log_2 n$ by $O(X (\log X)^{1-C})$. Meanwhile the count divisible by $p^2$ for any $p > c(\log X)^K$ is at most $2X \sum_{j > c(\log X)^K} j^{-2} = O_K(X (\log X)^{-K})$. Hence this promise holds for natural density $1$ of all positive integers, without assuming any distribution on the hidden primes of an individual input.

[Proof](../log/2026-12-09-conic-degree-compression.md#one-rational-conic-per-batch-on-a-density-one-class); [Standalone verification](../checks/conic_degree_compression.py).
