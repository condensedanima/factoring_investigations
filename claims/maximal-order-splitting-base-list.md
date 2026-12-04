---
id: maximal-order-splitting-base-list
title: A deterministic list contains a single maximal-order base that also splits any odd non-prime-power
kind: theorem
status: proved
quantifier: "all odd positive integers N with at least two distinct prime divisors; deterministic polynomial time in log N"
assumes: []
depends_on: [universal-maximal-order-word-list]
superseded_by: null
tags: [order-finding, deterministic-construction, Shor, general-composites]
---

From $N$ alone one can list polynomially many units, among which some $g$ has **both** $\operatorname{ord}_N(g)=\lambda(N)$ and $1<\gcd(g^{\lambda(N)/2}-1,N)<N$. The list computes neither $\lambda(N)$ nor a label for such a $g$. This is a deterministic design of inputs for the order-finding step of Shor's algorithm. It is not a classical replacement for that step.

Write $n=\lceil\log_2 N\rceil$. Take as generators the unit primes in $(n^6,2n^6]$ (finite small exceptions can use the entire unit group). They generate $H=(\mathbb Z/N)^\times$: otherwise a nonprincipal Dirichlet character modulo $N$ would be identically one on them. The weighted sum on the interval would be $(1+o(1))n^6$ by the prime number theorem, excluding primes dividing $N$ of total log weight at most $\log N$. For a nonprincipal character the [proved Dirichlet GRH](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/#lean) gives $O(n^3\log^2(Nn))=o(n^6)$, including imprimitive characters. Deterministically enumerate polynomially many such primes and use size bound $b=n$ in [[universal-maximal-order-word-list]].

In its proof keep the constraints for each odd prime dividing $\lambda(N)$. Replace the binary one by *two* local Legendre constraints: prescribe $-1$ at a prime $p\mid N$ with $v_2(p-1)$ maximal and $+1$ at any other prime $q\mid N$. These primes are only for the proof. Their two nonzero binary linear forms on generator words are independent, since CRT on units realizes all four pairs of signs and the unit primes generate $H$. Write the two coefficient polynomials from the word construction as $F_1,F_2$ of degree $<k$. None of $F_1,F_2,F_1+F_2$ is the zero polynomial. Away from at most $3(k-1)$ choices of $A\in\mathbb F_{Q_2}$, their two value vectors are independent over $\mathbb F_2$. The random linear functional specified by $B$ then gives the prescribed sign pair with probability $1/4$. After alphabet rounding the good fraction at 2 is at least $1/8$. All other local alphabets and the large-prime trials are unchanged. Use LLSZ density $1/(8L)$: the good fraction from odd primes alone is at least $(2/L)(1-1/(2L^2))^L\ge1/L$. This modified list still depends only on the number of generators and their public size bound.

A local nonsquare at $p$ has the full 2-part of $p-1$ in its order; a square at $q$ has smaller 2-part than $2^{v_2(p-1)}$. Reduction from odd prime powers only adds odd factors to orders. Thus all prime parts of $\lambda(N)$ are attained, while raising to $\lambda(N)/2$ gives $-1\bmod p$ and $+1\bmod q$. The gcd is proper. The maximal-order condition is stronger than needed merely to split $N$. [Small arithmetic and local-alphabet checks](../checks/order_word_sieve.py).