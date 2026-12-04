---
id: maximal-order-splitting-base-primes
title: Two small primes and a short list of powers suffice for a maximal-order splitting unit
kind: theorem
status: proved
quantifier: "all odd integers N with at least two distinct prime divisors; deterministic polynomial bit time"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, small-primes, primitive-lambda-roots, deterministic-construction]
---

Independent proof of [[maximal-order-splitting-base-list]], **without** a rectangle hitting set. Put $n=\lceil\log_2 N\rceil$ and let $K$ be the product of all **odd** primes at most $2n$. Enumerate unit primes $g\le n^8$ and $n^6<h\le2n^6$ and integers $0\le t\le n$, outputting

$$w=g^{2(1+Kt)}h^K\pmod N.$$

For all sufficiently large $N$ some word has order $\lambda(N)$ and splits $N$ at its half-order. Finite smaller inputs may instead list all units. Neither the exponent nor the good triple is determined by the list. This formula uses residues of just two small primes; $K$ has polynomial bit length.

**Proof.** [Martin, Corollary 3.1](../papers/martin-prime-lambda-roots.md) and the Dirichlet GRH theorem put a prime of order $\lambda(N)$ among the $g$: the bound is $O((\omega(\varphi(N))\log_1\omega(\varphi(N)))^4(\log N)^2)=o(n^8)$. Fix one. Let $p\mid N$ maximize $v_2(p-1)$ and let $q\mid N$ be another prime. In the dyadic $h$ interval there is a prime with $(h/p)=-1$ and $(h/q)=+1$, not dividing $N$. Expand the two sign indicators, use the quadratic explicit-formula error $O(n^3\log^2(Nn))=o(n^6)$ on the three nonprincipal characters, and remove divisors of $N$ of total log weight at most $\log N$. Since $K$ is odd the two signs of $w$ are those of $h$, independently of $t$. The 2-part of $\operatorname{ord}(w)$ is maximal at $p$ and strictly smaller at $q$, including for prime powers dividing $N$.

For each odd $\ell\mid\lambda(N)$ choose one cyclic prime-power component of the unit group on which $g$ has maximal $\ell$-part. In that component the exponent coordinate of $g$ reduces to a nonzero $a$ modulo $\ell$; denote that of $h$ by $b$. The coordinate of $w$ is $2(1+Kt)a+Kb$. If $\ell\le2n$, this is $2a\ne0$. If $\ell>2n$, it is a nonconstant affine function of $t$, with at most one zero in the $n+1$ trials. At most $n$ odd prime divisors need be handled; consequently some $t$ retains all odd prime powers simultaneously. With this $t$ the order is $\lambda(N)$, and $w^{\lambda(N)/2}$ is $-1$ at $p$ and $+1$ at $q$, yielding a proper gcd. [Finite tests including both small and large odd order primes](../checks/order_word_sieve.py).

The maximal-order prime is Martin's, not a new least-root bound. His theorem concerns the ordinary unit group; it does not replace [[universal-maximal-order-word-list]] in the two-torus construction.