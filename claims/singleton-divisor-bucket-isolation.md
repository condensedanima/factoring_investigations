---
id: singleton-divisor-bucket-isolation
title: A public random residue bucket isolates a small divisor with inverse-polynomial probability
kind: lemma
status: proved
quantifier: "every composite N; divisors in [2,floor(sqrt(N))] counted without multiplicity"
assumes: []
depends_on: []
superseded_by: null
tags: ["factoring","isolation","resultants"]
---

Let $D$ be the number of integers dividing $N$ in $[2,\lfloor\sqrt N\rfloor]$, including the endpoint for squares, and let $n$ be the input bit length. Try all dyadic scales up to the interval length. At a scale $D\le d<2D$, draw a prime $r$ uniformly from $[Cnd,2Cnd]$, then a uniform residue $u$. For each fixed divisor a pairwise collision requires a prime divisor of a nonzero difference of bit length at most $n$. Its number of such primes is at most $n\log 2/\log(Cnd)$; dividing by the prime count in the interval and summing over the other $D-1$ divisors gives $O(nD/(Cnd))$. With fixed large $C$ the expected number of isolated divisors is at least $D/2$. The chance of choosing an isolated residue is at least $D/(8Cnd)=\Omega(1/n)$. Prime rejection sampling and the list of scales take polynomial bit time. No count $D$ need be computed.

Let $I$ be the resulting intersection of a progression with the small-divisor interval and $J=[\lceil N/\max I\rceil,\lfloor N/\min I\rfloor]\cap\mathbb Z$ for nonempty $I$. Choose a prime $\ell>\max(N,\max I\max J)$ of polynomial bit length. Then $P=\prod_{a\in I}(T-a)$ and $Q=\prod_{b\in J}(bT-N)$ have exactly the admissible divisors as common roots modulo $\ell$, with simple roots and no modular wrap. Both are supplied by endpoints, not dense coefficients. A singleton-only extractor with polynomial time bound suffices because any answer can be verified by integer division.

[Source](../log/2026-12-09-subresultant-orbit-doubling.md#isolation-and-the-field); [finite checks](../checks/subresultant_orbit_doubling.py).
