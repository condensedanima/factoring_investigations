---
id: primitive-four-plane-chart-two-quadrics
title: Primitive four-plane charts bypass unfactored bad reduction for two quadrics
kind: theorem
status: proved
quantifier: "smooth rationally soluble pairs in 11 or 12 variables; also 8 through 10 with a supplied rational hyperbolic four-frame; chart content with no prime factor above a fixed cutoff"
assumes: []
depends_on: ["two-quadrics-eleven-twelve-with-bad-primes"]
superseded_by: null
tags: ["quadrics","rational-points","CRT"]
---

There is a factor-free expected-polynomial-time point algorithm for the stated class. In an integral model with four hyperbolic pairs, compute the content $C$ of the coefficients of **all** chart three-minors of $B$ on the graph of null four-planes. It suffices that $C$ has no prime above the fixed cutoff (check by fixed trial division). More generally the same algorithm takes the factorization of $C$ only. A unit three-minor on the original four-plane suffices even when that minor is definite. Primitivity of the ambient matrices alone is not this hypothesis.

In the sieve proof of [[two-quadrics-eleven-twelve-with-bad-primes]], retain bounded primes and known divisors of $C$ as individual places. Strip those powers from the bad-reduction modulus to get an unfactored $M$. At each $p\mid M$ a chart three-minor is a nonzero polynomial, so a uniform chart tuple is bad there with probability $O(1/p)$ by the degree bound. Sample modulo $M$ and accept iff the gcd of $M$ and the evaluated minors is 1; CRT gives inverse-polylog acceptance by the product of the local bounds. Add that accepted tuple's congruence to the sieve box. Away from $M$ and the individually treated places the regular codimension-three sieve and determinant-character randomization still apply. At the unknown primes the returned four-plane has rank at least three, so places that need local normalization are all known. In dimensions 8–10 the supplied hyperbolic frame and fixed-small-prime local solver replace the generic high-dimensional local search. The proof uses no factorization of $M$.

[Full proof and chart hypotheses](../log/2026-12-06-small-quadratic-pencils.md#an-unfactored-bad-reduction-modulus-and-a-checkable-factor-free-class).
