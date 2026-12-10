---
id: diagonalizable-two-quadrics-twelve-variables
title: Smooth real-soluble rationally diagonalizable pairs in twelve variables admit a bit-polynomial point algorithm
kind: theorem
status: proved
quantifier: "all smooth real-soluble simultaneously Q-diagonalizable pairs of quadrics in 12 variables, with no diagonalization supplied"
assumes: []
depends_on: ["two-quadric-radical-fifth-direction","unconditional-five-variable-isotropy"]
superseded_by: null
tags: ["quadrics","rational-points"]
---

A smooth real-soluble pair in twelve variables with a rational simple determinant root whose regular part has at least four directions of each real sign has a factor-free Las Vegas polynomial-bit-time point algorithm. Rational roots of the bounded-degree determinant polynomial are found over $\mathbb Q$, including infinity, without factoring its integer values. Test signature by rational congruence. Split four hyperbolic planes from the regular quotient using [[unconditional-five-variable-isotropy]]; the successive residual ranks are $11,9,7,5$ and both signs remain before each split. Then apply [[two-quadric-radical-fifth-direction]].

If the pair is simultaneously diagonalizable over $\mathbb Q$, the twelve determinant roots are distinct and rational by smoothness. Real inertia changes one at a time along the half-circle from a regular form to its negative, giving a chamber of signature $(6,6)$. A neighboring simple root has quotient signature $(5,6)$ or $(6,5)$, hence meets the criterion. No diagonalizing basis is needed by the algorithm.

[Source](../log/2026-12-06-singular-pencil-boundary-and-flag-obstruction.md#twelve-variables-without-any-presentation).
