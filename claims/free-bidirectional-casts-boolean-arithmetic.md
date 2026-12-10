---
id: free-bidirectional-casts-boolean-arithmetic
title: Free bidirectional canonical casts suffice for reversible Boolean arithmetic
kind: obstruction
status: proved
quantifier: "odd N, Q=2^m>N; reversible cyclic affine operations and free canonical-representative casts in both directions"
assumes: []
depends_on: []
superseded_by: null
tags: ["mixed-modulus","Shor","reversible-computation"]
---

For bits $b,c$ in the $Q$ register let $s=N-2+b+c$. Two canonical casts and cyclic affine operations give $bc=(s-[s]_N)N^{-1}\bmod Q$. Copy this bit into a target and uncompute the scratch. For a bit index $i$ of a clock value $x$, set $w=[2^{m-1-i}x]_Q$ and use
$$x_i=([w]_N+Q/2-[[w+Q/2]_Q]_N)Q^{-1}\pmod N.$$
The subtraction tests exactly whether the $Q/2$ addition wrapped. Together with reversible copying, NOT and bit toggles these compute ordinary binary modular exponentiation with polynomially many casts and no billed native multiply-add. Uncompute scratch and apply the clock Fourier transform for the usual Shor experiment. A mixed-modulus multiplication count that charges neither cast does not bound Boolean arithmetic. No assertion is made about a bounded number of *charged* casts.

[Source](../log/2026-12-09-coherent-multicarry-boundary.md#mixed-clocks-a-public-period-reduction-and-the-cost-of-casts); [finite checks](../checks/coherent_multicarry_boundary.py).
