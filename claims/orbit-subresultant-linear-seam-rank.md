---
id: orbit-subresultant-linear-seam-rank
title: Linear seam compression of orbit subresultant coefficients needs one channel per cofactor
kind: obstruction
status: proved
quantifier: "s distinct cofactor roots and s contiguous prefix lengths on each side of a seam, with no collisions"
assumes: []
depends_on: ["marked-orbit-resultant-jets"]
superseded_by: null
tags: ["subresultants","rank","linear-compression"]
---

For cofactor roots $y_b$ and $H(T)=\prod_b(T-y_b)$, the seam table for either first-subresultant coefficient has rank $s$. Up to unit row and column scalings the leading coefficient table factors as $(1/P_h^-(y_b))_{h,b}\,\operatorname{diag}(1/H'(y_b))\,(1/P_t^+(y_b))_{t,b}^{\mathsf T}$. The constant coefficient adds nonzero $-y_b$ to the diagonal (the cofactors here are nonzero). Multiplying each column by the longest contiguous product on that side turns the entries into evaluations of monic polynomials of degrees $s-1$ down to 0, a basis change of Vandermonde. Hence each factor is invertible. This proves no rank bound for all representations of a projective quotient.

A separate one-variable linear bound survives projectivization: with two cofactor roots $X/b,X/c$ and disjoint product sets, the relative Pochhammer $P(X/b)/P(X/c)$ has $m$ simple poles with nonzero residues and its proper Laurent tail has Hankel rank $m$ by Vandermonde. Its binary sections at any level with at least $m$ sections likewise have rank $m$ if $\ell\equiv3\bmod4$ and poles are distinct up to sign. In this case the powered nodes are still distinct. The full-rank measurements for normalized seam tables in the source are finite checks, not part of the seam theorem.

[Source](../log/2026-12-09-subresultant-orbit-doubling.md#exact-transfers-and-their-cost); [checks](../checks/subresultant_orbit_doubling.py).

Uses the coefficient formula from [[marked-orbit-resultant-jets]].
