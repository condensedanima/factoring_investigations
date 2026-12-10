---
id: projective-subresultant-factorial-transfer
title: Coprime two-cofactor projective subresultants compute modular factorials
kind: lemma
status: proved
quantifier: "length-binary progression inputs, off-promise coprime rectangles, ell prime exceeding the product bound below"
assumes: []
depends_on: ["marked-orbit-resultant-jets"]
superseded_by: null
tags: ["factorial","subresultants"]
---

For two distinct cofactor roots $y,z$, the first subresultant is proportional to the remainder of $P$ modulo $(T-y)(T-z)$ (pivot on the quadratic rows). Thus $[S(y):S(z)]=[P(y):P(z)]$. For $I=\{2,4,\ldots,2k\}$, $y=2(k+1)$, $z=2(2k+1)$, choose $N=yz$ and $J=\{y,z\}$. This is a coprime rectangle and $\max I<\sqrt N$. The projective evaluations give $P(z)/P(y)=\binom{2k}{k}\bmod\ell$ for $\ell>N$. Halving $t$ computes $t!\bmod\ell$ from $(2k)!=\binom{2k}{k}(k!)^2$ and the last factor for odd $t$ in $O(\log t)$ queries under $\ell>4(\lfloor t/2\rfloor+1)(2\lfloor t/2\rfloor+1)$. This is neither a runtime lower bound nor a reduction using a singleton-only oracle.

[Source](../log/2026-12-09-subresultant-orbit-doubling.md#relative-factorials-remain-in-the-projective-answer); [exact check](../checks/subresultant_orbit_doubling.py) with $93!=29839\bmod65537$.

Uses the first-subresultant conventions of [[marked-orbit-resultant-jets]].
