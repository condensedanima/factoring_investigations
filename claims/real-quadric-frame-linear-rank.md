---
id: real-quadric-frame-linear-rank
title: Linear pencil rank suffices for real transverse five-frame compression
kind: lemma
status: proved
quantifier: "s>=2 real quadrics, regular real common zero, minimum complex pencil rank at least 30s"
assumes: []
depends_on: []
superseded_by: null
tags: ["quadrics","real-geometry","transverse-compression"]
---

There is a real five-frame on which the restrictions are a common scalar form of signature $(4,1)$, with all $5s$ polar covectors independent and a common zero as close as desired to the supplied regular real point $x$. This does not construct a rational compression.

Let $E_x=\operatorname{span}_i A_i x$ and take a positive $6s$-dimensional space for $Q_1$ in $\operatorname{ann}E_x$. For a general embedding of that space the map $a\otimes b\mapsto A_a b\bmod E_x$ has no nonzero rank-at-most-four tensor in its kernel: for one fixed such tensor the condition has codimension at least $30s-2s$, greater than the projective tensor locus dimension $4(s+6s-4)-1$. For $j\le4$ the compact spaces of mutually orthogonal frames for all forms project to prior frames with sphere fibers of dimension at least $6s-s(j-1)-1$; Vietoris–Begle gives cohomology vanishing through $3s-2$. The regular action of $(\mathbb Z/2)^2$ on four frame positions and the nonzero Euler class $(uv(u+v))^{s-1}$ force a frame with equal evaluations for every form, by the Borel spectral sequence in degree $3s-3$. These four vectors have independent covectors modulo $E_x$ by the rank-at-most-four exclusion. Their common perpendicular still has a surjective derivative at $x$, so a nearby vector $y$ in it has value $-\epsilon$ times the common value; its combination with the first positive vector gives the nearby common zero. Independence persists under the perturbation.

[Detailed argument](../log/2026-12-06-singular-pencil-boundary-and-flag-obstruction.md#making-a-real-transverse-compression-in-linear-dimension); compare [[nested-quadric-frame-dimension-obstruction]] for the rational descent.
