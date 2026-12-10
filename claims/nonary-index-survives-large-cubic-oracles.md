---
id: nonary-index-survives-large-cubic-oracles
title: A smooth nonary cubic of index three survives generic point extensions of large smooth cubics
kind: obstruction
status: proved
quantifier: "over Q(t), every finite tower of free variables, smooth cubic function fields in at least ten variables, and extensions of degree prime to three"
assumes: []
depends_on: [smooth-cubic-point-search-factoring, ten-variable-cubic-all-points-gcd-obstruction]
superseded_by: null
tags: [cubic-hypersurfaces, rational-points, index, function-fields]
---

Take fixed cyclic cubic number fields $K,L$ and the nonary form $F=\mathrm{Nm}_K X-t\mathrm{Nm}_L Y-t^2\mathrm{Nm}_L Z+t^3H$, $H$ integral at $t=0$. It may be chosen smooth with $H|_{Z=0}=0$: choose constant $H$ so the cubic at $t=1$ is the smooth split-coordinate four-cube, four-cube and one-cube model in [[smooth-cubic-point-search-factoring]]. This smooth $F$ stays of index three over any tower of the stated kind. In particular no generic rational use of such larger-cubic point extensions, even with free parameters and prime-to-three finite extensions, produces its point. This is not a separation of algorithms on explicit integer coefficients.

Start at the $t$-adic valuation, $v(t)=1$, with $K,L$ both fields over the residue field. Extend by the Gauss valuation on free variables. For a smooth cubic function-field step over the current discretely valued field of residue characteristic zero, put its cubic into integral coefficients. If its reduction has at most three essential variables, put them first, scale them by the uniformizer and divide the form by the uniformizer. The gradient resultant valuation drops by $(n-3d)2^{n-1}>0$, as in [[ten-variable-cubic-all-points-gcd-obstruction]]. At termination the reduction has a unique simple geometrically integral nonlinear component: a product of three linear factors would have at most three essential variables. The local ring of the model at the generic point of this component is a DVR: it has dimension one and its quotient by the uniformizer is a field. Thus there is an extension of the valuation with unchanged uniformizer and regular residue extension, preserving the two residue cubic fields. At a finite extension of degree prime to three, choose a place with local degree prime to three by the degree sum (residue characteristic zero); both ramification and residue degree there are prime to three. This preserves the field condition and $3\nmid v(t)$.

At the resulting place, a hypothetical primitive zero with block minimum valuations $a,b,c$ has three norm-term valuations $3a,v(t)+3b,2v(t)+3c$ because the residue norms are anisotropic. Ignore identically zero blocks. These valuations are pairwise distinct mod three; the least is at most $2v(t)$, strictly smaller than the perturbation valuation. Cancellation is impossible. The same applies after any further prime-to-three extension, so every closed point has degree divisible by three; a general rational line section gives a zero-cycle of degree three. [Tower and specialization limits](../log/cubic-escape-wave.md#several-generic-queries-do-not-descend-to-the-hard-nonary-section). The finite norm controls in [the cubic script](../checks/cubic_escape_wave.py) do not test the function-field assertion.
