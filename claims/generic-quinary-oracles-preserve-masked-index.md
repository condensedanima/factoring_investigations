---
id: generic-quinary-oracles-preserve-masked-index
title: Generic quinary point extensions preserve index two for the masked quadratic pair
kind: obstruction
status: proved
quantifier: "rational function field on independent P1,P2,N; finite adaptive towers of generic points on nonsingular quadrics in >=5 variables, free parameters, and odd-degree extensions"
assumes: []
depends_on: ["smooth-diagonal-quadric-systems-factoring"]
superseded_by: null
tags: ["quadrics","factoring","valuation"]
---

In the symbolic masked pair over $\mathbb Q(P_1,P_2,N)$ put $M=P_1P_2$. Its intersection has index two after any tower in the statement. This is an obstruction to generic rational identities, not integer algorithms or arbitrary point-oracle distributions.

Maintain a DVR with $v(N)$ odd and $M$ nonsquare in the residue field, initially the $N$-adic place. Free parameters extend by the Gauss valuation. For a generic point on a nonsingular form in at least five variables, diagonalize over the current field and scale each coordinate by powers of a uniformizer to reduce coefficient valuations to 0 or 1. One parity occurs at least three times; make it the unit parity by a common rescaling and further coordinate scales. The special fiber then has rank at least three and is geometrically integral. The local ring at its generic point is a DVR with the same uniformizer, and its residue function field is regular over the previous residue field. It cannot acquire $\sqrt M$. Under an odd-degree field extension choose an odd-degree completion factor. In residue characteristic zero both local ramification and residue degrees are odd, preserving both properties.

At a normalized primitive point in the old pair, one of the two coordinate blocks has a unit. In that block the two leading binary norms $S$ and $kN S$ have opposite valuation parity since $v(S(z))=2\min_i v(z_i)$. Their sum has valuation at most $v(N)$ when a coordinate is a unit, contrary to the perturbation of order $2v(N)$. In the unramified tower version this already rules out primitive second-order residues. The same reasoning prohibits a final closed point of odd degree, and adjoining $\sqrt M$ gives a degree-two diagonal point. Thus the index is exactly two.

[Source](../log/2026-12-06-radical-escape-and-norm-transfer.md#a-specialization-preserved-by-every-generic-quinary-answer).

The symbolic family is the mask of [[smooth-diagonal-quadric-systems-factoring]].
