---
id: two-quadrics-eleven-twelve-with-bad-primes
title: One input-derived factorization suffices for point search on eleven- and twelve-variable pencils
kind: theorem
status: proved
quantifier: "smooth rationally soluble pairs of quadrics over Q in n=11 or 12 variables"
assumes: []
depends_on: ["unconditional-five-variable-isotropy"]
superseded_by: null
tags: ["quadrics","factoring-oracle","rational-points"]
---

Choose a balanced nonsingular rational pencil member $A$ deterministically by real determinant-root isolation. Given the factorization of $2\det A\cdot\operatorname{disc}\det(sA+tB)$ (after integral normalization), a rational common zero can be found in unconditional Las Vegas polynomial bit time. No subsequent plane determinant needs factoring. In particular point search in these dimensions has an upper reduction to factoring; this assertion does not say that factoring reduces to that unrestricted search.

The [full proof and precision bounds](../log/2026-12-06-small-quadratic-pencils.md) are part of this claim. Split four hyperbolic pairs in $A$ by [[unconditional-five-variable-isotropy]]. At the known bad places and the real place approximate transverse null four-planes whose $B$ restriction is locally isotropic. Outside the bad support, the corank-two locus of $B$ on the null Grassmannian has codimension at least three: failure of transversality would give a nonzero totally $A$-isotropic invariant space for the regular semisimple $A^{-1}B$. A box and resultant sieve therefore finds a global null four-plane for which $B$ is indefinite and has cyclic discriminant outside the known support. Known-prime local normalization glues it to an integral cyclic quaternary $G$ with $v_2(\det G)\le1$, without factoring $D=\det G$.

For the final step sample a unit represented by $\operatorname{adj}(G)$ modulo $D$ to prescribe the gluing class for a binary form of determinant $-D$. Choose a matched class at 2 and sign at infinity. A trial with a prime or a product of two known primes in the class must also have each prime split in $\mathbb Q(\sqrt D)$. To avoid requiring Dirichlet GRH, use a fair prescribed determinant sign at a new good prime before sampling the four-plane, with a common a priori determinant size bound. This excludes the one potential exceptional character with probability at least $1/2$; favorable classes for the remaining character and the splitting character have positive density, supplying the one- or two-prime proposal. See the [exceptional-character step](../log/2026-12-06-small-quadratic-pencils.md#removing-grh-by-varying-the-discriminant-character). Known-prime square roots give the binary gluing form. Compute a null three-plane in the resulting split unimodular six-space and intersect with the original quaternary. Individual local solubility alone would not produce this intersection.
