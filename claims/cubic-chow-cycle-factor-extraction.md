---
id: cubic-chow-cycle-factor-extraction
title: Every prime-to-three zero-cycle on the smooth norm-block cubic gives a factor by coefficient gcds
kind: theorem
status: proved
quantifier: "every complementary trial for distinct-prime semiprimes N=rs; every effective rational zero-cycle of degree m not divisible by 3 on either smooth cubic in 8 or 9 variables, with arbitrary ramification and multiplicities"
assumes: []
depends_on: [smooth-cubic-point-search-factoring]
superseded_by: null
tags: [factoring, cubic-hypersurfaces, zero-cycles, Chow-forms, ramification]
---

Use the two public cubics of [[smooth-cubic-point-search-factoring]]. On a complementary trial the cubic has equation
\[
 U(X)-N V(Y)-N^2 V(Z)+N^3H(X,Y,Z)=0,
\]
where $U$ is a cyclic cubic norm, inert at $r$ and split at $s$, and $V$ is a cyclic cubic norm with the opposite types. The $Z$ block uses two or three basis coordinates. The bases at $r,s$ are étale. Let an effective rational zero-cycle on this cubic have degree $m$ with $3\nmid m$. Clear the denominators of its Chow form in the public coordinate blocks:
\[
 B(A,B',C)=\prod_{P}\big(A\cdot X(P)+B'\cdot Y(P)+C\cdot Z(P)\big)\in\mathbb Z[A,B',C].
\]
The product runs over geometric points with multiplicity, up to a common nonzero scalar chosen to give integer coefficients. **At least one nonzero integer coefficient has different $r$- and $s$-valuations.** On each nonzero coefficient, remove whole powers of $N$ and take a gcd with $N$. This deterministic algorithm splits $N$ in polynomial time in the dense input length. It does not factor the Chow form, compute maximal orders, or assume that the fields of the points are unramified at $N$. If points are given over explicit number fields, a determinant of multiplication computes each norm of a linear form. There are only eight or nine variables, so expansion and bit size are polynomial in the total length of those field and coordinate presentations (and explicit cycle degree). One can instead use a single closed-point constituent of degree prime to three if given a list with binary multiplicities.

**Proof.** Fix $p\mid N$, let $t^3=N$ in $\overline{\mathbb Q}_p$, and use the valuation with $v(p)=1$. Replace the variables in the Chow form by $(A,tB',t^2 C)$. For a coefficient $b$ of original block degrees $(i,j,k)$ the new valuation is $v_p(b)+(j+2k)/3$. The minimum gives the initial form: divide by a scalar of this valuation and reduce in the residue field. Its degree in the $A$ variables (maximum total $A$-degree of a surviving monomial) depends **only** on the set of coefficients attaining the minimum. Distinct monomials remain distinct. Multiplicativity of this initial form up to nonzero scalar follows by taking the product of normalized linear factors in a common finite extension; the residue polynomial ring is a domain.

Consider a closed point over a number field $E$ and a place $w\mid p$ with ramification $e$ and residue degree $f$. The $ef$ embeddings inducing $w$ have the same three minimum coordinate valuations, measured now in the integer normalization at $w$: call them $a,b,c$ (infinity for a zero block). Projectively normalize so their minimum is zero. The three scores for a rescaled linear factor are $3a,e+3b,2e+3c$. The initial factor has $A$-degree one exactly when the first score is minimal, with ties included. This test does not depend on the embedding inducing $w$. Thus places with $3\mid ef$ contribute zero modulo three to the degree in $A$, including all possible ties.

At every remaining place the scores are distinct modulo three for the nonzero blocks. Their minimum is at most $2e$, while $N^3H$ has valuation at least $3e$. If a minimizing block has inert residue norm at $p$, its norm term attains its score: over the residue field of $w$ the unramified cubic algebra is still a field, since $3\nmid f$. All other terms have strictly greater valuation, contrary to the equation at the point. This also applies to the injective two-coordinate subspace. At $r$ the $X$ block therefore cannot minimize; at $s$ only $X$ can minimize. For each closed point the sum of $ef$ over $w\mid p$ is its degree over $\mathbb Q$. Including cycle multiplicities, the two initial degrees in $A$ are congruent to $0$ at $r$ and $m$ at $s$ modulo three. If every nonzero coefficient had equal valuations at $r,s$, the two sets of minimizing monomials would coincide. This is impossible.

This gives a randomized reduction of factoring every distinct-prime semiprime to producing an effective zero-cycle of degree prime to three on a promised smooth, rationally soluble cubic in either dimension; the runtime includes the cycle representation. The rational-point case is $m=1$. For the singular six-variable core, [[complementary-core-curve-degree-divisibility]] uses a norm of the common value. That identity does not persist under an arbitrary $N^3H$ smoothing. A generic line always produces a degree-three cycle, which does not meet the hypothesis. No zero-cycle finder follows from the coefficient algorithm.

[Standalone finite checks](../checks/cubic_chow_cycle_extraction.py) include nonrational quadratic cycles ramified at input primes, their degree-four union, both smooth arities, and irreducible degree-three line sections on which the coefficient gcds fail as expected.
