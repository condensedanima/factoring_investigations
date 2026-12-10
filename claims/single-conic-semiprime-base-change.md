---
id: single-conic-semiprime-base-change
title: A semiprime factors from base-change decisions on a single rational conic per randomized batch
kind: theorem
status: proved
quantifier: "all odd distinct-prime semiprimes N; n=bitlength N; input number fields of degree O(n^0.2844)"
assumes: []
depends_on: [separable-root-decision-factoring, small-degree-congruence-targets, cyclic-frobenius-square-subgroup-probe, etale-square-to-conic-decision]
superseded_by: null
tags: [semiprimes, quaternion-algebras, conics, base-change, decision-to-search]
---

Factoring a semiprime reduces in randomized polynomial bit time to asking, for many explicit number fields $F$, whether **the same rational conic** $X^2-aY^2=NZ^2$ has an $F$-point. One positive rational integer $a$ is used for every query of a batch, independent of the character rows, and $[F:\mathbb Q]=O(n^{0.2844})$. The oracle returns a bit, not a point. It is the conic that is fixed within the batch; there is no single conic independent of $N$, nor a constant bound on field degrees.

Strip small primes as usual. Take a uniform unit $a\bmod N$ of Jacobi sign $+1$ with positive lift. With probability $1/2$ it is nonsquare at both $p,q$, rather than square at both. One can simply discard any batch failing final factor verification. Alternatively check the choice using the same conic over $\mathbb Q(\sqrt S)$ with $S\equiv1\bmod N$, $S\equiv N\bmod{8a}$: nonsolubility means both signs are negative, by [[etale-square-to-conic-decision]]. This test only rejects bad anchors. Select a unit $V$ of Jacobi sign $-1$; adjoining $\sqrt V$ preserves one input completion and kills the quaternion at the other. Adjoining $\sqrt{aV}$ reverses the roles when both signs of $a$ are negative. These two labels do not depend on the conductor or on a prime's actual name.

For one cyclic difference row of degree $d=h^f$ use its explicit torsor $T$ over $\mathbb Z/N$. Choose a monogenic generator with unit discriminant and lift its polynomial to an Eisenstein number field $K$ as in [[etale-square-to-conic-decision]]. On $T$ choose a uniform unit $z$, compute $w=z\sigma(z)$, where $\sigma$ is deck translation by $d/h$. Choose integral $H\in\mathbb Z[X]$ of degree $<d$ lifting $aw$ in this power basis mod $N$, with the independent coefficientwise congruence $H\equiv N\bmod{8a}$ (a scalar). These congruences are compatible. At the class $y$ of $X$ in $K$ the value $H(y)$ is nonzero by its unit reduction. For each selector $V'=V,aV$ query the fixed conic over every field factor of
\[
 K[\sqrt{V'},\sqrt{H(y)}].
\]
The characteristic-zero algebra is explicitly represented and factors in polynomial time; every field degree is at most $4d$. The congruence at $8a$ makes $H(y)/N$ a local square at places over $2a$, hence kills all possible nuisance invariants there on adjoining the last root. Other places outside $N$ are harmless (two units at odd primes; $a>0$ at real places).

At the input prime with nonsquare selector, $a$ becomes locally square: every original residue degree either was even or is made even by the selector. At the selected prime the selector is locally square. If the row translation is nonzero, the order-$h$ deck step fixes each component, so $w$ is a square in every residue field there. If a residue degree was even then already $a$ is a square; if odd, adjoining $\sqrt{aw}$ makes it a square. There is no negative symbol in either case. If the translation is zero, the $d$ components are prime fields, $a$ is nonsquare in all, and independent signs of $z$ make $w$ nonsquare on at least one component with probability $1-2^{-(d-d/h)}\ge1/2$, by [[cyclic-frobenius-square-subgroup-probe]]. There $aw$ is square and the extension preserves $(a,N)=-1$ since $v_p(N)=1$. Thus a negative decision on any factor certifies a true zero of the row at that labelled prime. Repeat to see every true zero except with inverse-polynomial failure across the batch. These queries may be made before seeing any answers.

Use the two labelled columns' zero relations and the public aggregate of every row exactly as in [[separable-root-decision-factoring]]. Apply [[small-degree-congruence-targets]] to bound $d$; the numerical ranks and coefficient bit sizes are polynomial and no query temporarily builds a conductor-sized field. Reconstruct and verify the primes, repeating failed batches. This sharpens the squarefree semiprime case of [[variable-field-conic-decision-factoring]]. For general integers the two-selector proof does not hash an unbounded prime support or detect all even valuations. [Local and global Hilbert controls](../checks/local_square_conic.py).
