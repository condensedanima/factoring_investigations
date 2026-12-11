---
id: frobenius-squareclass-kernel
title: The kernel on square classes of an abelian torsor is its Frobenius subgroup
kind: lemma
status: proved
quantifier: "every odd residue prime and every finite abelian group acting regularly on the geometric points; scalar localization for odd group order"
assumes: []
depends_on: []
superseded_by: null
tags: [Frobenius, squareclasses, etale-algebras, quadratic-residuosity]
---

Let $T_p$ be a finite étale $\mathbb F_p$-algebra, $p$ odd, on whose geometric points a finite abelian group $G$ of algebra automorphisms acts regularly. Label the points by $G$ using precomposition. Frobenius commutes with the action, hence is translation by some $f_p\in G$. Then
$$
\ker\bigl(G\longrightarrow\operatorname{Aut}(T_p^\times/T_p^{\times2})\bigr)=\langle f_p\rangle.
$$
Indeed, the field factors correspond to the orbits of Frobenius, i.e. the cosets of $\langle f_p\rangle$. The squareclass group has one binary coordinate per factor; a field isomorphism preserves its two signs. The action on the coordinates is thus the coset action and has the displayed kernel. For uniform $z\in T_p^\times$, $z\,g(z)$ is always square if $g$ belongs to the kernel and is square with probability at most $1/2$ otherwise: a moved pair must have equal independent signs. This extends the particular translation tested in [[cyclic-frobenius-square-subgroup-probe]].

**Scalar localization.** Let $T$ be a finite free étale algebra over $R=\mathbb Z/A$ with such fibres at all primes dividing odd $A$, and suppose $|G|$ is odd. Fix units $D_1,\ldots,D_r$ in $R$. The label of $p$ is their vector of Legendre bits (1 for nonsquare). For $v\ne0$ choose $i$ with $v_i=1$, put $a=D_i$, and set
$$
B_v=R[\sqrt{D_j a^{v_j}}:j\ne i].
$$
The notation denotes independent monic quadratic adjunctions. The scalar $a$ fails to be a square in $B_v$ precisely when the label occurs. Where $a$ is nonsquare, all the radicands are squares precisely at the requested label; otherwise a quadratic field makes $a$ square everywhere above that prime. All field factors of $T_p$ have odd degree, so at a matching prime each retains the nonsquare $a$. In each such factor adjoining $\sqrt{a b}$ makes $a$ square precisely when $b$ was square. Consequently for any unit $b$ of $T$,
$$
a\text{ square in }(B_v\otimes_R T)[\sqrt{ab}]
\iff b\text{ square in }T_p\text{ for every }p\text{ with label }v.
$$
These equivalences persist through repeated prime powers by lifting roots of units at odd primes. Uniform global units project uniformly onto the product of the residue units, since the reduction is surjective with a nilpotent kernel on rings. Thus at a unique labelled prime the single scalar test with $b=z\,g(z)$ tests membership in $\langle f_p\rangle$ with the stated one-sided error. No field decomposition is needed to construct the query.

[Finite cubic tensor example](../checks/scalar_qr_factorization.py); application: [[scalar-qr-factorization]].
