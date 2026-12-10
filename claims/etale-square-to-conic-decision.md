---
id: etale-square-to-conic-decision
title: A local unit-square test can be read by global conic solubility even at repeated prime powers
kind: lemma
status: proved
quantifier: "odd A, finite free etale algebras of rank D over Z/A with all residual primes larger than 4 D^2 log_2(2A), scalar unit a; arbitrary multiplicities"
assumes: []
depends_on: []
superseded_by: null
tags: [Hilbert-symbol, quaternion-algebras, local-global, etale-algebras, prime-powers]
---

Given an explicit finite free étale algebra $T$ over $\mathbb Z/A$ and a scalar unit $a$, a polynomial-size randomized batch of **decision** queries asks if smooth ternary diagonal conics have points over explicitly presented number fields. With this batch one detects $a\notin T^{\times2}$ with arbitrarily high probability. A scalar square never produces a false nonsquare. A proper gcd during construction can instead be returned in a factoring reduction; generator retries can also be made without splitting. All fields, coefficients, and random choices are computed without knowing the primes of $A$.

Choose a uniform coefficient vector in $T$. The discriminant of its characteristic polynomial is a nonzero polynomial of degree $D(D-1)$ over every residue field (the squared Vandermonde in embedding coordinates). Check that the discriminant is a unit, retry otherwise; the union bound gives constant expected cost under the stated cutoff. The power basis is then a basis over $\mathbb Z/A$. Lift its monic characteristic polynomial $f$ to an integer polynomial, imposing the Eisenstein conditions at 2 coefficientwise by CRT if $D>1$. Then $K=\mathbb Q[X]/(f)$ is a field, unramified with maximal power-basis order at $p\mid A$, and its residue fields there are precisely those of $T/pT$. Since $p$ is odd, $a$ is square in $T^\times$ iff it is square in every such residue field (Hensel, or the odd-order principal-unit kernel).

**Odd valuations.** If every $v_p(A)$ is odd, take a positive integer lift $a$ coprime to $A$. Choose a positive $S$ with $S\equiv1\pmod A$, $S\equiv A\pmod{8a}$. Query whether
\[
 X^2-aY^2=A Z^2
\]
has a nonzero point over $K(\sqrt S)$. At $p\mid A$ the extra extension splits locally, and the odd-place Hilbert symbol $(a,A)$ is negative exactly at a nonsquare residue of $a$, since $A$ has odd valuation. At every prime above $2a$, $S/A$ is a square locally, so the extended field contains $\sqrt A$ there. Elsewhere both slots are units at odd places; the real conic has a point as $a>0$. Hasse–Minkowski proves the equivalence. The conic has **rational coefficients**. With mixed multiplicities this query alone can miss a nonsquare.

**All valuations.** Put $n=\lceil\log_2(2A)\rceil$. For $m=1,2,4,\ldots\le n$ take independent positive uniform units $c\bmod A$, using their least positive lifts. Choose a positive integer $a_0\equiv a\pmod A$, $a_0\equiv1\pmod{8c}$. In the finite étale $K$-algebra $K[\beta]/(\beta^m-cA)$, the integral element $\beta$ is a unit at all finite places away from $cA$. Choose an integer $u\equiv1\pmod A$, $u\equiv0\pmod{a_0}$, and adjoin a square root of $S=\beta+u(1-\beta)$. Choose $u>1$ so $S$ does not vanish on any factor: if necessary skip the at most $m$ bad choices, testing the norm over $\mathbb Q$. On all number-field factors of the resulting algebra query the conic
\[
 X^2-a_0Y^2=\beta Z^2.
\]
Factor *polynomials in characteristic zero*, not integers: a finite étale algebra given by a rational multiplication table has a separating element of polynomial bit length. For example use $z=\sum b_i t^i$ in a basis; each pair of embeddings excludes at most $D'-1$ integer values of $t$, for total rank $D'$. Factor its characteristic polynomial over $\mathbb Q$ and express the slots in its power basis by linear algebra. All ranks are $\le 2mD$, and the displayed tower has constant depth past $K$, hence polynomial coefficient size. Test every resulting field, not one arbitrarily chosen factor.

The first slot is locally square at $2$ and all primes dividing $c$. At primes over $a_0$ (odd, prime to $cA$), $\beta$ is a unit and $S/\beta\equiv1$ in the residue field, so the second slot becomes square after adjoining $\sqrt S$. At other odd primes outside $A$ both slots are units. At all real places $a_0>0$. At $p\mid A$, $S\equiv1$ in the residue field, so this last quadratic step never removes a local obstruction there. If $a$ was locally square at all $p\mid A$, every query conic therefore splits.

Conversely fix a witness $p$, $e=v_p(A)$ and a place of $K$ there at which $a$ is nonsquare. For $m=2^{v_2(e)}$, at least $1/m$ of unit choices of $c$ make $cA/p^e$ an $m$th power modulo $p$. Hensel lifts a unit root (odd $p$); multiplying by $p^{e/m}$ gives a root of $Y^m=cA$ in $\mathbb Q_p$ of **odd** valuation. Some factor of the tower thus leaves the chosen completion unchanged and has $(a_0,\beta)=-1$. One NO certifies nonsquareness. $O(n\log(1/\delta))$ independent choices at each scale suffice for miss probability $\le\delta$. This is an arithmetic way to detect an even-exponent prime, not an assumption that the squarefree part of $A$ was supplied.

[Finite global Hilbert-symbol controls](../checks/local_square_conic.py). For the local rule and global decision criterion see [Voight, §§5–7](https://arxiv.org/html/1004.0994v2#S5).
