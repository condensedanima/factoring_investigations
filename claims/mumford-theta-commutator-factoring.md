---
id: mumford-theta-commutator-factoring
title: One aggregate Mumford theta-group commutator bit factors odd semiprimes
kind: theorem
status: proved
quantifier: "all odd distinct-prime semiprimes N = pq; explicit finite etale algebras S over Z/N of rank O_epsilon((log log N)^{1+epsilon}) and pairs of units"
assumes: []
depends_on: ["separable-root-decision-factoring","single-conic-semiprime-base-change"]
superseded_by: null
tags: ["Fourier-Mukai","theta-groups","Weil-pairing","abelian-varieties","factoring"]
---

Let $E: y^2=x(x-1)(x+1)$ with rational $2$-torsion $P=(0,0)$, $Q=(1,0)$ over $R=\mathbb Z/N$ (odd distinct-prime semiprime). For an explicit finite étale $S/R$, put $A=\operatorname{Res}_{S/R}E_S$ with its product principal polarization $\mathcal O_E(2[0])$, whose Mumford theta-group commutator on $A[2]$ is the product Weil pairing. At each $v\mid N$, write $S_v=\prod F_i$ with $f_i=[F_i:\mathbb F_v]$ and let $b_i(z)\in\{0,1\}$ be the nonsquare indicator of a unit $z$ in $F_i$. Encoding $(z,w)\in(S^\times)^2$ on the $(P,Q)$-axes by $b_i(z)P$ and $b_i(w)Q$ defines the aggregate theta commutator bit
$$B_N(S;z,w)=(-1)^{\sum_{v\mid N}\sum_i f_i b_i(z)b_i(w)}\in\{\pm 1\}.$$
Randomized polynomial-time semiprime factoring is equivalent to evaluating this single Boolean aggregate $B_N(S;z,w)$ from public $(N,S,z,w)$, without local Frobenius labels or explicit point coordinates.

Take a cyclic character-difference torsor $T/R$ of prime-power degree $d=h^e$ with order-$h$ deck step $\tau$, a Jacobi-$(-1)$ selector $V$, and $S=T\otimes_R R[s]/(s^2-V)$. For independent uniform units $x,w\in S^\times$, query $B_N(S; x/\tau(x), w)$. At the prime where $V$ is nonsquare, every residue degree $f_i$ of $S$ is even, so that prime contributes $+1$ identically regardless of Frobenius coupling between $T$ and $V$. At the prime where $V$ is square, $S$ splits into two copies of $T$ (same parity in each copy, so query on $T\otimes_R R[s]/(s^2-V)$ with $w$ asymmetric across the two copies—wait, on $S=T[\sqrt V]$ with independent uniform $w\in S^\times$, the two copies receive independent $w$-bits!). When the row translation is nonzero, $\tau$ fixes every residue factor of $T$, so $x/\tau(x)$ is square everywhere and $B_N=+1$ with probability $1$. When the row translation is zero, $x/\tau(x)$ has nontrivial sign image of rank $\ge 2(d-d/h)\ge 2$, so uniform $w$ produces $B_N=-1$ with probability $\frac12(1-2^{-2(d-d/h)})\ge 3/8$. Using selectors $V$ and $aV$ (with $a$ Jacobi-$+1$, nonsquare at both primes with probability $1/2$) and logarithmic repetition recovers both labelled prime columns for the character decoder of [[single-conic-semiprime-base-change]] and [[separable-root-decision-factoring]]. Evaluating $B_N$ from unit encodings without factoring remains open.

[Full proof](../log/2026-12-09-mukai-and-wildcard-wave.md#a-non-scalar-theta-commutator-for-a-labelled-frobenius-bit); [finite commutator controls](../checks/mukai_and_wildcard_wave.py).
