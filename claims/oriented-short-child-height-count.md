---
id: oriented-short-child-height-count
title: The constructed oriented norm rows rarely give a second power saving in child height
kind: obstruction
status: proved
quantifier: "every fixed delta in (0,1/2), eta in [0,delta), and fixed modulus polylog exponent and smoothness constant"
assumes: []
depends_on: [crt-oriented-norm-square-classes]
superseded_by: null
tags: [norm-descent, short-vectors, height]
---

Fix $0<\delta<1/2$, $0\le\eta<\delta$, and constants $B,C>0$. Among $N\in(Z/2,Z]$, at most $Z^{1-\delta+\eta+o(1)}$ admit integers $M,X,Y,A$ satisfying all of

$$1\le M\le Z^{1/2+\eta}(\log Z)^B,\quad P^+(M)\le C\log Z,\quad Y\ne0,\quad 0<|A|\le Z^{1/2-\delta},$$
$$X^2-NY^2=MA,\qquad X^2+NY^2\le (2/\sqrt3)M\sqrt N.$$

Here $M=1$ is allowed. In particular [[crt-oriented-norm-square-classes]] uses $M\le 2\ell_1^2\sqrt N$ with $\ell_1\le n/32$, $n=\operatorname{bitlength} N$. With $\eta=0$ the exceptional count for its generated rows is at most $Z^{1-\delta+o(1)}$ for **every** fixed $\delta>0$ below $1/2$. This holds simultaneously over orientations and choices of such moduli. It rules out making these children polynomially smaller than $\sqrt N$ on a positive fraction of inputs in the dyadic interval. It does not rule out using children of size $\asymp\sqrt N$ in a recursion.

**Proof.** There are $Z^{o(1)}$ possible $M$: for large $Z$ the modulus bound is at most $Z$, and for any fixed $0<\epsilon<1$, Rankin bounds their number by $Z^\epsilon\prod_{\ell\le C\log Z}(1-\ell^{-\epsilon})^{-1}=Z^{\epsilon+o(1)}$. The log of the product is bounded by $O_\epsilon(1+\sum_{j\le C\log Z}j^{-\epsilon})=o(\log Z)$. Let $\epsilon$ be arbitrarily small. The **positive norm bound** gives $|X|\ll Z^{1/2+\eta/2}(\log Z)^{B/2}$ and $|Y|\ll Z^{\eta/2}(\log Z)^{B/2}$. For each $(M,X,Y,A)$ there is at most one $N=(X^2-MA)/Y^2$. Multiply the counts; restrictions such as integrality or coprimality can only decrease them. No fixed congruence class for $X$ as $N$ varies is assumed.

**Why the norm bound is necessary.** Without it, the raw norm equation alone cannot prove the density-zero conclusion in [the recursive-norm scratch note, Proposition 4](../log/2026-12-05-recursive-norm-inventor.md). For every large positive nonsquare $N$ let $x^2-Ny^2=1$ be a nontrivial Pell solution. Choose the least $M=9^j>2\sqrt N$, so $M\le18\sqrt N\le3N/16$ eventually, and write $s=3^j$. Then $X=sx,Y=sy,A=1$ satisfy the raw equation in the claimed range. If one additionally wants $N$ split at 3, restrict to nonsquares $N\equiv1\pmod3$, still a positive-density family. This is not offered as a reduced-vector counterexample. The same scratch note's Lemma 1 has a finite counterexample to its displayed shortest-vector statement: $c=5,h=3,s=8,M=64$ yields $X=33,N=769$, but $(-31,1)$ is in the same lattice and shorter than $(33,1)$.

[Standalone exact checks](../checks/oriented_short_child_count.py) verify the finite counterexample, the raw Pell family on explicit inputs and the retained orientation identity. The asymptotic count is the argument above, not an extrapolation.