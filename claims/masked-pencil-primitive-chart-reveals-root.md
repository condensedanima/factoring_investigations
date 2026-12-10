---
id: masked-pencil-primitive-chart-reveals-root
title: A primitive graph chart on the masked eight-variable pencil already reveals a root or factor
kind: obstruction
status: proved
quantifier: "all masked eight-variable pencils of smooth-diagonal-quadric-systems-factoring; arbitrary split pencil member and explicit rational coordinate map"
assumes: []
depends_on: ["smooth-diagonal-quadric-systems-factoring","primitive-four-plane-chart-two-quadrics"]
superseded_by: null
tags: ["quadrics","factoring","unimodular-gluing"]
---

For the masked pair with $q=\langle1,-M,kN,-kNM\rangle$, let $C$ be the integer coefficient content of the three-minors of the restricted second form in an integral graph chart on a split member. If $N\nmid C$, the frame coefficients alone give a proper gcd or a root of $M$ modulo the full $N$. A public procedure producing such a chart with inverse-polynomial probability therefore factors the input by comparison with the independent private root.

If $\gcd(C,N)$ is proper we are done; otherwise rank at least three holds over every $\mathbb F_p(K)$, where $K$ denotes the skew chart variables. Normalize the physical graph matrix by a single denominator and common coefficient content. Normalize the restricted Gram $H(K)$ similarly. The original two matrices restrict to constant integer multiples $d_FH,d_GH$ by polynomial primitivity. Test all physical coordinate coefficients by gcd. In a block containing a unit coefficient, the restriction equation mod $N$ has right side $L_1^tL_1-M L_2^tL_2$, rank at most two. So $d_F$ (or $d_G$ for the other block) has proper gcd or is divisible by $N$. A unit coefficient of $L_2$ now gives a root by the matching pure-square coefficient. If the two rows vanish mod $N$, reduce mod $N^2$ and divide by $N$; the same test on the secondary pair must reveal something because the block has a unit. This also applies to a supplied single plane with rank-three primitive restriction.

The [explicit lattice and graph calculation](../log/2026-12-06-eight-frame-attack.md#exact-contents-with-and-without-the-private-orientation) attains $C=N$ from public data and $C=1$ from a private root. It imposes the two independent congruences at divisors $m\mid kN,n\mid M$ and obtains $C=kNM/(mn)$; the graph's leading ternary minor is the negative of that integer. Thus the chart improvement is not a free preprocessing step. [Exact controls](../checks/eight_frame_attack.py) include a squared prime in $N$ and both chart components.

Uses the input of [[smooth-diagonal-quadric-systems-factoring]] and the chart criterion of [[primitive-four-plane-chart-two-quadrics]].
