---
id: masked-pair-radical-padding-escapes
title: Radical padding of the masked pair has exact nonrevealing points at arbitrary congruence depth
kind: obstruction
status: proved
quantifier: "masked two-quadric pair with all input primes >=7; common term N^e u t^2 with e>=0 and rational unit u at N"
assumes: []
depends_on: ["smooth-diagonal-quadric-systems-factoring","effective-weak-approximation-quadrics"]
superseded_by: null
tags: ["quadrics","factoring","weak-approximation"]
---

Write $S(x,y)=x^2-My^2$ and extend both masked equations by the same $-N^eut^2$. On their diagonal space with $Q=S\perp kN S$, put $e=2h$ or $2h+1$. In the first case let the old pairs be $N^hs,N^hw$; in the second $N^{h+1}w,N^hs$. After division the equation is $aS(s)+cNS(w)=ut^2$, where $(a,c)=(1,k)$ or $(k,1)$. For every $b\ge1$ one can construct an exact rational point with $t$ a unit, both coordinates of $s$ units, and $w/t=(0,1)\bmod N^b$. The active norm is a unit and neither scaled pair yields a root; the original block for $h\ge1$ has common $N$-power exactly $N^h$ and gives no proper coordinate gcd.

Start with $t=1,w=(0,1)$ modulo $N^b$. Solve the unit-target norm conic $S(s)=(u+cNM)/a$ with the unfactored modular conic algorithm. Multiplication by $z/\bar z$ for a random unit in the split quadratic algebra makes the solution uniform in the norm fiber. At each $p\mid N$ at most four out of $p-1$ fiber points have a coordinate zero; the total success probability is inverse-polynomial for $p\ge7$. The $t$ derivative is a unit. Apply [[effective-weak-approximation-quadrics]] on the normalized nonsingular indefinite quinary with this supplied smooth residue. In contrast a supplied primitive second-order class with $t=0\bmod N$ already gives a root or gcd, by the two layers at $N$ and $N^2$.

For $u=a$ the rational secant from $(1,0,0,0,1)$ supplies an explicit version; its raw $t$ coordinate is $a((W_1-W_5)^2-MW_2^2)\bmod N$, unit with probability $(\varphi(N)/N)^2$ on uniform raw parameters. These are exact available exits, not a claim about every point finder's distribution. [Source and mixed perturbations](../log/2026-12-06-radical-escape-and-norm-transfer.md#congruences-can-put-a-rational-solution-in-the-wrong-chart-at-any-depth); [checks](../checks/radical_escape_factor.py).

The unpadded mask is from [[smooth-diagonal-quadric-systems-factoring]].
