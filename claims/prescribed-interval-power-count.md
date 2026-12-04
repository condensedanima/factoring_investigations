---
id: prescribed-interval-power-count
title: Deterministic factoring on a power-sized rough family in every prescribed short multiplicative interval
kind: theorem
status: proved
quantifier: "each fixed b>=1, alpha,theta>0 with alpha+2b theta<5/12; every sufficiently large X"
assumes: []
depends_on: [smooth-cofactor-power-count]
superseded_by: null
tags: [deterministic-factoring, balanced-semiprimes, shifted-primes, prime-distribution]
---

Fix $b\in\mathbb Z_{\ge1}$, $\alpha,\theta>0$ with $\alpha+2b\theta<5/12$. The **same** deterministic polynomial-time machine of [[smooth-cofactor-power-count]] takes only $N$ as input and splits at least

$$X^{1+3\alpha/4-o(1)}\qquad(N=pq,\quad X<p<q\le9X/8)$$

distinct products in **every** sufficiently large such interval. All four $p\pm1,q\pm1$ have at least $b$ distinct prime divisors $>X^\theta$ apiece. For every fixed $0<\delta<\alpha/2$, the counted pairs satisfy $|ip-jq|\ge X^{1-\alpha-\delta}$ for all $1\le i,j\le X^{\alpha/2-\delta}$. In particular $b=2,\theta=1/20,\alpha=1/5,\delta=1/100$ gives the $23/20,\,0.79,\,0.09$ bounds of [[smooth-cofactor-power-count-grh]] **without GRH in the same interval**. This counts successes, not their proportion or a worst-case speedup.

Only the prime incidence step needs a different input from the shell proof. Take $\eta>\theta$, $A_*>12/5$, and $\gamma>0$ so that $\alpha+2b\eta<1/A_*-\gamma$. In [Alford–Granville–Pomerance, Theorem 2.1, printed p. 712](../papers/alford-granville-pomerance.pdf#page=10), set $x=X$, $A=A_*$, $\epsilon=1/100$ and their $\delta=\gamma$. For a common set of $O(1)$ exceptional divisors this gives

$$|\vartheta(z;m,c)-z/\varphi(m)|\le z/(100\varphi(m))\quad(z=X,9X/8)$$

for every reduced class at every nonexceptional modulus $m\le X^{1/A_*-\gamma}$. Both terms of their modulus bound apply because $z\ge X$. Subtraction leaves at least $(1/8-17/800)X/\varphi(m)>0.10X/\varphi(m)$ of prime weight in the **prescribed** interval. As in [[smooth-cofactor-power-count]], delete at most one prime per exceptional divisor from the pools; this costs a bounded number of primes and is not an algorithmic input.

Take $y=(\log X)^8$, $t=\lfloor\alpha\log X/\log y\rfloor$, and choose $t$ band primes, plus $2b$ large marks in $(X^\theta,X^\eta]$. Even with one extra band prime every modulus is at most $X^{\alpha+2b\eta+o(1)}$; a constant-factor upper bound for the extra-factor rejection therefore suffices. The reciprocal-$\varphi$ mass of the squarefree cofactors is at least $(c/(t\log y))^t=X^{-\alpha/8+o(1)}$ as a lower bound. Thus there are $H\ge X^{1-\alpha/8-o(1)}$ selected primes, and $D\le X^{1-\alpha+o(1)}$ buckets indexed simply by $d$. The mean occupancy is at least $X^{7\alpha/8-o(1)}$. In the overlap and sign arguments of [[smooth-cofactor-power-count]], replace $A=y^t$ by its new value $X^{\alpha+o(1)}$: the costs per selected prime are $A^{1/2+o(1)}$ and $A^{7/12+o(1)}$, both negligible. After deletion each reduced cofactor exceeds $X^{\alpha/2-o(1)}$; $d\gg X/A$ gives the separation bound. The number of distinct surviving products is $\gg H^2/D\ge X^{1+3\alpha/4-o(1)}$. Their public exponent and splitting base are exactly those of the shell proof. No unproved equidistribution statement, smooth-prime conjecture, or construction is used.