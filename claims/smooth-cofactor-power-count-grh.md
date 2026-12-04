---
id: smooth-cofactor-power-count-grh
title: Under Dirichlet GRH the same explicit exponent splits a power-larger balanced family
kind: theorem
status: audited
quantifier: "all sufficiently large X; at least X^(23/20-o(1)) distinct balanced semiprimes"
assumes: [Dirichlet-GRH]
depends_on: [smooth-cofactor-collision-family]
superseded_by: null
tags: [conditional-count, deterministic-factoring, balanced-semiprimes, primes-in-progressions]
---

There are $\ge X^{23/20-o(1)}$ distinct $N=pq$ with $X<p<q\le9X/8$ split by the *same* bare-input deterministic polynomial-time algorithm in [[smooth-cofactor-collision-family]]. All four $p\pm1,q\pm1$ have at least two prime divisors $>X^{1/20}$ each. Simultaneously $|ip-jq|\ge X^{0.79}$ for all $1\le i,j\le X^{0.09}$. The sole extra hypothesis is GRH for Dirichlet $L$-functions to control counts and a small character witness; it supplies no oracle, exponent, or factor to the machine. The lower bound is still of zero relative scale compared with $\asymp X^2/(\log X)^2$ pairs.

**Changes to the unconditional proof.** Put $L=\log X$, keep $y=L^8$, and take $t=\lfloor L/(5\log y)\rfloor$. Now $A_+=y^t=X^{1/5+o(1)}$, $A_-=(y/2)^t=X^{1/5-o(1)}$, and $\sum_a1/\varphi(a)\ge(c/(t\log y))^t\ge X^{-1/40-o(1)}$. Use two minus and two plus marks in $(X^{1/20},X^{1/16}]$. Require that there be no additional prime of $(y/2,y]$ dividing $p-1$, exactly as before; omit the signature set $S$. Even with one extra band prime, every modulus is $\le X^{1/5+4/16+o(1)}=X^{0.45+o(1)}$. The [GRH estimate for arithmetic progressions](https://kskedlaya.org/ant/chap-bombieri.html#eq-pnt-error-under-grh) gives $\psi(x;m,c)=x/\varphi(m)+O(\sqrt{x}\log^2(xm))$ uniformly for the reduced classes used here. At both endpoints the difference therefore equals its main term with relative $o(1)$ **for each marking**, not just summed over all moduli. Prime powers are negligible even class by class since $\sqrt X\log^2 X=o(X/\varphi(m))$. Hence the same relative union bound removes extra band primes despite the sparsity of the modulus set, and bounded mark multiplicity gives $H\ge X^{39/40-o(1)}$ distinct primes.

There are at most $X^{4/5+o(1)}$ possible buckets, hence $\ge X^{2(39/40)-4/5-o(1)}=X^{23/20-o(1)}$ distinct pairs. The mean occupancy is at least $X^{7/40-o(1)}$. At each selected prime the number of partners sharing $\ge t/2$ band factors is at most $2^t(t+1)y^{t/2}=X^{1/10+o(1)}$, so discard these at negligible cost. The reduced cofactors then exceed $X^{1/10-o(1)}$, while $d\gg X^{4/5-o(1)}$, giving the asserted separation just as in the unconditional proof. For the primitive quadratic Jacobi character of conductor $N$, [the character explicit formula](https://kskedlaya.org/ant/chapter-11.html) under GRH gives $\sum_{m\le z}\Lambda(m)\chi(m)=O(\sqrt z\log^2(Nz))=o(z)$ at $z=n^6$. The prime number theorem, with prime powers removed, gives a negative prime below this public cap. The algorithm and its exponent are unchanged.