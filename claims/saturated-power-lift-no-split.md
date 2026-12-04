---
id: saturated-power-lift-no-split
title: Raising a unit to a multiple of the principal-unit exponents creates no extra splitting event at a lifted modulus
kind: obstruction
status: proved
quantifier: "every squarefree N>=2, k>=1, unit a modulo N^k, and positive exponent M divisible by N^(k-1)"
assumes: []
depends_on: []
superseded_by: null
tags: [p-adic-lifts, Teichmuller, multiplicative-order, obstruction]
---

For the stated inputs,

$$\gcd(a^M-1,N^k)=\gcd(a^M-1,N)^k.$$

Indeed, for every $p\mid N$, write $M=p^{k-1}t$. Then $a^{p^{k-1}}$ reduces to $a$ modulo $p$, and its $(p-1)$st power is 1 modulo $p^k$ by Euler. Reduction is injective on the subgroup of $(p-1)$st roots of unity modulo $p^k$: its kernel has $p$-power order. Thus $a^M$ belongs to this subgroup and equals 1 modulo $p^k$ precisely when it equals 1 modulo $p$. For $p=2$ the subgroup is trivial and the same argument applies. Squarefreeness gives the identity prime by prime. For a pair of units replace $a$ by their ratio to obtain the corresponding equality test.

In particular no partial lift or Wieferich distinction is left when an exponent already contains $N^{k-1}$. Without that divisibility an extra lift can matter: modulo $15^2$, $2^4-1=15$, so the two gcds are 15 and 15, not 15 and 225. This argument says nothing about additive polynomials of Teichmüller representatives, exponent lifts without the multiplier, or extracting usable information from the higher digits themselves. [Finite saturated and unsaturated controls](../checks/multiregister_work_contrast.py).