---
id: quartic-cm-affine-scalar-ceiling
title: Affine scalars on quartic CM twists hit an identity at a hidden prime with mean probability at most X to the minus one plus little o of one
kind: obstruction
status: proved
quantifier: "fixed b>=1, independent distinct primes in the X and X^b octaves; polynomial-size bit-length menus of primitive nonconstant affine scalars in N=pq"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, elliptic-curves, complex-multiplication, probability]
---

Consider only the public point/twist draw, initial gcds and final division-polynomial gcd of [[quartic-cm-public-exponent-family]]. On independent uniform distinct primes in $(X,2X]$ and $(X^b,2X^b]$, the probability of a split, summed over a polynomial-size bit-length menu of primitive affine scalars $AN+C$ with $A\ne0$, is at most $X^{-1+o(1)}$. Zero scalar values cannot split; multiplying the scalars by polylogarithmically bounded integers does not change the exponent. The result does not cover other curves, non-affine scalars or nonidentity readouts.

Write a local twist group at $r\asymp R$ as $C_g\times C_h$, $g\mid h$, $m=gh\asymp r$. The order is even and less than $2r$ for large $r$, so $r\nmid h$. At uniform points the killed fraction is at most $\gcd(h,k)/h$; raw sampling of affine unit pairs costs only a constant in this bound. For all integer partners $L<s\le2L$, and each $d\mid h$, either $Ars+C=0\bmod d$ has a unique class or none (primitivity). The gcd divisor sum gives total killed mass at most $L\tau(h)/h+1$, using $\sum_{d\mid h}\varphi(d)=h$. This already bounds prime partners. At split Gaussian primes $g=\gcd(\Re(\pi)-1,\Im(\pi))$ by the Smith invariants of $\mathbb Z[i]/(\pi-1)$ for each Frobenius twist; at inert primes $g\mid(r-1,r+1)$ by the Weil pairing, so $g\le2$. Summing over a Gaussian box of side $O(\sqrt R)$ gives $\sum_{r,\mathrm{twists}}g\ll R\log R$ by counting common divisors of the two coordinates. Since $1/h=g/m$, summation over target primes gives $LR^{o(1)}+O(R)$. Use both choices of target prime, add the initial unit checks and divide by the number of prime pairs. The polynomial-size menu does not change the exponent. [Full proof](../log/orthogonal-factoring-wave.md#how-often-can-this-readout-work); [finite group-law control](../checks/orthogonal_factoring_wave.py).
