---
id: prime-values-of-primitive-diagonal-cubics
title: Sampling known prime values of any primitive diagonal cubic in at least five variables
kind: theorem
status: proved
quantifier: "each fixed k >= 5; every nonzero integral coefficient list b_1,...,b_k of gcd 1, without a pairwise-coprimality hypothesis"
assumes: []
depends_on: []
superseded_by: null
tags: [diagonal-cubics, circle-method, prime-values, constructive-arithmetic]
---

A Las Vegas algorithm returns integers $t_i$ and a prime $p=\sum b_i t_i^3\equiv2\pmod3$ in expected time polynomial in $L=\lceil\log_2(2\max(2,|b_1|,\ldots,|b_k|))\rceil$. It requires neither coefficient factorizations nor representations of a *prescribed* prime. The argument applies uniformly when the same prime divides all but one of the coefficients.

Put $a_i=|b_i|$. Draw the number $J$ of failures before the first fair-coin success, set $B=2^{(1+L+J)^3}$, and independently choose the absolute coordinates uniformly up to $X_i=\lfloor(B/a_i)^{1/3}\rfloor$. Accept if the value lies in $[B,2B]$, is $2\bmod3$ and passes deterministic primality testing; restore the signs of the coefficients on the returned coordinates. All bit-cost moments per trial are polynomial in $L$ for fixed $k$. The success probability is $\gg_k(1+L)^{-9}$, not the density of primes in a progression chosen without regard to the form.

Here are the uniformity steps in the [full proof, including the arc estimates](../log/diagonal-search-wave.md#a-uniform-prime-value-sampler). For $V=\prod(B/a_i)^{1/3}$ and any subset of $[B,2B]$, the total representation count in the box has main term $(V/B)\sum_h\mathcal J(h/B)\mathfrak S(h)$ and error $O_k(VB^{-1/1000})$ when $(\max a_i)^k\le B^{10^{-6}}$. The real factor is bounded below on $[1,2]$. For the minor arcs apply Hölder and Hua's eighth moment to four squared sums, Weyl's inequality to a fifth and Parseval to sum the errors over target values. This is an averaged bound, not a pointwise five-variable asymptotic. For the major arcs of denominator at most $B^{1/32}$, the prime-power cubic sums at good primes have normalized bounds $2\ell^{-j-r/2}$ at exponent $3j+r$, $0\le r<3$. Summable tails remain after allowing a factor $\prod a_i$ for coefficient valuations. See also [Wooley's notes, §§3–4](https://www.math.purdue.edu/~twooley/2023ant/2023antnotes.pdf) for the classical exponential-sum estimates.

Set $D=9\prod_{\ell\ne3,\,\ell\mid\prod a_i}\ell$ in the *proof only*. Good local factors have product bounded below uniformly (a nonsingular residue representation at each bounded good prime; summable errors for large primes). For unit $h\bmod D$ the bad-prime product is exactly $D^{1-k}R_D(h)$, where $R_D$ counts representations mod $D$. At 3, first fix residues mod 3: cubes are fixed mod 9 and the next lift after division by 9 has a unit linear pivot. A uniform vector mod $D$ gives a unit value $2\bmod3$ with probability $\gg(1+\log D)^{-6}$. At each bad $\ell\ge5$ conditioning on the other coordinates gives unit probability at least $1-3/\ell$, by primitivity. Even in the presence of an exceptional quadratic character, at least half this mass lies in favorable classes. Unless the character factors mod 3, multiplication of the whole vector by a unit $s\equiv1\pmod3$ with $\chi(s)=-1$ interchanges the two signs, since $\chi(s^3)=-1$. In the remaining case all values $2\bmod3$ are favorable. [Thorner–Zaman, Theorem 1.4](../papers/thorner-zaman-chebotarev.pdf#page=3), with abelian subgroup the full cyclotomic group, gives $\gg B/(\varphi(D)\log B)$ primes per favorable class in the octave. Weighting classes by $R_D(h)$ and using the additive error gives the stated probability. For the proof one sufficiently large *fixed* value of $J=J_0(k)$ suffices; its positive constant sampling probability avoids an unknown cutoff in the algorithm.

A consequence for unpaired inputs: partition 35 pairwise coprime nonzero coefficients into seven blocks of five. Sampling each block gives seven disjoint vectors with distinct known prime values $2\bmod3$; forbidding six earlier primes does not change the bound for large fixed slack. A rational point on the resulting seven-prime diagonal gives a point on the original diagonal by scaling these vectors. The same argument requires only a primitive coefficient list within every block. It does *not* solve the seven-prime equation.

[Finite local residue and prime-value controls](../checks/diagonal_search_wave.py). The numerical prime samples illustrate the construction; they are not evidence for the uniform density estimate.
