---
id: density-one-neighbor-menu-defect
title: Length-dependent exponent menus remove only a polylogarithmic-scale part of four neighboring orders on density one
kind: obstruction
status: proved
quantifier: "each admissible menu, every w(n) tending to infinity, and a 1-o(1) fraction of the specified balanced 3,7-mod-8 pairs in each dyadic window"
assumes: []
depends_on: [sqrt-exponent-menu-obstruction]
superseded_by: null
tags: [factoring, order-certificates, density-one, sieve, residual-order]
---

Use the model of [[sqrt-exponent-menu-obstruction]]: $X=2^k$, $p,q\in I=(X,9X/8]$, $p\equiv3$, $q\equiv7\bmod8$, common bit length $n=2k+1$. Let $F_*$ be the product of the prescribed polynomially many $F_{j,n}(N,\lfloor\sqrt{k_jN}\rfloor)$, with the nonzero polynomials, coefficient bit lengths, degrees and integers $1\le k_j\le n^{O(1)}$ as there. For any prescribed $w(n)\to\infty$, on $1-o(1)$ of these pairs,

$$\max_{h=p-1,p+1,q-1,q+1}\gcd(h,|F_*|)\le n^{w(n)}.$$

In particular for every positive exponent $M\mid |F_*|$ on that set, both local orders of $2^M$ are $\gg N^{1/4}/n^{w(n)+1}$ off another $o(1)$ fraction. This includes the actual orders, not just a group's exponent. It does not cover all functions of the input bits.

**Small-prime parts.** Set $Y=n^B$ for a fixed sufficiently large $B$ specified below. Uniformly for either neighbor $h=p\pm1$, the mean of $\log\prod_{\ell\le Y}\ell^{v_\ell(h)}$ is $O(\log Y)$ over the chosen prime class. For $\ell^j\le X^{1/3}$ the Brun–Titchmarsh bound summed over prime powers gives $O(\sum_{\ell\le Y,j\ge1}\log\ell/\varphi(\ell^j))=O(\log Y)$, using the prime number theorem/Mertens. Ignoring the mod-8 restriction costs a constant. The first power of each $\ell$ crossing $X^{1/3}$ divides one neighbor for at most $O(X^{2/3}+1)$ integers; even charging $\log(2X)$ to each and summing over $\ell\le Y$ gives $o(1)$ in the mean. Markov gives the required $n^{w(n)}$ bound outside relative size $O_B(1/w(n))+o(1)$.

**Middle divisors cover almost all large factors that could be captured.** Almost every prime in the class has some prime $s\in[2Y,X^{1/5}]$ dividing its chosen neighbor. Indeed the count has mean $\mu+o(1)$ and variance $O(\mu)$ with $\mu=\sum_s1/(s-1)\asymp\log\log X\to\infty$. For the first and second factorial moments apply [Bombieri–Vinogradov](https://kskedlaya.org/ant/chap-bombieri.html#T-bv) in its prime-counting form at the two endpoints, with moduli $8s,8st\le8X^{2/5}$. Multiplicity per modulus is bounded; the chosen residue at 8 costs the same factor in the normalizing count. The second factorial main term differs from $\mu^2$ by $O(1)$. Chebyshev proves the assertion. Hence no prime $r>X/Y$ divides that neighbor, since $rs>2X$ and the two primes are distinct.

There are at most $n^{O(1)}$ primes dividing the contents of any menu entries. Removing all $p$ whose chosen neighbor is divisible by one such prime $>Y$ costs $O(n^{O(1)}(X/Y+1))=o(X/\log X)$ for sufficiently large $B$. Fix a remaining $p$ and a prime $r>Y$ dividing its neighbor. Here $Y<r\le X/Y$. The second-derivative estimate in the dependency bounds the number of *integers* $q\in I$ on which entry $j$ vanishes modulo $r$ by

$$O\left(D_j X[1/r+(1+k_j^{1/4})(X/r)^{-1/3}]\right),$$

using $N\equiv\pm q\bmod r$. For ordinary polynomials the elementary root bound suffices. Sum over the polynomial-size menu and $O(n)$ candidate primes at this $p$. Since $r,X/r\ge n^B$, choose $B$ larger than the resulting fixed powers of $n$ so the sum is $o(X/\log X)$. Interchange $p,q$ and take both signs. Now every surviving gcd divides the small-prime part bounded above. Finally primes with $\operatorname{ord}_p(2)\le \sqrt X/n$ divide the product of $2^j-1$ through that limit; its logarithm is $O(X/n^2)$, so their relative number tends to zero. Divide the order by its gcd with $M$ to obtain the actual-order claim.

The diverging exponent cannot be replaced by a single fixed $H$ uniformly over menus in a density-one assertion. For the constant polynomial $\prod_{\ell\le n}\ell$ (prime factors only), count divisors of $p-1$ among primes $\sqrt n<\ell\le n$. Every fixed factorial moment of this count tends to $(\log2)^j$ by the same average theorem on polylogarithmic moduli. For any fixed $j>2H$, Cauchy–Schwarz applied to the $j$th falling factorial (its second moment stays bounded) gives positive probability of at least $j$ divisors, making the gcd exceed $n^H$.