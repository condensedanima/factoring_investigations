---
id: long-hidden-powering-cycle-families
title: Polynomially many semiprimes have a logarithmic local powering period missed by every shorter signed exponent
kind: theorem
status: proved
quantifier: "absolute constants alpha,beta,c>0; all sufficiently large size ceilings Y; at least Y^alpha distinct semiprimes N in [Y^alpha,Y]"
assumes: []
depends_on: [public-powering-orbit-split]
superseded_by: null
tags: [factoring-families, Linnik, cyclotomic-orders, deterministic-factoring]
---

There exist absolute $\alpha,\beta,c>0$ such that for every sufficiently large $Y$ there are at least $Y^\alpha$ distinct $N=pq\in[Y^\alpha,Y]$ with the following properties. Put $n=\lceil\log_2 N\rceil$.

* $p\equiv3\bmod4$, $q\equiv5\bmod8$, $p<q$, and an odd prime $c n\le k\le n$ satisfies $\operatorname{ord}_{p-1}(q)=k$. The public deterministic iteration of [[public-powering-orbit-split]] splits $N$ in $O(n^2)$ modular multiplications.
* There are primes $\ell\mid p-1$ and $w\mid q-1$, both $>N^\beta$, missed by **every** $N^j-1$ and $N^j+1$ for $1\le j<k$. In particular $p,q$ themselves have at least $\beta\log_2 N$ bits. For uniform unit base $a$, the probability that *any* positive exponent supported on primes up to $N^\beta$ and the prime divisors of these shorter signed values gives a nontrivial $\gcd(a^M\pm1,N)$ is at most $1/\ell+1/w$. Arbitrary powers and subsets can be taken, including the exponents of a repeated-squaring chain. This compares a specified class of probes, not all deterministic bases or all factoring algorithms.

**Construction.** Use [Linnik's theorem](../papers/powering-cycles-and-primes.md) in the form: every reduced class modulo $m$ contains a prime at most $C m^D$ for absolute effective constants. Take $D=6$ without optimizing. Let $X$ be large and choose an odd prime $\log_2 X\le k\le2\log_2 X$ and a prime $h\in[X,2X]$. Take a prime $\ell\equiv1\bmod kh$, so $X<\ell\ll(kh)^D$. Choose $p\equiv1\bmod\ell$, $p\equiv3\bmod4$ by the same theorem. Thus $p>\ell$, $p\ll (4\ell)^D$, $\log p=\Theta(\log X)$. Vary $w$ over the primes in $[p^2,2p^2]$, omitting divisors of $\prod_{i=1}^k(p^{2i}-1)$. The log of that product is $O(k^2\log p)$, hence only $O(k^2)$ candidates are lost; the prime number theorem leaves $\gg p^2/\log p$.

Write $p-1=2\ell^e m$ with $m$ odd and $(m,\ell)=1$. Since $k\mid\ell-1$, the cyclic group of units modulo $\ell^e$ contains a root $z$ of exact order $k$ whose reduction mod $\ell$ still has order $k$ (the reduction kernel is an $\ell$-group). Impose simultaneously

$$q\equiv z\pmod{\ell^e},\qquad q\equiv1\pmod m,\qquad q\equiv5\pmod8,\qquad q\equiv1\pmod w.$$

The CRT class is reduced, with modulus $\ll p^3$. Linnik gives $w<q\ll p^{3D}$. These congruences prove $\operatorname{ord}_{p-1}(q)=k$. For $j<k$, reduction of $N$ modulo $\ell$ is $q$ of odd prime order $k$, so neither sign of 1 occurs. Modulo $w$ it is $p$, and $w\nmid p^{2j}-1$ by construction. A cyclic group with order divisible by $\ell$ has at most a $1/\ell$ fraction of elements of order prime to $\ell$. Outside the two exceptional local sets, even $a^{2M}$ cannot equal 1 at either prime, proving the simultaneous probability bound. This does not assert that base 2 has to wait until step $k$.

**Sizes and multiplicity.** Any one $q$ occurs for $O_D(1)$ distinct $w$, since their product divides $q-1\ll p^{3D}$ and $w\ge p^2$. Distinct $q$ give distinct semiprimes. For all large $X$, $p\le X^{2D^2}$ and $N\le X^{C_0}$ with $C_0=2D^2(3D+2)$. Also $N>X^3$, so $k\le n$ and $k\ge c n$ for e.g. $c=1/(2C_0)$. Taking $X=Y^{1/C_0}$ yields the stated count and lower size with $\alpha=1/(2C_0)$; $\ell>X\ge N^{1/C_0}$ and $w>\ell$ allow $\beta=1/(2C_0)$. These exponents are deliberately loose. The construction is an existence/counting proof using CRT and ordinary unconditional prime theorems. Its expensive prime searches are **not run by the factoring algorithm**. It gives neither balanced-size primes in the ratio sense ($q>p^2$ here), nor positive density among all semiprimes. [Finite checks](../checks/powering_orbit_family.py).