---
id: smooth-cofactor-power-count
title: A deterministic public exponent factors a power-sized family of balanced semiprimes with four rough neighbors
kind: theorem
status: audited
quantifier: "for every sufficiently large X, at least X^(23/20-o(1)) distinct N=pq, X/32<p<q<=X, q/p<=9/8"
assumes: []
depends_on: [smooth-cofactor-collision-family]
superseded_by: null
tags: [deterministic-factoring, balanced-semiprimes, smooth-cofactors, shifted-primes, character-sieve]
---

For every sufficiently large $X$, the single deterministic polynomial-time algorithm of [[smooth-cofactor-collision-family]], on input $N$ alone, splits at least $X^{23/20-o(1)}$ distinct $N=pq$, $X/32<p<q\le X$, $q/p\le9/8$. On every counted pair:

* each of $p-1,p+1,q-1,q+1$ has at least two distinct prime divisors $>X^{1/20}$;
* $|ip-jq|\ge X^{0.79}$ for every $1\le i,j\le X^{0.09}$.

No GRH is used. Unlike [[smooth-cofactor-power-count-grh]], the location of the short multiplicative interval containing a particular pair can vary across the shell. The public machine forms $M=(N-1)\prod_{r\le n^8,\ r\;\mathrm{prime}}r$, $n=\lceil\log_2N\rceil$, and uses the first small negative Jacobi witness in the ordinary order-splitting chain. No list below is supplied to it.

**Count selected primes.** Set $L=\log X$, $y=L^8$, $t=\lfloor L/(5\log y)\rfloor$. Let $\mathcal T$ be the primes in $(y/2,y]$, and $\mathcal R$ those in $(X^{1/20},X^{13/250}]$. Use [Alford–Granville–Pomerance, (0.3)](../papers/alford-granville-pomerance.pdf#page=3), deduced from their [Theorem 2.1](../papers/alford-granville-pomerance.pdf#page=10), with $B=41/100<5/12$ and with both arguments $x$ and $y$ there equal to $X$. There are $O_B(1)$ exceptional integers; delete one prime divisor of each from the two pools, if present. No modulus formed from the pools is a multiple of an exceptional integer. This deletes at most $O(1)$ primes, negligible for both the cardinality of $\mathcal T$ and the reciprocal weight of $\mathcal R$. The exceptional set is used to **count** inputs, never computed or used to factor them.

Form squarefree $a$ from $t$ primes of $\mathcal T$. Thus $A_-=(y/2)^t\le a\le A=y^t$, $A_-,A=X^{1/5+o(1)}$. Choose disjoint two-element subsets $R_-,R_+$ of $\mathcal R$ and impose $p\equiv1\pmod{a\prod R_-}$, $p\equiv-1\pmod{\prod R_+}$. This is one reduced class $c\bmod m$, $m\le X^{1/5+4(13/250)}=X^{0.408}$. AGP gives $\pi(X;m,c)\ge\pi(X)/(2\varphi(m))$. Brun–Titchmarsh gives $\pi(X/32;m,c)\le 2(X/32)/[\varphi(m)\log(X/(32m))]$; subtracting leaves $\gg X/(\varphi(m)L)$ in the shell, uniformly. Reject $p$ with any extra prime of $\mathcal T$ dividing $p-1$. Brun–Titchmarsh at $X$ applies also to $mr\le X^{0.408+o(1)}$; the total rejected weight is $O(\sum_{r\in\mathcal T}1/(r-1))=o(1)$ times the unfiltered lower bound. Only nondeleted pool primes are counted in the uniqueness condition; a deleted prime never appears in any candidate $a$.

The two pairs of large marks supply constant total reciprocal-$\varphi$ weight, since $\sum_{r\in\mathcal R}1/(r-1)\to\log((13/250)/(1/20))>0$ and repetitions cost $o(1)$. The small-cofactor mass is at least $y^{-t}\binom{|\mathcal T|}t\ge(c/(t\log y))^t\ge X^{-1/40-o(1)}$ by the prime number theorem. After the extra-factor rejection the cofactor $a$ is uniquely determined by each selected prime. Large-mark multiplicity per $p$ is bounded absolutely. There are therefore $H\ge X^{39/40-o(1)}$ distinct selected primes.

**Pair and demand separation.** Partition $(X/32,X]$ into a bounded number of intervals with right/left endpoint ratio at most $9/8$. Bucket each $p$ by its interval and $d=(p-1)/a$. There are at most $D\le X^{4/5+o(1)}$ buckets. Cauchy–Schwarz gives $\gg H^2/D$ unordered pairs. A prime goes into one bucket, so each semiprime occurs once. The mean occupancy $H/D\ge X^{7/40-o(1)}$. At each $p$, partners sharing at least $t/2$ prime positions with $a$ number at most $2^t(t+1)y^{t/2}=X^{1/10+o(1)}$. Remove them. In any remaining pair $p=da+1,q=da'+1$, each cofactor after cancellation by $\gcd(a,a')$ exceeds $X^{1/10-o(1)}$. Hence for the asserted $i,j$, $ia-ja'\ne0$, and $|ip-jq|\ge d-|i-j|\ge X^{0.79}$ since $d\gg X/A$.

**Many pairs have a small splitting base without GRH.** Fix $p,d$. From the primes $s\equiv1\bmod4$ in $(L^6/2,L^6]$ exclude divisors of $dp$. At most $O(L)$ exclusions leave $\gg L^6/\log L$ choices by the prime number theorem modulo 4. Write $z=L^6$, $k=\lfloor\log A/(2\log z)\rfloor$. Let $\mathcal U$ consist of the products $u$ of $k$ different allowed primes. All $u\le\sqrt A$; $U=|\mathcal U|\ge A^{5/12-o(1)}$ by the binomial bound $(c z/(k\log z))^k$. For any partner with no negative Jacobi symbol on these primes we have $(q/s)=(p/s)$ by reciprocity (neither is zero), hence

$$F(a')=\sum_{u\in\mathcal U}(p/u)((da'+1)/u)=U.$$

Here $(\cdot/u)$ is the Jacobi character. On all $1\le h\le A$, the diagonal terms of $\sum_h|F(h)|^2$ cost at most $AU$. For $u\ne v$, factor the character product into the nonprincipal primitive quadratic character of conductor $m=uv/(u,v)^2$ and the condition $\gcd(dh+1,(u,v))=1$. Inclusion–exclusion on the latter gives $\le2^k=A^{o(1)}$ sums. In each, $h$ runs through one arithmetic progression of step coprime to $m$; multiplying by the inverse of its slope mod $m$ reduces to an ordinary interval character sum. Pólya–Vinogradov bounds its modulus by $O(\sqrt m\log(2m))\le A^{1/2+o(1)}$. Consequently the number of failing partners at this $p$ is at most

$$U^{-2}\sum_{1\le h\le A}|F(h)|^2\le A/U+A^{1/2+o(1)}\le A^{7/12+o(1)}=X^{7/60+o(1)}.$$

This and the overlap bound are both $o(H/D)$, even if every bad pair lies in the most populated buckets. Discarding them leaves $\gg H^2/D\ge X^{23/20-o(1)}$ distinct products. Each has a negative Jacobi witness below $L^6\le n^6$, for which the exponent and 2-adic chain in [[smooth-cofactor-collision-family]] apply verbatim. [Arithmetic checks](../checks/smooth_cofactor_collisions.py); [primary-source notes](../papers/agp-shifted-prime-count.md).