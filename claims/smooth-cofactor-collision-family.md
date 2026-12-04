---
id: smooth-cofactor-collision-family
title: A deterministic public exponent splits many balanced semiprimes beyond every polylogarithmic ratio search
kind: theorem
status: audited
quantifier: "every fixed integer b>=1, 0<theta<1/(4b), all sufficiently large X, at least X exp(f/2) distinct semiprimes, f=(log log X)^2/log log log X"
assumes: []
depends_on: []
superseded_by: null
tags: [deterministic-factoring, balanced-semiprimes, shifted-primes, Bombieri-Vinogradov, smooth-cofactors]
---

Put $I=(X,9X/8]$, $L=\log X$, $l=\log L$, $f=l^2/\log l$. There is a single deterministic algorithm running in $\operatorname{poly}(\log N)$ on input $N$ alone. For every fixed $b,\theta$ as in the header, it returns a divisor on at least $X\exp(f/2)$ distinct $N=pq$ with $p<q$ in $I$. **On the same inputs** every $p\pm1,q\pm1$ has at least $b$ distinct prime factors $>X^\theta$, and

$$|i p-j q|\ \ge X e^{-2f}\qquad(1\le i,j\le e^{f/3}).$$

Thus none of these inputs needs smooth neighboring orders or factors close to a rational ratio with coefficients polynomial in $\log N$. This is a counting lower bound on a special family, not a worst-case bound for factoring.

**Public algorithm.** Let $n=\lceil\log_2 N\rceil$. For odd $N$ form $M=(N-1)\prod_{r\le n^8,\ r\textrm{ prime}}r$. Try integer bases $2\le s\le\min(n^6,N-1)$, taking any proper gcd. At the first unit with Jacobi symbol $-1$, write $M=2^v m$, $m$ odd, and gcd-test $s^{2^i m}-1$ for $0\le i\le v$. Return a proper gcd or report no split; no claim about the latter inputs. The prime sieve, exact exponent, Jacobi tests, and power chain are polynomial-bit operations. The exponent has $O(n^8\log n)$ bits even by a crude estimate. No certification of a hidden order is part of the input.

**Prime incidences.** Let $y=L^8$, $t=\lfloor l/(8\log l)\rfloor$, $\mathcal T$ the primes in $(y/2,y]$, and $\mathcal A$ the products of $t$ distinct primes of $\mathcal T$. Put $A_-= (y/2)^t$, $A_+=y^t$; both have logarithm $(1+o(1))f$, and $A_+/A_-=2^t=L^{o(1)}$. Choose $h=\lceil10\log_2 L\rceil$ primes $1\bmod4$ in $(l^2,2l^2]$, calling their set $S$ and their product $W$. The prime number theorem for the fixed modulus 4 supplies these; $\log W=O(l\log l)=o(f)$ and $\sum_{s\in S}1/(s-1)=o(1)$. None of these proof parameters is needed by the algorithm.

Fix $\theta<\eta<1/(4b)$. For $a\in\mathcal A$, choose two disjoint $b$-element sets $R_-,R_+$ of primes in $(X^\theta,X^\eta]$ and mark primes $p\in I$ with $p\equiv1\bmod a\prod R_-$ and $p\equiv-1\bmod\prod R_+$. Each is one reduced class, and the modulus occurs at most $\binom{2b}{b}$ times (the small factors determine $a$). Reject the marking if any *additional* prime in $\mathcal T$ divides $p-1$ or if any prime of $S$ divides $p-1$. For the main count and the union bound of these rejections all moduli are $\le A_+ y X^{2b\eta}<X^{1/2-\delta}$ for some $\delta>0$. In the extra-$\mathcal T$ count each modulus occurs at most $(t+1)\binom{2b}{b}$ times; in the extra-$S$ count it has bounded multiplicity. Use [Bombieri–Vinogradov, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#T-bv) at the two endpoints. Total error in the $\Lambda$-weighted counts is $O_B((t+1)X/L^B)$ for any fixed $B$; nonprime powers cost at most $O((t+1)X^{1-\delta}\log^2 X)$ even if charged separately at every modulus.

The unfiltered main term is $\gg X\sigma$ for $\sigma=\sum_{a\in\mathcal A}1/\varphi(a)$: Mertens supplies constant mass $\log(\eta/\theta)+o(1)$ per large prime and repetitions cost $o(1)$ of that mass. Each extra prime $r$ imposes one further class of relative weight $1/(r-1)$. Their total cost relative to the main term is $o(1)$, since $\sum_{r\in\mathcal T}1/(r-1)=O(1/\log y)$ and similarly for $S$. The rare cofactor set is still visible to the average theorem:

$$\sigma\ge y^{-t}\binom{|\mathcal T|}{t}\ge (c/(t\log y))^t\ge L^{-1}$$

for large $X$, as $|\mathcal T|\gg y/\log y$ and $t\log(t\log y/c)=(1/4+o(1))l$. Each $p\pm1$ has only $O_\theta(1)$ large marks, and every remaining $p$ has a *unique* $a$ (all its distinct $\mathcal T$-prime factors of $p-1$). Dividing out the weights and bounded multiplicity leaves $H\gg X/L^2$ distinct selected primes.

**Pair and separate.** Bucket each selected $p$ by $d=(p-1)/a$. At most $D\ll X/A_-$ buckets occur. Hence there are $\gg H^2/D$ unordered pairs by Cauchy–Schwarz and $H/D\to\infty$. A selected prime belongs to exactly one bucket, so unique factorization gives no duplicate semiprimes. Write a pair $p=da+1,q=da'+1$.

Remove pairs sharing at least $t/2$ cofactor prime positions. At each $p$ there are at most $2^t(t+1)y^{t/2}=A_+^{1/2+o(1)}$ choices of $a'$ of this kind, negligible compared with $H/D\gg A_-/L^2$. Also remove pairs having $(s/N)=+1$ for every $s\in S$. For a fixed $p,d$ and a root choice $a'$, quadratic reciprocity at $s\equiv1\bmod4$ means $q=da'+1$ must have the same quadratic character mod $s$ as $p$. Since $\gcd(d,W)=1$, precisely $(s-1)/2$ residues of $a'\bmod s$ satisfy this. Counting **all integers** $1\le a'\le A_+$ by CRT bounds these partners by $(A_++W)2^{-h}=o(A_-/L^2)$. Both deletions together thus cost $o(H^2/D)$ pairs. At least $\gg X A_-/L^4\ge X\exp(f/2)$ remain.

On each remaining pair, $d\mid N-1$, and $a,a'$ are odd and squarefree with all primes $\le y\le n^8$. Hence both $p-1,q-1\mid M$ and their 2-valuations are exactly $v_2(d)$. Some $s\in S$ (well below $n^4$) has negative Jacobi symbol; *any* negative unit has full local order 2-valuation at precisely one of the two primes and smaller valuation at the other. The chain in the algorithm therefore splits. The mark conditions give all four rough neighbors. Finally $a/\gcd(a,a')$ and $a'/\gcd(a,a')$ are each at least $(y/2)^{t/2}>e^{f/3}$. For the asserted $i,j$, $ia-ja'\ne0$; hence $|ip-jq|=|d(ia-ja')+i-j|\ge d-e^{f/3}\ge Xe^{-2f}$. In particular $|p-q|$ itself is large. This rules out the stated proximity condition, not all uses of rational approximations or all other factoring algorithms.

**Comparison.** [[balanced-rough-four-neighbor-factoring]] uses individually enumerable small cofactors. Here the reduced cofactors eventually exceed every polynomial in the input length; the algorithm enumerates only their possible *prime divisors*. [[density-one-neighbor-menu-defect]] precludes interpreting this construction as a positive-density certification in its stated model. [Finite verification of the public exponent, signatures and duplicate-free bucketing](../checks/smooth_cofactor_collisions.py).