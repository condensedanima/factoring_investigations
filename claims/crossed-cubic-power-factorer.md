---
id: crossed-cubic-power-factorer
title: Three power iterates split crossed cubic orders missed by every single deck comparison
kind: theorem
status: proved
quantifier: "for all sufficiently large X, at least c X^4/(log X)^2 distinct semiprimes with p in (X,2X] and q in (X^5,2X^5]"
assumes: []
depends_on: [shanks-cubic-probe-rerandomization]
superseded_by: null
tags: [factoring, cubic-tori, cyclotomic-orders, prime-progressions]
---

The following randomized bit-polynomial procedure, given only $N$, returns a verified divisor with constant probability per trial on the family below. Draw a random unramified Shanks cubic modulo $N$, then a uniform $u$ on its norm-one torus (take $v/\sigma v$ for a uniform unit $v$). Compute the common gcd of $N$ and the three coordinates of $u^{N^3-1}-1$. Return only a proper gcd. Shanks rejections and nonunit trials can also give a factor. No order, exponent factorization, conductor choice, or splitting orientation is supplied. This is a polynomial-bit *classical cyclotomic-order* algorithm on a sparse family, not an improvement to general factoring complexity.

**Why the third iterate helps.** Write $m=p^2+p+1=ab$ with $(a,b)=1$, $a,b>1$, $p\equiv2\pmod3$. Choose the partner $q$ in the class

$$q\equiv1\pmod a,\qquad q\equiv p\pmod b.$$

The class is reduced. At an inert $p$, $T_p$ is cyclic of order $m$. On its order-$a$ component the public $N$-power is Frobenius $p$, on its order-$b$ component it is the *opposite* Frobenius $p^2$. Both have exact order three on each nontrivial divisor: $p^3-1=(p-1)m$ and $(p-1,m)=1$. Thus the third iterate fixes everything; **no** single deck action describes the first iterate. The three probabilities for $u^N=u$, $u^N=u^p$, $u^N=u^{p^2}$ are respectively $1/m,1/b,1/a$. In particular the old sufficient condition $m\mid N-1$ of [[cubic-torus-public-exponent-factorer]] fails as strongly as possible: $(m,N-1)=1$.

At a split $q$, $T_q\simeq(C_{q-1})^2$; the fraction fixed by the exponent $N^3-1$ in the sense $u^{N^3-1}=1$ is $(\gcd(p^3-1,q-1)/(q-1))^2\ll X^{-4}$ in the stated windows. The gcd is therefore $p$ with probability $1-O(X^{-4})$ *conditional on this orientation*. The exact type counts in [[shanks-cubic-probe-rerandomization]] give that orientation with probability $2/9+O(1/p+1/q)$, independently at the two primes. No claim of non-splitting by unrelated classical algorithms is needed.

**How many inputs have genuinely different components?** We can take $a$ prime in $[X^{1/12},X^{1/8}]$ and $b=m/a\gg X^{15/8}$. A positive proportion of the primes $p\in(X,2X]$, $p\equiv2\pmod3$, have such an $a\mid m$ with $a^2\nmid m$. Here are the details. Count, for each $p$, prime divisors $a$ in that interval with $a\equiv1\pmod3$. There are two roots of $T^2+T+1$ modulo $a$. By [Bombieri–Vinogradov, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#T-bv) and partial summation at the two endpoints, the first moment divided by the number of window primes in the stated $p$ class is $\sum_a2/(a-1)+o(1)$, bounded above and away from zero by Mertens in the fixed progression. The second factorial moment is bounded: distinct $a,a'$ give four roots at modulus $aa'$, and $3aa'\ll X^{1/4}$. In applying the average theorem each modulus is used at most twice with at most four reduced classes. Cauchy–Schwarz gives a positive fraction with at least one such divisor. Removing all $p$ for which any counted $a^2\mid m$ loses at most $O(\sum_a (X/a^2+1))=o(X/\log X)$, by the two simple Hensel lifts.

For these $p$ use [Alford–Granville–Pomerance, Theorem 2.1](../papers/agp-shifted-prime-count.md) at $Y=X^5$ and $2Y$. Since $m\ll Y^{0.41}$ this gives $\gg Y/(\varphi(m)\log Y)\gg X^3/\log X$ primes $q$ in the chosen reduced class for each nonexceptional $p$. The theorem excludes moduli divisible by one of boundedly many integers $e>\log Y$. For any such $e$, $p^2+p+1\equiv0\pmod e$ has at most $2^{\omega(e)}$ solutions (simple roots except at 3, where none lift modulo 9). For $e\le\sqrt X$, Brun–Titchmarsh costs $O(2^{\omega(e)}X/(\varphi(e)\log X))=o(X/\log X)$. For $\sqrt X<e\ll X^2$, counting even integers costs $X^{1/2+o(1)}$; larger $e$ cannot divide $m$. The positive proportion survives. Choose just one $a$ per $p$ and multiply the bounds to obtain the count, with no double counting by the disjoint prime windows. On every resulting input the three one-step probabilities are $O(X^{-1/12})$, whereas the three-iterate gcd has constant success. The fixed Jacobi sign of [[three-term-torus-graph-obstruction]] also has exponentially small gap on these inputs.

[Prime-pair, local-kernel and actual composite gcd controls](../checks/crossed_cubic_power.py). The device of using a known multiple of a cyclotomic order is classical; the crossed action and separation from all three one-step deck tests are what is proved here.