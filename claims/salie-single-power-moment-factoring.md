---
id: salie-single-power-moment-factoring
title: One exact power moment of the Salié intensity determines every prime of a squarefree input
kind: theorem
status: proved
quantifier: "every odd squarefree N>1 with one exact integer at N; unrestricted integer factorization by deterministic polynomial-time Turing reduction"
assumes: []
depends_on: [salie-soft-log-primary-frequencies]
superseded_by: null
tags: [Salie-sums, exact-moments, 2-adic, deterministic-reduction, prime-powers]
---

For odd $N>1$, let $n$ be its bit length, $d$ the least power of two strictly greater than $n$, and $I_N(t)=N^{-1}|\sum_x^*(x/N)e_N(t(x+x^{-1}))|^2$, where $(x/N)$ is the Jacobi symbol. Define the unnormalized, unit-restricted moment
$$U(N)=\sum_{t\in(\mathbb Z/N)^\times} I_N(t)^d.$$
It is a positive integer of $O(n^2)$ bits. Given the factorization one can compute it deterministically in polynomial time. Conversely, on squarefree inputs **one exact value of $U(N)$ at the original modulus** suffices to recover all primes deterministically in polynomial time. With repeated factors a deterministic algorithm can use the same moment oracle at smaller divisors as well. Powers of two are removed directly. No evaluator from $N$ alone is known here. An inverse-polynomial estimate of the normalized mean is not the oracle in this statement.

**The local integer.** Write $P=p^e\parallel N$. On units the CRT intensity is the product of $2+e_P(4t_P)+e_P(-4t_P)$ using independently rescaled unit coordinates $t_P$; this is the Salié identity in [[salie-soft-log-primary-frequencies]]. Consequently for any positive integer $d$ the moment is the product of
$$A_{P,d}=\sum_{j=-d}^d {2d\choose d+j} c_P(4j),\qquad c_P(k)=P[P\mid k]-(P/p)[P/p\mid k].$$
Indeed $(2+z+z^{-1})^d=z^{-d}(1+z)^{2d}$. The termwise bound $I_N(t)\le 4^{\omega(N)}$ gives the bit bound. The local unit cosines never give a zero factor at odd modulus. The formula also proves the forward complexity bound.

Remove by trial division all $p\le d$, dividing their known local integers out of the original moment. Call the remaining modulus $M$; the exponent $d$ stays fixed in this calculation. If $M=1$ there is nothing left. For $p\mid M$ set $C={2d\choose d}$. Every nonzero $j$ in the sum has $p\nmid 4j$, hence
$$A_{p,d}=pC-4^d,\qquad A_{p^e,d}=\varphi(p^e)C\quad(e\ge2).$$
Because $d$ is a power of two, $v_2(C)=1$ (use $v_2(k!)=k-s_2(k)$). Write $B=C/2$ and $L=4^d/2$. Then $B$ is odd and $L>M^2$ is a power of two.

**Squarefree inversion.** Let $r=\omega(M)$ and $V$ be the moment after removing the known local factors. Here
$$V=2^r\prod_{p\mid M}(Bp-L),\qquad r=v_2(V).$$
Let $e_k$ be the elementary symmetric functions of the primes of $M$, including $e_0=1$. Start with $W_0=V/2^r$. Its expansion and the digit rule are
$$W_0=\sum_{j=0}^r(-1)^j B^{r-j}e_{r-j} L^j,\qquad e_{r-j}=\big[(-1)^j B^{-(r-j)}W_j\big]_L,$$
$$W_{j+1}=(W_j-(-1)^jB^{r-j}e_{r-j})/L,$$
where $[\ ]_L$ means the least nonnegative residue. Each digit is exact: $B$ is invertible modulo $L$ and $e_k\le\prod_{p\mid M}(1+p)<M^2<L$. The coefficients give the monic integer polynomial $\prod_{p\mid M}(X-p)$. Isolate its integer roots in polynomial bit complexity, for example by Sturm counts and bisection at half-integers on $[1,M]$. There are at most $O(r\log M)$ occupied intervals, and the polynomial has $O(n)$-bit coefficients. This recovers the primes without any further measurement.

**Repeated factors.** Write $S=\{p:p\parallel M\}$, $r=\omega(M)$, and $T=\prod_{p^e\parallel M,\ e\ge2}\varphi(p^e)$. The same local calculation gives
$$V=2^r B^{r-|S|}T\prod_{p\in S}(Bp-L).$$
For $1\le h\le\min(n,v_2(V))$ compute $D_h=[(V/2^h)B^{-h}]_L$. The true $h=r$ is in the list and gives
$$D_r=T\prod_{p\in S}p=M\prod_{p^e\parallel M,\ e\ge2}(1-1/p).$$
If a repeated prime exists, $0<D_r<M$ and $p^{e-1}\mid D_r$ at each repeated $p^e$. Therefore $1<\gcd(D_r,M)<M$. On unrestricted inputs take any verified proper gcd in the list and recurse on both parts. If none exists then $M$ is squarefree and the one-moment inversion applies. A squarefree input under the single-query promise can go straight to that inversion. Alternatively, to retain the one-query guarantee in a uniform algorithm, try the squarefree inversion first when $v_2(V)\le n$; accept only a list of primes with product $M$, using deterministic polynomial-time primality tests, otherwise use the gcd list. Proper splits form a tree with $O(\log N)$ nodes.

For $N=pq$, [[salie-squarefree-all-scale-spectrum]] already gives $p+q$ at degree one. The purpose of the higher power here is to encode **all** symmetric functions at an arbitrary number of primes in one integer. The elementwise finite-place absolute value of the normalized Salié sum being one does not constrain the 2-adic digits of an orbit sum.

Verified by [exact group-algebra moments and inversion checks](../checks/salie_power_moment.py), with [a direct comparison to the defining exponential sums](../checks/salie_construction_probe.py). These checks use exhaustive or factored test data to produce the oracle value; neither method implements a polynomial-time evaluator on unfactored inputs.
