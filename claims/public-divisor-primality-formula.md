---
id: public-divisor-primality-formula
title: Polynomial preprocessing of a public integer gives a shallow primality test for its divisors
kind: lemma
status: proved
quantifier: "every public binary N >= 2, every hidden candidate 0 <= x <= N"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, AKS, threshold-circuits, verification]
---

From $N$ alone, without its factors, one can construct in deterministic polynomial time a polynomial-size bounded-fan-in Boolean formula of logarithmic depth for “$x$ is a prime divisor of $N$.” The input wires are the bits of $x$. This is a **preprocessing** result; it does not place general primality in uniform NC¹.

Write $n=\lceil\log_2(2N)\rceil$. Check $x\ge2$ and $x\mid N$ by integer division. Use exact unary-exponent roots ([Hunter et al., Lemma 3](../papers/hunter-et-al-rational-radicals.pdf#page=4)) for $2\le j\le n$ to reject proper powers. Precompute the primes through $R=\max(3,(n+2)^5)$; handle $x\le R$ by this table and reject a larger $x$ divisible by one of those primes. For $x>R$ find an $r\le R$ with $\gcd(x,r)=1$ and $x^i\not\equiv1\pmod r$ for $1\le i\le \lceil\log_2 x\rceil^2$; alternatively use $1\le i\le n^2$. The latter bound has a uniform public cutoff after increasing $R$ to a fixed polynomial as follows. For every prime factor of any $r$ dividing $x$ discard its contribution by bounding the lcm of all prime powers $\le R$ supported on $x$ by $R^n$. Every remaining $r$ of small order divides $\prod_{i\le n^2}(x^i-1)$ of bit length $O(n^5)$. If all coprime $r\le R$ have small order, $\mathrm{lcm}(1,\ldots,R)$ divides the product of those two bounds (use the actual prime-power product for the first). Its logarithm grows at least linearly in $R$. Thus $R=100(n+2)^5$ works, adjusting the public table to this final $R$. Small-order tests use only polynomially many factors $x$ in each multiplication; a table of units modulo small $r$ handles the gcd. Use the first qualifying $r$ or try all qualifying $r$ in parallel.

For each public $r\le R$, $1\le a\le n\lceil\sqrt r\rceil$ and $0\le j<n$, precompute
\[
 P_{raj}=(X+a)^{2^j}\pmod{N,X^r-1}.
\]
Repeated squaring is done in the preprocessing. In the formula choose $P_{raj}$ or 1 according to the $j$th bit of $x$. Multiply the chosen polynomials as **integer** polynomials using one iterated integer product: pack coefficients as digits of base $2^L$ with $L>n\log_2(rN+1)+1$. Every coefficient of the entire product is at most $(rN)^n$, and its degree is less than $nr$. Extract the digits, sum exponents in each residue class modulo $r$, and reduce coefficients modulo $x$. Since $x\mid N$, this gives exactly $(X+a)^x\bmod (x,X^r-1)$. Compare with $X^{x\bmod r}+a$. For a prime all identities hold; passing all tests includes the number of identities required in the proof of [Agrawal–Kayal–Saxena, §4, Theorem 4.1, Lemmas 4.3–4.7](../papers/aks-primes-in-p.pdf#page=4). Its proof requires the displayed order and small-gcd conditions, not minimality of $r$; using more bases is harmless. With the proper-power check, a passing $x$ is prime. Division, iterated integer multiplication and sums here are uniform TC⁰ ([Hesse–Allender–Barrington, Cor. 6.3](../papers/hesse-allender-barrington-division.md)); constant many such stages are in NC¹, and unfolding a fan-in-two depth-$O(\log n)$ circuit gives a polynomial-size formula. All integers, coefficients and tables in the public preprocessing have polynomial bit length.

[Public-modulus polynomial-power checks](../checks/public_divisor_aks.py); [source and transfer limits](../papers/aks-divisor-verification.md).
