---
id: one-prime-order-splitting
title: Supplied-order splitting needs coverage at only one hidden prime
kind: theorem
status: proved
quantifier: "every odd N with at least two distinct prime divisors; supplied positive integers M,K with the one-prime defect bound"
assumes: []
depends_on: [one-local-residual-order]
superseded_by: null
tags: [factoring, deterministic, order-finding, partial-relations]
---

# Supplied-order splitting needs coverage at only one hidden prime

Let $L=\ln N$. Suppose that for **at least one** unknown prime $p\mid N$,
$$\frac{p-1}{\gcd(p-1,M)}\le K.$$
Given $N,M,K$, deterministic splitting is possible in
$$\exp(O(\sqrt{L\ln(L+2)}))\, (\operatorname{bitlength}(M)+\lceil\sqrt K\rceil)\operatorname{poly}(L,\log(2K))$$
bit operations, using the arithmetic and candidate-enumeration estimates of [Brox's supplied-exponent manuscript, §§2–6](../papers/brox-order-splitting.pdf). No factorization of $M$ is supplied. $N$ may have repeated prime factors. For $K=1$ this weakens the promise of its Theorem 1.1 from *every* $p-1$ dividing $M$ to *one* $p-1$ dividing $M$, with the same asymptotic bound. This is a promise on a supplied integer, not a construction of $M$ from $N$.

**What the tests need.** In a Miller chain with even exponent $E=2^tu$, $u$ odd, test $\gcd(z^{u2^j}-1,N)$ for $j=0,\ldots,t$, stopping on a proper divisor or on the first global identity. Treat nonunits first by gcd and ignore $z=0\bmod N$. For $K=1$ take $E=2M$: the last gcd contains at least $p$ for every unit $z$. If no proper divisor appears, the chain therefore reaches a global identity, regardless of the orders at the other primes. More generally a *per-base* verified $z^E=1\bmod N$ suffices for the same conclusion. If the first identity is at stage $j>0$, the preceding gcd is 1. Since the two factors of $x^2-1$ are coprime at every odd prime, its preceding value is $-1$ modulo every full prime power dividing $N$. Thus $z^u$ has the same order $2^j$ at every prime and prime power. Its two-part is the two-part of the order of $z$, since $u$ is odd. This also holds for stage zero.

**One character witnesses failure for all bases.** Put $e_q=v_2(q-1)$ for each prime $q\mid N$. If the $e_q$ differ, use the Legendre character at a prime maximizing $e_q$; a nonsquare there has order with full two-part, greater than the two-part possible at a prime with smaller $e_q$. If all $e_q$ agree, take the product of the Legendre characters at any two distinct prime divisors; value $-1$ means one square and one nonsquare, whose order two-parts differ. In both cases a unit with character $-1$ cannot pass the preceding test without a divisor. The character depends on $N$ only, not on the tested base, the witness prime $p$, or the particular $E$. The initial gcd already treats nonunits at which this character is $-1$.

**A common exponent where commonality matters.** For general $K$, at the promised prime every $z^M$ has order dividing $(p-1)/\gcd(p-1,M)$ in the cyclic group $\mathbb F_p^\times$. Uses [[one-local-residual-order]]: for any requested unit $z$ obtain a proper divisor or a short $t_z\le\lceil\sqrt K\rceil^2$ with $z^{Mt_z}=1\bmod N$. In each scale of Brox Algorithm 6.1, first process its known root basis $q_0=-1,q_1,\ldots,q_j$. If there is no factor, take $E=2M\prod_{i=0}^j t_{q_i}$ for the **whole basis** and run the chains again with this $E$. Now all basis elements share the same odd exponent $u$. The pivot, digit tests and formulas (2)–(4) of §3 use only synchronized orders and this common $u$; they produce the required compatible roots or a factor. Using different odd exponents inside formula (2) would be unjustified. No global exponent is needed for anything else: use $E_z=2Mt_z$ individually for each subsequent tested scalar or field image. For $K=1$, the same $E=2M$ may be used everywhere from the start, by the one-prime last-gcd argument.

**Termination and cost.** Brox Algorithm 6.1 uses its supplied exponent only in these basis and scalar tests. The trial-divisor guards and field enumeration do not depend on it. If the scale for the fixed active character did not split, all its tested values would avoid $-1$, and its roots would be compatible. This is exactly the contradiction in §§5–6; it neither assumes a common exponent for the scalar tests nor needs to know $p$. Finite exceptions take the original fallback. Put $S=\exp(O(\sqrt{L\ln(L+2)}))$. The total number of bases, scalar tests, and other enumeration work is at most $S\operatorname{poly}(L)$. The basis product adds at most $O(j\log(2K))$ bits to $2M$; even forming it and rerunning the whole basis costs at most a fixed power of $S$ times $(\operatorname{bitlength}(M)+1)\operatorname{poly}(L,\log(2K))$. Each black-box request costs the bound in the cited local lemma. Fixed powers of $S$ keep the stated form. In removing soft logarithms in the local lemma, binary powering takes time linear in the number of exponent bits, times $\operatorname{poly}(L)$; the product-tree part has only logarithms in $K,N$.

For the application **after** the certified prime bases have been constructed, [[one-local-residual-order]] bounds the defect at the smallest prime. The resulting splitter avoids explicitly building the index lcm. Neither the cost of obtaining those certificates nor Cogentic's initial trial scan has been removed from its published end-to-end algorithm.
