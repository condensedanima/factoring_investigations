---
id: one-prime-defect-polytime-grh
title: Under quadratic GRH a polynomial residual defect at one prime suffices to split in polynomial time
kind: lemma
status: proved
quantifier: "every odd composite N with at least two distinct prime factors and supplied M,K satisfying the one-prime defect promise"
assumes: [quadratic-Dirichlet-GRH]
depends_on: [one-local-residual-order, majority-order-relations-grh]
superseded_by: null
tags: [factoring, partial-relations, order-finding, conditional]
---

# A polynomial-scale target for local order certificates

Put $n=\lceil\log_2N\rceil$. Suppose that $M\ge1$ and $K\ge1$ are given and that $(p-1)/\gcd(p-1,M)\le K$ at at least one prime $p\mid N$, without specifying $p$. Under quadratic Dirichlet GRH one can split $N$ **deterministically** in time polynomial in $n$, $\operatorname{bitlength}(M)$ and the **value** of $K$. No $p-1$ at the other primes is constrained. In particular it would suffice for conditional classical polynomial-time factoring to construct such $M,K$ uniformly in polynomial time, with both the bit length of $M$ and the value of $K$ polynomial in $n$. This construction is the missing hypothesis, not a consequence of GRH.

**Proof.** Trial-divide through $B=n^6$ (or through $N-1$, if smaller). For each prime $a\in(B/2,B]$, the order at $p$ of $a^M$ divides the hypothesized local defect. By [[one-local-residual-order]] this gives a divisor or a verified exponent $E_a=Mt_a$ for $a\bmod N$, of bit length $O(\operatorname{bitlength}(M)+\log(2K))$. If none split already, these certificates cover **all** the dyadic primes. Apply [[majority-order-relations-grh]]: the active quadratic character is negative on some certified base and its Miller chain splits. The finitely many small inputs in the explicit-formula argument can be covered by trial division as a finite fallback, or by interleaving trial division with the search. Perfect powers and even inputs have elementary deterministic preprocessing if full factoring is requested.

For a *deterministic, unconditional* but superpolynomial overhead with the same supplied input see [[one-prime-order-splitting]]. The optional elementary randomized comparison needs no GRH: sample uniformly in $\{1,\ldots,N-1\}$, split on nonunits, otherwise apply the local lemma and test the verified exponent. The active nonprincipal quadratic character takes value $-1$ on exactly half the units (CRT and equal-size cosets); every such base yields a divisor. Thus the expected trial count is at most two, with verification and no wrong outputs. Random sampling is not the proof of the deterministic conditional statement.

**What is weaker at polynomial scale?** A polynomial *value* of $K$ can be absorbed for free at this scale: $p-1\mid M K!$, and $K!$ has $O(K\log(2K))$ bits and is constructible in polynomial time in $K$. Likewise a polynomial list of polynomial-bit candidates $M_i$, only one of which works at one prime, can be replaced by their product. Thus the real relaxation is **one hidden prime instead of every prime**. Bounding $K$ rather than requiring divisibility at that prime changes the cost at superpolynomial scales, but is equivalent at polynomial scale.

**An unconditional deterministic test class.** Suppose $N=pq$ for distinct primes $p,q\equiv3\pmod4$ and $N\equiv5\pmod8$. Then one prime is $3$ and the other $7\bmod8$. By the supplementary law, $2$ is a nonsquare at the first and a square at the second; its local orders have 2-adic valuations $1$ and $0$. Run [[one-local-residual-order]] just on the unit $2$. It splits or returns a verified global multiple of its order, whose Miller chain splits. No GRH, random sampling or nonresidue search is necessary for this class. A polynomial-time method to produce $M,K$ is still missing even here.
