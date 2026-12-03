---
id: majority-order-relations-grh
title: Order multiples for a majority of small prime bases suffice under quadratic GRH
kind: lemma
status: proved
quantifier: "each fixed epsilon > 0, all sufficiently large odd N with at least two distinct prime divisors and least prime divisor greater than B = ceil(log2 N)^6"
assumes: [quadratic-Dirichlet-GRH]
depends_on: []
superseded_by: null
tags: [factoring, dirichlet-characters, partial-relations, conditional]
---

Let $n=\lceil\log_2 N\rceil$, $B=n^6$, and let $I$ consist of the primes in $(B/2,B]$. Suppose we are given a set $S\subseteq I$ with $|S|\ge(1/2+\epsilon)|I|$ and verified positive integers $E_a$ such that $a^{E_a}=1\pmod N$ for $a\in S$. Under GRH for primitive quadratic Dirichlet characters, a deterministic procedure using time polynomial in $n$ and the total bit length of the certificates finds a proper factor. No common multiple of the full residue-field orders is required. Trial division through $B$ handles the excluded small prime factors in polynomial time for this choice of $B$.

**The splitting class.** For each $p\mid N$ let $e_p=v_2(p-1)$. If the $e_p$ differ, choose $p_*$ with maximal $e_p$ and take $\chi(a)=(a/p_*)$. A negative value forces $v_2(\operatorname{ord}_{p_*}(a))=e_{p_*}$; at a prime with smaller $e_p$ the local valuation is smaller. If all $e_p=e$, choose two distinct divisors $p,q$ and take $\chi(a)=(a/p)(a/q)$. A negative value means one square and one nonsquare; the respective local order valuations are $<e$ and $e$. Both characters are primitive quadratic, conductor at most $N$. This is the active character in [Cogentic, Lemma 3.1(2)](../papers/cogentic-deterministic.pdf#page=13). Knowing which character occurs is unnecessary.

**Intersection.** The standard explicit formula under Dirichlet GRH gives $\sum_{m\le x}\Lambda(m)\chi(m)=O(\sqrt x\log^2(Nx))$ for these nonprincipal primitive characters. At $x=B,B/2$ the error is $O(n^5)=o(B)$. Removing prime powers contributes $o(B)$. The prime number theorem then gives $(1/2+o(1))|I|$ primes of each sign, uniformly in the conductor up to $N$; all primes in the interval have $\log a=(1+o(1))\log B$. A set of density at least $1/2+\epsilon$ hits the negative class.

**Use the certificates.** For each $a\in S$, write $E_a=2^t u$ with $u$ odd and test $\gcd(a^{u2^j}-1,N)$ for $0\le j\le t$. At a prime where the local order has 2-adic valuation $j_0$, the prime divides the gcd exactly for $j\ge j_0$. Unequal valuations force a proper gcd, also for nonsquarefree $N$. Modular exponentiation and the ensuing squarings take polynomial bit time. The proof does not bound the time to produce $S$ or any $E_a$.

**What transfers from Google.** The same intersection argument works at its larger $B$ since $\sqrt B\log^2(NB)=o(B)$. Proposition 9.3(1) and the runtime proof in [§11.2, p. 56](../papers/cogentic-deterministic.pdf#page=56) put $(1-o(1))|I|$ primes among the successful bases **on sufficiently large inputs surviving Step 1**. On those inputs GRH would allow stopping at one of their verified $E_a$, before Step 3 forms the index lcm. It does not remove the stated Step 1 scan. The paper's $B$, the certificate size bound, and the Step 2 enumeration are all on superpolynomial scales. It does not prove the polynomial-scale certificate premise above. Compare [[cogentic-index-saturation-floor]] ([cutoff proof](cogentic-index-saturation-floor.md)).

For the uniform explicit formula used in the intersection step, see [Kedlaya, §11.1, especially Lemma 11.1 and the formula at the end of the section](https://kskedlaya.org/ant/chapter-11.html). Set $T=x$; on GRH the low zeros have $|\rho|\ge1/2$, and summing the unit-height zero counts with weights $1/(1+|\operatorname{Im}\rho|)$ gives the displayed bound for the individual character. No estimate for primes in a single residue class with $x$ larger than the conductor is being imported.