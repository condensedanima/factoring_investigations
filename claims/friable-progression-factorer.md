---
id: friable-progression-factorer
title: A large-modulus smooth representative conjecture gives deterministic all-input factoring at exponent one half
kind: theorem
status: proved
quantifier: "every input N >= 2, asymptotic worst-case bit time; the arithmetic hypothesis is uniform in the modulus"
assumes: [uniform-friable-cover, quadratic-Dirichlet-GRH]
depends_on: [contracting-smooth-relations, majority-order-relations-grh]
superseded_by: null
tags: [deterministic-factoring, smooth-numbers, conditional]
---

Write $S_m=\sqrt{\log m\log\log m}$ with natural logarithms, and $L_m[1/2,C]=\exp((C+o(1))S_m)$. Set $Y=\lceil e^{2S_m/5}\rceil$, $H=\lceil e^{13S_m/10}\rceil$. **Uniform friable cover (conjecture).** For all sufficiently large $m$ with no prime factor $\le Y$, every unit class modulo $m$ has a positive $Y$-smooth representative at most $mH$. This is a statement about integer divisibility, including for prime moduli. It asks for neither an algorithm nor information about a hidden factor. [[friable-cover-exceptional-fraction]] proves an almost-all-classes comparison under Dirichlet GRH.

Under the displayed conjecture and quadratic Dirichlet GRH, the following deterministic algorithm completely factors every $N$ in $L_N[1/2,1.7]$ bit operations. Its factoring guarantee actually needs the cover only for the classes $b^Q$ tested below. The stronger arithmetic formulation makes the conjecture independently testable. No smoothness of a prime divisor's neighbors is assumed.

At modulus $m$, handle even inputs, primes and perfect powers; trial-divide through $Y$, splitting and recursing on any divisors. On a surviving composite list the $r$ primes $b_i\le Y$. Take $Q=\operatorname{bitlength}(mH)+1$. For each $b_j$ compute $a_j=b_j^Q\bmod m$ with $1\le a_j<m$. Sieve the $H$ integers $a_j+tm$, $0\le t<H$, and take any smooth hit $u_j$. This is the whole class up to $mH$. Since $\sum_i v_{b_i}(u_j)\le\log_2(mH)<Q$, [[contracting-smooth-relations]] supplies a nonzero common exponent $E$. In particular the equality could not merely be the integer factorization of $b_j^Q$: that integer exceeds the search ceiling. For a missing lift, revert to trial division. Under the conjecture only finitely many surviving moduli need this fallback. Rounding the elementary schedule to computable upper dyadic bounds within a factor two does not change the running time; alternatively use the larger dyadic bounds in both the search and the hypothesis.

For all sufficiently large $m$, the factor base contains the dyadic primes up to $\lceil\log_2 m\rceil^6$. As in [[majority-order-relations-grh]], their Miller chains with $E$ split a non-prime-power: the negative class of the active quadratic character has distinct local order 2-adic valuations. At a given prime, passing to its powers does not affect the criterion for *that prime* to divide a gcd. Every reported divisor is verified. Recurse; at most $O(\log N)$ nodes, with the same upper time bound per node. Under the all-class conjecture alone, generation of the whole unit group by the factor-base primes also supplies an active base for each individual modulus: a unit of negative character has a smooth representative, and one of its prime factors must be negative. The GRH route allows the weaker targeted hypothesis.

If no chain splits a composite that is not a perfect power, finish that node by ordinary trial division as well. This makes the procedure total without supplying a numerical threshold for the character estimate or the conjecture.

**Cost.** More generally put $Y=\exp((c+o(1))S_m)$, $H=\exp((h+o(1))S_m)$, with the corresponding cover hypothesis. For each progression and each $\ell\le Y$ prime, generate the offsets in the single class $-a_j m^{-1}\bmod\ell$. There are $O(H\log Y+Y)$ offset/prime records by the harmonic sum bound. Sort by offset, divide out at each hit to exhaustion, and include the exceptional value 1 as smooth. This costs $(H+Y)(\log m)^{O(1)}$ per progression. The determinant has $O(r\log(2Q))$ bits. Ordinary elimination modulo enough small distinct primes and CRT takes $r^4(\log m)^{O(1)}$ bit operations: use $O(r\,\mathrm{poly}(\log m))$ primes of bit length $O(\log r+\log\log m)$, skip no singular reductions (their determinant residue is zero), and reconstruct once the modulus exceeds twice the Hadamard bound. Searching all Miller chains costs at most $r^2(\log m)^{O(1)}$. The leading upper constant is $\max\{c+\max(c,h),4c\}=1.7$ at $c=2/5,h=13/10$.

This is smaller in *deterministic time exponent* than the [Cogentic](../papers/cogentic-deterministic.md) and [Brox](../papers/brox-after-google.md) statements, but uses a distribution conjecture those statements do not need. It does not improve their randomized counterparts or prove polynomial-time factoring. [Small-modulus construction, including failure and repeated primes](../checks/contracting_smooth_returns.py).

For the gap to a pointwise theorem in the literature see [Balog–Pomerance (1.9)](../papers/balog-pomerance-smooth-progressions.md). The [fixed-schedule census](../checks/friable_cover_census.py) compares actual covered classes with targeted hits at small prime and composite moduli. [[ten-mask-smooth-factorer]] gives the same rate in expectation under GRH by using random translates rather than the conjecture.
