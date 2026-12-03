---
id: cogentic-index-saturation-floor
title: The index cutoff in Cogentic Lemma 11.1 is superpolynomial in the input length
kind: obstruction
status: proved
quantifier: "all N >= 9 and all B > 1 satisfying the displayed cutoff rule"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, deterministic, subgroup-index, parameter-barrier]
---

Let $L=\ln N$. Cogentic's deterministic factoring manuscript, [Lemma 11.1, p. 55](../papers/cogentic-deterministic.pdf#page=55), uses the sufficient cutoff

$$K\ \ge\ B\exp\!\left(\frac{L\ln(6L)}{\ln B}\right).$$

For **every** choice of $B>1$ satisfying this rule, $K\ge \exp(2\sqrt{L\ln(6L)})$. In particular the rule cannot certify $K=(\log N)^{O(1)}$.

**Proof.** Set $x=\ln B>0$. Taking logarithms gives $\ln K\ge x+L\ln(6L)/x\ge 2\sqrt{L\ln(6L)}$ by AM–GM. The bound on $\ln K$ grows faster than any fixed multiple of $\ln L$.

**Where the cost is paid.** In §11.2, Step 1, the subroutine explicitly tries the integers from 2 through $\min(K,N-1)$, stopping on a divisor. Take $N=pq$ with odd primes $p<q<2p$; arbitrarily large such pairs exist by Bertrand's postulate. Here $p>\sqrt{N/2}$, so for all sufficiently large such $N$, both $p$ and $K$ exceed or equal $\exp(2\sqrt{L\ln(6L)})$. The scan therefore takes at least $\min(p,K)-1$ iterations. Step 3 also constructs the explicit index multiplier $\operatorname{lcm}(1,\ldots,K)$ on the branch using the saturation certificate. Its logarithm is asymptotic to $K$ by the prime number theorem.

This is a lower bound for the **printed cutoff and scan**, not for the actual subgroup index, order splitting, or factoring. It does not depend on the correctness of the manuscript's analytic estimates. A smaller index proved by a different argument, an implicit index multiplier with a new way to use it, or a split that avoids saturation would be a different method. See the [paper note](../papers/cogentic-deterministic.md).
