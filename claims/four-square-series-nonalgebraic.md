---
id: four-square-series-nonalgebraic
title: The full four-square theta series is transcendental modulo every odd prime
kind: obstruction
status: proved
quantifier: "every odd prime ell; full generating series over F_ell(x)"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, theta-series, finite-fields, coefficient-extraction]
---

Put $\theta(x)=1+2\sum_{m\ge1}x^{m^2}$. For each odd prime $\ell$, neither $\theta$ nor $\theta^4$ is algebraic over $\mathbb F_\ell(x)$ after reduction modulo $\ell$.

**Proof.** Let $a_n=[x^n]\theta\bmod\ell$. If a series over a finite prime field is algebraic, its coefficient sequence is $\ell$-automatic ([Christol–Kamae–Mendès France–Rauzy, Theorem 1](../papers/christol-kamae-mendes-france-rauzy.pdf)). In particular its $\ell$-kernel, the set of subsequences $(a_{\ell^e t+r})_{t\ge0}$ with $0\le r<\ell^e$, is finite. To see the last implication, one can read the digits of $t$ first and append an $e$-digit suffix for $r$: in a finite automaton there are only finitely many maps from states to outputs. Leading zeros can be ignored.

For each $e\ge1$, consider the suffix $r=1$. The first positive $t$ with $a_{\ell^e t+1}\ne0$ is $t=\ell^e-2$. Indeed, $m^2\equiv1\pmod{\ell^e}$ implies $m\equiv\pm1\pmod{\ell^e}$: the odd prime $\ell$ cannot divide both $m-1$ and $m+1$. After $m=1$ the next positive solution is $m=\ell^e-1$, and the coefficient there is $2\ne0$. These first positive positions distinguish infinitely many subsequences. This contradicts finiteness of the kernel. If $\theta^4$ were algebraic then $\theta$, a root of $Y^4-\theta^4$, would be algebraic by transitivity. At $\ell=2$ we instead have $\theta=1$.

**Scope.** Jacobi's identity gives $[x^N]\theta^4=8\sigma(N)$ for odd $N$. At an odd product of two distinct primes $N=pq$, this coefficient determines $p+q$. The proof rules out applying an algebraic-series coefficient algorithm to the *entire* reduced series. It gives no lower bound for one queried index, for a promise restricted to semiprimes, or for general binary algorithms. No novelty claim. See [the coefficient papers](../papers/bostan-christol-dumas.md).
