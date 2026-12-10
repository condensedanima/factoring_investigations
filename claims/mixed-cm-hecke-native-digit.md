---
id: mixed-cm-hecke-native-digit
title: One bit of a quartic-twist Hecke coefficient is the mixed-torus native selector
kind: lemma
status: proved
quantifier: "all N=pq with distinct odd primes p=1 mod 4 and q=3 mod 4; every unit twist b, including the fixed twist 2"
assumes: []
depends_on: [quartic-trace-ratio, native-bit-genus-calibration]
superseded_by: null
tags: [CM, Hecke, quartic-twists, quadratic-residuosity, native-bit]
---

Let $a_b(n)$ denote the elliptic $L$-series coefficient for $E_b:y^2=x^3-bx$. For any positive $b$ coprime to $N$, set $C_b=a_b(N^2)$. Then

$$C_b\equiv N-4\,[ (b/p)=+1]\pmod8.$$

When $(b/N)=+1$, this congruence is a two-way equivalence between the one unknown bit of $C_b\bmod8$ and quadratic residuosity of $b$ modulo $N$. In particular $b=-D_1\bmod N$ selects the correct first native-bit law on the promised opposite mixed pair of [[native-bit-genus-calibration]]. Taking the **fixed curve** $E_2$ on $N\equiv7\pmod8$ gives the genus of the prime above two, which chooses the third Gaussian-chart call and fixes the fourth. It is not necessary to evaluate the full coefficient or obtain a factor to use this implication. No public polynomial-bit-time algorithm for the residue is known here.

**Derivation.** At either odd $r\mid N$ the curve has good reduction. The [weight-two Hecke recurrence and coprime multiplicativity, Bach–Charles §2](../papers/bach-charles.pdf#page=2), give $C_b=(a_b(p)^2-p)(a_b(q)^2-q)$. At $q$ the terms at $x$ and $-x$ in $-a_b(q)=\sum_x(x^3-bx\mid q)$ cancel, so $C_b=N-q a_b(p)^2$. At $p$ they agree. Among the $(p-1)/2$ pairs with $x\ne0$ (an even count), exactly one has zero contribution if $b$ is a square and none if it is a nonsquare. Every remaining pair contributes $\pm2$. Hence $a_b(p)/2$ is odd precisely for a square $b$; this is the local parity calculation of [[quartic-trace-ratio]], used here at just one prime. Squaring gives $a_b(p)^2=4\bmod8$ or $0\bmod8$, respectively. The odd multiplier $q$ does not affect that bit.

**With no twist at all.** For $b=1$, $a_1(p)/2$ is odd, so its square equals 1 modulo 8. Thus $C_1=N-4q\bmod32$. The residue modulo 16 is already public from $q\equiv3\bmod4$; the next bit distinguishes $q\equiv3$ from $q\equiv7\bmod8$. On $N\equiv7\pmod8$ that bit also decides whether 2 is a square at both factors. This is a fixed level-32 modular form throughout. As integers one has $\gcd(C_1,N)=q$ because $a_1(p)$ is nonzero of absolute value at most $2\sqrt p<p$ for $p\ge5$. Computing $a_b(N)$ instead gives zero on every mixed input. An ordinary Jacobi sum at modulus $N^2$, or Schoof at a known prime, is not a coefficient oracle at this composite index.

[Standalone finite check](../checks/mixed_hecke_native_digit.py) uses independent PARI elliptic coefficients as a finite reference, not a polylog evaluator. The [first-layer QR equivalence](first-native-layer-quadratic-residuosity.md) describes exactly how much sampling a correct selector buys.