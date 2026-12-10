---
id: level-one-eta-horocycle-trace-factoring
title: An unnormalized level-one eta horocycle trace recovers sigma_1(N) at constant absolute precision
kind: theorem
status: proved
quantifier: "all positive integers N >= 1 for the exact identity; all odd semiprimes after O(log N) trial division for recovery of sigma_1(N)"
assumes: []
depends_on: []
superseded_by: null
tags: ["Arakelov-geometry","Dedekind-eta","Green-function","divisor-sum","factoring"]
---

Let $Q_0(z)=\prod_{m\ge 1}(1-e^{2\pi i m z})=e^{-\pi i z/12}\eta(z)$ and $C=\log Q_0(i)\approx -0.00187259<0$. Define the unnormalized $N$-point horocycle trace
$$A(N)=\sum_{a=0}^{N-1}\log\left|Q_0\!\left(\frac{a+i}{N}\right)\right|.$$
For **every** positive integer $N\ge 1$ (including non-squarefree $N$),
$$A(N)=\sum_{d\mid N}\mu(d)\,\sigma_1(N/d)\,\log Q_0(di).$$
Indeed, for each Fourier-product index $m\ge 1$ with $g=\gcd(m,N)$, multiplying $1-e^{2\pi i m(a+i)/N}$ over $a\bmod N$ gives $(1-e^{-2\pi m/g})^g$. Writing $m=gk$ with $\gcd(k,N/g)=1$, applying Möbius inversion $1_{\gcd(k,N/g)=1}=\sum_{d\mid\gcd(k,N/g)}\mu(d)$, and summing $\sum_{g\mid N/d}g=\sigma_1(N/d)$ yields the identity identically.

Strip small primes $\le\lceil\log(2N)\rceil+3$ by trial division. On every remaining odd semiprime $N=pq$, the $d>1$ terms decay as $O((p+q)e^{-2\pi\min(p,q)})<|C|/4$, so knowing $A(N)$ to **constant absolute error** $<|C|/8$ determines $\sigma_1(N)=N+p+q+1$ by rounding $A(N)/C$ to the nearest integer, recovering $p,q$. Because $|A(N)|\sim |C|N$ (and the single $a=0$ summand is $-\pi N/12+\frac12\log N+O(1/N)$), constant absolute error on $A(N)$ corresponds to $O(1/N)$ relative error on the mean $A(N)/N$; fast evaluation of $A(N)$ remains open.

[Proof and variance analysis](../log/2026-12-09-arakelov-heights-attack.md#3-a-level-one-green-trace-with-no-class-enumeration-in-its-definition); [finite controls including N=1147](../checks/arakelov_heights_attack.py).
