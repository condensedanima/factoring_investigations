---
id: jacobi-calibrated-square-fiber-interference
title: A conic calibrates the mixed Fourier interference by the same local quadratic character at every center
kind: lemma
status: proved
quantifier: "distinct odd-prime semiprimes, every prescribed unit square a, every unit b of Jacobi symbol +1"
assumes: []
depends_on: []
superseded_by: null
tags: [fourier-sampling, Jacobi-symbol, calibration, norm-equations]
---

Let $N=pq$, $J=(\cdot/N)$, and $J(b)=+1$. Write $\lambda(b)=(b/p)=(b/q)$, unknown to the algorithm. At **any** assigned unit square $a$, compute $U,V$ satisfying $U^2-aV^2=b\bmod N$ by the [Adleman–Estes–McCurley binary norm algorithm](https://doi.org/10.1090/S0025-5718-1987-0866095-8). This uses no root of $a$. The public gate assigns $s_b(x)=J(U+Vx)$ to each root $x$ of $a$; this is always a sign since $(U+Vx)(U-Vx)=b$. Then

$$s_b(-x)=s_b(x),\qquad s_b(ux)=\lambda(b)s_b(x)$$

for either mixed root of unity $u$. In the first identity multiply the two Jacobi signs to obtain $J(b)$. For the second, at the prime where $u=1$ the two local signs square to one; at the other prime their product is the quadratic character of $b$. Exchanging the primes leaves it unchanged. These identities do not depend on how the conic solver chose its point, and the second sign is the same at *all* centers. A product of the public gates for $b_1,\ldots,b_m$ raised to binary exponents $e_j$ carries the common relative sign $\prod_j\lambda(b_j)^{e_j}$, without any common root across measurements.

For a fixed center let $D(k)$ denote the phase-free Born density and $G(k)$ its incoherent mixture of the two coherent global-sign pairs. With $z(x)=s_b(x)$, the exact Fourier density is $G+\lambda(b)(D-G)$. With the quarter-turn gate $z(x)=1$ for $s_b(x)=1$ and $z(x)=i$ otherwise, it is instead

$$D_b^{(i)}(k)=G(k)+\tfrac12(1+\lambda(b))\,[D(k)-G(k)].$$

Indeed each pair gives a real cosine amplitude before the gate. A relative quarter turn cancels its real cross term with the other pair at every $k$. In particular for a Blum semiprime take $b=-1$. Now $\lambda(b)=-1$ is known without the factors and the *pure, unmeasured, phased* four-root state has exactly the same complete Fourier law as the global-sign-pair sampler. One can even use $s(x)=J(x)$ in that case: $J(-1)=1$ and $J(u)=-1$. For random short centers the only error is that of the given rooted center sampler; no Fourier bits are discarded. This exact equality concerns the phased experiment, not the phase-free target. At an externally prescribed $a$ an efficient sampler for $G$ is not supplied by the identity.

The calibration makes a quadratic-residuosity bit multiply a specific interference term; it does not read that term. It also does not turn a QR oracle into a classical factoring algorithm. Compare the distinct [quartic-state sign predictor](quartic-conic-sign-prediction.md) and [[full-center-rooted-rejection-threshold]]. [Exact sign and phased DFT fixtures](../checks/jacobi_center_calibration.py).
