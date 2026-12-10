---
id: closed-carry-gcd-mass
title: Closed Gaussian carry branches bound the probability of a proper gcd
kind: obstruction
status: proved
quantifier: "odd distinct-prime semiprimes; Gaussian branch expansions of the specified carry and diffusion gates"
assumes: []
depends_on: ["cyclic-carry-simulate-or-factor"]
superseded_by: null
tags: ["factoring","Gaussian-circuits"]
---

Put $b=1/p+1/q-2/N$. For normalized branch states $v_h$ with coefficients $c_h$, let $C$ consist of branches whose odd output coordinate is uniform or a deterministic value not exposing a factor. The unnormalized event mass of a proper gcd in their sum is at most $b(\sum_C|c_h|)^2$, by the triangle inequality after projection onto the event. For $m$ coordinates the union bound replaces $b$ by $\min(1,mb)$. On each Gaussian branch the affine symplectic image of the coordinate character has translation $ha$ and affine phase $e_N(hd)$; its computational-start expectation vanishes unless $ha=0$. Thus the coordinate is uniform on $d+g\mathbb Z/N$, where $g=\gcd(N,a_1,\ldots)$. The only unclassified cases give an immediate factor via $g$ or $\gcd(d,N)$. Their total absolute weight $W$ adds at most $W$ to the projected norm bound.

On a block of size $D\ge2$ the diagonal reflection $2\mathbf1_0-1$ has absolute harmonic mass $3-4/D$. Fourier conjugation gives diffusion about the uniform state, so $s$ such diffusions multiply the harmonic bound by at most $3^s$.

For one parity carry on $xy$ between arbitrary diagonal quadratic chirps and before the full two-coordinate Fourier transform, retain odd labels $h$ with $h$ and the odd Hessian determinant units. If $p,q>9$, at least one odd label $h\le9$ survives because the determinant is quadratic with leading coefficient $-1$. Restricting the pre-Fourier norm sum to unit $x$ makes the $xy$ harmonics orthogonal in $y$. The selected state's squared norm is thus at least $(\varphi(2N)/(2N))(2/(9\pi))^2$. Its normalized event mass is $O(b\log^2 N)$; bounded small primes make the bound vacuous. Without a norm lower bound the unnormalized statement does not imply a bound after postselection.

[Exact cross-label Gram formulas](../log/2026-12-09-coherent-multicarry-boundary.md#closed-gaussian-branches); [finite checks](../checks/coherent_multicarry_boundary.py).

Uses the Gaussian branch expansion of [[cyclic-carry-simulate-or-factor]].
