---
id: fixed-conic-image-inversion-factors
title: Inverting a fixed conic coordinate on totally split samples factors every semiprime
kind: theorem
status: proved
quantifier: "every N=pq for distinct primes greater than 29; every randomized inverter on the specified samplable distribution"
assumes: []
depends_on: [cubic-square-class-quartic-compression]
superseded_by: null
tags: [factoring, randomized-reduction, quartics, modular-conics]
---

Use the scalar family $Q_t(Y)=(Y^2-t)^2-8Y+4t+12$ and the fixed conic image $t=y^2-2+2z$, $(y-1)^2+z^2=-1$ from [[cubic-square-class-quartic-compression]]. There is a factor-free expected-polynomial-time sampler of a single $t$ **uniform on the regular parameters for which the quartic splits completely at both primes**. If an algorithm given only $(N,t)$ returns *any one* preimage with probability $\eta_N$ on this distribution, a trial returns a proper divisor of $N$ with probability at least $3\eta_N/4$. There is no assumption that $p,q$ are balanced, no growing Frobenius degree, and no calibration across primes. This is a search consequence. A classifier of image membership need not return a preimage; on this particular distribution the correct decision is always yes.

**The planted sample.** Draw a uniform projective point $[a:b:c]$ of the fixed conic $a^2+b^2+c^2=0\pmod N$, using the modular conic solver and uniform pencil of the dependency. Keep $abc$ a unit and set

$$v_1=a/b,\quad v_2=b/c,\quad v_3=c/a,\qquad t=v_1^2+v_2^2+v_3^2.$$

Reject nonunit $t^2+3t+9$. The two CRT samples remain independent. Keep privately the four sums $y_j=\pm v_1\pm v_2\pm v_3$ with sign product $+1$. All are roots of $Q_t$, and every pair differs by a unit. Four explicitly known global roots do not exhaust the CRT fiber: it has sixteen elements.

**The exact covering count.** Over a residue field the triples $x_i=v_i^2$ lie on the Shanks line with $x_{i+1}=-1/(1+x_i)$, since $a^2+b^2+c^2=0$. Conversely, if a regular $Q_t$ has four rational roots, their four even-sign sums recover the four oriented square roots in the Shanks algebra by the dependency. This algebra must split: in the inert case there is exactly one root. There are three cyclic orderings of the three Shanks roots compatible with the fixed deck map. For each, there are four choices of $v_i$ of product one, yielding exactly four projective triples $[a:b:c]=[v_1v_2:v_2:1]$. Their coordinates satisfy the conic equation since $x_1 x_2+x_2+1=0$. Thus every admissible local parameter has exactly twelve preimages. Conditional on $t$, any fixed quartic root appears equally often at each of the four private indices: the four sign changes for a fixed ordering act simply transitively on those indices. Nonunits and branch values remove at most fourteen points per local conic, as in the dependency.

**Extraction.** Check the returned $y$ by evaluating $Q_t$ and take $\gcd(N,y-y_j)$ for each private $j$. Conditional on $t$ and on the inverter's output, the index of $y$ is uniform among four at $p$, independently among four at $q$. Distinct indices give a proper gcd, with probability exactly $3/4$. A preimage $(y,z)$ and a quartic root are interchangeable since $2z=t+2-y^2$. Conversely, with the factors one finds roots by finite-field polynomial factorization and CRT. This is the collision principle behind Rabin inversion, here on the **same fixed image** arising from the mixed cubic statistic, not a claim that the inverter exists. [Uniform-index and composite gcd controls](../checks/cubic_quartic_compression.py).