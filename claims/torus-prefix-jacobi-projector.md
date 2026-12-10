---
id: torus-prefix-jacobi-projector
title: A prefix of public torus twists isolates a proper conductor on squarefree composites
kind: theorem
status: proved
quantifier: "every odd squarefree N with at least two prime factors; random list success at least 1-2^(-lambda), or a proper divisor"
assumes: []
depends_on: [jacobi-twisted-torus-trace, deterministic-salie-intensity-decoding]
superseded_by: null
tags: [quadratic-tori, Salie-sums, quadratic-characters, Fourier-sampling, conductor]
---

Let $N$ be odd and squarefree, $k=\omega(N)\ge2$, $n=\lceil\log_2 N\rceil$, and $J=(\cdot/N)$. Without knowing $k$ or any prime factor, one can construct a list of $O(n+\lambda)$ classical samplers in expected polynomial time. With probability at least $1-2^{-\lambda}$, some list entry has the following property for a fixed proper divisor $1<M<N$. The same entry works for every twist $c\in(\mathbb Z/N)^\times$. Set $\epsilon=(c/M)$ and let $a$ be $2\bmod M$, $-2\bmod N/M$. Its output $(S,\eta)$ consists of a residue and one sign. At **every** residue, including nonunits and branch points, its unnormalized mass and signed mass are respectively

$$U_c(s)=1+\epsilon\,( (s^2-4)/M),\qquad W_c(s)=J(s+2)+\epsilon J(s-a).$$

Here $((s^2-4)/M)$ denotes a Jacobi symbol. Both masses have the *same* normalization: $\Pr(S=s)=U_c(s)/Z_c$, $\mathbb E[\eta\,\mathbf1_{S=s}]=W_c(s)/Z_c$, with $Z_c=N(1+\epsilon(-1)^{\omega(M)}/M)$. No sampler uses $M$, $a$ or $Z_c$. In particular for $c=1$ the trace law has exact additive period $M$. For $k=2$ one prescribed Jacobi-negative generator already gives the good entry, without any probability of failure.

**Construction.** Choose a unit $D_1$ of negative Jacobi symbol, followed by $n+\lambda$ independent uniform units. Gcd rejections may instead return a proper divisor. By CRT, local nonsquare bits $v(D)$ are uniform in $\mathbb F_2^k$ for a uniform unit. The probability that a nonzero linear functional kills all the independent vectors is at most $(2^k-1)2^{-(n+\lambda)}$. On full span there is a prefix of rank $k-1$, since rank starts at one and increases by at most one per generator. Its unique nonzero orthogonal vector is the indicator of a nonempty subset $I$ of the prime factors. It cannot be the all-ones vector because $J(D_1)=-1$. Take $M=\prod_{p\in I}p$. Return the sampler specifications for **all** nonempty prefixes, sharing the generator list; no rank test on hidden bits is required.

For a prefix of length $j$, draw independent fair bits $e_i$, put $E=c\prod_{i\le j}D_i^{e_i}\bmod N$, and draw $x,y$ uniformly modulo $N$. If $v=x^2-Ey^2$ is a unit, return

$$S=2(x^2+Ey^2)/v\pmod N,\qquad \eta=J(v).$$

Otherwise redraw everything, **including the bits**. For fixed $E$ the local acceptance probability at $p$ is $(p-1)(p-(E/p))/p^2$. Thus every trial succeeds with probability at least $(\varphi(N)/N)^2\ge1/(k+1)^2$, using $p_i\ge i+1$ for the sorted prime factors. The same elementary bound permits uniform unit sampling; half the units have negative Jacobi symbol.

**Fiber calculation.** For each fixed $E$ every projective class of accepted pairs has $\varphi(N)$ representatives. Write $\chi_p=(\cdot/p)$ with value zero at zero. The local unweighted and signed fiber counts from [[jacobi-twisted-torus-trace]] are $1+\chi_p(E)\chi_p(s^2-4)$ and $\chi_p(s+2)+\chi_p(E)\chi_p(s-2)$. Take the CRT products and average over the bits *before* normalizing. A term indexed by a subset of primes survives exactly when its indicator is orthogonal to every prefix vector. At the rank-$k-1$ prefix only the empty subset and $I$ survive. In the signed product the $I$ term is $\epsilon\prod_{p\in I}\chi_p(s-2)\prod_{p\notin I}\chi_p(s+2)=\epsilon J(s-a)$. This proves both formulas without omitting endpoints. The local sum $\sum_s\chi_p(s^2-4)=-1$ follows by counting $(s-y)(s+y)=4$; multiplication over $I$ gives $Z_c$. Each factor $\chi_p(s^2-4)$ is nonconstant and not identically zero. Any period not divisible by a prime in $I$ would, by taking multiples and using CRT, give a full period group in that coordinate while fixing all others. Fix the other character values nonzero to obtain a contradiction.

**What this gives for intensity.** Let $H_E(t)$ be the full norm-tagged projective trace sum with additive phase $e_N(tS)$, $e_N(u)=\exp(2\pi i u/N)$. Its prefix average $A_c(t)=\mathbb E_e H_E(t)$ is the *unnormalized* Fourier transform of $W_c$. For unit $t$ the primitive quadratic Gauss sum gives

$$A_c(t)=\tau_N J(t)\big(e_N(-2t)+\epsilon e_N(at)\big),\qquad |\tau_N|=\sqrt N.$$

In particular $|A_1(t)|^2/N=2+2\cos(2\pi(a+2)t/N)$, and $\gcd(a+2,N)=N/M$. The cosine decoder in [[deterministic-salie-intensity-decoding]] applies at a good prefix with $1/50$ absolute intensity error; check candidate frequencies by gcd, trying all prefixes. For $k=2$ the two summands in the average before squaring are in quadrature, so this agrees with [[salie-torus-proper-conductor]]. In general this is the **square of an average**, not an average of intensities. The sampler gives the normalized mean $A_1(t)/Z_1$, of magnitude at most $3/\sqrt N$. No constant-error evaluator for $|A_1|^2/N$ follows.

[Finite check of the full signed and unsigned laws, the good prefix including a composite conductor, and the unit-frequency identity](../checks/torus_prefix_projection.py). For the exact decision content of distinguishing these samples on semiprimes, see [[torus-trace-distinguishing-residuosity]].
