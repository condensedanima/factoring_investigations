---
id: factored-ideal-class-smoothing
title: A hyperbola of factored integer pairs samples every imaginary ideal class at the same raw rate
kind: lemma
status: audited
quantifier: "every odd fundamental discriminant D < -4 and every squarefree divisor N of D with at most two prime factors"
assumes: []
depends_on: []
superseded_by: null
tags: [quadratic-forms, sampling, class-groups]
---

Let $Z=2^m\ge |D|^4$ and $\mathcal O=\mathcal O_{\mathbb Q(\sqrt D)}$. There is a randomized polynomial-bit-cost proposal (in $\log Z$, in expectation) which fails or returns an explicit integral ideal $J$ of norm $j\le Z$ prime to $N$. For each class $c\in\mathrm{Cl}(\mathcal O)$ its **unconditional** mass, counting failed proposals as no output, is

$$\Pr([J]=c)=\frac{\pi}{(m+1)\sqrt{|D|}}\prod_{p\mid N}(1-1/p)\left(1+O\big(\sqrt{|D|/Z}\big)\right).$$

The error is uniform and absolute. No class number, factor of $N$, or estimate for a Hecke $L$-function is needed. The proposal need not by itself succeed with appreciable probability for an arbitrary fixed discriminant.

**Factored hyperbola.** Choose $i$ uniformly in $0,\ldots,m$, a uniform factored $u\in[2^i,2^{i+1})$, and an independent uniform factored $v\in[1,2^{m-i}]$. For the first interval, reject below $2^i$ from [Kalai's uniform factored-integer sampler](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/11/2003-Generating_Random_Factored_Numbers_Easily-SODA.pdf) on $[1,2^{i+1}-1]$. Reject $uv>Z$ or $\gcd(uv,N)>1$. Each admissible ordered pair has raw mass $1/((m+1)Z)$. At a split prime assign its exponents in $u,v$ to the two prime ideals in a fixed order. At an inert prime require its two exponents to agree and assign this common exponent to the inert ideal; at a ramified prime require its exponent in $v$ to vanish. The survivors correspond bijectively to integral ideals of norm $uv$ prime to $N$. Decomposition of **known** primes uses quadratic arithmetic modulo those primes (at 2, factor the defining polynomial modulo 2); multiply their ideals by HNF arithmetic. The bit sizes are polynomial in $\log Z$. This is an ideal proposal, not an algorithm to factor a prescribed norm. See also [Lebowitz-Lockard–Pomerance on generating factored ideals](https://math.dartmouth.edu/~carlp/kalai3.pdf).

**Counting one class.** Choose any integral ideal $B$ in the inverse class. The ideals in $c$ of norm at most $T$ are $(\alpha)/B$ for $0\ne\alpha\in B$ of $|\alpha|^2\le T\,\mathrm NB$, counted modulo the two units. In the complex plane $B$ has covolume $\mathrm NB\sqrt{|D|}/2$ and shortest length $\lambda\ge\sqrt{\mathrm NB}$, since $|\alpha|^2/\mathrm NB$ is a positive integer. Lattice points in a disk of radius $R$ number its area divided by covolume plus $O(1+R/\lambda)$: sum horizontal chord lengths along lines parallel to a shortest vector with line spacing at least $\sqrt3\lambda/2$; rounding endpoints costs $O(1+R/\lambda)$, and replacing the unimodal chord sum by an integral costs $O(R/\lambda)$. Hence the class count is $\pi T/\sqrt{|D|}+O(1+\sqrt T)$, uniformly. Removing the single ramified ideal above each $p\mid N$ by inclusion-exclusion translates the class and replaces $T$ by $T/p$; there are at most four terms. Divide by $(m+1)Z$ to obtain the claim.

Consequently, if $I$ is any ideal in the principal genus, $[IJ^2]$ puts the same raw mass times $|\mathrm{Cl}(\mathcal O)[2]|$ on each principal-genus class, to the same relative error. This is counting preimages of squaring, not solving for one. It is the *raw* normalization, proportional to $1/\sqrt{|D|}$, that permits mixing different discriminants without estimating their class numbers. Used in [[square-root-window-modular-square-sampling]]. [Finite hyperbola bijection and reduced-form fixtures](../checks/square_window_sampling.py).

Verified by [arithmetic review](../log/2026-12-05-square-window-discovery.md#review-record).