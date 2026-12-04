---
id: shor-affine-interval-estimator
title: Classical additive simulation of affine interval tests on Shor's Fourier register
kind: lemma
status: proved
quantifier: "every unit a mod N, Q=2^m at least 2, every interval I in Z/Q and every invertible affine relabeling"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, Fourier-sampling, classical-simulation, exponential-sums]
---

Let $Y$ be the measured Fourier label in [Shor's order-finding circuit](../papers/shor.md) with exponent window $[0,Q)$, $e_Q(t)=e^{2\pi i t/Q}$. For any public $b,c$ with $b$ odd, interval $I$ (possibly wrapping) and $0<\epsilon,\delta<1$, there is a randomized classical estimator of $\Pr[bY+c\in I\bmod Q]$ with additive error at most $\epsilon$ and failure probability at most $\delta$, in time polynomial in $\log N,m,1/\epsilon,\log(1/\delta)$. It uses no order or factorization oracle. This is simulation of a family of actual circuit output statistics, not of samples from their joint law.

**Why the modular layer contracts.** For a real test function $f$ write $\widehat f(k)=Q^{-1}\sum_y f(y)e_Q(ky)$. The overlap of the work-register states at exponents $x,x'$ is $1_{a^{x-x'}=1\bmod N}$. Grouping ordered pairs by their *ordinary* integer difference, then pairing $k$ and $k-Q$, gives

$$\mathbb E f(Y)=\widehat f(0)+\sum_{k=1}^{Q-1}\widehat f(k)W(k),\quad W(k)=(1-k/Q)1_{a^k=1}+(k/Q)1_{a^{Q-k}=1}.$$

Both tests are cheap even when the order does not divide $Q$. For the unpermuted interval, $|\widehat{1_I}(k)|\le 1/(Q|\sin(\pi k/Q)|)\le 1/(2s)$ at $s=\min(k,Q-k)>0$. Divide the residues into at most $m$ nonempty bands $2^i\le s<2^{i+1}$. Each has at most $2^{i+1}$ residues, so it has Fourier $\ell^1$ mass at most 1. Pick a band uniformly and then a residue uniformly inside it; if $\pi$ is that proposal distribution then $|\widehat{1_I}(k)|/\pi(k)\le m$. For an affine relabel $f(y)=1_I(by+c)$, send the proposal residue $k'$ to $k=bk'\bmod Q$ and multiply its coefficient by $e_Q(-k'c)$. The same bound holds. Evaluate the geometric series for the coefficient and the two modular powers in $W(k)$; the estimator is the real part of $\widehat f(k)W(k)/\pi(k)$ plus the known $|I|/Q$. Hoeffding gives $O(m^2\epsilon^{-2}\log(2/\delta))$ samples. For numerical evaluation all nonzero denominators $|1-e_Q(k')|$ are $\gg1/Q$ and the smallest proposal is $\gg1/(mQ)$; $O(m+\log m+\log(1/\epsilon))$ working bits up to constant factors suffice. Empty/full intervals may be returned directly.

**A constraint on leveraging these probes.** If the true mass differs from the uniform prediction by $\eta$, the same proposal, without estimating any phase, hits a $k$ with $a^k=1$ or $a^{Q-k}=1$ with probability at least $\eta/m$, since its importance-weighted correction is zero elsewhere and bounded by $m$. Thus a noticeable bias in an efficiently chosen affine interval already entails an accessible nonzero order multiple. The calculation extends verbatim to any efficiently evaluable test spectrum with a samplable normalized envelope $|\widehat f(k)|\le B\pi(k)$: replace $m$ by $B$. The bound is absolute, *not relative to the mass of a prefix*. In a bitwise sampler posterior errors grow like the reciprocal of that mass. This distinguishes the statement from the arbitrary-conditional hypothesis of [Yoran–Short](../papers/yoran-short.md) and the exponentially precise [[shor-one-collision-decoder]]. [[shor-dyadic-band-blindness]] gives an exactly uniform subcase. [Direct QFT and estimator-moment checks](../checks/shor_interval_estimator.py).