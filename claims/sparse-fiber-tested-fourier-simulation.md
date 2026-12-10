---
id: sparse-fiber-tested-fourier-simulation
title: Mean collision multiplicity bounds the cost of simulating Fourier readouts of measured function graphs
kind: theorem
status: audited
quantifier: "every efficiently computable function on an explicitly decomposed finite abelian group, every bounded classical joint test of the full label and Fourier index"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, Fourier-sampling, classical-simulation, sparse-fourier]
---

Let $G$ be a product of cyclic groups of known orders, $f:G\to Y$ efficiently evaluable, and $z(x)$ a computable unit phase. Prepare $|G|^{-1/2}\sum_x z(x)|x,f(x)\rangle$, read $y=f(x)$ in its computational basis, and Fourier-measure the first register. Given a public bound

$$\kappa\ \ge\ \frac1{|G|}\sum_y |f^{-1}(y)|^2,$$

there is a classical algorithm for the expectation of **any** efficient real test $T(y,k)\in[-1,1]$ on the two complete labels, to additive error $\epsilon$ with failure probability $\beta$, in time polynomial in $\log |G|,\kappa,1/\epsilon,\log(1/\beta)$ and the evaluation costs. The center marginal need not be uniform. The algorithm neither enumerates fibers nor needs to decide their size; an isolated large fiber is charged according to its contribution to the displayed mean. Any circuit family satisfying a polynomial bound therefore has a BPP decision simulation for this experiment.

For $T_y(k)=T(y,k)$ write $\widehat T_y(h)=\mathbb E_k T(y,k)\langle k,h\rangle$ using the positive Fourier sign. Born's rule gives

$$\mathbb E T=\mathbb E_{x\sim G}\ \sum_{h:f(x-h)=f(x)}z(x)\overline{z(x-h)}\,\widehat T_{f(x)}(h).\tag{1}$$

The order of operations matters. Draw $x$ *first*, compute $y=f(x)$, and ask chosen queries of the ordinary, public function $T_y$. At this one label use [Akavia–Goldwasser–Safra, Theorem 5](../papers/akavia-goldwasser-safra.pdf) to list all Fourier coefficients of magnitude at least $\tau=\epsilon/(8\kappa)$. For each listed $h$, the single evaluation of $f(x-h)$ tells whether to use it in (1). The price of omitting the rest is at most $\tau\,\mathbb E_x |f^{-1}(f(x))|\le\epsilon/8$. No second independent draw conditioned on $y$ is needed.

For details of the error budget, one can cap the retained list at $L=\lceil 4/\tau^2\rceil$ after estimating the magnitudes on the initial polynomial-size list, dropping those estimated below $3\tau/4$ (estimate each to $\tau/8$). On success this keeps all coefficients of magnitude at least $\tau$ and, by Parseval, at most $4/\tau^2$ entries. Evaluate their complex coefficients by independent uniform samples to error $\epsilon/(8L)$ simultaneously. Use the real part of the resulting sum, bounded by $2L$ after clipping to that interval. Set the conditional failure probability of these inner routines to $O(\epsilon/(L+\kappa))$, uniformly in $x$. On inner failure the error relative to the exact row is at most $2L+|f^{-1}(f(x))|$, whose contribution to the mean is $O(\epsilon)$ with an arbitrarily small absolute constant. On success the bounds above apply. Average independent rows by Hoeffding and the stated confidence follows. Approximate phases to $O(\epsilon/L)$ precision, adjusting constants. The same proof works for an efficiently sampled $x$ which is uniform conditional on its label, using its own center law and mean fiber size in (1); membership and the unit phases must be testable at the sampled $x$ and its translates.

**Actual order-finding records.** For the ordinary [Shor experiment](../papers/shor.md), use representatives $0,\ldots,Q-1$ and $f(j)=g^j\bmod N$. If $r=\operatorname{ord}_N(g)$ then $|f^{-1}(y)|\le\lceil Q/r\rceil$. For **every efficient classical decoder of the complete pair** $(g^j,k)$, its acceptance probability on a short clock $Q\le sr$ is classically approximable in time polynomial in a supplied positive integer bound $s$ and the other parameters. The simulator never uses $r$. A product of independent clocks and a joint test is covered with the product of their mean collision multiplicities, by taking the direct product group and tuple-valued $f$. This includes $O(\log\log N)$ full records of constant multiplicity. For $d$ named classical outcomes, apply the theorem to each indicator to accuracy $O(\epsilon/d)$ and failure probability $O(\epsilon/d)$, clip negative estimates and normalize (return any outcome if they all vanish). The TV error is $O(\epsilon)$, so it sums over fresh adaptive rounds when only these reported outcomes are retained. A one-shot search relation with an efficiently verifiable solution would already give a solution under uniform frequency with at least $1/s$ its success probability, since the conditional density is at most $s$; that elementary domination alone does not approximate arbitrary acceptance probabilities.

The usual factoring clock $Q\asymp N^2$ has $Q/r\ge N$ and the displayed complexity does not place it in BPP. For a transparent illustration of small Fourier coefficients at long clocks, in an exactly periodic graph with $r\mid Q$ take the mathematical test $1_{(Q/r)\mid k}$. Its Born acceptance is one, but its only Fourier coefficients are $r/Q$ on the $Q/r$ multiples of $r$. No fixed inverse-polynomial threshold will see them when $Q/r$ is exponential in the input bits. This example uses the period to define the test and is not a lower bound against other factoring algorithms. Compare the all-clock but restricted interval tests in [[shor-affine-interval-estimator]] and the different no-root, prescribed-center result [[prescribed-square-fourier-readouts]]. [Finite checks for repeated, wrapped, injective and uneven fibers, and the long-clock example](../checks/full_center_fourier_readouts.py).

Verified by the [cold readout review](../log/2026-12-06-full-center-wave.md#review-record). In the Fourier learner a threshold $\tau$ on magnitude means a threshold $\tau^2$ on weight.
