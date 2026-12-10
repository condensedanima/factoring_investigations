---
id: public-period-all-clock-fourier-tests
title: Bounded fibers on a public period permit tested Fourier mean estimation at every clock length
kind: theorem
status: proved
quantifier: "all public periods N and binary clock lengths Q; efficiently evaluable N-periodic graph and unit phase; given maximum fiber bound K"
assumes: []
depends_on: ["sparse-fiber-tested-fourier-simulation"]
superseded_by: null
tags: ["Fourier-sampling","classical-simulation","mixed-modulus"]
---

Prepare the uniform $Q$-clock graph state of $f(x\bmod N)$ with an optional efficiently computable $N$-periodic unit phase. Measure the tag and Fourier frequency. Any efficient bounded test of the full pair has an additive randomized mean estimator in time polynomial in $\log(NQ),K,1/\epsilon,\log(1/\delta)$ and evaluation costs. This is not a fine-output sampler.

Write $v_j$ for the native graph's tag-amplitude vector. The long clock's Fourier vector at $k$ is $\sum_j D_{kj}v_j$, where $D_{kj}=Q^{-1}\sum_{x<Q}e^{2\pi i x(k/Q-j/N)}$. Each column squares to a probability law. Replacing the coherent sum by the native measurement followed by relabeling $j$ with $|D_{kj}|^2$ costs $O(N(1+\log Q)(1+\log N)/Q)$ in TV for $Q\ge N$. Indeed $|D_{kj}|\le\min(1,1/(2|k-Qj/N|_Q))$ and has $\ell^1$ norm $O(1+\log Q)$. For $j\ne l$ one of the two distances is at least half the center separation, giving absolute overlap $O(N(1+\log Q)/(Q|j-l|_N))$. The sum of absolute errors over tags is bounded by the row sum of this overlap matrix since $\sum_j\|v_j\|^2=1$. If $N\mid Q$, the columns have disjoint supports.

For large enough $Q/N$, use [[sparse-fiber-tested-fourier-simulation]] on the native graph with the relabeled test, retaining $O(1/\epsilon)$ closest bins by the square-summable tail. Otherwise apply the same theorem directly at length $Q$, where fibers have size at most $K\lceil Q/N\rceil$. An arbitrary native *mean* collision bound need not survive restriction to a small prefix; the maximum bound avoids this issue.

[Source](../log/2026-12-09-coherent-multicarry-boundary.md#mixed-clocks-a-public-period-reduction-and-the-cost-of-casts); [finite checks](../checks/coherent_multicarry_boundary.py).
