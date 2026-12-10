---
id: power-window-linear-dimension
title: Low-dimensional residue scores cannot track macroscopic power windows for random bases
kind: obstruction
status: proved
quantifier: "every cyclic subgroup of order r, every fixed D-dimensional real or complex score space, and random generators with adaptively translated macroscopic windows"
assumes: []
depends_on: []
superseded_by: null
tags: [power-windows, harmonic-analysis, rank, random-generators, factoring]
---

Fix a cyclic subgroup $C$ of order $r\ge2$ and a $D$-dimensional space of functions on its actual elements. The space may depend on $C$, its encoding, even the factors; it may **not** depend on the particular generator drawn. Draw $g$ uniformly among its generators. Even allowing the test to choose a score $f$ in the space with normalized $\|f\|_2\le1$ **after seeing $g$ and unlimited training data**, and to choose its starting position and width $r/R\le H\le r/2$, the mean square of the largest absolute adjacent-window gap is at most
\[
 \frac{4D R^2(1+\log r)^2}{r}\left(\frac r{\varphi(r)}\right)^2.
\]
An $L^2$ approximation of a generator-dependent score with error $\eta$ adds at most $\sqrt{2R}\,\eta$ to its gap, by Cauchy–Schwarz on the normalized signed interval indicator. Arbitrary nonlinear thresholding of a trained linear score need not preserve the small linear dimension. This macroscopic interval bound differs from the conditional next-coin bound [[shor-coin-generator-blind-obstruction]] and the short-window parity calculation in [the adaptive shift log](../log/2026-12-04-adaptive-shift-observable.md).

Fix a reference generator and write $g=g_0^a$, $a$ uniform in $(\mathbb Z/r)^\times$. Let $F$ be one normalized score in reference exponent coordinates and use normalized Fourier coefficients. For a frequency $j\ne0$ the magnitude of its signed window weight is at most $R/|j|_r$ by the geometric-series bound, uniformly over all allowed widths and all origins; $|j|_r=\min(j,r-j)$. Thus the gap is bounded by $B_a(F)=\sum_{j\ne0}R|\widehat F(ja^{-1})|/|j|_r$. If $j$ has additive order $m=r/\gcd(r,j)$, its random image is uniform on those $\varphi(m)$ indices. Write $E_m$ for the Fourier energy there. Their reciprocal lengths sum to at most $2(m/r)(1+\log r)$. Minkowski in the random $a$, then Cauchy–Schwarz across divisors and Parseval, give
\[
 \|B_a(F)\|_2\le \frac{2R(1+\log r)}r\sum_{1<m\mid r}m\sqrt{E_m/\varphi(m)}
 \le \frac{2R(1+\log r)}r\sqrt{\sum_{m\mid r}m^2/\varphi(m)}.
\]
The sum is at most $r(r/\varphi(r))^2$, since $m/\varphi(m)\le r/\varphi(r)$ and $\sum_{m\mid r}m\le r\prod_{p\mid r}(1-1/p)^{-1}$. For an orthonormal basis $F_i$, every allowed score has gap at most $(\sum_{i\le D}B_a(F_i)^2)^{1/2}$, regardless of which coefficients were fitted. Square and average. Any common generator-dependent multiplicative translation inside $C$ only changes the window origin and is already allowed. Normalized mixtures of translated individual scores obey the same single-score bound when they all use one template.

For uniform units modulo **any** distinct odd semiprime $N=pq$, $p<q$, condition on the generated subgroup. Its generator is uniform there. The mean of $1/r$ is bounded by $\mathbb E_A[1/\operatorname{ord}_q A]=(q-1)^{-1}\sum_{m\mid q-1}\varphi(m)/m\le\tau(q-1)/(q-1)$, with $A$ uniform modulo $q$. Use $r/\varphi(r)=O(\log\log(3r))$ or the elementary $r/\varphi(r)\le1+\log_2 r$ (order the distinct primes increasingly and telescope). Markov bounds the chance of gap $\ge\epsilon$ by $O(D R^2(1+\log N)^4\tau(q-1)/(\epsilon^2(q-1)))$. The trivial subgroup has gap zero. For inverse-polynomial advantage on an inverse-polynomial fraction of bases this requires $D\ge q^{1-o(1)}$ for polynomial $R$. No assumption on shifted-prime statistics is needed. This is a dimension bound, not a lower bound on general polynomial-time tests: succinct score matrices can have exponential rank.

[Finite orbit-energy, planted and trained-score controls](../checks/power_window_score_geometry.py).
