# Output-only period dequantization and aliasing barriers

*Archived from read-only scout `NewPeriodMethods` (2026-12-09).* Inputs reviewed: [[shor-graph-cast-lower-bound]], [[billed-mixed-casts-operator-simulation]], [[rounded-orbit-fourier-sampler]], [[typical-long-shor-prefix]], [[sparse-fiber-tested-fourier-simulation]], and [joint-short-log-construction.md](joint-short-log-construction.md).

## 1. Average-case bare-input dequantization up to near-order scale

Combining [[rounded-orbit-fourier-sampler]] with the average-case order bound of [[typical-long-shor-prefix]] yields an output-only classical sampler for the rounded joint Fourier law of
$$A^{-1/2}\sum_{a<A} u_a\,|a,\,g^a,\,g^{2a}\rangle$$
at clock $A = 2^{\lfloor \log_2(N/(8n^{6b}))\rfloor}$ ($n=\lceil\log_2 N\rceil$, $K = 2^{\lceil\log_2(12/\varepsilon^2)\rceil}$) for uniform distinct primes $p<q\in(X,9X/8]$ and uniform unit $g\bmod N$. Off an $O_b((\log X)^{-b})$ exceptional event on $(N,g)$, $\operatorname{ord}_N(g)\ge N/(4n^{6b})\ge 2A$, so independent uniform $(J',S',V')$ with $J'$ binned at width $K$ is within $\varepsilon$ TV of the quantum measurement, retaining $\log_2 N - 6b\log_2 n - O(\log(1/\varepsilon))$ index bits (vs. $\tfrac12\log_2 N - O(n/\log n)$ for the deterministic [[public-windows-for-rounded-orbit-sampling]]). Because $A\le \operatorname{ord}_N(g)$, this remains strictly inside the no-aliasing regime and carries no order information beyond the work label.

## 2. Aliasing / mean-collision barrier

Order recovery via continued fractions or simultaneous Diophantine approximation requires clock $Q \gtrsim r^2$ (Shor's $Q \sim N^2$) so that Dirichlet peak spacing $Q/r$ resolves centers to precision $1/r$. At that clock, the forward map $a \mapsto g^a \bmod N$ has mean collision multiplicity
$$\kappa_Q = \frac{1}{Q}\sum_y |f^{-1}(y)|^2 = 1 + 2\sum_{j=1}^{\lfloor(Q-1)/r\rfloor}\left(1 - \frac{jr}{Q}\right) \approx \frac{Q}{r} \gtrsim r = \Theta(N).$$
Thus [[sparse-fiber-tested-fourier-simulation]] (cost $\operatorname{poly}(\kappa_Q)$) is already $\operatorname{poly}(N)=2^{\Theta(n)}$ right where the Fourier distribution enters the aliasing regime $Q > r$.

## 3. Height limit on common-divisor congruences

For $D = \gcd(p-1,q-1)$ with $p=1+aD$, $q=1+bD$, $D = (p+q-2)/(a+b) \le (p+q-2)/2 \le \frac32\sqrt N$ on balanced semiprimes. Any public divisor $L\mid\gcd(N-1,\varphi(N))$ obeys the same bound, only reducing [[short-log-divisor-list]] to polylog size when $D \ge \sqrt N/(\log N)^C$, and finding such an $L$ remains hard.

## 4. Sharpest open output-only targets

1. **Public fiber-size count $s_Q(0) = \#\{a<Q : g^a\equiv 1\pmod N\} = \lfloor (Q-1)/r\rfloor + 1$:** at $Q=N^2>r^2$, a single exact count determines $r = \lfloor Q / (s_Q(0)-1)\rfloor$.
2. **Blind paired-shear short-log sampling:** [joint-short-log-construction.md](joint-short-log-construction.md) and `checks/joint_short_log_construction.py` already verify a fixed-dimensional IP decoder recovering factors on a 212-bit semiprime ($p=6\cdot3^{64}+1$, $q=177\cdot2^{100}+1$, $g=7$, $A=2^{159}, B=2^{52}, H=2^{20}, T=7$) from two rounded shears of the same shots; only the blind classical sampler for the joint two-shear distribution is missing, with `checks/long_period_shor_bins.py` providing exact small-$N$ Dirichlet-law checks.
