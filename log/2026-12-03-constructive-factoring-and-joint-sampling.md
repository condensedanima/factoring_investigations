# Constructive wave: balanced inputs and the long Shor window

Question: can one exhibit a result whose algorithm takes only the input integer, without assuming that a useful order multiple, hidden prime, or evaluator is available?

## A public factorer with a power-sized success set

[[prescribed-interval-power-count]] proves an unconditional lower bound of $X^{23/20-o(1)}$ **distinct** split semiprimes with both factors in every sufficiently large $(X,9X/8]$. Each of the four neighbors has at least two prime divisors $>X^{1/20}$, and $|ip-jq|\ge X^{0.79}$ for $1\le i,j\le X^{0.09}$. The general statement trades the count for $b$ required prime factors and their size. The public machine combines $N-1$ with each prime up to $\lceil\log_2 N\rceil^8$ and uses a small negative Jacobi base. The chain itself is classical. The point is the simultaneous, unconditional count on non-smooth, well-separated pairs with large reduced cofactors.

The steps are separated so a failure in a stronger estimate does not invalidate an independent proof:

- [[balanced-rough-four-neighbor-factoring]]: one small prime per cofactor, elementary quadratic recovery; $\gg X/\log X$ with arbitrarily many fixed large marks. The bounded-ratio mechanism here is a generalized Fermat search.
- [[smooth-cofactor-collision-family]]: squarefree cofactors too large to enumerate in polynomial time, Bombieri–Vinogradov, and an elementary CRT signature sieve; an unconditional super-polylogarithmic improvement over that count.
- [[smooth-cofactor-power-count]]: the introductory exceptional-divisor estimate of Alford–Granville–Pomerance plus a quadratic-character second moment gives the power count in a broad shell, keeping $q/p\le9/8$.
- [[prescribed-interval-power-count]]: the full [AGP Theorem 2.1, printed p. 712](../papers/alford-granville-pomerance.pdf#page=10) restores the same power count in the prescribed interval. [[smooth-cofactor-power-count-grh]] is an independent direct proof of the numerical case using GRH, not an assumption of the unconditional theorem.

This does not give a positive proportion of all pairs (there are order $X^2/(\log X)^2$), let alone a worst-case polynomial factorer. [[density-one-neighbor-menu-defect]] shows, in its precise polynomial/rounded-root model and mod-8 class, why extrapolating from specially correlated neighboring orders to typical pairs is unjustified.

## Direct quantum connection

[[rounded-orbit-fourier-sampler]] retains both Fourier work registers of $(g^a,g^{2a})$ and controls the **joint law** after rounding the exponent label, even when the orbit collides modulo one prime. [[public-windows-for-rounded-orbit-sampling]] chooses the register length or a tuple of bases without knowing a hidden order. [[rounded-long-period-shor-sampler]] extends the result to the actual repeated, noncommensurate Shor window $N^2\le Q<2N^2$: for order $r$, $T$ equal bins and both full work outputs the distance from independent uniforms is at most $9\sqrt{T/r}$. Its proof separates leakage across a bin boundary from correlations among the work frequencies using a coherent bin flag. A public-base version retains roughly half the bit length of $N$ in the exponent readout; the precision needed to recover $r$ by continued fractions is not simulated. This is evidence against a particular coarse interference readout, not against a classical simulation of fine interference by a different mechanism.

For uniformly random distinct primes in the displayed interval and a single public random base, [[typical-long-shor-prefix]] retains $\log_2 N-O_b(\log\log N)$ high bits to joint TV $O_b((\log N)^{-b})$ for every fixed $b$. The extra input is only a distribution in the theorem, not in the algorithm: on those inputs the shared divisor $(p-1,q-1)$ and the two random local order indices have polynomially decaying tails.

At the other end, [[long-shor-prefix-recovery]] gives an explicit fixed-dimensional decoder: $k$ independent prefixes at $T\ge24N^{1+1/k}$ suffice with constant probability for each fixed $k\ge2$. This is a form of [Seifert's tradeoff](../papers/short-register-order-recovery.md), not a new full sampler. As $T/r\to\infty$, the uniform distribution already fails for the index marginal alone. The concrete next sampling problem is to reproduce the positions of the peaks, across independent samples, just above one input length of precision.

[[bipartite-jacobi-fiber-simulator]] is a separate exact positive simulation result for a restricted entangled circuit: local quadratic phases and a bipartite sign interaction let a hidden norm sign be turned into a residue-valued projective readout without factoring. It is not a simulation of arbitrary Bell settings, and the bipartite assumption is essential to its gradient proof. Do not infer from this that the quartic scalar or cubic Bell bit has been evaluated.

## Other constructive leads

[[public-powering-orbit-split]] and [[long-hidden-powering-cycle-families]] give an unconditional family for the deterministic iteration $b\mapsto b^N\bmod N$ with certified hidden cycle length of order $\log N$. Shorter universal signed exponent probes miss a polynomial-sized neighbor prime on both sides. The primes are not ratio-balanced in that construction. [[additive-half-gap-collision-search]] gives a collision algorithm for sparse binary gaps by splitting the support using all cyclic half-windows; a global collision is not silently treated as a split.

For all-input time, [the endpoint schedule](2026-12-03-endpoint-schedule-proposal.md) is a proposal about changing the parameter ranges of external factoring manuscripts. The concrete enumeration is specified; the claimed rate must **not** be quoted as a theorem without a uniform analytic transfer. The baseline comparisons are [Google](../papers/cogentic-deterministic.md) and [Brox](../papers/brox-after-google.md). None of the family or sampling theorems above improves their general-input bounds.

Finite arithmetic and phase checks: [cofactor pairs](../checks/smooth_cofactor_collisions.py), [small cofactor and sparse-gap rows](../checks/balanced_order_buckets.py), [short Fourier windows](../checks/rounded_orbit_fourier.py), [long Fourier windows](../checks/long_period_shor_bins.py), [powering cycles](../checks/powering_orbit_family.py), [square fibers](../checks/bipartite_jacobi_simulator.py). They check identities and controls, not asymptotic prime counts.