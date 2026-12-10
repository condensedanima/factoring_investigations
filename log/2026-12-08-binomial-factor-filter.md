# A folded binomial coefficient did not retain the factor

On every $N=pq$ with odd primes $p<q<2p$, $\gcd(\binom{N-1}{(N-1)/2},N)=p$. In characteristic $p$ put $s=q-p$. Then
\[
 (1+X)^{N-1}=(1+X^{p^2})(1+X)^{ps-1}\quad\text{in }\mathbb F_p[X].
\]
The degree $(N-1)/2$ lies strictly above $ps-1$ and below $p^2$. In characteristic $q$, the base-$q$ digits of $N-1$ are $(p-1,q-1)$, so Lucas's congruence makes *every* coefficient in the row nonzero modulo $q$. Extracting the exact central coefficient is not the algorithm: its usual explicit representation has $\Theta(N)$ bits, and no fast modular extraction is supplied here.

I tested an explicit polynomial-time substitute instead. For every prime $h\le2\operatorname{bitlength}(N)$ and $t\in\{1,-1,2\}$, compute $(1+X)^{N-1}$ by binary powering in $(\mathbb Z/N)[X]/(X^h-t)$. Take a gcd of the coefficient at $((N-1)/2)\bmod h$. It is the folded sum $\sum_j t^j\binom{N-1}{i+jh}$, not a single binomial. As a control also take the residue of degree zero (or one if degree zero was the tested residue); the *exact*, unfolded edge coefficient is a unit. Both are end-to-end $N$-only split tests. No Fourier, order or binomial oracle enters.

On the [same eight unfiltered 23-bit-prime pairs](2026-12-07-even-native-quartic-trace.md), neither the center nor the edge found any factor. The elementary gap does not imply cancellation of the other summands in a short cyclic ring. No success is attributed to this filter, nor do these finite observations exclude other ways to extract a coefficient. [Standalone check](../checks/folded_binomial_factor.py): `python3 checks/folded_binomial_factor.py`, CPython 3.14.8; additionally compares all folded slots with short exact binomial sums and the unfurled central gcd on all balanced odd prime pairs through 120.