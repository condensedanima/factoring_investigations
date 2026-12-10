---
id: joint-midpoint-smooth-factorer
title: A joint rank-twelve lattice extracts the Fermat midpoint from partial smooth information computed from N
kind: theorem
status: proved
quantifier: "all distinct odd semiprimes satisfying the explicit determinant inequality for either of two public schedules"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, short-logarithm, lattices, smooth-divisors]
---

Write $C=\lceil\sqrt N\rceil$, $w=(p+q)/2-C$, $\delta=(q-p)/2$. The quantum short-logarithm exponent is $w+C-1$, but the following classical algorithm actually recovers $w$ without querying its bits. Set $L(Y)=Y+C-(N+1)/2$, $F(Y)=(Y+C)^2-N$; then $L(w)=-\varphi(N)/2$, $F(w)=\delta^2$. Form coprime smooth public $P=U^2,Q$, and a radius $B$ by the two schedules below. In the proof only put $J=\gcd(P,\varphi(N)/2)$ and $H=\gcd(Q,\delta)$. At most two rank-twelve reductions suffice if $0\le w\le B$ and, for either schedule,
\[
 J^{10}H^{10}>\sqrt{12}\,2^{11/4}\left(B^{66}P^{55}Q^{60}\right)^{1/12}.
\]

Here $Z=2^{\lfloor(\log_2 N)/2\rfloor}$. Use alternately assigned odd primes for $U$ and $Q$; stop each product on first reaching its threshold. In the narrow schedule the thresholds are $Z^{1/10},Z^{1/5}$ and $B=2^{\lceil(\log_2 Z)/4\rceil}$; in the wide one they are $Z^{1/3},Z^{2/3}$ and $B=\max(1,\lfloor Z/8\rfloor)$. Primes dividing $N$ are already factors. All schedule entries have polynomial bit length.

For degree $0\le i<12$ set $e=\min(i,10)$, $h=\min(\lfloor i/2\rfloor,5)$. Choose a monic $A_i$ by public coefficientwise CRT, equal to $Y^{i-e}L^e\bmod P^e$ and $Y^{i-2h}F^h\bmod Q^{2h}$. Take the coefficient row of $P^{10-e}Q^{2(5-h)}A_i$ scaled in column $j$ by $B^j$. At $w$ each row polynomial vanishes modulo $J^{10}H^{10}$, because the linear and squared-gap congruences hold at the same integer and $J,H$ are coprime. Triangularity gives determinant $B^{66}P^{55}Q^{60}$; LLL and Cauchy–Schwarz give exactly the displayed bound on the integer value, forcing an integer zero. Isolate all possible integer roots in $[0,B]$, test whether $F(w)$ is square, and verify the factors. The argument needs one short vector, not independence of multivariate polynomials. Neither $J,H$ nor any residue-factor mask is passed to the code. The old [[short-log-divisor-list]] takes a true divisor as input; [[noisy-crt-orbit-factorer]] predicts the factor instead of its midpoint.

[Full proof, unconditional counts in dyadic shells, and comparator](../log/short-log-constructive.md). [Standalone factorer](../checks/short_log_constructive.py): 225-, 385-, 417- and 641-bit constructive tests, prime and unbalanced negatives, plus ablations removing the half-totient or the squared-gap information. The determinant condition is sufficient, not necessary, and there is no proof a typical product meets it.
