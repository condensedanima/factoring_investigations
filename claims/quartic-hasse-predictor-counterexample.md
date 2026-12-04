---
id: quartic-hasse-predictor-counterexample
title: The formally cancelled Hasse coefficient does not supply sparse quartic slope agreement on every input
kind: counterexample
status: proved
quantifier: "four explicit 5-mod-8 semiprimes; refutes the all-input one-over-n agreement assertion for this predictor"
assumes: []
depends_on: [quartic-trace-ratio]
superseded_by: null
tags: [complex-multiplication, quartic-interference, hasse-invariant, counterexample]
---

For odd $m$ define $H_m(b)=[x^{m-1}](x^3-bx)^{(m-1)/2}$. At an odd prime $p$, $H_p(b)\equiv-T_p(b)\pmod p$: Euler's criterion and the sums of powers in $\mathbb F_p$ leave only the coefficient at $p-1$ (the constant term contributes zero). For odd $k$, $H_{pk}(b)\equiv H_p(b)H_k(b)\pmod p$: factor the power using $(pk-1)/2=(p-1)/2+p(k-1)/2$, apply Frobenius, and observe that the low factor's degree $3(p-1)/2<2p-1$ permits just the degree $p-1$ in its residue class. These identities give an apparent reason to try the same index at an auxiliary prime. They give no equality there with a trace at the hidden prime.

For $m\equiv1\bmod4$, the binomial theorem gives $H_m(b)=(-b)^{(m-1)/4}\binom{(m-1)/2}{(m-1)/4}$. Cancelling **over the rationals before reducing** therefore gives the cheap candidate $b_\ell=(H_N(2)/H_N(1))^2=2^{(N-1)/2}\bmod\ell$. For $n=\lceil\log_2N\rceil$ and auxiliary primes $n^4<\ell\le2n^4$, consider the concrete conjecture that on every split $N\equiv5\bmod8$ at least $1/n$ of these match $(T_N(2)/T_N(1))^2$. This is the $c=1$ agreement scale of [[noisy-quartic-slope-recovery]].

**Counterexample.** $N=85=5\cdot17$, $n=7$. The true squared ratio is $4$. A hit would require $\ell\mid 2^{40}-1$. None of the 290 auxiliary primes does; 42 hits were required. The same [standalone check](../checks/quartic_hasse_predictor.py) reports 0/464, 0/2003 and 0/3502 at $N=221,2117,11413$. It obtains the true ratio from the original character sums, independently of the Hasse formula. These finite inputs do not decide a sufficiently-large-$N$ variant or any different predictor. On **any** input, primes with $\ell-1\mid(N-1)/2$ all predict 1: their correct product divides the nonzero $W^2-U^2$, of absolute value less than the flipped prime. Restricting to that universally aligned subset cannot meet the interpolation product bound.

Uses [[quartic-trace-ratio]] for the identification of the true positive rational slope; the Hasse coefficient in the proposed predictor is a different quantity.
