---
id: modular-order-bits-by-interval-shifts
title: Exact modular order bits admit statistical zero knowledge via exponent intervals
kind: theorem
status: proved
quantifier: "all moduli M>=2, all supplied units g, every bit of ord_M(g) and the strict order threshold"
assumes: []
depends_on: [quadratic-additive-factor-threshold-szk]
superseded_by: null
tags: [Shor, order-finding, statistical-zero-knowledge, interval-sampling]
---

For a given unit $g\bmod M$, each bit of $r=\operatorname{ord}_M(g)$, and the predicate $r<B$, are in SZK without an order certificate, factorization or analytic assumption. The samplers here are simply $g^x\bmod M$ for $x$ uniform on a public exponent interval: no quadratic masks. The thing [Shor](../papers/shor.md) obtains by Fourier measurement is recovered by a nonadaptive batch of statistical comparisons. This does not simulate those comparisons in BPP. The trivial-hidden-subgroup and multiplicatively gapped hidden-subgroup size statements in [Sdroievski–da Silva–Vignatti, Theorems 4.1 and 4.2](https://eccc.weizmann.ac.il/report/2018/193/download/) are different predicates; this comparison is not a claim of priority.

The period no longer divides a known short integer. Take a public power of two $C\ge 8M^2$, the smallest such, and in the proof write $C/r=c+\alpha$, $c$ a nearest integer, $|\alpha|\le1/2$. The product of consecutive small primes $\ell$ exceeds $C+1$; let $L$ be the last one. Test $g^j=1$ for all positive $j\le 10^5 L$ in the constructor, dealing directly with small orders. Try the scale grid of [[quadratic-additive-factor-threshold-szk]] up to $2M$, plus a **single common** phase guess $v\in[-1/2,1/2]\cap (1/4096)\mathbb Z$. For each $\ell,b$ compare the two modular-power distributions on $[0,H)$ and $K+[0,H)$ with
\[
 H=\max(1,\lfloor P/(8\ell)\rfloor),\qquad K=\operatorname{nint}((C-(b+v)P)/\ell).
\]
There are guesses with $0\le r-P\le r/(4096L)$ and $|v-\alpha|\le1/8192$. For all rows at those guesses,
\[
 |K-(c-b)r/\ell|\le\tfrac12+ r/(8192\ell)+|b+v|(r-P)/\ell < H/100.
\]
As $g^x=g^y$ exactly when $r\mid x-y$, the unique close row for each $\ell$ is $b=c\bmod\ell$ and the other rows are disjoint before finite sampling error. The grid is polynomial in $\log M$, not in $M$. CRT gives $c$ and $d=\operatorname{nint}(C/c)=r$ since $|C/c-r|\le r^2/(2C-r)<1/2$.

Use the shared entropy threshold and seed-tagged SD composition of the dependency for all scales and phases. For every candidate require one match per $\ell$, a positive CRT value, $1\le d\le M$ and $g^d=1\bmod M$. Every verified candidate is a positive multiple of the true order; a good scale and phase give the order itself. Thus the minimum of the verified list equals $r$, not just a multiple, on every good seed. The minimum and any requested bit have logarithmic Boolean depth using parallel comparisons. For the modular-power check the reduction **precomputes** $g^{2^i}\bmod M$ in ordinary polynomial time. The combining circuit selects either this value or 1 for each bit of $d$, multiplies these polynomially many ordinary integers of polynomial total bit length and reduces once modulo $M$; uniform $\mathrm{TC}^0$ suffices. No general parallel modular-powering claim is needed. On bad seeds the final SD distance is still at most one. The argument applies to bits or any uniform NC¹ predicate of $r$, with $g$ handled as a public base. Invalid units can be assigned a fixed answer by a gcd in the constructor.

[Exact interval, phase-offset and order-verification controls](../checks/modular_order_phase_windows.py). The gap toward a classical order finder is deciding these overlapping versus disjoint power windows, not finding an auxiliary arithmetic object.

The alternative proof [[opaque-shor-period-bits-szk]] keeps this conclusion but needs neither modular arithmetic on labels nor the final powering check. Its two-input extension [[opaque-shor-log-bits-szk]] also reads the discrete logarithm.
