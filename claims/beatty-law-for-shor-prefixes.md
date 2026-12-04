---
id: beatty-law-for-shor-prefixes
title: The ordinary Shor prefix law is close to a rational Beatty distribution even when the order does not divide the Fourier length
kind: lemma
status: proved
quantifier: "every unit of order r, Q>=r, and every positive T dividing Q; no divisibility of Q by r"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, Fourier-sampling, period-finding, Beatty-sequences, precision-threshold]
---

Let $B=\lfloor TJ/Q\rfloor$ for the ordinary long-window Shor index $J$, $T\mid Q$. If $h$ is uniform in $\{0,\ldots,r-1\}$, define $B_*=\lfloor Th/r\rfloor$, $m=r/\gcd(r,T)$, and $H_0=0$, $H_j=\sum_{v=1}^j1/v$. Then

$$d_{\mathrm{TV}}(B,B_*)\le \min\{1,\;8(T/Q)H_{\lfloor m/2\rfloor}\}.$$

In particular at $T\asymp r$, $Q\ge r^2$, the error is $O((\log r)/r)$ **even if $r\nmid Q$**. Let $\rho=r\bmod T$. The exact distance of $B_*$ from uniform on $T$ labels is $\rho(T-\rho)/(rT)$; hence the actual marginal has that distance up to the displayed additive error. When $r\mid Q$ the laws agree exactly at all resolutions. If $T\mid r$, $B$ is exactly uniform, even when $r\nmid Q$; an independent exact periodicity argument is given below. The comparison is for the index alone, not automatic independence of augmented Fourier work registers. It describes the target distribution without supplying a way to sample unknown $r$.

**Boundary leakage.** The exact index experiment samples uniform $h$ followed by $j$ with probability $|Q^{-1}\sum_{a<Q}e^{2\pi ia(j/Q-h/r)}|^2$; this is just the partial trace, as in [[long-shor-prefix-recovery]]. Couple $B$ and $B_*$ using this same $h$. If $m\mid h$, the center $Qh/r$ is an integer bin boundary because $T\mid Q$. The conditional Fourier label is then *exactly the center*, with no ambiguity at the boundary. Otherwise its circular distance to the nearest boundary is $w=(Q/T)\|Th/r\|$. The conditional probability of landing in another bin is at most $4/w$ by the elementary squared-Dirichlet tail ($|D_h(j)|^2\le1/(4\operatorname{dist}(j,Qh/r)^2)$ away from the center; use 1 for $w<2$). The fractional part of $Th/r$ is uniform on the grid with denominator $m$, so summing over its positive distances gives at most $(4T/Q)m^{-1}\,2\sum_{v\le m/2}m/v$, as claimed. The ideal mass of label $b$ is $(\lceil(b+1)r/T\rceil-\lceil br/T\rceil)/r$: precisely $\rho$ bins receive the upper count and the others receive the lower count. This proves the TV formula. For any subsequent work measurement the coherent comparison of [[rounded-long-period-shor-sampler]] also compares its real transcript to the ideal binned-phase/conditional-work transcript with error at most $\sqrt{16(T/Q)H_{\lfloor m/2\rfloor}}+r/(2Q)$.

**Exact symmetry.** The Fourier expansion of the fine index probability in the $j$ variable only has terms $e^{2\pi i Dj/Q}$ with $r\mid D$: the work basis vectors for exponents $a,a'$ coincide exactly if $r\mid a-a'$. Thus shifting $j$ by $Q/\gcd(r,T)$ leaves the law invariant, giving bin period $T/\gcd(r,T)$. This part even survives arbitrary per-exponent phases; the Beatty comparison above uses ordinary unphased Shor. In particular when $T\mid r$ the period in bins is one. Periodicity is not an algorithm to compute the gcd, and no computational or sample-complexity lower bound is asserted. [Finite checks including exactly aligned centers and noncommensurate grids](../checks/shor_prefix_decoding.py).