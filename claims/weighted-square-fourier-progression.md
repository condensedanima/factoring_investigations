---
id: weighted-square-fourier-progression
title: Balanced square-root Fourier progressions admit a classical five-eighths length algorithm without a root
kind: theorem
status: proved
quantifier: "every prescribed unit square on every balanced odd distinct semiprime, every unit stride, modulation, start and computable unit phase"
assumes: []
depends_on: [weighted-hidden-crt-small-roots, prescribed-square-progression-fourier-sampling]
superseded_by: null
tags: [classical-simulation, fourier, lattices, coherent-interference]
---

Let $a$ be any prescribed unit square modulo $N=pq$, $p<q\le2p$, and prepare in the quantum experiment the equal superposition of its four roots with arbitrary public unit phases $z(s)$. The classical algorithm is given **neither a root nor the factors**. Let $D(k)=\tfrac14|\sum_{s^2=a} z(s)e_N(ks)|^2$, the Fourier outcome density relative to uniform. For all $1\le L\le N$, unit $d$, start $k_0$ and modulation $v$, approximate
\[
 L^{-1}\sum_{j=0}^{L-1}D(k_0+dj)e_N(-vj)
\]
to additive $\epsilon$ in $(1+N^{5/8}/(L\epsilon))\operatorname{poly}(\log N,\log(1/\epsilon),\text{phase cost})$ expected time (bounded-error polynomial time on truncating the prime-field root routines). [[prescribed-square-progression-fourier-sampling]] gives $2/3$ without a root or a balance guarantee. These are *normalized* local means even when the whole cell has exponentially small mass. With $v=0$ one can sample the ordinary readout $K\bmod m$ for any prescribed $m\le N^{3/8}\operatorname{poly}(\log N)$ to inverse-polynomial TV error in polynomial time. The input guarantee is uniform over $a$, not an average over conveniently chosen centers.

Write $U(t)=L^{-1}\sum_{j<L}e_N(jt)$. In the pair expansion $x=d(s-s')$ has multiplier $U(x-v)$ and $|U(t)|\le N/(2L|t|_N)$ off zero. Keep the arc $|x-v|_N\le T=\lceil3N/(L\epsilon)\rceil$ (or the full ring). The twelve off-diagonal terms have total absolute prefactor at most three, so omission costs at most $\epsilon/2$. Count diagonal terms as $U(-v)$. For a unit $x$, $(s-s')(s+s')=0$ forces $s'=-s$; enumerate $x^2=4d^2 a\bmod N$ in the arc with the monic quadratic algorithm and set $s=x/(2d)$. For nonzero nonunit $x$, one prime divides $x$ and the complementary prime divides $x^2-4d^2a$. Conversely any such simultaneous solution yields a proper factor by $\gcd(x,N)$ since $4d^2a$ is a unit. [[weighted-hidden-crt-small-roots]] lists these solutions at radius $N^{3/8}$ in either ordering. If one occurs, factor and compute all sixteen terms exactly apart from requested phase precision. If none occurs, diagonal plus the retained globally opposite root pairs are sufficient. There is no presumed factor-providing event in the runtime.

Each geometric kernel uses a constant number of exponential evaluations; for nonzero $t$, $|1-e_N(t)|\gg1/N$, so $O(\log N+\log(1/\epsilon))$ bits plus the phase-oracle precision suffice. Quadratic arc costs at most $O(1+T/N^{1/2})$ cells, mixed arc $O(1+T/N^{3/8})$. To sample $K\bmod m$, propose uniform $k$ and its residue cell. Approximate the cell's mean density, clip to $[0,4]$, accept with that estimate divided by four; exact mean acceptance is $1/4$. An error $\xi$ in each mean costs at most $\xi/(1-\xi)$ TV, with room for coin rounding. If $\gcd(m,N)>1$ is proper, one already has the factors. The sampler returns a genuine draw of the approximate readout. It does not give an individual fine-grained Fourier amplitude.

An additional shortcut applies to the unmodulated case only. Any nonzero mixed $x$ has $|x|_N\ge p\ge\sqrt{N/2}$. If $T<\sqrt{N/2}$, skip the mixed search altogether. Thus $L\ge 6\sqrt N/\epsilon$ suffices for polynomial time with only quadratic cells; for fixed accuracy this gives output modulus of order $\sqrt N$. The five-eighths statement above also handles arbitrary modulation at which that gap around zero need not exist.

[Factor-free progression and sampler](../checks/weighted_fourier_progression.py), [phased, mixed, negative and wrapped controls](../checks/weighted_hidden_crt_controls.py).
