---
id: root-normalized-fourier-intervals
title: A public cosine law simulates interval readout after normalization by a retained root
kind: theorem
status: proved
quantifier: "all distinct odd primes p,q, every unit square center with a retained root, every cyclic interval partition"
assumes: []
depends_on: []
superseded_by: null
tags: [fourier, quantum-measurement, square-roots, weak-simulation]
---

Let $N=pq$ and $w$ be a unit root at the chosen center. The experiment prepares its four-root superposition with unit phases $z_x$, applies the additive QFT, and bins $\kappa=2wK\bmod N$ in $m$ cyclic intervals. For the phase-free state the following sampler takes no factors and no center: propose uniform $\kappa$, accept with probability $(2+\cos(2\pi\kappa/N))/3$, report its bin. Its TV error is at most
\[
 m\left({1\over8\sqrt{N+1}}+{1\over\sqrt{1+4N}-1}\right).
\]
If phases are present and $z_0=z_w\bar z_{-w}$ is known, replace the cosine by $\Re(z_0 e_N(\kappa))$. The mean proposal count is $3/2$. This is worst-case over centers, phases, and prime balance. The preparer needs $w$ to realize the coordinate; it is not an algorithm for transforming an ordinary observation $(w^2,K)$ without a root.

Let $u$ be a nontrivial square root of one, in the proof only. Expanding the twelve off-diagonal pairs at normalized positions $\{\pm1/2,\pm u/2\}$ gives the public pair $\pm1$ of amplitude $1/2$ in the density relative to uniform. The other three real tones are $u$ (amplitude at most $1/2$) and $v_\pm=(1\pm u)/2$ (at most one each). A tone at $b$ sums over any interval to a complex number of absolute value $\le 1/|\sin(\pi b/N)|\le N/(2|b|_N)$, where $|b|_N$ is centered absolute value. For the involution $|u|_N^2-1\ge N$. For each nontrivial idempotent $v=v_\pm$, its centered representative satisfies $v(v-1)\ge N$, so $|v|_N\ge(\sqrt{1+4N}-1)/2$. Sum these three bounds per bin and divide by $2N$ for TV. The simulator only keeps the public tone; no frequency search or unknown constant is an input.

[[full-center-native-fourier-rounding]] uses a slope fixed across centers and averages its error over a center window; the experiment here uses a root-dependent slope and needs no averaging. [[rounded-signed-square-label-sampler]] measures a different, squared observable and does not require a retained root. [Detailed phase expansion, sharpness qualifications and corrected bound](../log/positive-circuit-sampler.md); [finite exact-spectrum and rounding controls](../checks/positive_circuit_sampler.py). No factoring claim follows from this simulation.
