---
id: rounded-orbit-fourier-sampler
title: Uniform classical sampling of the rounded joint Fourier law of a modular-power graph
kind: theorem
status: audited
quantifier: "every distinct odd semiprime N=pq, unit g, 1<=A<=ord_N(g), arbitrary phase per exponent and every cyclic interval of K index frequencies"
assumes: []
depends_on: []
superseded_by: null
tags: [quantum-simulation, modular-orbits, Fourier-sampling, CRT, information-loss]
---

For $y_a=g^a\bmod N$, prepare the [short-log work graph](quadratic-work-register-erasure.md) $A^{-1/2}\sum_{a=0}^{A-1}u_a|a,y_a,y_a^2\rangle$, $|u_a|=1$, and apply the three additive QFTs. Write $(J,S,V)$ for its outcome, $z=(s,v)$ and $e_m(t)=e^{2\pi i t/m}$. The work readouts $S,V$ are independent uniform: sum over the full index Fourier basis. For **each** cyclic interval $I$ of $K$ consecutive labels in $\mathbb Z/A$,

$$\mathbb E_z\left|\frac{\Pr[J\in I\mid z]}{K/A}-1\right|^2\le \frac{24}{K}.$$

Consequently for any fixed partition into consecutive bins of size at least $K$, independent uniform $(J',S',V')$ followed by the **same** binning is within $\sqrt{6/K}$ total variation of the joint experiment. An efficient classical sampler needs neither the factors nor the order. For $A$ a power of two, dropping just $\lceil\log_2(6/\epsilon^2)\rceil$ *least significant* index bits suffices, retaining both work readouts in full. If the number to drop exceeds $\log_2 A$, the work-only law is exactly uniform. This is ordinary fixed rounding, not random hashing. The result concerns the graph measurement, not the extra interfering control bit or Shor's long, repeated period window.

**Proof.** Let $r_p,r_q$ be the two local orders, $r=\operatorname{lcm}(r_p,r_q)\ge A$. Set $\beta(l)=K^{-1}\sum_{j\in I}e_A(jl)$. The relative deviation is

$$ A^{-1}\sum_{a\ne b}u_a\bar u_b\,\beta(a-b)\,e_N\big(s(y_a-y_b)+v(y_a^2-y_b^2)\big). $$

Orthogonality in $s,v$ groups the ordered pairs by their two differences. Crucially a fixed pair of differences determines $y_a/y_b$ at *both* primes, even if its first coordinate is a nonunit. Locally, if $y_a-y_b=0$, the ratio is one. Otherwise division of the second difference by the first gives $y_a+y_b$, determining the ordered pair. Thus all lags in a group agree modulo $r$. In $[-A+1,A-1]$ a group has at most one positive and one negative lag. Bound the squared grouped sum by twice the sum of its two squared parts. For fixed positive lag $l$ there are $A-l$ pairs. Equality of their first differences requires $g^{b-b'}=1$ at each prime where $g^l\ne1$. If $r_l$ is the lcm of the orders at those primes, each first difference occurs at most $1+(A-l)/r_l$ times. Negative lags have the same counts. Taking absolute values of the phases gives the upper bound

$$\frac{4}{A^2}\sum_{l=1}^{A-1}|\beta(l)|^2(A-l)\big(1+(A-l)/r_l\big).$$

By Parseval $\sum_{l\bmod A}|\beta(l)|^2=A/K$. Thus the terms from 1 cost at most $4/K$, and those with both primes active ($r_l=r\ge A$) cost another $4/K$. If $r_p\mid l$, just $q$ is active. The geometric-series estimate gives

$$(1-l/A)|\beta(l)|\le\min(1,A/(Kl)),\quad 0<l<A,$$

using $|\sin(\pi l/A)|\ge 2\min(l,A-l)/A$ and keeping the triangular factor near $A$. The contribution is at most $(4/r_q)\sum_{h\ge1}\min(1,(A/(Kr_p h))^2)\le 8A/(K r_p r_q)\le8/K$ by comparison with the integral from zero. Interchanging $p,q$ costs another $8/K$. Both primes cannot be inactive: $0<l<A\le r$. Summing the four bounds gives 24. Multiply each bin's relative $L^1$ error by $|I|/(2A)$ and sum to obtain TV.

**Sharp mean-square scale.** If $A\le\min(r_p,r_q)$, the ordered-pair difference is unique for every $a\ne b$. Parseval then gives the exact relative variance $1/K-1/A$ for **any** $K$-element subset (not just an interval) and every choice of phases. This shows the order of the mean-square bound, not a TV lower bound. [[public-windows-for-rounded-orbit-sampling]] removes the order promise from a bare-$N$ experiment. [Finite QFT checks](../checks/rounded_orbit_fourier.py).