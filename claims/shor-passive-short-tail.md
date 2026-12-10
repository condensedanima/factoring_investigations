---
id: shor-passive-short-tail
title: A growing-dimensional LLL decoder needs only a square-root-length tail after uniform Shor bits
kind: theorem
status: proved
quantifier: "every odd order r>1, every modular base of that order; polynomially many public scales when r is unknown"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, Seifert, LLL, simultaneous-approximation, weak-simulation]
---

Let $h=\lfloor\log_2 r\rfloor$ for an odd order $r>1$. From $d=\max(8,\lceil\sqrt{2(h+1)}\rceil)$ independent ordinary dyadic Shor samples at a window of $h+\sqrt{2h}+O(\log(h+2))$ bits, polynomial-time LLL returns a verified positive multiple of $r$ with probability at least $9/10$. In each sample the low $h$ bits are exactly independent fair bits. A classical simulator need only reproduce their joint law with the remaining $O(\sqrt h+\log(h+2))$ bits; for passive samples this does **not** require prescribed-prefix queries. No conditional tail sampler is constructed. The use of several short registers is [Seifert's tradeoff](../papers/short-register-order-recovery.md); compare [[long-shor-prefix-recovery]] for fixed dimension and high-bit truncation. We give the growing-dimension guarantee and low-bit simulation explicitly, without a lattice-distribution conjecture or novelty claim about short registers.

**Parameters.** Set $D=2^{h+1}$, $B=64d$, $A=2^{\lceil d/2\rceil}(1+dB)$, choose the smallest dyadic $E$ satisfying $E^d\ge64 A D$, and take the least dyadic $Q\ge8 A D(1+B)E$. Then $\log_2 Q=h+d/2+h/d+O(\log(d+2))$. These deliberately loose constants keep the estimates uniform. Unknown $h$ can be tried over all input bit positions, testing any returned multiple by powering. For a general base, first remove its 2-part by raising it to $2^n$ as in [[shor-first-informative-coin]].

Write $P_{r,Q}(y)=Q^{-2}\sum_{u,v<Q}[r\mid u-v]e_Q((u-v)y)$ for $u,v\ge0$. Summing over $y=x\bmod H$ for $H=2^h$ kills all lags except multiples of $Q/H$. Since $r$ is odd and $H\le r$, the only surviving common multiple with absolute value $<Q$ is zero. Thus $y\bmod H$ is exactly uniform. No independence from the high bits is implied.

**Recovery.** Equivalently draw independent uniform $s_i\bmod r$ and measure a phase $s_i/r$ on the $Q$-grid. The conditional mass at circular distance $z>0$ cells from $Qs_i/r$ is at most $1/(4z^2)$ by the geometric sum, so all $d$ observations $y_i$ lie within $B$ cells of their centers except with probability $\le 2d/(B-1)$. Form the lattice of vectors $(t,t y_1-Qk_1,\dots,t y_d-Qk_d)$ for integer $t,k_i$. On this event the vector with $t=r$ and centered coordinates has norm at most $r(1+dB)$. The first vector of a standard $3/4$-LLL reduced basis has norm at most $2^{d/2}\lambda_1$ in this $(d+1)$-dimensional lattice. Its norm is therefore $<AD<Q$. Its first coordinate cannot vanish since nonzero lattice vectors with $t=0$ have norm at least $Q$.

If this vector had $r\nmid t$, then $0<|t|<AD$ and $\|t s_i/r\|_{\mathbb R/\mathbb Z}\le\epsilon:=AD(1+B)/Q\le1/(8E)$ for all $i$. Set $m=r/\gcd(r,t)\ge2$. When $m<1/(2\epsilon)$ this forces $m\mid s_i$ for all $i$; the probability that this happens for *any* such $m$ is at most $\sum_{m\ge2}m^{-d}<1/100$. Otherwise the fraction of the denominator-$m$ grid within $\epsilon$ of zero is at most $2\epsilon+1/m\le4\epsilon$. Union over the fewer than $2AD$ possible $t$ bounds this failure by $2AD(4\epsilon)^d\le1/32$. These estimates are unconditional on the observation errors, so they add to the earlier tail bound. The total is below $1/10$. Use the absolute first coordinate and verify it by modular powering. The dimensions and input bit lengths of LLL are polynomial. Independent sample laws each within $1/(10d)$ total variation still give constant success by coupling.

**What this excludes.** Filling the remaining bits independently at random instead would make the entire label uniform. The $B'$-cell neighborhoods of the $r$ phase centers have true mass $\ge1-2/(B'-1)$ and uniform mass $\le(2B'+1)r/Q$. Taking $B'\asymp\sqrt{Q/r}$ shows their distance tends to one in this regime. A short tail describes the output, not the complexity of its conditional work state.

[Reproducible finite grid, passive decoding and wrong-tail controls](../checks/shor_passive_tail.py).
