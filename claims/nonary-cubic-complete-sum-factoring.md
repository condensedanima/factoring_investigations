---
id: nonary-cubic-complete-sum-factoring
title: One exact untwisted complete exponential sum modulo N factors the complementary smooth nonary cubic
kind: lemma
status: proved
quantifier: "complementary smooth nonary cubics F of smooth-cubic-point-search-factoring on distinct odd semiprimes N=sr"
assumes: []
depends_on: ["smooth-cubic-point-search-factoring"]
superseded_by: null
tags: ["cubic-hypersurfaces","exponential-sums","factoring"]
---

For the smooth nine-variable cubic $F(X,Y,Z)=\operatorname{Nm}_K(X)-N\operatorname{Nm}_L(Y)-N^2\operatorname{Nm}_L(Z)+N^3 H$ of [[smooth-cubic-point-search-factoring]] and any $a$ coprime to $N$, the complete prime exponential sums at zero twist are
$$\sum_{z\bmod p} e_p(aF(z))=p^6\begin{cases}-p(p+1),&p=r,\\ p(2p-1),&p=s,\end{cases}$$
of order $\Theta(p^8)$ rather than Deligne's smooth-leading-form scale $O(p^{9/2})$. By CRT multiplicativity,
$$T=\sum_{z\bmod N} e_N(aF(z))=-N^7(r+1)(2s-1).$$
Setting $d=-T/N^7-2N+1=2s-r$ recovers $s$ and $r$ immediately from the integer square root solving $2s^2-ds-N=0$. Likewise the exact count of ternary $\operatorname{Nm}_K(X)\equiv 0\pmod N$ zeros is $3s^2-3s+1$, which also recovers $s$.

At prime powers $p^h$ ($1\le h\le 3$, where $N^3 H$ is invisible), the normalized count is exactly $p^{-8h}\#\{F=0\bmod p^h\}=1+\sum_{m=1}^h\varphi(p^m)J_m^K J_{m-1}^L J_{m-2}^L$, where $J_m^{\mathrm{split}}=p^{-m}(1+m(1-p^{-1}))$ and $J_m^{\mathrm{inert}}=p^{-3\lceil m/3\rceil}-\mathbf 1_{m\equiv 1\,(3)}(1-p^{-3})p^{-(m-1)}/(p-1)$ ($J_m=1$ for $m\le 0$). The [source note](../log/2026-12-09-nine-var-smooth-cubic-points.md#what-the-bad-primes-actually-contribute) also derives explicit local primitive density lower bounds $\sigma_s^*\ge 3(1-1/s)^2$, $\sigma_r^*\ge 3r^{-2}(1-1/r)^2$, and the gradient-resultant precision cutoff $m\ge 2v_p(R_F)+1$.

[Full derivation](../log/2026-12-09-nine-var-smooth-cubic-points.md#exact-prime-and-low-prime-power-sums); [exact checks](../checks/nine_var_smooth_cubic_points.py).
