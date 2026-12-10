---
id: rankin-incomplete-crt-degree-lower-bound
title: Rankin-trick matching lower bound for plain incomplete-CRT list decoding
kind: obstruction
status: proved
quantifier: "every binary integer length n = ceil(log_2(2N)), every polynomial target-modulus cap L = n^C (fixed C >= 1), and every cyclic-character degree cap Y = (log n)^(1 + o(1))"
assumes: []
depends_on: ["polylog-degree-congruence-and-conic-factoring"]
superseded_by: null
tags: ["incomplete-CRT", "Rankin-bound", "smooth-divisors", "degree-lower-bound", "factoring"]
---

Consider the plain first-order CRT polynomial-interpolation certificate of `[[polylog-degree-congruence-and-conic-factoring]]`, even allowing **adaptive** selection of prime moduli $\ell \le L = n^C$ ($C \ge 1$ fixed) and all cyclic subgroup projections of order at most $Y$ at every target prime $\ell$.

For lattice dimension $d + 1$, the exact index contribution of $\ell$ is $\ell^{\min(a_\ell, d + 1)}$. Even using the optimal column scaling $N^j$ and dropping all positive LLL and evaluation losses, [the full determinant derivation](../log/2026-12-09-global-split-invariants.md#why-stopping-at-constant-degree-takes-another-idea) shows that for $d \ge 1$ the **harmonic determinant budget** on an interval of size $\Theta(N)$ must satisfy
$$\sum_{\ell \le L} \frac{\log \ell}{a_\ell} \;=\; \Omega(n)$$
(specifically, $\sum_{\ell \le L} \frac{\log \ell}{a_\ell}$ must supply $\Omega(n)$ before the factor $(d+1)/4$, whereas the Shannon entropy sum $\sum_{\ell \le L} \log g_\ell$ is *not* what enters the LLL determinant: even $r = 2$ at every odd prime gives $\sum \log 2 \asymp \pi(L) \gg n$ without producing a short lattice vector!).

Writing $g_\ell = \sum_{b \mid M,\, b \mid \ell - 1} \varphi(b)$ and $\ell - 1 = b h$ (dropping the primality condition on $\ell$) bounds this harmonic determinant budget by
$$\sum_{\ell \le L} \frac{\log \ell}{a_\ell} \;=\; \sum_{\ell \le L} \frac{g_\ell \log \ell}{\ell - 1} \;\le\; (\log L)(1 + \log L) \sum_{\substack{b \le L \\ b \mid M}} \frac{\varphi(b)}{b} \;\le\; (\log L)(1 + \log L)\,\Psi(L, Y),$$
where $\Psi(L, Y)$ counts $Y$-smooth positive integers up to $L$. By Rankin's bound $\Psi(L, Y) \le L^\sigma \prod_{r \le Y} (1 - r^{-\sigma})^{-1}$ (for any fixed $0 < \sigma < 1$, whose log Euler product is $O_\sigma(Y^{1-\sigma}) = o(\log n)$ when $Y = (\log n)^{1 + o(1)}$; letting $\sigma \to 0^+$):
- Whenever $Y = (\log n)^{1 + o(1)}$ (in particular for any constant cap $Y = O(1)$ or $Y = O(\log n)$), $\Psi(L, Y) = n^{o(1)}$, so $\sum_{\ell \le L} (\log \ell)/a_\ell = n^{o(1)} \ll n$, strictly ruling out the plain first-order CRT interpolation certificate.
- For fixed $K > 2$ and $Y = (\log n)^c$ ($c > 1$), $\Psi(n^K, (\log n)^c) \le n^{K(1 - 1/c) + o(1)}$, matching the $O_\varepsilon((\log\log N)^{1+\varepsilon})$ exponent threshold of `[[polylog-degree-congruence-and-conic-factoring]]`.

This obstruction is uniform over all (even adaptively chosen) subsets of polynomially bounded prime moduli $\ell \le n^C$ for the first-order coefficient-lattice determinant certificate on an interval of size $\Theta(N)$. It does **not** rule out non-CRT decoders, specially short actual lattice vectors, exploiting $N$ to narrow the candidate interval or lists, or non-abelian bounded-degree splitting polynomials.

[Full derivation](../log/2026-12-09-global-split-invariants.md#why-stopping-at-constant-degree-takes-another-idea); [Standalone verification of harmonic divisor expansion across four degree caps](../checks/global_split_invariants.py).
