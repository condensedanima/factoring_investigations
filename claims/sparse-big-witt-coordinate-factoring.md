---
id: sparse-big-witt-coordinate-factoring
title: Two index-N big-Witt coordinates over a known prime-power base factor odd semiprimes
kind: theorem
status: proved
quantifier: "deterministic from two fixed degree-2 rational functions over Z/5^k for all distinct-prime semiprimes N = 3 mod 4; randomized over Z/2^k for all distinct odd semiprimes; plus all-N primitive necklace congruence"
assumes: []
depends_on: []
superseded_by: null
tags: ["Witt-vectors","p-adic-Hodge","Artin-Schreier","factoring","rational-functions"]
---

Write big-Witt coordinates $a_m$ and ghost components $g_j$ of $Z(T)=\prod_{m\ge 1}(1-a_m T^m)^{-1}\in 1+T\mathbb Z[[T]]$ via $T Z'(T)/Z(T)=\sum_{j\ge 1} g_j T^j$, $g_j=\sum_{d\mid j}d\,a_d^{j/d}$. For rational $Z(T)$ of polynomial degree, every ghost $g_N\bmod \ell^k$ is computable in polynomial time by binary matrix powering, whereas the sparse coordinate $a_N\bmod\ell^k$ is the unresolved oracle.

**1. Deterministic fixed-series reduction for all $N\equiv 3\pmod 4$.** Take the **fixed, $N$-independent** rational functions
$$Z(T)=\frac{1-3T}{(1-T)(1-2T)},\qquad Z(T)^6$$
over the known ring $S=\mathbb Z/5^k$ with $5^{k-1}>N$ ($k=O(\log N)$), stripping primes $\le\max(5,k)$. Its ghosts are $g_j=1+2^j-3^j$, so $g_1=a_1=0$. Modulo $5$, $g_p\equiv 0\pmod 5$ for $p\equiv 1\pmod 4$ and $g_q\equiv 2\pmod 5$ for $q\equiv 3\pmod 4$. Hence $5\mid a_p=g_p/p$ while $a_q=g_q/q$ is a $5$-adic unit. Since $q\ge k$, $a_p^q\equiv 0\pmod{5^k}$, so $U(Z):=g_N-N a_N(Z)\equiv q a_q^p\pmod{5^k}$ is a $5$-adic unit, and $U(Z^6)/U(Z)\equiv 6^p\pmod{5^k}$. Because $6$ generates $1+5\mathbb Z/5^k\mathbb Z$ of order $5^{k-1}>N$, a deterministic digit-by-digit $5$-adic discrete logarithm recovers $p$.

**2. Randomized reduction for all distinct odd semiprimes.** Take $k=\lceil\log_2 N\rceil+2$, choose a prime $e\in[2n+4,4n+8]$, sample a uniform monic irreducible $P\in\mathbb F_2[T]$ of degree $e$, lift $Q(T)=T^e P(1/T)$ to $\{0,1\}$ coefficients, and form $Z_\alpha(T)=(1+Q_1 T)/Q(T)\bmod 2^k$. Again $g_1=0$. Over $\mathbb F_{2^e}$, $g_p-g_q\equiv\operatorname{Tr}(\alpha^p+\alpha^q)\pmod 2$. Since $p,q$ are odd and distinct, $y^2+y=x^p+x^q$ is geometrically connected of genus $(\max(p,q)-1)/2$, so Hasse–Weil gives opposite parities of $(a_p,a_q)$ with probability $>3/8$. When $U(Z_\alpha)$ is odd (publicly verifiable), the even-base power vanishes mod $2^k$ and $U(Z_\alpha^5)/U(Z_\alpha)\equiv 5^s\pmod{2^k}$ recovers the cofactor $s$ of the odd-coordinate prime via $2$-adic discrete log.

**3. Euler-necklace all-$N$ congruence.** For $(1-bT)^{-1}=\prod_{m\ge 1}(1-T^m)^{-L_m(b)}$ ($mL_m(b)=\sum_{d\mid m}\mu(d)b^{m/d}$), setting $b=1+2^n$ gives $N L_N(1+2^n)\equiv 2^n\varphi(N)\pmod{2^{2n}}$ for **every** $N>1$, and for semiprimes $L_N(2)\bmod(2^h-1)$ over small odd primes $h=O(\log N)$ recovers $p+q$ by cyclic binary digits.

[Full proof and delta-ring/prismatic discussion](../log/2026-12-09-padic-hodge-attack.md#ordinary-big-witt-coordinates-over-a-known-auxiliary-prime); [dense peeling controls](../checks/padic_hodge_attack.py).
