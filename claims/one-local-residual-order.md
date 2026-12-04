---
id: one-local-residual-order
title: One bounded local residual order suffices for a factor or a global period multiple
kind: lemma
status: proved
quantifier: "every composite N, unit a modulo N, supplied positive integer M and positive integer K with the stated one-prime promise"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, local-orders, order-finding, partial-relations]
---

# One bounded local residual order suffices for a factor or a global period multiple

Suppose **some** prime divisor $p\mid N$ satisfies $\operatorname{ord}_p(a^M)\le K$. Neither $p$ nor any order is given. Deterministically return a proper divisor of $N$ or a positive $t\le\lceil\sqrt K\rceil^2$ with $a^{Mt}=1\pmod N$. The cost is $\widetilde O((\operatorname{bitlength}(M)+\sqrt K)\operatorname{poly}(\log N,\log(2K)))$ bit operations. Only the supplied $M$ and the short multiplier $t$ are needed; no lcm through $K$ is written. The return is not necessarily the exact period, nor does a common annihilator alone factor $N$.

**Proof.** Compute $b=a^M\bmod N$, $m=\lceil\sqrt K\rceil$, the powers $b^j$ for $0\le j<m$, and $b^{im}$ for $1\le i\le m$. The intervals $im-j$, $0\le j<m$, partition $[1,m^2]$. Build the monic polynomial $F(X)=\prod_{j=0}^{m-1}(X-b^j)$ over $\mathbb Z/N\mathbb Z$ and evaluate it at the $m$ giant steps. These product and remainder trees require only monic division, valid over this ring even with repeated or noninvertibly separated evaluation points. Polynomial multiplication of degree $m$ modulo $N$ costs $\widetilde O(m(\log N+\log(2m)))$ bit operations, for example by packing nonnegative representatives with enough bits per convolution coefficient. Fast monic remaindering uses reciprocal series with unit constant coefficient. Thus building the trees and testing the $m$ gcds fits the stated time.

For the row containing $\operatorname{ord}_p(b)$ at least one difference $b^{im}-b^j$ vanishes modulo $p$. Consequently some $g_i=\gcd(F(b^{im}),N)>1$. If $g_i<N$, return it. If $g_i=N$, scan just this row: at least one constituent difference has gcd $>1$ with $N$. A proper gcd suffices; gcd equal to $N$ means actual equality modulo $N$, hence $b^{im-j}=1$ since $b$ is a unit. This covers repeated prime powers and the case where different factors divide different differences; it never infers that a zero product over the ring has a zero constituent. The $m$ additional gcds do not change the bound. This is the usual baby-step/giant-step product-tree technique, not a sub-square-root order search.

**Use with Cogentic before index saturation.** Suppose the certified dyadic primes of [Lemma 11.1](../papers/cogentic-deterministic.pdf#page=55) are supplied, with $M_*$ annihilating all of them mod $N$, and $P^-(N)>K_{\rm idx}$. For $p=P^-(N)\le\sqrt N$ let $G$ be the subgroup they generate in $\mathbb F_p^\times$. The manuscript's multiset count gives $[\mathbb F_p^\times:G]<B(6L)^k$ with $L=\ln N$ and $k=\lfloor\ln(p-1)/\ln B\rfloor\le L/(2\ln B)$. The order of $a^{M_*}$ at $p$ divides this index for **every** unit $a$, because $|G|\mid M_*$. Thus a computable ceiling for $B(6L)^{L/(2\ln B)}$ serves as $K$. For example, with the source's integers $n=\lfloor\log_2N\rfloor$, $L_0$, $e_B=\log_2 B$, use $K=B2^{\lceil(n+1)\lceil\log_2(6L_0)\rceil/(2e_B)\rceil}$. Then $\ln\sqrt K=(1/(4\ln2)+o(1))L^{.64}\ln L$ on the printed schedule. This is the cost scale of the search **for one requested base**, not a smaller exponent for the entire factorer. See [[cogentic-index-saturation-floor]] for the original cutoff and [[partial-relations-primary-split]] for an alternative when integer relation rows, rather than a one-prime order bound, are supplied.
