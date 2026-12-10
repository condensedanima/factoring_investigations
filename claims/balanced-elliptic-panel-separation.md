---
id: balanced-elliptic-panel-separation
title: The balanced curve-address count survives joint neighboring-order and close-ratio exclusions
kind: theorem
status: audited
quantifier: "every sufficiently large real X, for the two algorithms of the balanced elliptic address theorem"
assumes: []
depends_on: [balanced-elliptic-address-factoring]
superseded_by: null
tags: [factoring, balanced-semiprimes, exponent-panels, elliptic-curves]
---

Both counts in [[balanced-elliptic-address-factoring]], with the same per-input probability, hold even with the following simultaneous restrictions. Write $L=\log X$, $N=pq$. For **each** $w\in\{p-1,p+1,q-1,q+1\}$,
\[
 \prod_{\substack{l\mid w,\ l\ {\rm prime},\ l>L^4\\ l\nmid N^{2j}-1\ {\rm for\ every}\ 1\le j\le L}}l > X^{1/4}.
\]
Consequently even the **combined** panel $N^j\pm1$, $1\le j\le L$, supplemented by all primes up to $L^4$, misses index $>X^{1/4}$ in each order, regardless of the multiplicities used in its exponent. Moreover $|ip-jq|\ge X^{3/4}$ for every $1\le i,j\le X^{1/8}$. These conditions rule out specific order-coverage and close-ratio explanations, not arbitrary ECM, continued-fraction relations, or generic factoring algorithms.

**Bad-pair upper bound.** It is enough to discard $X^{23/12+o(1)}$ products among all $X<p,q<2X$: $23/12<2-1/16$. Fix one neighbor $w$ of $p$ and put $B=L^4$. Factor $w=a v$ with $a$ $B$-smooth and $v$ supported on primes $>B$. For $z\ge1$, Rankin's inequality at $s=3/4$ gives $\Psi(z,B)\le z^{3/4}X^{o(1)}$, since $\log\prod_{l\le B}(1-l^{-3/4})^{-1}=O(B^{1/4}/\log B)=o(L)$ by partial summation over primes. Thus $v\le X^{2/3}$ occurs for at most
\[
 \sum_{v\le X^{2/3}}\Psi(3X/v,B)\le X^{3/4+o(1)} X^{1/6}=X^{11/12+o(1)}
\]
values of $w$. The number with a square divisor $d^2>X^{1/6}$ is $\ll \sum_{d>X^{1/12}}3X/d^2\ll X^{11/12}$. Discard these cases, each with $O(X)$ possible partners. For the remaining $w$, $v/\operatorname{rad}(v)$ divides the largest square dividing $w$, hence $R=\operatorname{rad}(v)>X^{1/2}$.

If the assertion fails for $w$, the product $u$ of primes of $R$ captured by some panel member exceeds $X^{1/4}$. For each prime $l\mid u$ we have $p\equiv\pm1\bmod l$, hence $q^{2j}=1\bmod l$ for at least one $1\le j\le L$. There are at most $\sum_{j\le L}2j=O(L^2)$ allowable residues for $q\bmod l$. By CRT the number of admissible classes modulo $u$ is at most $O(L^2)^{\omega(u)}\le u^{1/2+o(1)}$, since each $l>L^4$. Each fixed $u\mid w$ therefore costs $O((1+X/u)u^{1/2+o(1)})\le X^{7/8+o(1)}$ partners (use $u\le3X$). Sum over at most $X^{o(1)}$ divisors of $w$ and $O(X)$ choices of $w$; the same argument applies with $p,q$ reversed. This proves the panel exclusion, including the case in which different panel exponents capture different prime factors.

For the ratio condition set $K=X^{1/8}$. At each fixed $p$ and $j\le K$, balance restricts the numerator $i$ of a bad ratio to $O(j)$ values. Each interval for $q$ contains $O(1+X^{3/4}/j)$ integers. Across $p$ this costs $O(X(K^2+KX^{3/4}))=O(X^{15/8})$. Subtract the two bounds from the lower bound on the elliptic family. No independence assumption about the addressed curves or either prime's neighbors is needed.

In fact a successful generator trial in the separated shell of the main theorem must already split during scalar arithmetic: by Hasse the order of a curve at $q$ is strictly between $m$ and $2m$ for sufficiently large $X$, where $m$ is the good curve order at $p$. It cannot contain a point of order $m$. The lattice rescue in the main proof is useful for other balanced ratios, not needed to get the count on this shell. [Explicit equal-order rescue outside this separated shell](../checks/smooth_curve_cardinality_readout.py).
