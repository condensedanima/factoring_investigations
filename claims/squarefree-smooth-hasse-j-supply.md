---
id: squarefree-smooth-hasse-j-supply
title: Many elliptic invariants at primes in each dyadic shell have a smooth squarefree twist order
kind: lemma
status: audited
quantifier: "every sufficiently large real X; fixed integer C >= 16 or the stated quasipolynomial cutoff"
assumes: []
depends_on: []
superseded_by: null
tags: [elliptic-curves, smooth-numbers, prime-distribution]
---

Write $L=\log X$. Take $y=L^C$ with fixed integer $C\ge16$, or $y=\exp((\log L)^2)$. For $5X/4<p<8X/5$ prime, let $S_p$ be the nonspecial $j\in\mathbb F_p$ for which a curve of invariant $j$ has odd, squarefree, $y$-smooth order. Then
\[
 \sum_p |S_p|\ \ge\ X^{2-1/C-o(1)}\quad\hbox{or respectively}\quad X^{2-o(1)}.
\]
This is an aggregate, not a lower bound for every prime. The sets need not be computed. The elliptic-curve counting estimate below is due to Lenstra; the squarefree constraint is used in [[balanced-elliptic-address-factoring]] to read out a cardinality from one point.

**Supply of squarefree centers.** Put $g=\sqrt{y/L}$ and $k=\lfloor\log(X/g)/\log y\rfloor$. For each product $b$ of $k$ distinct primes from $(y/2,y]$, start with $P=1$ and multiply by successive primes $1\bmod4$ as long as $P\le X/(bg)$ remains true after the multiplication. The next prime is at most $4L$ for large $X$: the log product of all such primes up to $4L$ is $(2+o(1))L$. Thus $u=X/(bP)$ satisfies $g\le u<4Lg$. By the prime number theorem in the fixed class $3\bmod4$ there is a prime $r$ in $(5u/4,3u/2]$ in that class. All prime factors of $Pr$ are below $y/2$ since $Lg=o(y)$; $r$ is not among the factors of $P$. The resulting $m=bPr\in(5X/4,3X/2]$ is odd and squarefree, and its prime factors $>y/2$ recover $b$. With $Z=\pi(y)-\pi(y/2)\gg y/\log y$, the number of centers is at least $\binom Zk\ge(Z/k)^k$. Here $k\log y=(1-o(1))L$ and $\log(Z/k)\ge\log y-\log L-O(1)$. This gives $X^{1-1/C-o(1)}$ or $X^{1-o(1)}$ distinct centers, respectively.

**Primes adjacent to centers.** Outside $O(X^{0.88})$ integer exceptions $m$ in the shell, $(m,m+\sqrt m-3]$ contains $\gg\sqrt X/\log X$ primes. Here is the power saving used. In the notation of [Gafni–Tao, Definition 1.1 and Theorem 1.2, (1.8)](https://arxiv.org/pdf/2505.24017#page=4), use the continuous classical upper bound for the zero-density exponent $A(\sigma)$: $1/(1-\sigma)$ for $0\le\sigma\le1/2$, Ingham's $3/(2-\sigma)$ up to $3/4$, and Huxley's $3/(3\sigma-1)$ thereafter. The bound is at most $12/5$, and is $\ge2$ only for $1/2\le\sigma\le5/6$. At $\theta=1/2$, (1.8) consequently gives $\mu(1/2)\le1-(1/6)(2-6/5)=13/15<0.88$. In particular the real exceptional measure for a fixed relative deficit of $1/2$ is $O(X^{0.88})$. Varying the start from integer $m$ to $x\in[m,m+1)$ and replacing the right endpoint $m+\sqrt m-3$ by $x+\sqrt x$ changes the Mangoldt sum by $O(\log X)$. Prime powers of exponent $\ge2$ in this interval contribute $O(\log^2 X)$: there are $O(\log X)$ exponents and at most a constant number of bases for each by their spacing. Thus a prime-poor integer interval forces the whole unit interval of real starts into the exceptional set, with slack in the choice of the implied prime lower bound. This does not assume a prime in *every* Hasse interval. Since $1-1/C\ge15/16>0.88$, the exceptions do not change the center-count exponent.

**Pass to curves.** For each retained $(m,p)$, $0<p+1-m<\sqrt p$. Write $T_p$ for the distinct orders obtained at $p$. The preceding paragraphs give $\sum_p|T_p|\ge X^{3/2-1/C-o(1)}$ or $X^{3/2-o(1)}$. [Lenstra, *Factoring integers with elliptic curves*, Proposition (1.9)(b)](https://pages.cs.wisc.edu/~cs812-1/Lenstra1987.pdf#page=10) bounds the weighted number of $\mathbb F_p$-isomorphism classes with orders in $T_p$ below by $c(|T_p|-2)\sqrt p/\log p$. The weight is $1/|\operatorname{Aut}_{\mathbb F_p}E|$. A nonspecial $j$ accounts for at most two classes; the two special invariants account for at most ten classes together when $p>3$. We may subtract $O(1)$ per prime for the latter and $O(X^{3/2})$ overall for Lenstra's two excluded traces per prime. Multiplication of the incidence lower bound by $\gg\sqrt X/\log X$ now proves the assertion. No Siegel-zero assumption or elliptic smoothness heuristic enters it.
