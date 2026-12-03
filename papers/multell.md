# Dąbrowski, Pomykała and Shparlinski: On oracle factoring of integers

Andrzej Dąbrowski, Jacek Pomykała and Igor E. Shparlinski, [arXiv:1912.00345v4](https://arxiv.org/abs/1912.00345v4) · [PDF](multell.pdf).

Definition 1.1 gives a `MultEll(N,B,M)` oracle. On squarefree $m\le N$ it supplies bounded positive multiples of products of local curve orders for the allowed $b\le B$ with $\gcd(b,m)=1$. On nonsquarefree inputs it returns an error, which is itself information (Remark 1.5). The curves are $E_b:y^2=x(x^2-b)$. Theorem 1.2 gives deterministic polylogarithmic time outside at most $N/(\log N)^\delta$ exceptions, for fixed $0<\delta<1/4$, $2<\gamma<2+(\sqrt{257}-15)/16$, $B=\lfloor(\log N)^\gamma\rfloor$, $M=N^{O(1)}$, **given** this oracle.

This route needs only order multiples, not exact point counts, but no uniform, factor-free construction of those multiples is part of the theorem. Density among all integers does not give worst-case coverage, or even the same exceptional proportion among balanced semiprimes. Compare [Cogentic Theorem 1.3](cogentic-deterministic.md), which constructs different order multiples at a superpolynomial cost.
