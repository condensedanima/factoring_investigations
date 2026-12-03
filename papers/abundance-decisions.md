# Joseph M. Shunia: Deterministic integer factorization from abundance decisions

[arXiv:2611.34242v1, Nov. 25, 2026](https://arxiv.org/abs/2611.34242v1) · [PDF](abundance-decisions.pdf). Preprint; theorem statements checked, proof not audited.

Theorem 1.1: complete factorization of every integer $N\ge2$ is deterministic polynomial-time Turing equivalent to deciding $\sigma(x)>2x$ for arbitrary binary $x$. For $n=\lceil\log_2 N\rceil$, the factoring reduction asks $O(n^4)$ adaptive queries of $O(n^6)$ bits. One need not infer the factors from a single abundance bit at $N$; the freedom to change the argument is essential. For example, an odd semiprime $pq$ with $p<q$ is always deficient, since $(1+1/p)(1+1/q)<2$.

Theorem 1.2 turns a threshold comparison for $\sigma(x)$ into an abundance query by choosing a coprime multiplier. Lemma 2.1 gives the needed accuracy of its abundancy index, $1/(100x_0)$ at the remaining cofactor $x_0$. Constant relative accuracy of the unknown abundancy index does not cover the near-threshold cases in this argument.

Theorem 3.1 gives a different interface: if $J=48(1+n)^2$, the $2n$ exact values $\sigma(N^{J+s})$, $0\le s<2n$, recover the full factorization deterministically; the arguments have $O(n^3)$ bits and are fixed before any answer is read. Compare [Bach–Miller–Shallit](bach-miller-shallit.md), who use one divisor sum and randomization. The missing algorithm is a factor-free, uniform decision of the abundance inequality on the generated inputs (or an exact evaluator at the stated powers). The reduction supplies neither.
