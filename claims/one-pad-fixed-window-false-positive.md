---
id: one-pad-fixed-window-false-positive
title: One public square nearly perfectly separates a specified checksum window but not a hidden random window
kind: counterexample
status: proved
quantifier: "every N=pq with odd primes p<q≤2p, H=floor(sqrt(N)/4)≥1, and each specified origin"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, checksum, small-roots, window-tests]
---

Let $k$ be uniform on $(\mathbb Z/N)^\times$ and publish $(K,c)=(k^2,x+k)\bmod N$. Fix an origin $b_0$ in the description of the test. Without the factors or tags there is a deterministic polynomial-time Boolean score $T$ with **exact** signed gap $1-H/\varphi(N)$ on $b_0+[0,H)$ versus $b_0+[H,2H)$. But if the same score is used at an undisclosed uniform origin $b$, its RMS gap is at most $4\sqrt{H/N}=O(N^{-1/4})$. This gives a computable false positive for using one specified window as evidence of a hidden-prime-period statistic. The construction does not distinguish windows of $g^x$.

Translate $b_0$ to zero by replacing $c$ with $c-b_0$. Take $T=1$ iff there is an integer $0\le z<H$ such that $(c-z)^2=K\pmod N$. All roots in the specified range are found in polynomial bit time by [Coppersmith, Corollary 1, p. 243](https://www.di.ens.fr/~fouque/ens-rennes/coppersmith.pdf#page=11): the polynomial is monic of degree two, and $H\le\sqrt N$. On the first window $z=x$ is a witness. For $H\le x<2H$, every possible $d=z-x$ is nonzero with $|d|<2H<p$. Hence $d$ is a unit, and the equation is equivalent to $2k=d\pmod N$. The $H$ possible values of $d$ give distinct units, so the acceptance probability is exactly $H/\varphi(N)$ on each such $x$. The same argument after translation works for windows crossing the origin of the public residue clock.

For random $b$ the score must stay fixed. Write $F(x)=\mathbb E_k T(k^2,x+k)$. For each fixed $k$, the witness condition implies $x\in[0,H)+v-k$ for one of the four roots $v$ of $k^2$; the union has at most $4H$ elements. Thus $\mathbb E_x F(x)^2\le\mathbb E_x F(x)\le4H/N$. Convolution by a normalized interval has $L^2$ norm at most one. Subtracting two such averages gives the asserted RMS bound. In particular the first score can look nearly perfect even though at a fresh hidden origin it is exponentially weak in the bit length. [[compact-checksum-random-window]] requires the latter experiment, for precisely this reason.

[Actual factor-free small-root solver, exact fixed-window law, wraparound and RMS controls](../checks/one_pad_specified_window.py).
