---
id: smooth-padding-amplifies-quartic-interference
title: Smooth padding amplifies a single untwisted quartic intensity
kind: lemma
status: proved
quantifier: "all N=pq with distinct primes p,q both 1 modulo 4; one absolute-error-one reading on one constructed squarefree modulus"
assumes: []
depends_on: [two-twist-gauss-split, untwisted-interference-decoding]
superseded_by: null
tags: [quartic-interference, amplification, Gaussian-primes, changing-modulus]
---

For squarefree $m$ supported on primes $1\bmod4$, let

$$I_m(v)=\frac{|\sum_{x\bmod m}(x/m)e_m(vx^2)|^2}{2^{\omega(m)}m}.$$

This has mean one over **unit twists** and $I_N(v)=Z_N(v)/N$ on the semiprime promise. Given only $N$, one can deterministically either split $N$ or construct a completely factored squarefree $P$ coprime to $N$ such that **one reading of $I_{NP}(1)$ to absolute error at most 1 yields a divisor**. Construction and decoding cost polynomial in $n=\lceil\log_2N\rceil$; $NP$ has $O(n\log(n+1))$ bits. The known $\omega(NP)=2+\omega(P)$ may be supplied. The reading is not given by the construction.

**What can be amplified.** For a split prime $r$, put $C_r=T_r(1)/2$. [[two-twist-gauss-split]] and the signed local identity in [[untwisted-interference-decoding]] give the local mean-one factor $1+(v/r)C_r/\sqrt r$. CRT therefore gives

$$I_{NP}(1)=G\,I_N(P^{-1}\bmod N),\qquad G=\prod_{r\mid P}\left(1+\left(\frac{NP/r}{r}\right)\frac{C_r}{\sqrt r}\right).$$

All factors of $G$ are computable from the input and the constructed pad. The twist on the right need not be 1; it changes only the two signs in the single-intensity decoder. The queried twist on the left is exactly 1.

**Choose the pad.** Start with $k=128n$. Collect $k$ distinct primes $r>20$ with $r\equiv1\bmod4$ and $4C_r^2\ge r$; let $B$ be the largest. Trial primality tests and the defining $r$-term integer traces suffice. [Mitsui's prime-element theorem, Kai Thm 1.2.1](../papers/kai-mitsui.md), gives $B=O(k\log(k+1))$ unconditionally: a fixed Gaussian box of area $\asymp B$ inside the norm bound $B$, in a fixed odd-real/even-imaginary unit class modulo 4, can be chosen with real coordinate $>\sqrt r/2$. It contributes $\gg B/\log B$ distinct rational primes after bounded associate and conjugate multiplicity. The odd coordinate of a Gaussian representation has absolute value $|C_r|$. If a pool prime divides $N$, return it.

For $1\le t\le16B$ put $h_*=4t^2+1$. Retain a pool prime if $\operatorname{sgn}(C_r)(Nh_*/r)=+1$. Over a full period modulo $r$, $\sum_t( (4t^2+1)/r)=-1$: counting $z^2-(2t)^2=1$ gives $r-1$ pairs by the factorization into two linear terms. Exactly two character values vanish. Either prescribed sign thus occurs at least $(r-3)/2$ times per period. Full periods cover at least $15/16$ of the trial range for each $r$, so the favorable fraction exceeds $1/3$. By averaging, some $t$ retains at least $k/3$ primes. Find the first such $t$ by testing the symbols. Let $h$ be the product of primes dividing $h_*$ to odd exponent; factor $h_*=O(B^2)$ by trial division. Every prime factor is $1\bmod4$, since $-1$ is a square there. Check for a common prime with $N$. The retained signs persist on replacing $h_*$ by $h$, and no retained prime divides $h$.

On the retained set make an edge $rs$ iff $(r/s)=-1$. Quadratic reciprocity makes the graph undirected. Partition it into two sets, each inducing only even degrees. Here is the construction: with adjacency matrix $A$, degree parity vector $b$ and $D=\operatorname{diag}(b)$, solve $(A+D)x=b$ over $\mathbb F_2$. For any kernel vector $y$, $0=y^T(A+D)y=b^Ty$, since $A$ is alternating. Symmetry then puts $b$ in the image. For $x_i=1$, $(Ax)_i=0$; for $x_i=0$, $(A(\mathbf1-x))_i=0$. Take the larger part $V$ and put $P=h\prod_{r\in V}r$. For every $r\in V$ the product of symbols from the other vertices is $+1$. Its factor in $G$ is at least $3/2$. At $s\mid h$ even a bad sign gives $1-|C_s|/\sqrt s\ge1/(2s)$, since $s-C_s^2\ge1$. Consequently

$$G\ge h^{-2}(3/2)^{k/6}>2^{40}N^4$$

for all sufficiently large $n$. For a uniform stopping rule, check the rational lower bound $h^{-2}(3/2)^{|V|}$ directly and double $k$ if needed. It eventually passes for every $N$ unless a pool or pad factor already splits $N$, since $h=O((k\log k)^2)$ and $|V|\ge k/6$. Asymptotically the initial $k$ suffices. All enumerations, parity systems and products have polynomial bit cost.

**Precision.** Compute $G$ to relative error at most $\eta=2^{-40}N^{-4}$. Each local factor lies in $[1/(2r),2]$, so interval square-root arithmetic to $O(\log N+\log B+\log k)$ fractional bits per factor, with suitable guard constants, suffices for relative error $O(\eta/k)$ locally. For a reading $Y$ with $|Y-I_{NP}(1)|\le1$, $N Y/\widetilde G$ differs from the true $Z_N(P^{-1})$ by at most $N(G^{-1}+4\eta)/(1-\eta)$, using $0<I_N<4$. Rounding to a sufficiently fine dyadic still leaves error below $2^{-32}N^{-3}$. [[untwisted-interference-decoding]] applies verbatim to either choice of the two local signs. Verify its output by division.

**Scope.** Absolute error one does not mean one output bit. The constructed value is large: even $I_N(P^{-1})\ge1/(4N)$ by the same local bound. A relative-error oracle preserves its relative error upon division by $G$. For the bounded normalization $|\sum|^2/m^2$, padding multiplies the original bounded intensity by a factor at most one, by CRT and the triangle inequality. This construction does not amplify a sampling probability. It escapes [[coarse-quartic-twists-and-residuosity]] by changing the modulus and the dynamic range. The next analytic question is uniform **absolute** accuracy on these smooth-padded inputs, not an average-twist guarantee.

[Reproducible finite check of signs, gain, and decoding](../checks/quartic_padding.py).

Since the unit-twist mean at $NP$ is exactly one, Markov's inequality puts at most $4N/G$ of the twists at or above the guaranteed height $G/(4N)$. A theorem about accuracy on most twists can discard that entire set. A useful evaluator has to cover the prescribed untwisted argument or give a different guarantee that reaches it.

There is also a direct sampling obstruction on this scale. Expand $I_m(1)$ over two units $x,y$ and put $K=\varphi(m)^2/(2^{\omega(m)}m)$. For independent uniform units the average of $\cos^2(2\pi(x^2-y^2)/m)$ is $(1+|\mathbb E_x e_m(2x^2)|^2)/2\ge1/2$. Hence the absolute real term weights in the normalized double sum add up to at least $K/2$, using $|\cos|\ge\cos^2$ and $|(x/m)|=1$. Even the optimal one-pair importance proposal has second moment at least $K^2/4$ by Cauchy–Schwarz. Here $I_m(1)\le2^{\omega(m)}$, whereas $K=m^{1-o(1)}$: distinct split primes are at least 5, $\varphi(m)\ge m(4/5)^{\omega(m)}$, and $\omega(m)=o(\log m)$ by the factorial bound for a product of distinct integers. The plain average of independently reweighted pairs thus needs $m^{2-o(1)}$ draws for unit RMS error. This excludes that estimator, not algebraic aggregation or a different estimator.

[[quartic-amplification-error-threshold]] varies the Gaussian sector and pool size: the admissible absolute error can grow as $\exp(c\log m/\log\log m)$ for any fixed $c<\log2$. At the endpoint a zero reading is already valid, independent of the input.