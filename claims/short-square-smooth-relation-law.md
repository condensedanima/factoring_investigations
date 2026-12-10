---
id: short-square-smooth-relation-law
title: A polynomial-cost square-window proposal has the sharp friable-relation exponent
kind: theorem
status: audited
quantifier: "all sufficiently large odd Y-rough input moduli, including nonmaximal orders; fixed b>0 or C>1 in the two stated schedules"
assumes: []
depends_on: [square-root-window-modular-square-sampling, factored-ideal-class-smoothing, odd-order-factor-excluded-disk-count]
superseded_by: null
tags: [factoring, smooth-numbers, small-modular-squares, genus-theory]
---

Put $L=\log N$, $H=\lfloor\sqrt N\rfloor$, $S=\sqrt{L\log L}$, and take either $Y=\exp(bS)$, fixed $b>0$, or $Y=L^C$, fixed $C>1$. Write $u=\log H/\log Y$. A trial costing expected $\operatorname{poly}(L)$ bit operations, given no factors, fails or returns $(a,w)$ with $a\le H$ an odd unit and $w^2=a\pmod N$. Conditional on an output label, $w$ is exactly uniform among its roots. For $N$ with no prime divisor $\le Y$ the **raw probability per trial** satisfies

$$\Pr(H/20\le a\le H,\ P^+(a)\le Y)=\exp(-(1+o(1))u\log u).$$

The same estimate holds if the lower cutoff on $a$ is removed ($P^+(1)=1$). The $o(1)$ is uniform in these moduli at the stated schedules. We do not claim pointwise uniformity on arbitrary smooth labels. This probability is much smaller than the variation error of the earlier sampler, so that theorem alone supplies no lower bound. The following proof counts the successful raw proposals.

**Raw masses.** Put $K=\lceil(\log Y)^8\rceil$. Choose a prime $k\in[K,2K]$, $k\equiv-N\bmod4$, $k\nmid N$, uniformly; $K<Y$ eventually. Set $D=-kN$, $g=2^{\omega(N)}$, $F=\varphi(N)/N$. Use the square-twist seed of [[square-root-window-modular-square-sampling]], with $t=1$, independent lifts of the two residues to $[N^4,2N^4)$, distinct split primes, and cap $\lceil(\log_2(3N))^4\rceil$. Write $e_k$ for its success probability. Draw one raw ideal $J$ as in [[factored-ideal-class-smoothing]], with $Z$ a power of two at least $(2KN)^4$ and less than twice that. Reduce $IJ^2$ and compute the masked root exactly as in the square-window construction, with only the positive odd unit labels $a\le H$ prime to $k$ retained. No trial tests smoothness as part of the proposal.

For an eligible $a$ (a square modulo $N$, prime to $2kN$), its raw label mass conditional on the initial choice of $k$ is

$$e_k\,\frac{\pi Fg}{(1+\log_2 Z)\sqrt{kN}}(1+o(1))R_k(a),\qquad R_k(a)=\prod_{r\mid a}\left(1+\left(\frac{-kN}{r}\right)\right).$$

The seed class is in the principal genus; squaring classes has $g$ preimages there. Each reduced leading coefficient $a$ contributes precisely $R_k(a)$ classes, since $|D|>4a^2$. Every lift of the rational mask has the same probability conditional on its square and all ideal choices. Thus the root stays exactly uniform after any class or smoothness selection independent of the mask. For **all** $N$, including squarefree $N$ with more than two prime factors and nonmaximal orders, use [[odd-order-factor-excluded-disk-count]]: the $\omega(N)$ signs at primes of $N$ are independent genus coordinates since $k$ has odd valuation. The resulting raw mass per proper ideal class before squaring is $\pi F/((1+\log_2 Z)\sqrt{kN})$ with relative error $O(g\sqrt{kN/Z}/F)=o(1)$. No prime estimate conditional on GRH is used. Here $F\gg1/\log(2L)$ and $g\le\exp(O(u))$ by roughness. All integers in a proposal have polynomial bit length in $L$.

**Enough splitting primes at all sizes at once.** Use consecutive bands $[T,\sqrt2T)$ on a geometric grid, starting at $Y^{1/3}$ and ending just past $Y$, and also the seed interval $[N^4,2N^4)$. On the uniform primes of any one such interval let $f_k(r)=(k/r)$ and $v(r)=(-N/r)$, taking zero at ramification. For $k\ne k'$ the inner product of $f_k,f_{k'}$ is $O_A((\log T)^{-A})$ for every fixed $A$ by the prime-character-sum form of Siegel–Walfisz: the product is nonprincipal of conductor at most $4kk'\le16K^2$. There are $O(K)$ vectors of norm at most 1. Thus their Gram matrix has operator norm $1+o(1)$ uniformly and $\sum_k|\langle f_k,v\rangle|^2\le1+o(1)$. The bad primes dividing $kN$ have negligible proportion: $k<Y^{1/3}$, primes of $N$ are absent below $Y$, and there are at most $L/\log Y$ of them in a band crossing $Y$, negligible compared with $Y/\log Y$ since $C>1$. They are absent in the seed interval. Apart from $O(1)$ multipliers per band, a fixed positive fraction of its primes split in $D$. Discard the $O(\log Y)$ exceptional multipliers over all bands; the list has $\asymp K/\log K$ members. For each remaining $k$, $e_k=1-o(1)$: each marginal seed lift is uniform on units in its big interval, and conditional on the common square coset the two lifts are independent. Jensen gives simultaneous prime success $\gg L^{-2}$; coincident lifts cost $O(N^{-3})$. This uses no prime theorem modulo $N$. For $\sqrt Y\le t\le Y$ the interval $[t/2,t]$ contains a full band and hence $\gg t/\log t$ split primes.

**Counting distinct smooth integers.** Fix such a $k$. Put $X=\lfloor\sqrt H\rfloor$ and $\eta=(\log L)^{-1/2}$. The split primes in $[Y^{1-\eta},Y]$ have harmonic mass $W=\sum1/r\gg\eta$ by the disjoint full bands in that range. Starting at $R=X$, while $R>Y^2$ choose a prime with probabilities $1/(rW)$ on this set and replace $R$ by $R/r$. At termination $Y<R\le Y^2$. Choose the last two primes independently and uniformly among the split primes in $[\sqrt R/2,\sqrt R]$. The full product $m$ lies in $[X/4,X]$ and has at most $v=\lfloor\log X/((1-\eta)\log Y)\rfloor+2$ prime factors with multiplicity. This counting device needs no information about the factors of $N$.

An ordered sequence with prefix product $M=X/R$ has probability $\ll(\log Y)^2\max(1,W^{-v})/(MR)$. An integer $m$ has at most $v!$ orderings, since its prime factorization fixes the length. There are therefore at least $X\exp(-(1+o(1))(\log X/\log Y)\log(\log X/\log Y))$ distinct such $m$: $\log(1/\eta)=o(\log u)$ and $\log\log Y=o(u\log u)$.

Partition these $m$ by their hidden square coset at $N$. At least $(\#m)^2/g$ ordered pairs have the same coset, even if the cosets of the splitting primes are extremely biased. For each such pair, $a=m_1m_2$ is a square modulo $N$, lies in $[H/20,H]$ for large $N$, and has $R_k(a)\ge1$. There are at most $2^{2v}$ pairs for any $a$, by its divisor bound with $\Omega(a)\le2v$. This costs $\exp(O(u))$. The resulting $1/g$ in the number of distinct labels cancels the **exact genus-preimage multiplicity** $g$ in the raw mass. Averaging over the good $k$ proves the lower bound.

**Matching upper bound.** Always $R_k(a)\le2^{\omega(a)}$, $e_k\le1$. For $\delta=(\log u-2\log\log u)/\log Y$ (eventually positive and bounded away from 1) Rankin's bound gives

$$\sum_{a\le H,\ P^+(a)\le Y}2^{\omega(a)}\le H^{1-\delta}\prod_{r\le Y}\left(1+\frac{2r^{-(1-\delta)}}{1-r^{-(1-\delta)}}\right).$$

The log of the product is $O_C(Y^\delta\log\log(3Y))=o(u\log u)$, by the prime harmonic sum. The raw prefactor is at most $g L^{O(1)}/H$ and $\log g=O(u)$. This proves the reverse exponential inequality for all $a\le H$. In particular, for $Y=(\log N)^C$ the success probability is $N^{-1/(2C)+o(1)}$: a polynomial-size fixed prime base does not yield polynomially many useful rows in polynomially many independent trials of this proposal.

Used in [[short-square-rational-relation-factorer]]. [Finite counts of reduced classes and square cosets; rational dependency and smoothness fixtures](../checks/short_square_rare_relations.py).
