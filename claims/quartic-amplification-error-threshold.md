---
id: quartic-amplification-error-threshold
title: A sharp leading error threshold for smooth-padded quartic observations
kind: lemma
status: proved
quantifier: "each fixed computable 0 <= c < log 2 on the split-semiprime factoring promise; the upper bound holds for every sufficiently large squarefree modulus supported on split primes"
assumes: []
depends_on: [smooth-padding-amplifies-quartic-interference]
superseded_by: null
tags: [quartic-interference, precision, extremal-order, Gaussian-primes]
---

Use natural logarithms and $L(m)=\log m/\log\log m$ for $m$ large. For every fixed computable $0\le c<\log 2$, one reading of the mean-one $I_m(1)$ with absolute error at most $\exp(cL(m))$ suffices for deterministic polynomial-time splitting of every promised $N=pq$, $p,q\equiv1\bmod4$, at a constructed $m=NP$ of $O(n\log(n+1))$ bits. Construction can instead split $N$ directly. At $c=\log 2$ the identically zero response already meets this absolute error allowance for **every** sufficiently large squarefree $m$ supported on primes $1\bmod4$, at every unit twist. This is a threshold for the information required of this oracle, not a lower bound on factoring or a statement about relative error.

**Amplify below the threshold.** In [[smooth-padding-amplifies-quartic-interference]] choose a fixed rational $0<\eta<1$ with $\log(2-\eta)>c$, use $k=Kn$ auxiliary primes, and require $|C_r|/\sqrt r\ge1-\eta$. A thinner positive-area Gaussian box in [Mitsui's theorem](../papers/kai-mitsui.md) still gives $B=O_\eta(k\log k)$. The correcting multiplier and even-degree partition do not change: $v=|V|\ge k/6$, $h=O(B^2)$,

$$\log G\ge v\log(2-\eta)-2\log h,\qquad \log m\le\log N+\log h+v\log B.$$

Since $v\asymp k$ and $\log\log m\ge\log k-O_K(1)$, these inequalities give $L(m)\le(1+o(1))v$. Choose $K$ so large that $(\log(2-\eta)-c)Kn/6$ exceeds $4\log N$ by a fixed positive multiple of $n$. For large $n$, $G>2^{40}N^4\exp(cL(m))$. Division by $G$ and the original single-intensity decoder now work at the same precision as before. Finitely many small sizes can be handled by trial division; alternatively one can double the pool until a certified lower bound for $G$ exceeds the required threshold (using a fixed rational constant strictly between $c$ and $\log(2-\eta)$ to leave slack). The oracle may return a rounded integer with polynomially many bits; allowing an extra unit rounding error only changes a fixed guard constant.

**Why zero suffices at the endpoint.** Write $w_r=1+|C_r|/\sqrt r$ so $I_m(v)\le\prod_{r\mid m}w_r\le2^s$, $s=\omega(m)$. Choose a fixed small $\rho>0$ for which $\mathcal G=\{r\equiv1\bmod4:w_r>2-\rho\}$ has upper prime density less than some $d<e^{-1}$ among rational primes. Here is the prime-count input: odd-real Gaussian generators of such primes up to $x$ lie in a fixed finite union of sectors about the real axis inside $|z|\le\sqrt x$. Their total area divided by $x$ tends to zero with $\rho$. Bound the sectors by rectangles of total area $O(\sqrt\rho\,x)$; [Kai Thm 1.2.1](../papers/kai-mitsui.md) at fixed modulus bounds the log-weighted count by $O(\sqrt\rho\,x)+o_\rho(x)$ with an absolute leading constant. Norms below $\sqrt x$ contribute negligibly to the unweighted count; the others have log weight at least $\tfrac12\log x$. Thus $\rho$ can be chosen as claimed. The $j$th prime of $\mathcal G$ then has size at least $(1-o(1))j\log j/d$.

Suppose an unbounded sequence of moduli violates the endpoint bound. Necessarily $s\to\infty$. By the prime number theorem and summing $\log(j\log j)$, the product of any $a$ distinct primes has log at least $a(\log a+\log\log a-1+o(1))$ as $a\to\infty$. Thus $L(m)\ge(1-o(1))s$, by eventual monotonicity of $L$. If $b$ of the $s$ prime factors lie outside $\mathcal G$, then $\log I_m(v)\le s\log 2-b\log(2/(2-\rho))$. A violation forces $b=o(s)$.

Apply the product lower bound separately to the $s-b$ good primes, gaining the extra $-(s-b)\log d$, and to the $b$ remaining primes. The combined $a\log a$ terms are $s\log s+o(s)$ since $b/s\to0$. The combined $a\log\log a$ terms are $s\log\log s+o(s)$: if $b<\sqrt s$ its contribution to their difference is negligible; otherwise $\log\log b=\log\log s+O(1)$. Bounded $b$ also makes no difference. This yields

$$\log m\ge s(\log s+\log\log s-1-\log d+o(1)).$$

Because $-1-\log d>0$ and $\log[s(\log s+\log\log s+O(1))]=\log s+\log\log s+o(1)$, monotonicity gives $L(m)>s$ eventually on this sequence. This contradicts $I_m(v)>\exp((\log 2)L(m))$. The endpoint argument permits arbitrarily many split prime factors and needs no conjecture about the CRT signs.

The known operational distinction is large: direct sampling does not give the subthreshold oracle, yet the endpoint oracle takes no arithmetic at all. The argument does not determine the optimal *second-order* transition window.