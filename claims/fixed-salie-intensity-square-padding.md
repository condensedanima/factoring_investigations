---
id: fixed-salie-intensity-square-padding
title: Constant-accuracy fixed-parameter Salié intensity on prime-padded inputs suffices to split two prime powers
kind: theorem
status: proved
quantifier: "all odd N with exactly two distinct prime divisors, including arbitrary powers; all oracle queries at N times one prime of O(log N) bits"
assumes: []
depends_on: [salie-soft-log-primary-frequencies]
superseded_by: null
tags: [factoring, Salie-sums, quadratic-chirps, prime-padding, Fourier-recovery]
---

Let $I_M(t)=M^{-1}|\sum_{x\in(\mathbb Z/M)^\times}(x/M)e_M(t(x+x^{-1}))|^2$ for unit $t$, where $e_M(z)=\exp(2\pi iz/M)$. A classical evaluator of the single function $M\mapsto I_M(1)$ to absolute error $1/100$ gives a randomized polynomial-bit reduction to a proper divisor of every odd $N$ with exactly two primary components. The evaluator is only queried at $M=N\ell$ for one prime $N<\ell\le N^C$, where $C$ is an absolute constant. There is no frequency parameter, no sign or phase output, and no dependence of the requested accuracy on $N$. A quasipolynomial evaluator would give a quasipolynomial splitter on this promise. No evaluator is constructed here.

**Provenance and tradeoff.** [Kasper Nielsen's *Short readings of one fixed function*, section “A classical exponential sum with both parameters fixed”](https://github.com/kasper0406/factoring-connection/blob/026856012f35175b6a5730ac8e74b467272e25d3/experiments/polylog_factoring_2026_11_29/short-fixed-index.md#a-classical-exponential-sum-with-both-parameters-fixed) reads the signed normalized sum at $N\ell$ for $\ell=O(\log N)$ to inverse-polynomial precision in $\ell$, then uses deterministic CRT list recovery. [[salie-soft-log-primary-frequencies]] and [[deterministic-salie-intensity-decoding]] use constant-accuracy intensities but can vary the phase parameter on the input modulus. Here square residue classes allow the padding primes to be sampled without GRH. Differencing quadratic phases recovers the hidden linear frequencies even with that restriction. The price is larger padding and randomized decoding.

**Encode a square scale in the modulus.** Strip primes through $2^{20}$ (a fixed cutoff). Write $t=y^2\bmod N$ for a unit $y$. Sample a prime $\ell>N$ with $\ell\equiv t^{-1}\pmod N$. This can be done in expected polynomial bit time by sampling integers in that class through $X=N^C$ and testing primality. [Thorner–Zaman, Corollary 1.4 and Remark 1.5](https://arxiv.org/pdf/2108.10878#page=3) give log prime mass $\gg X/\varphi(N)$ there for sufficiently large effective $C$: the relative error is small, and the exceptional real character, if present, takes value $+1$ on every square unit. The excluded primes $\le N$ are negligible. Thus the per-trial probability is $\gg 1/\log X$. Finitely many small $N$ can also be handled by trial division.

By CRT on the Salié sum and the two-root formula at $\ell$,
\[
 I_{N\ell}(1)=I_N(t)\,[2+2\cos(8\pi \overline N/\ell)],
 \qquad \overline N=N^{-1}\bmod\ell.
\]
Reciprocity of the two inverses gives $\overline N/\ell\equiv1/(N\ell)-t/N\pmod1$. Since $0\le I_N(t)\le16$, replacing the bracket by $2+2\cos(8\pi t/N)$ costs at most $256\pi/(N\ell)$. Keep this public factor in the target rather than dividing by a cosine that may nearly vanish. Set $B(t)=(2+2\cos(8\pi t/N))I_N^*(t)$, where $I_N^*$ is the CRT extension to all residues from [[salie-soft-log-primary-frequencies]]. The oracle, clipped to $[0,64]$, approximates $A(y)=B(y^2)$ with error less than $1/64$ at unit $y$. For each query take a gcd first; a nonzero nonunit splits, and $A(0)=64$ needs no query on the two-component promise.

**Find a primary frequency after differencing.** Let $N=P Q$ be its hidden odd prime powers, and $f=4Q(Q^{-1}\bmod P)$, $g=4P(P^{-1}\bmod Q)$ modulo $N$. Thus $f+g=4$. The expansion of $B$ is the product of the three factors $2+e_N(jt)+e_N(-jt)$ at $j=f,g,f+g$. After collecting equal frequencies, write $B(t)=\sum_r c_r e_N(rt)$. All $c_r$ are nonnegative integers, their sum is 64, and $c_f,c_g\ge4$. The frequencies have the form $u f+v g$ with $u,v\in[-2,2]\cap\mathbb Z$. For any two distinct ones their difference is a unit in at least one primary component, since $p,q>4$. In the expansion of $G(y)=A(y+1)\overline{A(y)}$ a pair of frequencies $(r,s)$ contributes
\[
 c_rc_s e_N((r-s)y^2+2r y+r).
\]
The diagonal terms have distinct linear frequencies $2r$. At $2f$, the diagonal contribution has magnitude $c_f^2\ge16$. For $r\ne s$, completing the square in a component where $r-s$ is a unit gives a normalized quadratic Gauss bound $1/\sqrt{\min(p,q)}$; bound the other component by one. The total off-diagonal contribution is less than $4096/\sqrt{\min(p,q)}<4$. The product of the two clipped readings gives $G$ to absolute error at most $128/64=2$, so its normalized Fourier coefficient at $2f$ still exceeds 10 in magnitude. The same holds at $2g$.

Apply the [Akavia–Goldwasser–Safra heavy Fourier learner, Theorem 5](../papers/akavia-goldwasser-safra.md) on the known additive group $\mathbb Z/N$ with a fixed threshold below 10 and function bound $4096$. Use independent padding randomness fixed per argument (generate and memoize the answer on first access) so that the learner sees one bounded function within the pointwise tolerance. Trigonometry and numerical rounding can use slack in the bounds. A listed frequency $2f$ or $2g$ gives a proper gcd, as does any earlier nonunit argument. Standard amplification yields bounded error, or repeat verified trials for expected polynomial time with a guaranteed evaluator. The proof of the query cost uses the prime-supply theorem, not a prime search up to $N^C$ by enumeration.

[Finite CRT, padding and quadratic-correlation controls](../checks/fixed_salie_intensity_padding.py).
