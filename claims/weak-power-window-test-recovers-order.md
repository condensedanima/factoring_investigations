---
id: weak-power-window-test-recovers-order
title: Weak discrimination of adjacent exponent windows recovers the exact unknown order
kind: theorem
status: proved
quantifier: "every modulus M>=2 and unit g, every bounded randomized test and every 1<=H<=ord_M(g)/2 with stated gap"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, order-finding, Fourier-learning, classical-statistics]
---

Let $r=\operatorname{ord}_M(g)$ be unknown. Suppose a bounded classical test on the **work value** $g^x\bmod M$ distinguishes uniform $x\in[0,H)$ from $x\in[H,2H)$ with gap $\epsilon$, $2H\le r$. Given the test, a lower bound on its gap and an upper bound $R$ on $r/H$, a classical randomized algorithm recovers the **exact** order in $\mathrm{poly}(\log M,R,1/\epsilon)$ time and test cost. No other bound on the unknown order except $r\le M$ is needed. This is an input-exponent question, not simulation of intervals of Shor's *output* Fourier register as in [[shor-affine-interval-estimator]]. Discrete-log bits as prediction targets already occur in [Blum–Micali](https://doi.org/10.1137/0213053); here the group order itself is not supplied.

Write $f(x)=\mathbb E[T(g^x)]\in[0,1]$, viewed for analysis on $\mathbb Z/r$. The gap is the absolute value of a sum of $\widehat f(j)$ with coefficients $w_j$, where $w_0=0$ and $|w_j|\le R/\min(j,r-j)$ by summing the two geometric progressions. Since $\sum|\widehat f(j)|^2\le1$, the contribution from $\min(j,r-j)>J=\lceil 8R^2/\epsilon^2\rceil$ is at most $R\sqrt{2/J}\le\epsilon/2$. The remaining weights have sum at most $2R(1+\log J)$. Thus some signed harmonic with $1\le |j|\le J$ has $|\widehat f(j)|\ge\tau=\epsilon/[4R(1+\log J)]$. Its small numerator will matter just as much as its weight.

Use the public dyadic clock $Q$, the least power of two exceeding $\max(4M^2,16M/\tau)$. For $x=0,\ldots,Q-1$ query $F_Q(x)=\mathbb E[T(g^x)]$ by modular powering and fresh test coins. With $k$ nearest to $jQ/r$ modulo $Q$, write $D_Q(u)=Q^{-1}\sum_{x<Q}e^{2\pi ixu}$. Fourier expansion on the *true* period gives
\[
 \widehat F_Q(k)=\sum_{a\bmod r}\widehat f(a)D_Q(a/r-k/Q).
\]
The $a=j$ term has kernel magnitude at least $2/\pi$. For $a\ne j$, putting $d=\min(|a-j|,r-|a-j|)$ using residues, circular distance from $a/r$ to $k/Q$ is at least $d/(2r)$. Hence the kernel magnitude is at most $r/(Qd)$; Cauchy–Schwarz and $2\sum d^{-2}<4$ bound total leakage by $2r/Q$. Thus $|\widehat F_Q(k)|>\tau/2$. This step does not assume that the hidden period divides the clock.

Use the [chosen-query heavy Fourier learner, Akavia–Goldwasser–Safra, Theorem 5](../papers/akavia-goldwasser-safra.md), at magnitude $\tau/2$ (weight $(\tau/2)^2$), with independent bounded observations in the correlation estimates. For the indicated $k$, a representative of $j/r$ modulo one is within $1/(2Q)$ of $k/Q$. Its reduced denominator $d=r/\gcd(j,r)$ therefore appears among the continued-fraction convergents of $k/Q$; $Q>4M^2$ and $j\not\equiv0\bmod r$ avoid any ambiguity at the ends. Enumerate the convergents with denominator at most $M$ for every listed frequency. Test $g^{ud}=1$ for $1\le u\le J$ with $ud\le M$. The true $r$ is present since $\gcd(j,r)\le |j|\le J$, and no verified positive integer is smaller. Return the least verified value. Merely finding an arbitrary harmonic without controlling this numerator would not justify this step.

The two training distributions are generated without the order or factors. Trying the dyadic widths and taking the least verified candidate works if one width with $r/8\le H\le r/4$ admits such a test. Small orders can instead be found by enumeration. To factor semiprimes by Shor's classical postprocessing, success of the proposed tests must cover bases that actually separate local 2-parts, not just an arbitrary exceptional set of bases. For example a guarantee on every base suffices. We do not know such a test. [[modular-order-bits-by-interval-shifts]] concerns information-theoretic distinction of shifted windows, not a polynomial-time test on individual powers.

[Finite clock leakage, nonprimitive harmonic and exact-order controls](../checks/weak_power_window_fourier.py).

Subsequent scope correction: [[power-window-predictor-inverts-logarithms]] shows the individual-residue classifier also inverts arbitrary target logs. Even noticeable coverage at balanced semiprimes implies prime-order prime-field DLP by [[balanced-power-windows-imply-prime-dlog]]. A factoring-specific alternative with a proved factor-aware score is [[compact-checksum-random-window]].
