---
id: factored-gaussian-theta-bit-factoring
title: Factoring reduces unconditionally to weak prediction of a single bit for the diagonal form x²+N²y²
kind: theorem
status: proved
quantifier: "all integers; the predictor has a known inverse-polynomial advantage over uniform binary m per required public prime"
assumes: []
depends_on: [factored-gaussian-torus-generators, weak-theta-parity-order]
superseded_by: null
tags: [factoring, Gaussian-integers, theta-series, order-finding, randomized, weak-prediction]
---

Let $N$ be odd, $n=\operatorname{bitlength}(N)$, $U=N^2$, and $Q=2^{2\operatorname{bitlength}(U)+6}$. For an ordinary prime $\ell\equiv1\bmod4$, $\ell\nmid N$, define

$$R_N(\ell^{2m})=\#\{(x,y)\in\mathbb Z^2:x^2+N^2y^2=\ell^{2m}\}.$$

This number is either $2$ or $6\bmod8$. Suppose a fixed classical function of $(N,\ell,m)$ predicts which, with agreement at least $1/2+1/\operatorname{poly}(n)$ over uniform $0\le m<Q$, for each required $\ell\le8N^2$. The lower bound on the bias is known, and the function can be queried at chosen exponents. **Complete integer factoring has a randomized polynomial-time reduction to that predictor, unconditionally.** All prime indices, their Gaussian factors, and all modular group elements in the reduction are generated in classical randomized polynomial time. In particular the reduction does not request an ideal generator in a prescribed class, assume prime equidistribution in progressions of growing modulus, or use GRH. It proves a reduction, not that the predictor is efficient. With exact bits one can use just $O(n)$ predetermined powers of two for $m$ per prime, rather than Fourier list learning.

Uses [[factored-gaussian-torus-generators]] for uniform prime words and [[weak-theta-parity-order]] for noisy binary readout. The first construction is unconditional even without a coefficient oracle.

**1. Generate a uniform group element with its word already factored.** Write $S_N=(\mathbb Z/N)[i]$, $H=S_N^\times/(\mathbb Z/N)^\times$, and $I=[i]\in H$, of exact order two for $N>1$. Use [Lebowitz-Lockard–Pomerance, Theorem 3](../papers/lebowitz-lockard-pomerance-gaussian.md) at norm bound $8N^2$. From their uniform factored Gaussian point in the first quadrant keep those $z=a+bi$ with $1\le a,b\le2N$. This is a constant-probability restriction: the square is inside the disk and the disk is inside a square of comparable area. Conditional on it, $(a,b)$ is *exactly* uniform modulo $2N$. Keep $a,b$ of opposite parity so that $\operatorname{Nm}(z)$ is odd; their residues modulo odd $N$ are still independent uniform. If $\gcd(\operatorname{Nm}(z),N)$ is proper, return it. Otherwise retain the units, resampling past gcd $N$. Ignoring early factors, the conditional $z\bmod N$ is uniform in $S_N^\times$, so $[z]$ is uniform in $H$. The unit probability is at least $\prod_{p\mid N}(1-1/p)^2\ge(1+\omega(N))^{-2}$: locally the residual algebra is split or the quadratic field, and $p_j\ge j+1$ for the $j$th distinct prime. The factorization of the actual $z$ is retained throughout; it is *not* computed after choosing arbitrary residues. There are $O(n)$ prime factors with multiplicity.

**2. What one bit counts.** For a Gaussian prime $\pi\mid z$ above $\ell\equiv1\bmod4$, put $c=[\pi]\in H$ and $e=\operatorname{ord}(c^2\bmod\langle I\rangle)$. Its conjugate gives the same $e$ since $[\bar\pi]=c^{-1}$. Every Gaussian integer of norm $\ell^{2m}$ has a unique description

$$i^j\pi^{m+s}\bar\pi^{m-s},\qquad 0\le j<4,\quad -m\le s\le m.$$

Its imaginary coordinate is divisible by $N$ precisely when its class in $H$ is 1, as its norm is coprime to $N$. For given $s$ this happens for exactly two $j$ if $c^{2s}\in\{1,I\}$, and for no $j$ otherwise. Such Gaussian integers correspond bijectively to the integer pairs in the displayed diagonal form. Consequently

$$R_N(\ell^{2m})=2+4\lfloor m/e\rfloor.$$

Also $e\le |H|\le N^2$. There is a direct public test for $e\mid d$: compute $\pi^{2d}\bmod N$ and test whether its **real or imaginary coordinate is zero**. Because this power is a unit, these are exactly the scalar and $i$-scalar cases. No ideal classes need be represented. Apply [[weak-theta-parity-order]] to this bit and divisibility test. Its heavy harmonics recover $e$ even if the fundamental frequency has been erased; in fact every verified candidate is an order multiple and suffices below. For exact answers the recursion $q_0=b(1)$, $q_j=2q_{j-1}+b(2^j)$ computes $q_j=\lfloor2^j/e\rfloor$ from $b(m)=(R_N(\ell^{2m})-2)/4\bmod2$; for $2^j\ge2U^2$ recover $e=\lfloor2^j/q_j\rfloor$.

**3. Turn the prime-word certificates into a divisor.** For each distinct split rational prime dividing $\operatorname{Nm}(z)$ obtain a verified $e'_\ell\le U$ with $e\mid e'_\ell$. If none was returned for a required prime, abandon this attempt. Set

$$M=4\operatorname{lcm}_\ell e'_\ell,$$

using 1 for the empty lcm. Each corresponding $\pi^{4e'_\ell}$ is real modulo $N$. Inert Gaussian primes are real up to a unit, the ramified prime is absent by parity, and global Gaussian units have fourth power 1. Thus $[z]^M=1$ in $H$. We have *constructed* a multiple for this random group element, not assumed a multiple for either $p-1$ or $p+1$. The integer $M$ has $O(n^2)$ bits.

Let $p,q$ be any distinct prime factors of $N$. Reduction of $H$ at $p$ has image $\mathbb F_p[i]^\times/\mathbb F_p^\times$, cyclic of order $p-(-1/p)$: in the split case use the ratio of the two coordinates, in the inert case quotient the cyclic field unit group. For uniform $[z]$ the reductions at $p$ and $q$ are independent uniform by CRT and surjective lifting. In either cyclic group no atom of the random variable $v_2(\operatorname{ord}[z]_p)$ has mass greater than $1/2$. Therefore the two heights differ with probability at least $1/2$. Write $M=2^s t$, $t$ odd. If the heights differ, some $z^{2^j t}$, $0\le j\le s$, is real at exactly one of $p,q$. Taking $\gcd(\Im(z^{2^j t}),N)$ finds a proper divisor. This reasoning does not require squarefreeness, equal local group sizes, or statistical independence of $M$ from $z$: the implication holds for *every* correct multiple of that particular word.

Bound the learner's per-prime failure so that the probability of any missing true candidate in one attempt is at most $1/8$, uniformly in $z$. A unit attempt then splits with probability at least $3/8$; a direct nonunit factor only helps. Repeat, testing primality and perfect powers and recursing on verified factors. Sampling in expected polynomial time can be truncated and restarted (or capped by Markov for bounded-error time); accepting only checked divisors gives a Las Vegas expected-time algorithm if the predictor runs in polynomial time. The stronger small-index requirement $\ell=(\log N)^{O(1)}$ in [[theta-bit-all-integers-grh]] is not obtained here. In exchange, the present proof covers every input without an analytic hypothesis and uses a single explicit family of elementary diagonal forms.

[Finite Gaussian checks](../checks/factored_gaussian_theta.py), using direct representation counts, independent compressed evaluation and non-squarefree moduli. A straightforward mod-2 group-support evaluator may take time linear in the *value* of the period; the binary exponent and the split prime are not the missing construction. Predicting the coefficient without traversing that period remains open.