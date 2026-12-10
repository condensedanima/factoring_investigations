---
id: factored-gaussian-torus-generators
title: Uniform Gaussian torus samples with known split-prime decompositions
kind: theorem
status: proved
quantifier: "every odd N>1 and positive integer lambda; failure probability at most 2^(-lambda), expected polynomial bit complexity in log N and lambda"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, Gaussian-integers, torus, sampling, generators, constructive]
---

Let $H_N=((\mathbb Z/N)[i])^\times/(\mathbb Z/N)^\times$. Without knowing any factor of $N$, one can sample an exactly uniform element of $H_N$ together with an explicit word for it in $[i]$ and classes of Gaussian primes of rational prime norm $\ell\equiv1\bmod4$, $\ell\le8N^2$. The word has $O(\log N)$ factors with multiplicity. Consequently a single polynomial-size list of **prime-norm** elements, together with $[i]$, generates all of $H_N$ with probability at least $1-2^{-\lambda}$. This is generation, not a presentation, an order computation or a factorization of $N$. The primes have polynomial **bit length**; they are not restricted to polylogarithmic numerical norm.

**Proof.** [Lebowitz-Lockard–Pomerance, Theorem 3](../papers/lebowitz-lockard-pomerance-gaussian.md) samples a uniform Gaussian lattice point in the first-quadrant norm disk of bound $8N^2$ *with its factorization*. Keep the square $1\le a,b\le2N$, which occupies a constant fraction of the points. Keep opposite parity of $a,b$ and require $\gcd(a^2+b^2,N)=1$. Since $N$ is odd, the parity condition leaves the two residues modulo $N$ independent uniform. The norm condition is exactly invertibility; its probability is $\ge\prod_{p\mid N}(1-1/p)^2\ge(1+\omega(N))^{-2}$ by the split/field alternatives modulo an odd prime and lifting. Rejection thus costs polynomial expected time even if all proper gcds are discarded. Projection of the resulting unit to $H_N$ preserves exact uniformity. Odd norm excludes $1+i$. Inert rational primes are scalars; each remaining Gaussian prime has the required split prime norm. Its conjugate represents its inverse because the norm is a unit scalar. Removing the inert factors and retaining the global unit gives the claimed word; the norm bound bounds its length.

Let $n=\operatorname{bitlength}(N)$ and take $2n+\lambda$ independent words. A finite abelian group $H$ has at most $|H|-1$ maximal subgroups: each is the kernel of a nontrivial character of prime order, and distinct kernels use disjoint characters. Each has index at least 2, so the probability that any maximal subgroup contains all the samples is at most $(|H_N|-1)2^{-2n-\lambda}<2^{-\lambda}$, since $|H_N|\le N^2$. The union of the prime letters in their known words, with $[i]$, generates a subgroup containing all samples. No enumeration of maximal subgroups or test of generation is part of the procedure. The reason for using the factored sampler, rather than just drawing two uniform Gaussian coordinates, is precisely that the latter gives no fast way to name those prime letters.

Used by [[factored-gaussian-theta-bit-factoring]]; in fact one fresh word per splitting attempt suffices there. [Standalone finite sampler and construction checks](../checks/factored_gaussian_theta.py).