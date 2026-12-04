---
id: noisy-unlabelled-local-orders
title: Rare correct residues of unlabelled local orders suffice at a separating base
kind: lemma
status: proved
quantifier: "every fixed positive integer c, all sufficiently large odd composites with at least two distinct prime divisors, and a supplied separating unit and predictions as specified"
assumes: []
depends_on: [noisy-quartic-slope-recovery, one-local-residual-order]
superseded_by: null
tags: [factoring, order-certificates, list-decoding, weak-prediction]
---

Let $n=\lceil\log_2N\rceil$, $a\in(\mathbb Z/N)^\times$, and suppose two primes dividing $N$ have different $v_2(\operatorname{ord}_p(a))$. At each prime $n^{2c+6}<\ell\le2n^{2c+6}$ get one proposed integer residue $b_\ell$. Assume that at least an $n^{-c}$ fraction satisfy $b_\ell\equiv\operatorname{ord}_p(a)\pmod\ell$ for **some** $p\mid N$; the prime can change with $\ell$ and is never identified. Deterministic polynomial postprocessing gives a factor. This replaces constructing a positive global exponent by predicting some low-modulus local-order residues. On a two-prime input the proof loses only a factor of two in agreement.

**Proof.** There are fewer than $n$ distinct prime divisors. Some fixed integer $t=\operatorname{ord}_p(a)<N$ thus agrees on at least an $n^{-(c+1)}$ fraction. Use the integer specialization of the lattice interpolation in [[noisy-quartic-slope-recovery]] with $v=1$ and $d=\lceil4n^{c+1}\rceil$. Its logarithmic size threshold $\log P/(d+1)+d\log N+O(d+\log d)$ is smaller than the logarithm of the agreeing-prime product for this choice of auxiliary range. The resulting integer-root list contains $t$. For each positive $t'<N$ in the list, compute $g=\gcd(a^{t'}-1,N)$. Return any proper $g$; if $g=N$, test the Miller chain of the verified exponent $t'$. For $t'=t$, $g$ contains $p$, and if $g=N$ the chain splits by the assumed difference in local 2-parts. No false list entry can cause an incorrect divisor. This is the $K=1$ per-base distinction of [[one-local-residual-order]].

At $N=pq\equiv5\bmod8$ with both primes $3\bmod4$, $a=2$ works unconditionally. For general odd inputs, if the prediction promise holds **for every** dyadic prime base up to polynomial scale, quadratic Dirichlet GRH supplies separating bases by [[majority-order-relations-grh]]; the same holds for a fixed margin above half the bases as specified there, after trial-dividing small prime factors. No assertion about average agreement across bases replaces that intersection argument. Computing an order in an auxiliary field is not the local-order residue in this lemma. Nor do predicted zeros from tests $\ell\mid t$ suffice: the product of the correctly predicted zero primes divides $t<N$, below the interpolation threshold. An actual predictor remains missing.
