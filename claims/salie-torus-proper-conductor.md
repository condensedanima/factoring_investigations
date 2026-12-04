---
id: salie-torus-proper-conductor
title: Summing a Salié intensity and a torus intensity isolates one prime conductor
kind: theorem
status: proved
quantifier: "all distinct odd primes p,q, N=pq, every D with Jacobi symbol (D/N)=-1 and every unit input t"
assumes: []
depends_on: [jacobi-twisted-torus-trace, deterministic-salie-intensity-decoding]
superseded_by: null
tags: [conductor, Salie-sums, quadratic-tori, deterministic-reduction, interference]
---

Let $N=pq$, and fix a public $D$ with $(D/N)=-1$. Call the prime where $D$ is a square $r$, the other $b$; which is which is not given. For unit $t$ let $\Sigma_N(t)$ be the symmetric Salié sum of [[deterministic-salie-intensity-decoding]] and $H_D(t)$ the intrinsic norm-tagged torus trace sum of [[jacobi-twisted-torus-trace]]. Put

$$F_D(t)=\frac{|\Sigma_N(t)|^2+|H_D(t)|^2}{4N}.$$

Then for $\bar b=b^{-1}\bmod r$,

$$F_D(t)=4\cos^2(4\pi t\bar b/r)=2+2\cos(2\pi f t/N),\qquad f=4b\bar b\pmod N.$$

In particular $f\equiv4\bmod r$, $f\equiv0\bmod b$. This specific sum of **two squared magnitudes** cancels the entire dependence on the inert additive coordinate. It is not necessary to evaluate their phases, pick which summand is larger, or recognize $r$ beforehand. Every prescribed $D$ of negative Jacobi symbol works. A small one is obtainable by the quadratic-character prime bound used in [[paired-torus-gap-logarithm]].

**Proof.** In CRT additive coordinates write $A=4\pi t\bar b/r$, $B=4\pi t\bar r/b$. The Salié factors at the two primes, after removing Gauss sums and unit signs, are $2\cos A,2\cos B$. For the norm-tagged torus the factor at $r$ remains $2\cos A$, whereas at $b$ it becomes $-2i\sin B$. The product of the local Gauss magnitudes squared is $N$ in either calculation. The two normalized intensities are therefore $4\cos^2 A\cos^2 B$ and $4\cos^2 A\sin^2 B$. Their sum is the stated single tone. At nonunits the unmodified transforms on the squarefree modulus instead vanish. To extend the tone to a function of exact least period $r$ on all residues, set its value at zero to four; a proper input gcd already gives both primes, so use the explicit formula there. The frequency is nonzero mod $r$, and an odd prime does not divide 4.

**Readout and limit.** If the *pooled* quantity alone admits a deterministic approximation to $1/50$ at chosen unit $t$, then $(\tilde F_D(t)-2)/2$ approximates the unknown cosine to $1/100$. Use the anchor, paired scales $s\pm2^j$ and dyadic unwrapping of [[deterministic-salie-intensity-decoding]] directly on that cosine. The final constant-size list contains $f$ or $-f$; test each label by gcd. A nonunit query already splits $N$. This gives deterministic polynomial-time splitting with $O(\log N)$ adaptive queries, without an evaluator for either constituent intensity separately. Conversely a factorization gives $F_D$ to any polynomial-bit precision. The identity does not supply this estimator: directly summing publicly computable phases and taking their squared magnitudes is not polynomial in the input length. The frequency here is additive, not the frequency of the [short-log orbit](two-element-torus-gap-logarithm.md).

[Checks, including both orientations and all unit scales on small composite moduli](../checks/salie_echo_readout.py). The Salié evaluation is classical; we make no literature-priority claim for the complementary trace identity.