# Tetrahedral round: the within-class sampler is complete, the readout is not

The brainstorming branch reported no new algorithm and ran no computation. The corrections below distinguish its proposals from what holds. The [class-size readout](../claims/tetrahedral-class-pair-entropy.md) and [character bound](../claims/tetrahedral-character-readout-bound.md) are subsequent derivations with [reproducible controls](../checks/tetrahedral_class_pair_readout.py).

Inputs read: [[tetrahedral-frobenius-rerandomization]], [[cubic-square-class-quartic-compression]], [[fixed-conic-image-inversion-factors]], [[shanks-cubic-probe-rerandomization]], and the logs `cubic-random-readout-wave`, `graph-readout-invention`, `inert-singer-graph`, `split-graph-analysis`.

## Verdict

The sampler alone does not label one of its ordinary outputs. Its support **size** does distinguish the hidden class types, and the existing cubic symbol resolves the remaining orientation up to exchanging the primes. The size comparison is in SZK; a BPP estimator is not known.

## 1. Barrier

### 1.1 No side channel through the sampler *[inference]*

The twisted conic has $r+1$ local directions; at most fourteen are rejected, by [[cubic-square-class-quartic-compression]]. Thus the acceptance probability is $1+O(1/r)$, not necessarily identical in the four classes. The regular **output** count is the accepted **input** count divided by the local fiber size $12$, $4$, or $3$. These are different main terms.

### 1.2 What repeated samples can amplify

The proposed universal bound $\operatorname{TV}(P^k,Q^k)\le\sqrt{2k}\operatorname{TV}(P,Q)$ is false: take a point mass versus a Bernoulli law of mean $\delta=1/100$. At $k=4$ the product distance is $1-(1-\delta)^4>\sqrt8\,\delta$. Independent maximal couplings give the sharp general upper bound $1-(1-\delta)^k\le k\delta$. Even that bound applies to a small **TV distance**, not merely a small bias for one test. Full laws on different strata have disjoint supports.

### 1.3 Which bounded-degree statistics are covered

The following distinctions matter when specifying the test:

- identity versus double transposition is decided by the root count of the fixed quartic $Q_t(Y)$, a plane curve in $(t,Y)$;
- The cyclic Shanks cover is the quotient of the projective $x$-line by $S(x)=-1/(1+x)$. There are two geometric fixed points, not three; its source has genus zero. The orbit $\{0,-1,\infty\}$ over the pole is unramified for this cubic cover.
- Either oriented 3-cycle is distinguished by the cyclic quotient over a single prime. On the promise that both primes are inert, their orientation agreement is already decidable by the public aggregate [[shanks-cubic-explicit-aggregate]]: the sum is zero exactly when the orientations are opposite.

A rational function valued in $\mathbb F_r$ has no specified real-valued mean until a readout is chosen. The uniform estimate in [[tetrahedral-character-readout-bound]] covers multiplicative-character means, with the cyclic cubic exceptions made explicit. It does not cover arbitrary postprocessing: the Boolean test that the fixed quartic has a rational root already separates identity from double transposition perfectly over a known prime.

### 1.4 The parametrization adds no invariants *[inference]*

Geometric invariant rational functions descend to the quotient. This does not imply that every measurable statistic of a sampled point is such a function. Nor can one average over all twelve geometric deck maps on the rational points of a twist: a deck map need not preserve that rational locus.

### 1.5 Coherent sampling requires erasing the randomness

A reversible classical sampler with uniform accepted seeds gives $\sum_w |w\rangle|\pi(w)\rangle/\sqrt{\#w}$. Tracing out the seeds produces a mixture. It does not prepare the pure uniform stratum state. If that state **can** be prepared, its Fourier zero probability is $|S|/N$; this already separates the six centralizer products at constant additive precision. There is no need to estimate nonzero character sums for that experiment. Efficient seed erasure remains an extra requirement.

### Shared hidden assumption

The bounded-character approach and the entropy comparison access different quantities. A leading term survives in the support size even when elementary character averages cancel. The open algorithmic problem is to estimate a class-dependent quantity efficiently, without an SZK oracle or clean state supplied as input.

## 2. Scoped next unsolved steps

- **S1.** The multiplicative-character part is resolved in [[tetrahedral-character-readout-bound]]. Arbitrary raw coefficient bits or Boolean image tests are outside its hypotheses.
- **S2.** For two primes already promised inert, orientation equality is decidable with the existing symbol. Deciding in BPP **whether both are inert in the first place**, without the promise, is a different task. [[tetrahedral-class-pair-entropy]] distinguishes those cases in SZK.

## 3. False leads recorded

- $\gcd(f_t(X),X^N-X)$ does not generally count rational Shanks roots. The roots of $X^N-X$ **in** $\mathbb F_p$ are zero and the $\gcd(p-1,q-1)$-th roots of unity. The polynomial gcd may also see nonrational roots in extensions. Exponentiating to $N$ is not applying the local $p$-Frobenius.
- On the $(V4,V4)$ stratum, $\gcd\!\left(Q_t,\,(Y+a)^{(N-1)/2}-1\right)$ does **not** split with local Euler exponents. $(N-1)/2$ is not $(p-1)/2$; the selected set is membership in a subgroup of unknown index, so the usual quadratic-character probabilities do not apply. No factor follows.
