---
id: additive-window-fourier-factor-extraction
title: A weak test of adjacent quadratic-label windows reveals a proper divisor
kind: theorem
status: audited
quantifier: "every odd N with a proper nontrivial selector period m dividing N, every bounded randomized test, and every 1<=H<=m/2"
assumes: []
depends_on: [quadratic-additive-residue-labels]
superseded_by: null
tags: [factoring, Fourier-learning, hidden-period, classical-statistics]
---

Fix the quadratic channel $K$ of [[quadratic-additive-residue-labels]] and $1<m<N$. Consider encodings of two adjacent public intervals $[0,H)$ and $[H,2H)$, with $x$ drawn uniformly in each. If $2H\le m$ these experiments have TV at least $1-2\delta$; the label sampler is explicit and $\delta$ may be exponentially small. If a classical test on the public transcript distinguishes these experiments by $\epsilon$, there is a randomized algorithm to factor off a proper divisor in time polynomial in $\log N,m/H,1/\epsilon$ and the test and sampling costs. The hidden period, its scale ratio and an informative frequency are not supplied to the learner: one can use a promised lower bound on $\epsilon H/m$, or try thresholds by doubling their reciprocals. No claim that the test has been found.

Indeed $F(x)=\mathbb E[T(K(x))]\in[0,1]$ is a bounded, chosen-query evaluable **periodic expectation** on the known additive group $\mathbb Z/N$. By CRT-invariant sampling its Fourier coefficients vanish outside $jN/m$. Write $f$ for its function on $\mathbb Z/m$. The difference of its two window means is a linear combination of its nonconstant Fourier coefficients. The absolute weight on $j\ne0$ is at most $2\min(1,m/(2H\min(j,m-j)))$, by summing a geometric progression on each interval. All the weights sum to at most $(2m/H)(1+\log m)$. Hence for some $j\in\{1,\ldots,m-1\}$,
\[
 |\widehat F(jN/m)|=|\widehat f(j)|\ \ge\ \frac{\epsilon H}{2m(1+\log m)}.
\]
Apply [Akavia–Goldwasser–Safra, Theorem 5](../papers/akavia-goldwasser-safra.md) to list heavy Fourier coefficients on this known group. Queries to the expectation can be estimated by independent bounded observations; equivalently use independent observations for the factors in the learner's correlation estimates. Capped samplers with uniform error much smaller than the coefficient threshold perturb every coefficient by at most that error. Check the gcd of every returned nonzero index with $N$. At an indicated frequency it is a multiple of $N/m>1$ and is strictly smaller than $N$. Harmonic number $j$ need not be a unit; a proper divisor suffices.

For $N=pq$ with distinct odd primes take one $D$ of Jacobi sign $-1$, so $m$ is one of the two primes on **every** draw, with no balance assumption. Trying all dyadic $H$ costs $O(\log N)$ scales and includes one with $m/8\le H\le m/4$ for $m\ge5$ (small factors can be removed). If an efficient test has an inverse-polynomial gap at such a scale on an inverse-polynomial fraction of those selectors on each input, the reduction factors semiprimes in BPP. Training and scoring a proposed test on fresh labeled samples from either interval requires no factors; its test-time input excludes $x$, the interval bit and the private mask. The information-theoretic decoder in the dependency is not being substituted for this test. Nor is this a claim that coherently evaluating a classical randomized circuit leaves a coset state: the frequency argument is about the **classical conditional expectation**.

[Small-ring label tests](../checks/additive_selector_labels.py); [window/shift controls](../checks/additive_interval_phase.py). The earlier full-center square measurement used a separately supplied Fourier frequency; here the learner queries the selected additive input, and the putative test sees only the resulting label and public parameters.

Verified by the [cold Fourier review](../log/additive-period-discovery.md#cold-review). The AGS weight threshold is the square of the required coefficient magnitude.
