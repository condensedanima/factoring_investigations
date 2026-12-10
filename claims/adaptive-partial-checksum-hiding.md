---
id: adaptive-partial-checksum-hiding
title: Adaptive inspection of a constant fraction of pad orientations can leave the entire message statistically hidden
kind: obstruction
status: proved
quantifier: "every semiprime and selector of the scalar checksum theorem, t=400 ceil(log2(2N)) independent pads, at most floor(t/12) opened pads"
assumes: []
depends_on: [scalar-hidden-prime-checksum]
superseded_by: null
tags: [factoring, statistical-distance, additive-encoding, adaptive-tests]
---

In [[scalar-hidden-prime-checksum]] take $n=\lceil\log_2(2N)\rceil$ and $t=400n$. Give an observer the factors if desired, **all** squares, all $a_{ij}$ and $\gamma_j$, and the actual checksum. It can adaptively open up to $\lfloor t/12\rfloor$ pads, obtaining *every* sign mask of such a pad and even its full private root $k_i$. Its view at every fixed message is within
\[
 (p+q)e^{-t/24}+(N-1)(\sqrt3/2)^{t/12}
\]
of a common law independent of the message. Thus it cannot weakly distinguish the two windows with that access, even with unlimited computation. The claim counts pads whose orientation-dependent data are inspected, not arithmetic gates: an aggregate that reads all masks is outside its scope.

For any prime $s=p,q$ and nonzero frequency $j\bmod s$, the uniform squares have independent pad magnitudes with $\mathbb E\cos^2(2\pi j k_i/s)<1/2$. With probability at least $1/3$ the squared cosine is $\le3/4$ by Markov. A Chernoff bound gives at least $t/6$ such pads, except with probability $e^{-t/24}$ for that frequency. Union bound over the two prime fields. The good event is a property of the public squares alone. For every allowed opened subset, every nontrivial CRT character then retains at least $t/12$ small cosines at one of its nonzero local components.

Conditional on the squares, $a_{ij}$ and $\gamma_j$ **but before conditioning on the checksum**, all the root signs are independent and fair at both primes: negating a root component and sending each private $u$ there to $\gamma_j/u$ preserves every $a_{ij}$ and the conditional sampling law. Fix, arbitrarily, orientations and masks on any allowed set. The conditional checksum is a translate of the sum of the other independent pads. Every nontrivial normalized characteristic function has magnitude at most $(\sqrt3/2)^{t/12}$. Fourier inversion gives a *relative pointwise* error at most $\eta=(N-1)(\sqrt3/2)^{t/12}$ against uniform, for every checksum value, message and partial opening on the good event. An average bound for a fixed opened set would not suffice here.

In the comparison experiment draw all pre-checksum data normally and give an **independent uniform checksum**. Fix the observer's coins. For a specified leaf, the seen checksum and opened values determine the entire sequence of queries; the leaf adds no constraint on unopened masks. The real-to-comparison likelihood ratio at that leaf is the conditional probability of its checksum given the specified partial opening, divided by $1/N$. The pointwise bound therefore survives adaptive choices made *after seeing* the checksum. Average over side data and the bad-square event to obtain the displayed bound. Reading all orientations still permits efficient decryption with the factors: this obstruction does not contradict the construction.

[Exact adaptive leaf-law control](../checks/adaptive_checksum_openings.py).
