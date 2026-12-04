---
id: two-element-torus-gap-logarithm
title: Two individual conic elements suffice to encode the semiprime gap with a provably long period
kind: theorem
status: proved
quantifier: "all sufficiently large N=pq with distinct odd primes p<q; deterministic in poly(log N) bit time"
assumes: []
depends_on: [paired-torus-gap-logarithm, universal-maximal-order-word-list]
superseded_by: null
tags: [quadratic-tori, quantum-factoring, short-logarithms, derandomization]
---

Given $N$, deterministically find a proper factor or produce a polynomial list of $(D_1,D_2,w_1,w_2,X)$, where $w_i$ is **one** norm-one element in the specified quadratic algebra over $\mathbb Z/N$. On a list member $G=(w_1,w_2)$ and $X=(w_1^{(N-1)/2},w_2^{-(N-1)/2})$ obey

$$X=G^{\pm(q-p)/2},\qquad \operatorname{ord}(G\bmod q)\ge q^{7/4-o(1)}.$$

More generally the period bound is $q^{2-2/A-o(1)}$ for each fixed rational $A>1$ used in the small-norm lemma. Taking $A>4$ supplies the Ekerå–Håstad nonwrapping margin. Each **work label** in the forward orbit now consists of only two quadratic-algebra elements (four residues), regardless of the size of the list of small norm-ball generators used in preprocessing. The theorem does not choose the right parameter pair, recognize the order of a candidate, give a shorter elementary factor search, or implement the Fourier readout.

**Proof.** Use the two opposite local types of [[paired-torus-gap-logarithm]]. Embed each generator of its first norm ball as $(g,1)$ and each of its second as $(1,h)$. Let $k$ be the length of this single generator list. The exponent of its projection at $q$ is the lcm of the two local tuple orders; these are at least $q^{1-1/A-o(1)}$ and divide $q-1$ and $q+1$, respectively. The lcm is therefore at least $q^{2-2/A-o(1)}$. Both the projected and unprojected subgroups have exponent bounded by $2^{4n}$, $n=\lceil\log_2 N\rceil$: the entire group has at most $(p+1)^2(q+1)^2$ elements. Construct the words of [[universal-maximal-order-word-list]] from $k,4n$, and evaluate them in the **global** product group. The same words apply to the unknowable reduction at $q$, so some word realizes its full exponent there. The two signed power congruences survive all word operations. Try both overall target signs if a nonnegative short logarithm is wanted. No field, group decomposition, prime divisor, or order is supplied to the algorithm.

[Quadratic-torus identities](../checks/paired_torus_gap.py) and [finite word-sieve checks](../checks/order_word_sieve.py). The generic order-compression proof and this application are separate so the statement for arbitrary abelian groups can be reused.