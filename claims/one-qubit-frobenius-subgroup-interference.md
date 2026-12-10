---
id: one-qubit-frobenius-subgroup-interference
title: One controlled translation of a coherent square subgroup reads each required Frobenius bit at constant bias
kind: theorem
status: proved
quantifier: "every explicit probe of cyclic-frobenius-square-subgroup-probe, including arbitrary odd input prime powers"
assumes: []
depends_on: [cyclic-frobenius-square-subgroup-probe]
superseded_by: null
tags: [quantum-factoring, hidden-subgroups, interference, Frobenius, dequantization]
---

The *uncomposed* arithmetic tests in [[all-integer-nonadaptive-square-distance]] each admit the following direct quantum implementation without the factorization. Put $W=E^{\times2}$, draw $z$ uniformly in $A^\times$ and set $y=z\sigma(z)$. Prepare the coherent subgroup state $|W\rangle=|W|^{-1/2}\sum_{v\in W}|v\rangle$. On a fresh control initialized to $|+\rangle$, perform the controlled translation $T_y:v\mapsto yv$ and measure the control in the $X$ basis. Then

$$\Pr[-]=\tfrac12\bigl(1-2^{-j(d-d/h)}\bigr),$$

where $j$ is the number of surviving trivial-Frobenius primes in [[cyclic-frobenius-square-subgroup-probe]]. In particular this is **zero or at least $1/4$**, however large $N$ is. The statement concerns one output qubit, not one qubit of total workspace. For the overall factoring corollary one uses polynomially many such probes and the number-theoretic hypotheses of the unrestricted reconstruction, not a single circuit shot.

Indeed $T_y|W\rangle=|yW\rangle$, and the overlap of the two normalized coset states is exactly $1_{y\in W}$. The probability is $(1-\operatorname{Re}\langle W|T_y|W\rangle)/2$ averaged over $z$; the exact index gives the formula. No Fourier transform on a register of size $N^2$ and no fine-precision probability estimate occurs in this *readout*. State preparation is nontrivial: applying coherent squaring to a uniform register and discarding its input gives the **mixed** uniform law on $W$. For that state $\operatorname{Tr}(\rho T_y)=1_{y=1}$ (nonidentity translations have no fixed element), not $1_{y\in W}$. Drawing a square with classical coins does not simulate this experiment.

To prepare the state from public data, draw random units of $E$ and square them. Their squares are uniform in $W$. If the samples so far generate a proper subgroup, the next increases its size by at least two with probability at least $1/2$. Hence $O(\log |E|+\log(1/\epsilon))$ samples generate $W$ except with probability $\epsilon$, by comparison with Bernoulli trials (at most $\log_2|E|$ increases are needed). Use [Watrous, Theorem 1](../papers/watrous-quantum-solvable-groups.pdf) on this list; the ambient unit group is abelian, the coefficient basis uniquely encodes its elements and multiplication/inversion are polynomial on units. The theorem prepares the uniform pure subgroup state to trace-norm error $\epsilon$ without revealing the generators' CRT components. The same capped sampling as for the SD circuits only incurs a chosen small additional error. A constant budget leaves the ideal gap intact. All of this describes *quantum* polynomial time, not a new general speed bound compared with Shor.

Consequently a classical polynomial-time estimator of the ideal $\Pr[-]$ to additive error $<1/8$ (or a sampler to a sufficiently small fixed error allowing empirical estimation) on this explicit family suffices for full classical randomized polynomial-time factorization under the hypotheses of [[all-integer-nonadaptive-square-distance]]. This target asks for neither an arbitrary quantum circuit simulator nor a general Statistical Difference oracle. [Exact overlap versus mixed-state controls](../checks/subgroup_interference_bit.py).
