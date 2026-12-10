---
id: power-window-predictor-inverts-logarithms
title: A weak power-window classifier inverts arbitrary logarithms to the same base
kind: theorem
status: proved
quantifier: "each modulus and generator, every target in its cyclic subgroup, every bounded single-work-value classifier with the stated window gap"
assumes: []
depends_on: [weak-power-window-test-recovers-order]
superseded_by: null
tags: [order-finding, discrete-logarithm, Shor, hardcore-predicates, classical-readout]
---

Under the hypotheses of [[weak-power-window-test-recovers-order]], let $h$ be **any** element of $\langle g\rangle$ modulo $N$. The same weak classifier for base $g$ recovers the unique $u\in[0,r)$ with $h=g^u$, in randomized polynomial time in $\log N,R,1/\epsilon$ and the test cost. It need not predict arbitrary translated windows in advance. Giving only an estimate of the *distance between the two distributions*, rather than code or repeatable access to a test on a fresh residue, does **not** meet the hypothesis.

First recover $r$ using the dependency. Write $e(t)=\exp(2\pi it)$, $f(t)=\mathbb E T(g^t)$. The window gap gives a signed $0<|j|\le J=\lceil8R^2/\epsilon^2\rceil$ with $|A_j|=|\mathbb E_{t\bmod r}f(t)e(-jt/r)|\ge\tau=\epsilon/[4R(1+\log J)]$. The test is real, so take $j>0$. If $r\le2J$, enumerate powers. Otherwise estimate all $J$ coefficients to complex additive error $\tau/100$ by sampling known $t$; take the largest estimated magnitude. On the good estimation event its true magnitude exceeds $0.97\tau$.

For $k=0,\ldots,K=\lceil\log_2(8r)\rceil$, query the *unchanged* test on $h^{2^k}g^t$. The corresponding Fourier mean is
\[
 B_k=\mathbb E_{t\bmod r}T(h^{2^k}g^t)e(-jt/r)=e(2^kju/r)A_j.
\]
Estimate each $B_k$ to $\tau/100$. Dividing by the reference estimate of $A_j$ gives absolute complex error below $1/20$ from the target unit phase. Rounding its argument to the nearest multiple of $1/128$ of a turn gives $b_k\in[0,1)$ with $\|2^kju/r-b_k\|_{\mathbb R/\mathbb Z}<1/8$. A union bound and bounded-variable concentration cost polynomial time. This uses known modular multiplication and squaring of the **given target**, no exponent oracle for it.

Put $m_k=\operatorname{nint}(2b_k-b_{k+1})$. For $\theta=ju/r\bmod1$ write $2^k\theta=b_k+s_k+e_k$, $s_k\in\mathbb Z$, $|e_k|<1/8$. Then $m_k=s_{k+1}-2s_k$, since $|e_{k+1}-2e_k|<3/8$. Thus $b_K/2^K+\sum_{k<K}m_k/2^{k+1}$ is within $1/(8\cdot 2^K)$ of $\theta$ modulo one. Multiply by $r$ and round modulo $r$ to recover $ju\bmod r$. The congruence has $\gcd(j,r)\le J$ solutions. Check $g^v=h$ for each and return the unique canonical solution. The same test and reference coefficient work for arbitrarily many targets with fresh estimates. Amplify or verify if trying several public widths.

**Independent samples do not evade the implication.** For a joint test on $m$ independent elements from one of the two windows with acceptance gap $\epsilon$, put a fresh single test element in a uniformly random position between independent samples from window one on its left and window zero on its right. Those surrounding elements can be generated with known exponents. Telescoping gives signed gap $\epsilon/m$. This argument does not cover samples coupled through the *same hidden exponent*, or a statistic only estimated on a succinctly described distribution.

This is a hard-core-predicate phenomenon in the sense of [Blum–Micali](https://doi.org/10.1137/0213053), not a claim to have broken discrete logarithms. The inference here includes unknown composite order, any inverse-polynomial macroscopic window gap, and a possibly nonprimitive harmonic. See [[balanced-power-windows-imply-prime-dlog]] for the consequence when the base is random and only balanced composites need be handled. [Finite translation, nonprimitive-phase and CRT controls](../checks/power_window_log_transfer.py).

Closer precedents: [Long–Wigderson](https://doi.org/10.1137/0217021) for blocks of leading discrete-logarithm bits at a prime, and [Håstad–Schrift–Shamir](https://www.csc.kth.se/~johanh/discretelogcomposit.pdf) for hard exponent bits on Blum integers under factoring hardness. The input here is a repeatable adjacent-window test on a specified arbitrary cyclic subgroup; the translation proof uses neither a designated output bit nor a known prime-field generator.
