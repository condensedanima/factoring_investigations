---
id: short-log-one-qubit-coherences
title: Chosen dyadic coherences of a one-qubit short-log circuit suffice on all odd semiprimes
kind: lemma
status: proved
quantifier: "every N=pq with distinct odd primes; randomized polynomial-time reduction to chosen-frequency coherence estimates"
assumes: []
depends_on: []
superseded_by: null
tags: [Ekerå-Håstad, phase-estimation, short-logarithms, conditional-measurements]
---

Use the modular multiplication and Fourier registers of [Ekerå–Håstad, §§4.3, 5.2.2](../papers/ekera-hastad.md), with **one** control bit. For known units $g,x\bmod N$ and a power of two $A$, prepare

$$ (2A)^{-1/2}\sum_{a<A}|a\rangle\bigl(|0\rangle|g^a\rangle+|1\rangle|xg^a\rangle\bigr). $$

Here and below $a<A$ starts at zero. Apply the positive-sign QFT of length $A$ to the first register and trace out the last register. Let $B(j)$ be the *subnormalized* control-qubit density matrix in outcome $j$. With $e_A(z)=\exp(2\pi i z/A)$, the scaled coherence is

$$K(j):=2A B_{01}(j)=A^{-1}\sum_{a,b<A} e_A(j(a-b))\,\mathbf1_{g^{a-b}=x}.$$

Suppose $x=g^u$, $0\le u<A/2$, and $r=\operatorname{ord}(g)\ge A+u$. Equality in the indicator requires $a-b=u$, since $|a-b|<A$. Thus $K(j)=(1-u/A)e_A(ju)$, and injectivity on each arm gives $\operatorname{Tr} B(j)=1/A$. Conditional on $j$, measuring Pauli $X$ or $-Y$ gives the real or imaginary component of $K(j)$ in expectation. The quantum circuit samples a **random** $j$; it does not supply a chosen $j$ at constant cost.

**Decode from dyadic labels.** Write $A=2^h$. Given $K(A/2^k)$ to complex absolute error $<1/4$ for $k=1,\ldots,h$, recover $u$ deterministically. If $b=u\bmod 2^{k-1}$ is known, rotate the $k$th estimate by $e_{2^k}(-b)$. The true value is real and equals $+(1-u/A)$ or $-(1-u/A)$ according to the next bit. The margin is $>1/2$; elementary finite-precision rotations preserve its sign. This uses two quadratures and no lattice reduction. It is a choice-of-frequency variant of [Kitaev's powering idea](../papers/short-log-work-measurements.md), not a proof that a random one-bit short-log measurement admits this decoder.

**Choose windows without knowing either prime.** Write $p<q$, $E=(N-1)/2$, $d=(p+q-2)/2$. For any unit $g$, $g^E=g^d$: $E-d=(p-1)(q-1)/2$ is a multiple of both local exponents. Enumerate $B$ a power of two up to $N$, $c=tB$ for $t=4,5,6,7$ with $c\le E$, $A=2B$, and $x=g^{E-c}$. For $d\ge4$ one of the disjoint intervals $[c,c+B)$ contains $d$, with $u=d-c<B$. If the reduction of $g$ generates $\mathbb F_q^\times$, then $r\ge q-1>d\ge4B>A+u$. For a uniform unit this sufficient event has probability $\varphi(q-1)/(q-1)\ge1/(1+\log_2 N)$: the $i$th distinct prime divisor is at least $i+1$ and the Euler product telescopes after this replacement. A nonunit sample may already split $N$. Small $d$ is handled directly. No balance promise, order test or GRH is required.

For every bucket test the decoded candidate $d'=c+u'$ by checking the integral roots of $X^2-(2d'+2)X+N$ and their product. Wrong buckets and insufficient-order bases may yield anything. With polynomially many base trials this is bounded-error randomized polynomial time provided the chosen-frequency routine is polynomial time on all calls and accurate on the indicated nonwrapping inputs (or sufficiently reliably approximated across the successful bucket). Only $O((\log N)^2)$ labels are requested per base. Straight postselection on all these *specified* labels at a large $A$ is not polynomial: each has probability $1/A$ in the favorable window. [[quadratic-work-register-erasure]] gives a different, average-over-seeds classical approximation target for these same coherences. [Finite check](../checks/short_log_coherence.py).