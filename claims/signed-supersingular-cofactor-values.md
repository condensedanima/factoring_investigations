---
id: signed-supersingular-cofactor-values
title: Normalized division polynomials of the hidden cofactor are publicly evaluable at regular inputs
kind: theorem
status: audited
quantifier: "every N=pq with distinct primes p,q>3 both congruent to 3 modulo 4; arbitrary monic finite free branch of explicit degree for the characteristic-polynomial readout"
assumes: []
depends_on: []
superseded_by: null
tags: [integer-factoring, elliptic-curves, division-polynomials, Frobenius, resultants]
---

Let $E:y^2=f(x)=x^3+x$. Use the classical division functions $x([m]P)=L_m(x)=\phi_m(x)/\psi_m(x)^2$, with $\psi_1=1$, $\psi_2=2y$. For $r=p,q$ and $s=N/r$, these are **polynomial identities** in $\mathbb F_r[X]$:

$$-\psi_N(X)=\psi_s(X^{r^2}),\qquad \phi_N(X)=\phi_s(X^{r^2}).$$

In particular, at any scalar $w\bmod N$, $-\psi_N(w)$ gives the *normalized signed* value $\psi_s(w)$ separately at each prime. For any monic $g\in(\mathbb Z/N)[X]$ of degree $d$, the characteristic polynomial of $-\psi_N(X)$ in $(\mathbb Z/N)[X]/g$ gives, modulo $r$, the multiset polynomial $\prod_{g(\alpha)=0}(Y-\psi_s(\alpha))$ including multiplicities. The computation uses polynomially many bit operations in $\log N$ and $d$; it neither finds a root of $g$ nor expands $\psi_N$. A cofactor Kummer endpoint alone cannot distinguish these normalized values.

**Proof.** The terms at $x,-x$ in the quadratic-character formula for the trace of $E/\mathbb F_r$ cancel because $(-1/r)=-1$. Frobenius $F_r$ therefore satisfies $F_r^2=[-r]$; in particular $L_r=X^{r^2}$. The standard multiplication numerator has degree at most $r^2$, forcing the nonzero denominator $\psi_r$ to be constant in this characteristic. To fix its sign, the odd-index division recurrence gives $\psi_m(0)=(-1)^{(m-1)/2}$ for odd positive $m$: $\psi_1(0)=1,\ \psi_3(0)=-1$, all even values vanish at $(0,0)$, and exactly one of the two terms of $\psi_{2k+1}=\psi_{k+2}\psi_k^3-\psi_{k-1}\psi_{k+1}^3$ survives. Thus $\psi_r=-1$. The composition identity $\psi_{sr}(P)=\psi_s([r]P)\psi_r(P)^{s^2}$ gives the first assertion, since $s$ is odd and $x([r]P)=x(P)^{r^2}$. The identity for $L_N=L_s\circ L_r$ gives the numerator assertion after multiplying denominators. The $r^2$-power permutes the geometric roots of $g$ with multiplicities since $g$ has coefficients in $\mathbb F_r$. The characteristic-polynomial assertion follows by triangularizing multiplication over the algebraic closure, also for repeated roots. Consecutive odd $\psi_j$ and even $\psi_j/(2y)$ obey division-free doubling recurrences of bounded width, so evaluating a specified index costs $O(\log N)$ quotient-ring steps. The final characteristic polynomial can be computed over the integers and reduced, or by division-free determinant arithmetic over the base.

**A divided differential with an exceptional locus.** Put $V_n=L_n'/n$ in characteristic zero, written integrally as $V_n=y([n]P)/y(P)=(\psi_{2n}/(2y))/\psi_n^4$. The first identity is pullback of the invariant differential; the second follows by composition with $\psi_2$. For odd $n$ both numerator and denominator are polynomials in $x$. On the supersingular fiber $V_r=-f(X)^{(r^2-1)/2}$. Consequently

$$-V_N(X)=f(X)^{(r^2-1)/2}V_s(X^{r^2}).$$

At scalar $w$ with $f(w)\psi_N(w)$ a unit, $-V_N(w)$ gives **the genuine separable derivative divided by $s$** at each prime: the multiplier of $V_s$ is one by Fermat. This does not compute $s$. At the branch $w=0$, translation by the order-two point identifies its local Kummer coordinate to first order with the square of a group parameter, hence $L_s'(0)=s^2$ and $V_s(0)=s$. The multiplier vanishes there and the public value is zero. At poles or nonunits the regular-input assertion does not apply.

[Public quartic coefficient Frobenius and the earlier endpoint algorithm](../log/2026-12-09-semisimple-kummer-cofactor.md): evaluating the polynomial identities at $\kappa W$ gives the normalized values on the quartic as well. [Exact controls](../checks/signed_cofactor_values.py) include the order-four coordinate where the endpoint is fixed for every odd scalar, a regular nonzero divided derivative, the failed branch extension, a repeated-root resultant and order-three orientation signs. These are point-value and finite-rank multiset algorithms, not separable circuit reconstruction or a factoring algorithm.
