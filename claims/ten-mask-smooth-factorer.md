---
id: ten-mask-smooth-factorer
title: Ten common random translates suffice at the deterministic smooth-sieve schedule under GRH
kind: theorem
status: proved
quantifier: "every sufficiently large rough modulus per batch; complete zero-error factorization on each input with expected bit bound"
assumes: [Dirichlet-GRH]
depends_on: [contracting-smooth-relations, friable-cover-exceptional-fraction, majority-order-relations-grh]
superseded_by: null
tags: [index-calculus, deterministic-factoring, derandomization, smooth-numbers]
---

Use $S=\sqrt{\log m\log\log m}$, $Y=\lceil e^{2S/5}\rceil$, $H=\lceil e^{13S/10}\rceil$. Under Dirichlet GRH, an explicit batch using **ten independent uniform units in total** constructs an exponent annihilating all $r=\pi(Y)$ prime bases, with failure probability at most $\exp((-1/10+o(1))S)$ for each $Y$-rough modulus $m$. Different rows need not succeed on the same mask. This gives complete factorization in expected $L_N[1/2,1.7]$ time under GRH, without the uniform friable-cover conjecture. It is the common-translate construction, not a randomized speed record.

Let $C\subseteq G=(\mathbb Z/m)^\times$ consist of classes with a $Y$-smooth lift up to $mH$. Test membership and find a lift by sieving the $H$ candidates in the class, as in [[friable-progression-factorer]]. Set $Q=2\operatorname{bitlength}(mH)+1$. For masks $s_1,\ldots,s_{10}$, precompute whichever denominator lifts $v_k\equiv s_k\pmod m$ exist. For each prime $b_j\le Y$ seek a $k$ with such a denominator and a numerator lift $u_j\equiv s_k b_j^Q\pmod m$. Both lifts come from the ordinary sieve. Then

$$b_j^Q\equiv u_j/v_k\pmod m,\qquad \sum_i|v_{b_i}(u_j)-v_{b_i}(v_k)|\le2\log_2(mH)<Q.$$

One successful mask per row suffices by [[contracting-smooth-relations]]. No independence between rows, distribution of $b_j^Q$, or random-matrix assumption is used.

Write $\delta=1-|C|/|G|$. For *any* fixed unit $a$, a uniform $s$ misses $C\cap a^{-1}C$ with probability at most $2\delta$. By [[friable-cover-exceptional-fraction]], $\delta\le\exp((-1/20+o(1))S)$. The ten masks are independent of one another. A union bound over the $r\le\exp((2/5+o(1))S)$ fixed powers therefore bounds total failure by $r(2\delta)^{10}\le\exp((-1/10+o(1))S)$. All failures are observable: a row has no lift pair. The sieve and determinant bounds are those of [[friable-progression-factorer]], multiplied by at most a constant number of scans.

For complete factorization, strip small prime powers first; on the remaining rough cofactor use its own schedule, which has no larger cutoffs. Draw exact uniform units by rejecting nonunits; the expected number of draws per unit is $1+o(1)$ since $\sum_{p\mid m}1/p\le(\log_2 m)/Y$. Repeat independently on a failed batch. A successful $E$ annihilates the same small bases on every divisor of $m$; use the active quadratic character as in [[majority-order-relations-grh]] at the original rough cofactor's scale. Primality and perfect-power tests handle terminal cases. Interleave trial division for finitely many small inputs. No random masks are needed after the first successful batch.

**Deterministic target.** A public list $T_m$ would suffice if for every tested $a=b_j^Q$ at least one $s\in T_m$ belongs to $C\cap a^{-1}C$. A list of $\exp(o(S))$ masks costs the same leading constant. Monolithic coverage of every residue is a stronger sufficient condition: the single mask 1 then works. High density proves the random result; it does not prove that an explicit small list works. [Exact mask and failure checks](../checks/contracting_smooth_returns.py).
