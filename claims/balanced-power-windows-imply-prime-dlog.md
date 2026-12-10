---
id: balanced-power-windows-imply-prime-dlog
title: Power-window prediction on random bases of balanced semiprimes solves prime-field discrete logs of prime order
kind: theorem
status: proved
quantifier: "every family of polynomial-time power-window tests with inverse-polynomial coverage and gap on every balanced distinct odd semiprime; every prime-order subgroup of every prime field"
assumes: []
depends_on: [power-window-predictor-inverts-logarithms]
superseded_by: null
tags: [factoring, discrete-logarithm, random-self-reduction, CRT, Shor]
---

Suppose a uniform classical algorithm gives tests on individual integer residues for [[weak-power-window-test-recovers-order]]. On **every** balanced $N=pq$ ($p<q\le2p$), for a $\delta(n)$ fraction of uniform unit bases there is a useful public dyadic width $H$ with $r/8\le H\le r/2$ and gap $\epsilon(n)$, $n=\lceil\log_2(2N)\rceil$. Assume inverse-polynomial lower bounds for both. An inverse-polynomial fraction **conditional on Shor-separating bases** also suffices. Test construction may train using known exponents; include its success probability in the joint coverage. Then there is a randomized polynomial-time algorithm for the discrete log in **every prime-order subgroup of $\mathbb F_p^\times$**. Neither the factorization of $p-1$ nor a generator of the full prime field is required. The classifier is never called at a prime modulus. This applies to a proposed sufficient condition for factoring, not to factoring algorithms in general.

Input: prime $p$, a base $u$ of specified prime order $\ell\mid p-1$, and $v=u^x$. We know $p$: it is part of the discrete-log instance. Choose a prime $p<q\le2p$ with $\ell\nmid q-1$. This is an effective construction. If $\ell$ is at most a sufficiently large constant times $\log p$ or at most $4/\delta_*$, enumerate the logarithm directly; here $\delta_*$ is an inverse-polynomial lower bound for the **unconditional** coverage for input lengths in this range. Otherwise the prime number theorem gives $\gg p/\log p$ primes in the interval and at most $p/\ell+1$ excluded integers. Uniform trials and polynomial-time primality testing find a suitable prime with high probability. Finitely many small $p$ may be handled directly; this uses only the ordinary prime number theorem, not prime distribution in a varying progression.

Choose an actual uniform unit $g\bmod N$ with $N=pq$; denote its CRT components by $(A,B)$. The event $\ell\nmid \operatorname{ord}_p A$ has probability $\ell^{-v_\ell(p-1)}\le1/\ell$. Independently of where the promised good bases are concentrated, at least $\delta_*-1/\ell$ of all trials are good **and** have $\ell\mid\operatorname{ord}_p A$. The separating-base variant uses that at least half of the units separate: in each of the two residue groups the largest atom of the 2-adic order valuation has mass at most $1/2$, so independent valuations agree with probability at most $1/2$.

On such a trial the unique subgroup of order $\ell$ in $\langle g\rangle$ projects injectively onto $\langle u\rangle$ and trivially to $\mathbb F_q^\times$ since $\ell\nmid q-1$. Thus $(u,1)$ and $(v,1)$ are both in $\langle g\rangle$, even though we did not program the residues of $g$ and do not know the logarithm being sought. Construct the two targets by CRT. Invoke [[power-window-predictor-inverts-logarithms]] at the polynomially many public widths with the **same** random base and trained test for both targets. At a good width it recovers the order $r$ and their logs $L_u,L_v\in[0,r)$. Both logs are multiples of $r/\ell$, and $L_u/(r/\ell)$ is nonzero modulo $\ell$. Return
\[
 x=\bigl(L_v/(r/\ell)\bigr)\bigl(L_u/(r/\ell)\bigr)^{-1}\pmod\ell .
\]
Discard ill-formed candidates and check $u^x=v\bmod p$ before accepting. Wrong widths, orders returned on bad bases, or failed training cannot create a false logarithm. Polynomially many trials suffice. The target's trivial CRT component does not restrict the *classifier's training inputs* or the distribution of queried elements: multiplying by either target permutes the same cyclic subgroup.

Consequently the work-register window test is not a factoring-only target: knowing the balanced modulus's factors does not remove the prime-field log problem from a universal method. No separation of the complexities of factoring and discrete log is asserted. [[power-window-linear-dimension]] and [[power-window-polynomial-panels]] narrow specific candidate tests without assuming logarithms are hard. [Standalone prime-order embedding controls](../checks/power_window_log_transfer.py).
