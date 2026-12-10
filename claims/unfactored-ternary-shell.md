---
id: unfactored-ternary-shell
title: Exact uniform integer three-square samples at an unfactored target
kind: theorem
status: proved
quantifier: "all nonnegative integer targets and every common binary cap M >= 1"
assumes: [quadratic Dirichlet GRH]
depends_on: [aligned-ideal-class-proposal]
superseded_by: null
tags: [three-squares, sampling, Hurwitz-quaternions, nonmaximal-orders]
---

An expected polynomial-bit-time classical algorithm given $n$ reports emptiness or samples all ordered signed $x^2+y^2+z^2=n$ **exactly uniformly**, without a squarefree, prime, or supplied-factorization promise. At a common cap $M$ a single trial can instead assign the *same raw probability* $\asymp1/(\sqrt M\log^3(2M))$ to every individual point at any target $0\le n\le M$. There are versions at smaller dyadic caps with exactly computable relative weights. Neither the class numbers nor the number of square divisors is needed.

Remove $4^a$ by homothety and discard reduced targets $m\equiv7\pmod 8$. For a proposed content $d$ with $d^2\mid m$, put $t=m/d^2$, $D=-t$ if $t\equiv3\pmod8$ and $D=-4t$ otherwise. [Pollack–Schorn, §§2.2–3](../papers/pollack-schorn-three-squares.pdf#page=5) give a primitive base point $v$: the vector $e_3$ in their unimodular ternary form has norm $t$. Their auxiliary prime search works under the stated quadratic GRH by the cyclotomic prime-count bound with no exceptional real zero; or take bit length $\Theta(\log^2(2t))$ for the octave as in the implementation. View $v$ as a pure Hurwitz quaternion. Bézout on its coordinates shows $H\cap\mathbb Q[v]=O_D$, **including when $t$ has an odd square factor**.

Modulo conjugation by the 24 Hurwitz units, $\operatorname{Pic}(O_D)$ acts freely on primitive points of norm $t$: for an invertible ideal $I$ take a generator $q$ of $HI$ and send $v$ to $qvq^{-1}$. Locally $q=u_p a_p$ with $a_p$ generating $I_p$ and $u_p$ a Hurwitz unit. Intersecting $HI$ with the embedded field recovers $I$; since the centralizer of $v$ is that field, stabilizing the unit orbit forces $I$ principal. The stabilizer under actual unit conjugations has size $w_D=|O_D^\times|$.

There is one such class orbit unless $t\equiv3\pmod8$, when there are two. At an odd prime each primitive pure matrix is nonscalar modulo $p$, so a cyclic-vector basis puts it in the companion form of $X^2+t$ over $\mathbb Z_p$, also at conductor primes. At 2 a rational intertwiner can be made a Hurwitz unit exactly when its norm valuation lies in the valuation subgroup of the field norms. For $t\equiv1,2\pmod4$, respectively $1+v$ or $v$ has norm of valuation one. For $t\equiv3\pmod8$ the local quadratic field is unramified and the subgroup is $2\mathbb Z$; conjugation by $1+i$ exchanges the two types. If a rational intertwiner $z$ has the required local types at all primes then $I=\mathbb Q[v]\cap Hz$ is locally principal, $HI=Hz$, and gives the desired class globally. This proves the orbit count $o_t\in\{1,2\}$ without assuming maximality at odd conductor primes. In particular $r_3^*(t)=(24/w_D)o_t h(D)$.

Give $d$ raw mass $1/(Bd)$ by one dyadic harmonic draw, $B=\operatorname{bitlen}\lfloor\sqrt M\rfloor$. Use the tunable mass in [[aligned-ideal-class-proposal]] with $Y=4M+4$, a common $Z=2^L\ge256Y^4$, and $K=dK_X$, where at dyadic bound $X=2^j\ge m$ take $K_X=Z/(512\cdot 2^{\lceil j/2\rceil})$. The size condition holds since $|D|\le4m/d^2$. Choose the $o_t$ starts fairly, act by the proposed class, conjugate by a uniform Hurwitz unit, thin by $o_t/w_D$, and multiply by $2^a d$. A full point has a unique content on the reduced shell. Its raw mass is exactly
\[
 \frac1{Bd}\frac{dK_X P_Y}{18(L+1)ZY}\frac1{o_t}\frac{w_D}{24}\frac{o_t}{w_D}
 =\frac{K_XP_Y}{432 B(L+1)ZY},
\]
independent of the point. At zero keep a single distinguished output of a norm-one trial. For non-dyadic $M$ use its next power of two. Normalize by retrying the *whole* trial at scale $m$, not the potentially enormous original $4^a m$. Under quadratic GRH, $h(D)\gg\sqrt{|D|}/\log(2M)$: there are $\gg T/\log T$ split primes in an octave at large fixed-power $T=(2M)^C$, and each reduced inverse-class lattice accounts for $O(T/\sqrt{|D|})$ ideals there. Thus the primitive points alone give inverse-polylogarithmic success. The exceptional $D=-3,-4$ unit stabilizers are already in the formula.

[Full derivation and source comparison](../log/2026-12-08-ternary-class-shell.md). [Actual sampler and exact checks across classes, contents, and dyadic orbits](../checks/ternary_class_sampler.py). This is a normalized sampler on a free sphere, not a means of prescribing an unknown binary plane class or factoring $n$.
