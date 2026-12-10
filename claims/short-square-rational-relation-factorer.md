---
id: short-square-rational-relation-factorer
title: Ordinary rational square relations from the square-root window factor at the alpha-Dixon constant one
kind: theorem
status: audited
quantifier: "all integers N>=2; fixed b>0 or C>1; complete verified factorization, expected bit complexity"
assumes: []
depends_on: [short-square-smooth-relation-law, cogentic-sparse-relation-space]
superseded_by: null
tags: [factoring, smooth-numbers, Dixon, sparse-linear-algebra]
---

Write $S=\sqrt{\log N\log\log N}$. There is a classical zero-error factorer using the rational congruences $w^2=a\bmod N$, $1\le a\le\sqrt N$, of [[short-square-smooth-relation-law]]. With $Y=\exp(bS)$ its expected bit time is

$$\exp\!\big((\max\{b+1/(4b),2b\}+o(1))S\big),$$

and workspace is $\exp((b+o(1))S)$. Thus $b=1/2$ gives coefficient $1$ in time and $1/2$ in space. Alternatively $Y=(\log N)^C$, any fixed $C>1$, gives expected time $N^{1/(2C)+o(1)}$ and polynomial space. These are asymptotic **upper bounds for this rational-relation method**, not a general factoring speed record.

Remove small primes up to $Y$, and handle primes and perfect powers directly. On a remaining odd $Y$-rough composite with at least two distinct prime divisors, take independent trials of the smooth-relation theorem on that modulus using its own schedule; a factor found during unit tests can be used at once, or such gcds may instead be rejected to keep the trial law. The initial stripping costs $Y\operatorname{polylog}N$. Write $r=\pi(Y)$ and collect $r+1$ smooth columns. A successful draw occurs with probability $\rho=\exp(-(1+o(1))u\log u)$, $u=\log(\lfloor\sqrt N\rfloor)/\log Y$. The mean number of proposals is $(r+1)/\rho$, with $u\log u=(1/(4b)+o(1))S$ at the subexponential schedule and $(1/(2C)+o(1))\log N$ at the polynomial schedule. This is a rare-event estimate on the actual arithmetic sampler, not an independence conjecture about smoothness and square characters.

**Cost of testing smoothness.** Batch $\lceil Y\rceil$ proposals (failures can occupy empty slots). For $P=\prod_{l\le Y,\ l\ \mathrm{prime}}l$, form $P^{\lceil\log_2(2N)\rceil}$. A label $a$ is $Y$-smooth iff the remainder at $a$ vanishes. A product/remainder tree tests the whole batch in $Y\operatorname{poly}(\log N)$ bit operations and storage, using fast multiplication; see also [Bernstein, §14.5](https://cr.yp.to/2006-aws/notes-20060309.pdf). The extra final batch costs at most this bound. Trial divide only the needed smooth labels to recover their full valuations. This costs $Y^2\operatorname{poly}(\log N)$ in total. In particular no oracle factors a rejected cofactor.

Each parity column has $O(\log N)$ nonzero entries. A nonzero binary dependence is obtainable, with verification, in expected $Y^2\operatorname{poly}(\log N)$ bit time and $Y\operatorname{poly}(\log N)$ bits. One may take the symmetric block matrix and random diagonal projection proof in [[cogentic-sparse-relation-space]], generalizing its three-dimensional right nullspace to dimension at least one: on the semisimple event the kernel projection of a uniform vector is uniform there; its right part is nonzero with probability at least $1-1/Q$ over the extension field $\mathbb F_Q$, $Q\ge64(2r+1)$. A nonzero binary-basis coefficient of this right part gives a verified binary relation. This finite-field linear algebra step does not use any estimate of the Cogentic factoring manuscript. At the polynomial schedule ordinary elimination suffices.

For a dependency $T$ use the known valuations to form the integer root of $\prod_{i\in T}a_i$ modulo $N$, and divide $\prod_{i\in T}w_i$ by it. The result is uniform on the $2^{\omega(N)}$ CRT roots of unity: the accepted labels, the public factors, and the relation selector have not seen the sealed roots. One fresh nonempty relation therefore splits with probability $1-2^{1-\omega(N)}\ge1/2$. On failure repeat independently. Recurse on verified factors (or use a worklist), with at most $O(\log N)$ successful splits. Storage can be reused at each split. All claimed bounds are invariant under this polynomial overhead and all finite exceptions can be covered by trial division.

[Vallée, Theorems 5–6](https://doi.org/10.1090/S0025-5718-1991-1068808-2) obtains $\sqrt{4/3}$ from the $N^{2/3}$ window. The new smooth-law proof makes the $\alpha=1/2$ value $1$ effective for this type of rational square relation. [Lenstra–Pomerance, Theorem 10.5](../papers/lenstra-pomerance.md) already proved general expected time with coefficient $1$ by a class-group algorithm, and the repository's [Cogentic baseline](../papers/cogentic-randomized.md) is on the smaller $L[1/3]$ scale. Here imaginary quadratic classes *generate* rows; the final dependency and its two roots are ordinary integer arithmetic. This gives a concrete factoring use for the small-square generator, while its sharp polynomial-base probability rules out reaching polynomial time just by tuning the smoothness bound. [Exact small-modulus checks](../checks/short_square_rare_relations.py).
