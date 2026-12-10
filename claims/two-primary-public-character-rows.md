---
id: two-primary-public-character-rows
title: Public cyclic characters of order a power of two span the hidden-prime coordinates modulo two
kind: lemma
status: proved
quantifier: "all d=2^f >= 2 and odd A; computation polynomial in d, log A and the requested failure-bit bound"
assumes: []
depends_on: [compact-prime-conductor-torsor, public-character-row-span]
superseded_by: null
tags: [factoring, characters, Frobenius, exceptional-zero, prime-conductors]
---

The full-rank auxiliary-row conclusion of [[public-character-row-span]] also holds for $d=2^f$ with the rows represented by **order-$d$** prime-conductor torsors. The hidden columns are indexed by the distinct primes $p_i\mid A$, even if their multiplicities are even. Compute $L_{t,d}(A)$ publicly; the local values are only used in the proof. This allows target primes with $4\mid\ell-1$ in the CRT decoder.

Given a proper span mod 2, fix a nonzero annihilator with subset product $b=\prod_{i\in I}p_i>1$. Its odd prime valuations make $\sqrt b\notin K=\mathbb Q(\zeta_d)$. The abelian field $L=K(\sqrt b)$ has a unique nonidentity element $s$ fixing $K$. A prime with this Frobenius is $1\bmod d$ and $(b/t)=-1$; the parities of its oriented order-$d$ logs therefore have nonzero product pairing with the annihilator, since $(-1)^{L_{t,d}(b)}=(b/t)$. This does not require finding $b$.

Use [Thorner–Zaman, Theorem 1.4](../papers/thorner-zaman-chebotarev.pdf#page=3), taking the abelian subgroup to be the *whole* group of $L/\mathbb Q$: fixed field $\mathbb Q$, conductor parameter at most $4dA$ by the quadratic and cyclotomic conductor formulas. An exceptional real character with negative sign on $s$ improves the main term. One with positive sign is trivial on $\operatorname{Gal}(L/K)$, hence has conductor at most $d$. For such a character the effective bound $1-\beta\gg d^{-1/2}/\log^2(2d)$ near one follows from the class-number and derivative argument in [[public-character-row-span]]; the only exceptional character considered is nonprincipal. For an octave with $\log X=(d\log(2A))^C$ and sufficiently large constant $C$, the depleting term is negligible and the relative errors at both endpoints are small. In the favorable exceptional case the extra main term is increasing; its endpoint errors are bounded by an absolute small fraction of the ordinary octave main term. There are $\gg X/(\varphi(d)\log X)$ escaping primes. Use independent random integer trials in that octave and retain primes $t\equiv1\bmod d$ outside $A$ and the targets. An order-$d$ orientation is obtained from a random unit power with probability $1/2$. [[compact-prime-conductor-torsor]] realizes the specified row in bit time polynomial in $d,\log t$. In each fresh block of sufficiently many independent trials a proper span then grows with high probability; at most $\log_2 A$ increases suffice. The unknown subset and its field vary with the deficient span, not with the trial generator.

[Finite cyclic row and target controls](../checks/small_degree_targets.py). No claim about a deterministic small prime-conductor menu is made.
