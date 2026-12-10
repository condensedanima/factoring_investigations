---
id: prescribed-square-prime-pair-compression
title: Two split primes compress a prescribed modular square without seeing its root
kind: theorem
status: proved
quantifier: "every odd N >= 3 and every unit t that is a square modulo N"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, square-congruences, quadratic-forms, sealed-roots, prime-sampling]
---

Given only $N,t$, a classical Las Vegas algorithm returns a proper divisor or integers $A,w$ with

$$1\le A\le (2/\sqrt3)\sqrt{2N},\qquad \gcd(A,N)=1,\qquad w^2\equiv tA\pmod N.$$

Its expected bit cost is polynomial in $\log N$, uniformly in the **prescribed** square $t$. No representation of $t$ as a square, factorization, GRH, or prime estimate in a growing progression is used. The numerical bound applies to $A$, **not** to $w$ or to the modulus on which a root of $A$ would be needed. The construction is different from [[crt-oriented-norm-square-classes]], where the indexed output labels are not chosen in response to an input square.

**Couple the residues before searching for primes.** Write $G=(\mathbb Z/N)^\times$. Draw independent uniform units $s,v$, rejecting nonunits or returning their proper gcd. Set $b_1=s$, $b_2=tv^2/s$ in $G$. Since $t\in G^2$, the pair is generated equivalently by drawing a uniform coset $C$ in $G/G^2$, then two independent uniform members of $C$. Indeed, conditional on $s$, the second residue is uniform in $s^{-1}G^2=sG^2$. This equivalence is only an analysis of the sampler: it never computes the coset or a local Legendre symbol at a divisor of $N$.

Put $B=N^3$, $Z=8NB$. For each $b_i$ let $c_i\in[0,8N)$ be $b_i$ modulo $N$ and 3 modulo 8. Independently draw $j_i$ uniformly in $[B,2B)\cap\mathbb Z$, setting $P_i=c_i+8Nj_i$. Choose $k\in\{1,2\}$ uniformly and retain the trial if $P_1,P_2$ are distinct primes and $(-kN/P_i)=+1$ for both. Use exact polynomial-time primality testing. All sampled integers have $O(\log N)$ bits.

For one marginal, the candidate is uniform on the $B\varphi(N)$ eligible integers in $[Z,2Z)$. Every prime $3\bmod 8$ in the interval is eligible. By the prime number theorem at **fixed** modulus 8, their proportion is $\gg 1/\log N$. Each such prime is good for exactly one of the two $k$, since $(2/P_i)=-1$. Write $g(C,k)$ for the one-candidate good probability conditional on the coset and $k$. Before removing repeats the simultaneous probability is $\mathbb E_{C,k}g(C,k)^2\ge(\mathbb E_{C,k}g(C,k))^2\gg1/\log^2 N$. Even given the two residues, coincident candidates cost at most $1/B$. Uniform unit rejection costs $O(\log\log(3N))$ draws in expectation. For termination on every input, test one trial divisor per unsuccessful round; on exhausting them the modulus is prime and an ordinary prime-modulus square root gives $A=1$. This does not change the asymptotic expected cost.

**Produce the row.** Set $M=P_1P_2$. Find a root of $-kN$ at each prime by the exponent $(P_i+1)/4$, with either sign, then combine the two roots to $h\bmod M$. In the lattice $x\equiv h y\pmod M$, Gauss-reduce with squared length $x^2+kNy^2$. A shortest nonzero vector $(X,Y)$ satisfies

$$0<X^2+kNY^2\le (2/\sqrt3)M\sqrt{kN}.$$

The Gram determinant is $kNM^2$ and a Gauss-reduced companion has squared length at least that of the shortest vector and absolute projection coefficient at most $1/2$. Exact binary Gauss reduction costs polynomial bit time here. Set $A=(X^2+kNY^2)/M$, a positive integer. Since $M\equiv tv^2\bmod N$, take $w=X/v\bmod N$. A nonunit $A$ gives a proper gcd: the displayed upper bound is $<N$ for $N\ge3$. Otherwise $w^2=tA$ as claimed. No dependence on a retained square root is hidden in the reduction or its choice of signs.

There is an exact statement about the root. Fix the accepted primes, the multiplier and all tie and orientation choices, made without consulting $v$. Then $v$ is uniform on the roots of $P_1P_2/t$ modulo $N$. For a unit output, $v\mapsto X/v$ is a bijection from this fiber to the roots of $tA$. Hence $w$ is uniform even conditional on these public data. The law of the primes and $A$ itself is independent of the prescribed square $t$.

If $t=a^2$ was made from a private uniform unit $a$, this yields the rooted small integer $(w/a)^2=A$ at the **original** modulus. Conversely a root of this $A$ obtained independently of the private $a$ gives a root of $t$ by division, so the usual mixed-sign test applies. This last observation does not extract a root of $A$ from its prime factorization. For the distribution of $A$ and the limits on iterating see [[prime-pair-compression-height-floor]].

Verified by [exact small-input checks](../checks/prescribed_square_compression.py), including the square-coset coupling, both choices of quadratic form, nonunit and global-sign outcomes, and a mixed-root outcome. Finite checks do not prove the prime density or the running time.
