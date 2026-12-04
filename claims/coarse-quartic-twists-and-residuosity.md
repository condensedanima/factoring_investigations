---
id: coarse-quartic-twists-and-residuosity
title: Coarse quartic twists reduce verified factor search to fixed-modulus quadratic residuosity
kind: lemma
status: proved
quantifier: "all N=pq with distinct primes p,q both 1 modulo 4; additive error delta on arbitrary unit twists at this same modulus"
assumes: []
depends_on: [two-twist-gauss-split, untwisted-interference-decoding, quartic-trace-ratio]
superseded_by: null
tags: [quartic-interference, quadratic-residuosity, precision, oracle-reduction]
---

Let $F(v)=Z(v)/N$ and $H(v)=T_N(v)^2/(4N)$ on units modulo $N$. These normalizations put both functions in $[0,4]$. Suppose an algorithm finds a divisor using adaptive queries to either or both functions, at this **one modulus**, and works for every oracle within absolute error $\delta$ at every unit. With a quadratic-residuosity decision oracle at the same modulus, one can run that search with $O(\delta^{-2})$ candidate simulations for $0<\delta\le1/8$. Only verified proper divisors are accepted. In particular the overhead is polynomial in $n=\lceil\log_2 N\rceil$ for $\delta\ge n^{-C}$, $C$ fixed. No factorization, character orientation, or nonresidue is needed to start the simulation.

Conversely, given one Jacobi-negative unit $a$, the pair of coarse oracles at error $1/8$ decides quadratic residuosity at this modulus in at most eight scalar readings. A random unit search for $a$ takes two unit trials in expectation; under quadratic Dirichlet GRH a deterministic polynomial-size scan suffices. This is a decision result, not a factoring algorithm with a quadratic-residuosity oracle.

**The four possible readings.** Write $s=(v/p),\ t=(v/q)$. By [[two-twist-gauss-split]] there are signed $x,y\in[-1,1]$ such that

$$F(v)=(1+xs)(1+yt),\qquad H(v)=(1+(2x^2-1)s)(1+(2y^2-1)t).$$

In fact $x=C_p/\sqrt p$ and $y=C_q/\sqrt q$, including the CRT signs. By the signed trace identity in [[untwisted-interference-decoding]], $C_p^2=U_p^2$ for the real Gaussian coordinate in [[quartic-trace-ratio]]. The latter gives $T_p(v)^2=4U_p^2$ on squares and $4(p-U_p^2)$ otherwise. Multiplying the two local formulas proves the second identity.

**Simulate all twists, including adaptive choices.** Use a dyadic grid of spacing at most $\delta/32$ on $[-1,1]$. Enumerate its pairs for $(x,y)$. Moving both coordinates by at most one spacing changes $F$ by at most four spacings and $H$ by at most sixteen: each factor has magnitude at most two and $|2x^2-2x'^2|\le4|x-x'|$. Thus one grid pair gives a fixed valid rounded oracle simultaneously on every unit.

On Jacobi-positive $v$, both signs are $+1$ iff the residuosity oracle accepts; both are $-1$ otherwise. Save the first Jacobi-negative query $a$ on a simulated path. Try both choices for its sign at the first coordinate, $e=\pm1$. At every later Jacobi-negative $v$, query residuosity of $av$: if $av$ is square then the first sign of $v$ is $e$, otherwise it is $-e$. The second sign is its opposite. This branches at most once per grid pair. The true rounded oracle has a matching path through all adaptive queries. For a randomized search run the simulations on the same random tape; the matching branch reproduces that oracle's success probability. Use the search's stated polynomial time bound as a cutoff on *every* branch, including invalid ones. Testing a returned divisor needs no oracle. This argument enumerates possible advice; it does not compute $x,y$ or decide which grid pair is right.

**Decide residuosity at constant normalized precision.** Jacobi-negative units are nonsquares. For a Jacobi-positive $b$, compare the readings at $(v,bv)$ for $v=1,a$. If $b$ is square all true differences vanish. Otherwise $b$ flips both local signs. For a function $(1+As)(1+Bt)$ the two differences then have magnitudes $2|A+B|$ and $2|A-B|$ in some order. The maximum is $2(|A|+|B|)$. Since $\max(|x|,|2x^2-1|)\ge1/2$, some true difference from $F$ or $H$ is at least $1$, even if the odd Gaussian coordinate is small at both primes. Two reading errors of $1/8$ leave a gap: all measured differences are at most $1/4$ in the square case; one is at least $3/4$ otherwise. Compare with $1/2$.

[Direct global-sum checks of the two normalizations, calibration and separation](../checks/coarse_quartic_twists.py). The simulation does not apply to modular Frobenius packets, to queries at other moduli, or to the much finer *unnormalized* precision in [[untwisted-interference-decoding]].