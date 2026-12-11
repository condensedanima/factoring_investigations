---
id: scalar-qr-factorization
title: Complete factorization reduces to scalar quadratic residuosity in monogenic orders
kind: theorem
status: proved
quantifier: "every binary N >= 2, arbitrary prime support and multiplicities; one nonadaptive batch, success at least 99/100"
assumes: []
depends_on: [frobenius-squareclass-kernel, compact-prime-conductor-torsor, public-character-row-span]
superseded_by: null
tags: [factoring, quadratic-residuosity, Frobenius, decision-to-search, etale-algebras]
---

Given an odd $A>1$, an integer $a$ coprime to $A$, and a monic densely presented $f\in\mathbb Z[X]$ of positive degree with discriminant prime to $A$, ask if $a$ is a square in $(\mathbb Z/A)[X]/(f)$. Complete integer factoring reduces to this bit by a randomized polynomial-time truth-table reduction. Every $f$ can be irreducible over $\mathbb Q$. All queries have the same $A$, the input stripped of small prime powers. The decoder reports failure rather than returning an incorrect list. Conversely the factorization of $A$ suffices for deterministic polynomial-time decision. This is a different question from scalar QR in $\mathbb Z/A$ alone.

**Targets.** For $n=\lceil\log_2(2N)\rceil$, take primes $\ell\ge7$ in $3\bmod4$ in order until their product exceeds $N^2$, so their maximum $L=O(n)$ by the prime number theorem in this progression. Put $r=\lceil\log_2(1000n^2)\rceil$, $D=2^r L^2$. Strip primes through $4nD^2$, retaining full powers. If $A=1$ finish. For every $d=h^b\parallel (\ell-1)/2$ form the additive log character $L_{\ell,d}$ modulo $d$ with the same primitive root $g_\ell$ for all components. The character of a unit $x$ is the logarithm of $x^{(\ell-1)/d}$ to the base $g_\ell^{(\ell-1)/d}$. Add, for each $d$, the auxiliary rows of [[public-character-row-span]], amplified to total failure at most $1/1000$ over all $d$. Use [[compact-prime-conductor-torsor]] to construct the rank-$d$ cyclic algebras for all rows, with specified generators. Conductors can have polynomial bit length rather than polynomial value.

**Read the line.** Independently label the primes by the Legendre bits of $r$ uniform units modulo $A$. The chance of any zero or repeated label is at most $(n+\binom n2)2^{-r}\le 1/1000$. Use [[frobenius-squareclass-kernel]] to query each nonzero label's occupancy and localize as follows. For fixed $d$ write $S=\mathbb Z/d$ and $F(p)=(L_t(p))_t$ for the unknown column over all rows. For every ordered pair $s,t$, including equal indices, the tensor of their two algebras has geometric group $S^2$ and Frobenius $(L_s(p),L_t(p))$. Query, for each label and $j\in S$, whether
$$
(1,j)\in \langle (L_s(p),L_t(p))\rangle
$$
by testing the scalar in the lemma with $b=z\,g(z)$ for that translation $g$. All ranks are at most $2^r d^2\le D$. For $Q$ membership decisions, take $\lceil\log_2(1000Q)\rceil$ independent trials per decision and require every test to answer square. On singly occupied labels the chance of any error is at most $1/1000$. No quotient construction is used.

For a column with $L_s(p)$ a unit, the sole passing $j$ is $L_t(p)/L_s(p)$; a nonunit never admits a passing $j$. The diagonal pair identifies every available pivot. The full rank of the columns modulo $h$ ensures one exists per column. Thus the normalized column $b_p=F(p)/L_s(p)$ is known, indexed by label. The columns are still independent modulo $h$, so an invertible minor over $S$ gives the unique decomposition of the public vector
$$
F(A)=\sum_p\lambda_p b_p,\qquad \lambda_p b_p=e_p F(p)=F(p^{e_p}).
$$
The latter equality follows by uniqueness, not by dividing by $e_p$. At each target $\ell$, CRT of the target entries gives the log of $W_p=p^{e_p}$ modulo $(\ell-1)/2$. Twice this log determines $W_p^2\bmod\ell$. CRT over targets with the same label gives the integer $W_p^2$; take its positive square root, then the largest exact power exponent of $W_p$. Validate primality, distinctness and product after restoring stripped factors. Any malformed intermediate result or failed check means failure.

**Tables and bit bounds.** For each resulting finite free étale $R=\mathbb Z/A$-algebra $E$ of rank $m$, take a uniform element $x$ and the characteristic polynomial of its multiplication matrix. At $p\mid A$ any two of the $m$ distinct geometric evaluations agree on $x$ with probability at most $1/p$ (one nonzero linear equation). A union bound gives probability at most $n\binom m2/\min_{p\mid A}p<1/4$ of a discriminant not coprime to $A$. Test by gcd. Success gives a power basis by the Vandermonde determinant in each fibre and hence over $R$. Lift the monic polynomial coefficientwise to be Eisenstein at 2, possible since $A$ is odd. This is the primitive element step of [[separable-root-decision-factoring]] applied to the entire query. The scalar is unchanged. Determinants and polynomial arithmetic have polynomial bit cost. The original tensor tables themselves also lift to free integral algebras by lifting the quadratic radicands in the integral tensor basis.

All units are sampled from free tables of rank $m\le D$, a uniform element being nonunit with probability at most $nm/\min p<1/4$ by reduction to field factors. Test the multiplication determinant by gcd. Sample coefficients by capped fair-bit rejection, likewise cap the unit and power-basis searches. For a deterministic polynomial upper bound $J$ on the calls, use $\lceil\log_2(1000J)\rceil$ attempts per call (count inner coefficient calls using the outer caps). Coupling to unbounded independent draws costs at most $1/1000$ total failure; the sum of the four bounds is below $1/100$. All tests, including those for unoccupied labels, are prepared before receiving answers.

**Reverse direction.** At $p\mid A$ where $a$ is nonsquare, there must be no odd-degree field factor. Test for such factors by $\gcd(f,X^{p^j}-X)$ modulo $p$ for odd $1\le j\le\deg f$ by modular powering. Unit roots lift through all powers of $p$ by Hensel. In a multiplication table the number of field factors is the dimension of the fixed space of Frobenius; adjoining $\sqrt a$ doubles this dimension precisely when $a$ is square everywhere.

[Worked example and finite checks](../checks/scalar_qr_factorization.py). At $A=253$ and label coordinates $(-1,2)$, the cubic rows at 7 and 13 with primitive roots 3 and 2 give lines $(1,1)$ and $(1,2)$; the public sum $(0,2)$ decomposes into $(1,1)+(2,1)$. The test uses the actual two cubic algebras and $z=x-y$ for these slopes. For the remaining target logs at $7,19,31,43$ it uses factor-backed projected subgroups, not a public QR implementation.

For the presentations take $x=\zeta_7+\zeta_7^{-1}$, $y=\sum_{k\in\{\pm1,\pm5\}}\zeta_{13}^k$. The three conjugates sum to $-1$ in both cases. At 7, $x^2-2$ gives the power-2 conjugate, so the power-3 conjugate is $1-x-x^2$ and $x^3+x^2-2x-1=0$. At 13 let $y_i$ be the power-$2^i$ conjugate (cyclic indices). Multiplying out gives $y_i^2=4+y_{i+1}+2y_{i+2}$, thus $y_1=2-2y-y^2$. The first three power sums are $-1,9,-16$, giving $y^3+y^2-4y+1=0$. Both polynomials have discriminant supported on the corresponding conductor.

The finite check fixes one root $x$ in $\mathbb F_{p^3}$ and ranges over the three roots $y$. The three norms $(x-y)^{1+p+p^2}$ are $\{1,8,10\}$ at $11$ and $\{4,13,14\}$ at $23$. Each list has mixed signs, and the sign of a norm equals the sign in the cubic field. Thus $z$ distinguishes both nontrivial cyclic permutations of the three factors at each prime.

See also [[general-factorization-bit-perfect-zk]] for the earlier quotient-and-relations construction with a different decoder.
