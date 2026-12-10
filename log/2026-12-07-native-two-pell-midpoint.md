# A divisor or a square root of 2 from a Pell cycle

Let $N=pq\equiv7\pmod8$ be a product of distinct primes. The continued fraction of $\sqrt N$, run to its middle, gives either a proper divisor of $N$ or an explicit square root of $2\bmod N$. In particular it **must split $N$** when 2 is nonsquare at both primes. The same holds for $\sqrt{2N}$. The period need not be supplied, but the running time depends on it. A polynomial-budget version using pairs of earlier convergents gave certificates on four matched inputs and missed both signs on larger ones.

A root sets $e=0$ in the [Gaussian signed-gap formula](../claims/native-bit-genus-calibration.md). Given a proper divisor $g$, set $e=0$ for $g\equiv\pm1\pmod8$ and $e=1$ otherwise. The [even half-sum chart](2026-12-07-even-native-quartic-trace.md) then has $u\equiv (N+1)/2+4e\pmod8$. This uses the same predicate, not the same logarithm.

## Why the walk terminates with a witness

Take $D=N$ or $2N$, $a_0=\lfloor\sqrt D\rfloor$. Start at $(P_0,Q_0)=(0,1)$ and iterate

$$a_j=\lfloor(a_0+P_j)/Q_j\rfloor,\qquad P_{j+1}=a_jQ_j-P_j,\qquad Q_{j+1}=(D-P_{j+1}^2)/Q_j.$$

For the convergent $A_{j-1}/B_{j-1}$, $A_{j-1}^2-DB_{j-1}^2=(-1)^j Q_j$. Indeed the complete quotient $(\sqrt D+P_j)/Q_j$ gives $A_{j-1}=P_jB_{j-1}+Q_jB_{j-2}$ and $DB_{j-1}=P_jA_{j-1}+Q_jA_{j-2}$; subtract using the convergent determinant. Store only the numerators modulo $N$. Return a proper $\gcd(Q_j,N)$ on sight. At $Q_j=2$ the sign must be positive since $(-2/N)=-1$, so return $A_{j-1}\bmod N$.

Here is the midpoint argument. For cyclic indexing replace $(P_0,Q_0)$ by $(a_0,1)$; it has the same successor. The reduced states have $0<P<\sqrt D$, $\sqrt D-P<Q<\sqrt D+P$ and $Q\mid D-P^2$. The step preserves these conditions: $P'$ is the unique lift of $-P\bmod Q$ in $(\sqrt D-Q,\sqrt D)$, and $P'>0$ since $a\ge1$ if $Q>\sqrt D$, while $P'>\sqrt D-Q$ otherwise. In particular $\sqrt D-P'<Q<\sqrt D+P'$ (use $P'+P=aQ$). The involution $H(P,Q)=(P,(D-P^2)/Q)$ reverses the step: from $H(P_j,Q_j)=(P_j,Q_{j-1})$ the reverse lift is $P_{j-1}$. Thus the finite reduced orbit is a cycle. As $H$ sends cyclic state 0 to state 1, it sends state $j$ to state $1-j$ modulo the period $L$. At the first return $Q_L=1$, the norm identity forces $L$ even: $x^2-Dy^2=-1$ is impossible at the prime $3\bmod4$ dividing $N$.

At $j=L/2$ this symmetry gives $P_{j+1}=P_j$, hence $Q_j\mid 2P_j$. Every odd prime in $Q_j$ then divides $D$, hence $N$. An even $Q_j$ has only one factor of 2: $D-P_j^2$ is $6\bmod8$ for odd $D$ and odd $P_j$, or $2\bmod4$ for even $D$ and even $P_j$. Only the cyclic initial state has $Q=1$, by the reduced inequalities. Finally $Q_j<2\sqrt D<N$. The middle denominator therefore gives one of the advertised witnesses. Each step has polynomial bit cost. Counting $P$ and divisors of $D-P^2$ gives $L\le\sqrt D\max_{k\le D}\tau(k)=N^{1/2+o(1)}$ as an upper bound, not polynomial in the input length.

For $\max(p,q)\le C\min(p,q)$ only $O(C)$ states of the entire cycle can give either readout directly. If $r\mid\gcd(Q,N)$, then $r\mid P$, and $P/r<\sqrt{2C}$, $Q/r<2\sqrt{2C}$. For $Q=2$ the reduced interval and the parity of $P$ leave just one lift. Thus even a uniform cycle position with its convergent numerator supplied hits with probability $O(C/L)$. This bound is for a single-state test.

## Shorter relations and a limit on repeating the walk

Pool the first $T$ denominators of both fields, pairing each $Q_j$ with $X_j=A_{j-1}\bmod N$ from its own field. Include the virtual row $(Q,X)=(1,1)$ of positive sign. For two rows of the same sign test by integer square root whether $Q_iQ_j=2^b t^2$ with $b=0$ or $1$. Denominators sharing a prime with $N$ have already given a divisor. For $b=1$ return $X_iX_j/t\bmod N$, a root of 2. For $b=0$ test $\gcd(X_iX_j-t,N)$. These are two-row continued-fraction factoring relations with a specified extra target. No auxiliary factorization is needed. The program buckets the odd parts by necessary local conditions, then checks the exact product. At $T=\operatorname{bitlength}(N)^2$ this takes at most $O(T^2)$ comparisons on $O(\log N)$-bit integers; a miss gives no bit.

Allowing arbitrary integer powers of two chosen rows adds nothing to this test. Reducing an exponent by $2k$ removes $A_{i-1}^{2k}\equiv((-1)^iQ_i)^k\bmod N$ from the numerator and $Q_i^k$ from the positive rational square root used to normalize it. Only a global sign can change. A miss therefore excludes every factor-bearing square and every twice-square relation on at most two of the unit rows in that prefix; it does not exclude longer dependencies.

Even an unlimited supply of **norm-2 points in one field** cannot provide two independent roots. Write $\alpha=x+y\sqrt D$ of norm 2. The totally positive integral unit $\alpha^2/2$ has scalar coefficient $x^2-1\equiv1\pmod N$. It is an odd power of the fundamental totally positive unit $\eta$: an even power would put $\sqrt2$ in $\mathbb Q(\sqrt D)$. Under $\sqrt D\mapsto0\bmod N$ the image of $\eta$ squares to 1, so that odd power forces its image to be 1. For any other norm-2 point $\beta$, $\beta\bar\alpha/2$ is an integral norm-one unit: the two coordinates of each point are odd for odd $D$, and the scalar is even for even $D$. The unit is $\pm\eta^k$, hence the scalar residues of $\alpha,\beta$ agree up to global sign. This concerns norm 2 in the moving fields, not norm $N$ in the fixed field $\mathbb Q(\sqrt2)$. Crossing fields can split: at $N=287$ the walks give roots 17 and 24, whose difference gives 7. At $N=391$ they give $363\equiv-28$ and $28$; even all norm-2 points from both fields give just that one sign pair.

## Public-input runs

[Standalone CPython checker](../checks/native_two_pell_midpoint.py): run `python3 checks/native_two_pell_midpoint.py` for the panel, or append `514807148543 --pairs` to replay the cross-field row. CPython 3.14.8. The panel builder chose primes before examining any Pell rows. All six products are $-1\bmod4096$; each of $p-1,p+1,q-1,q+1$ has a prime divisor above 4096. Neither walk receives those primes. A row $(m,j)$ means denominator $Q_j$ for $D=mN$.

| $N$ | 2 square? (control) | $T$ per field | Short pair: witness and rows | First witness step in either plain walk |
|---:|:---:|---:|:---|---:|
| 176936222719 | yes | 1444 | root 64458696342; $(2,205),(2,223)$ | 85840 |
| 141473312767 | no | 1444 | divisor 534707; $(1,119),(1,169)$ | 80938 |
| 514807148543 | yes | 1521 | root 426384985441; $(2,227),(1,229)$ | 46248 |
| 630595469311 | no | 1600 | divisor 1202387; $(1,44),(1,470)$ | 101211 |
| 32281863593197752319 | yes | 4225 | miss | not run to completion |
| 32282210733943807999 | no | 4225 | miss | not run to completion |

On all 252 eligible pairs of primes below 200, the two uncapped walks together found 201 direct divisors, 24 divisors by comparing roots, and 27 root-only certificates. These counts do not estimate an asymptotic success probability. Neither the bounded pair test nor the period bound supplies a polynomial-time decision on all promised inputs.
