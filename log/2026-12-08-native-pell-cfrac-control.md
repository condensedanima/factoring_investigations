# The native Pell test versus ordinary continued-fraction factoring

The [midpoint argument](2026-12-07-native-two-pell-midpoint.md) computes the previously missing predicate on $N=pq\equiv7\pmod 8$, but its cost depends on the period. A midpoint denominator either exposes a proper gcd or is 2, in which case the corresponding convergent is a square root of 2 modulo $N$. A negative instance cannot return a root. The polynomial-budget two-row variant missed one positive and one negative 65-bit instance. I tried longer dependencies on the same inputs, including an ordinary CFRAC control.

**Algorithms.** Let $n=\operatorname{bitlength}(N)$, $B=n^2$. Both algorithms receive only $N$, try at most $2B$ denominators and use the identical odd-prime base through $B$. Each Pell row gives $x_j^2\equiv(-1)^j Q_j\pmod N$; test $\gcd(Q_j,N)$ first. Strip the known primes, including 2. An opaque square tail is divided out of $Q_j$ and its square root out of $x_j$. Two equal nonsquare tails $c$ in $Q_i,Q_j$ instead give the usable row $(Q_iQ_j/c^2, x_ix_j/c\bmod N)$, with the product sign. Inverses are taken only after the unit check. No assumption that a leftover is prime, no supplied prime divisor, and no factorization oracle. Partial rows with different overlapping composite tails need not be joined; a miss does not exclude all dependencies of the raw inputs.

* **Control:** Use $\sqrt N$ alone. Include sign and the parity of the 2-valuation as binary coordinates. On each kernel basis vector form the positive integer square root $t$ of the product and test the gcd of $\prod x_i/t-1$ with $N$.
* **Native:** Interleave rows of $\sqrt N$ and $\sqrt{2N}$, and omit the 2-coordinate. The total on a basis relation is now $2^e t^2$, $e\in\{0,1\}$. If $e=1$, the algorithm verifies $z^2=2\pmod N$ and retains $z$. Compare later roots with $z$ by gcd. If $e=0$, do the ordinary split test. Both runs stop when a proper divisor is verified. Neither runs a period-length search.

This is classical continued-fraction factoring, with 2 as a possible extra target. For a fixed collection of signed unit rows, recognizing a second inequivalent root of 2 does **not** enlarge the factor-bearing square-relation space: multiplying the two twice-square relations gives an ordinary square relation, after canceling repeated rows. The tested question is whether the extra field supplies useful rows sooner, or whether the bit becomes available before factoring the input.

**Two previous misses, total raw denominators until event.**

| $N$ | Native certificate for 2 | Native factor | One-field CFRAC factor |
|---:|---|---|---|
| 32281863593197752319 | root 5962171963298211597 at 2603 | 7516206727 at 2701, via two roots | 7516206727 at 1453 |
| 32282210733943807999 | nonsquare: divisor 4294967477 is $5\bmod 8$ | 4294967477 at 4147 | 4294967477 at 2943 |

These inputs have a prime $>4096$ dividing each of $p-1,p+1,q-1,q+1$ by construction in the midpoint panel. Both algorithms also split all four smaller frozen inputs. On four additional pre-specified SHAKE-selected inputs (48- and 64-bit primes, both truth values at each size), neither found a factor and the native run found no root at the same polynomial schedule. Thus these are new public-input certificates on the two previous misses, not evidence of a shortcut to factoring.

[Standalone run](../checks/native_pell_relation_control.py): `python3 checks/native_pell_relation_control.py`, CPython 3.14.8, standard library. Trial seeds, prime progression and budgets are in the script; only the generator sees the primes. Every returned factor is checked by division and each modular root is checked by squaring.