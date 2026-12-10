# Exponent scans for Jacobi words on the cubic torus

Let $N=pq$ with the cyclic cubic split at $p$ and inert at $q$. For a scalar word on the torus write $\Delta_p$ for the split mean on $T^2$ minus the split mean on $T$, and $\mu_q$ for the common inert mean. Condition each on a nonzero local norm. CRT gives unit-conditioned Jacobi total variation $|\Delta_p\mu_q|/2$. Without conditioning, zero masses must also be retained. The [finite fixture](../checks/graph_readout_invention.py) reproduces the twelve mixed CRT laws at $N=187,209,323$, raw and conditioned.

## Three-term sign

For $\operatorname{Nm}(1+u+M(u))$, $M(u)=u^N/\sigma u$, the corrected CPython 3.14.8 scan gives these maxima (rounded):

| Local quantity | Exhaustive prime and exponent ranges | Maximum |
|---|---|---:|
| $p\lvert\Delta_p\rvert$ | Every prime $5\le p\le131$, every split exponent $e\bmod(p-1)$ in $u^e/\sigma u$ | 12.46 |
| $q\lvert\mu_q\rvert$ | Every prime $5\le q\le31$, every inert exponent $A\bmod(q^2+q+1)$ in $u^A$ | 4.76 |

Restricting to the actual $N$-exponents in both inert orientations on the mixed grid $p\in\{11,17,31,43,61\}$, $q\in\{7,13,19,23,29,31\}$, $p\ne q$, the maximum of $N|\Delta_p\mu_q|$ was $18.6062$ (rounded). These finite counts establish no rate for primes going to infinity. Exploratory counts without a saved fixture are not used here. The proved short-slope and unbalanced bounds are in [[three-term-torus-graph-obstruction]]; the typical balanced case is open.

There is also an algebraic statement independent of the scan. On the geometric split torus each factor $1+x_i+x_i^e/x_{i-1}$ is geometrically irreducible: use the two independent coordinates $x_i,x_{i-1}$ and solve the linear Laurent equation for $x_{i-1}^{-1}$. The leading coefficient $x_i^e$ is a unit and the resulting nonzero Laurent polynomial is not a unit. The three-factor product therefore has an odd divisor on the torus even if some factors coincide. It is not a monomial times a rational square. This says nothing on its own about the size of the finite-field sum when the exponent grows.

## Six related words

At the split primes $13,19,31,43,61$ the fixture also evaluates $\operatorname{Nm}(1+u+u^N)$, $\operatorname{Nm}(1+u)\operatorname{Nm}(1+M)$, $\operatorname{Nm}(1+M)$, $\operatorname{Nm}(1+u+M^2)$, $\operatorname{Nm}(1+u+\sigma M)$ and $\operatorname{Tr}(1+u+M)$ at all exponents. On this grid, $p|\Delta_p|>15$ implies either that one of $e,e+1,e\pm(p-1)/2,e+1\pm(p-1)/2$ is within 14 of a multiple of $p-1$, or that $\gcd(e(e+1),p-1)\ge(p-1)/2$. This is not a classification of all exponents or words.

For the binomial product, the half-order effect is real: [[tuned-cubic-binomial-gap]] gives the exact split-prime gap, tending to $3/4$ for the difference of means. The fixture now checks the square-subgroup mean at the half-order exponent itself. At the inert primes $7,11,13,17,19,23,29$ the product has unit-conditioned mean one at the six exponents $A=\pm1,\pm q,\pm q^2$ modulo $q^2+q+1$. Outside these six the maximum of $q|\mu_q|$ for the product was $8.2239$ (rounded). The corrected trace word uses $3+\operatorname{Tr}(u)+\operatorname{Tr}(u^A)$ and its maximum over all these primes and exponents was $5.4289$ (rounded); the old shifted-trace figure does not apply.

If a public $E$ is a half-order exponent at $p$, then $p-1\mid2E$. This is already a local order multiple; a particular gcd can return $N$ if it vanishes at both primes. For $E=(N-1)/2$ the exact half-order condition is $q\equiv1\bmod 2(p-1)$, stronger than $p-1\mid N-1$. Also $x^N\sigma(x)=x^{N-1}x\sigma(x)$ has the old square class for odd $N$. Neither observation constructs a useful exponent on arbitrary inputs.

The [fixed scalar conic](../claims/cubic-square-class-quartic-compression.md) is a different output; none of these sign estimates bounds its image-membership gap.
