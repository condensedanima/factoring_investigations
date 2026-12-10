---
id: balanced-elliptic-address-factoring
title: Input-only factoring on balanced semiprime families of exponent arbitrarily close to two
kind: theorem
status: audited
quantifier: "every sufficiently large real X; polynomial algorithm for each fixed integer C >= 16; one quasipolynomial algorithm for the full exponent"
assumes: []
depends_on: [balanced-public-seed-transport, squarefree-smooth-hasse-j-supply]
superseded_by: null
tags: [factoring, balanced-semiprimes, elliptic-curves, small-roots]
---

For each fixed integer $C\ge16$, a single randomized polynomial-bit-time algorithm, given **only** $N$, finds a proper factor with probability at least $2/3$ on at least $X^{2-1/C-o(1)}$ distinct semiprimes in every sufficiently large shell
\[
 5X/4<p<8X/5,\qquad 7X/4<q<2X,\qquad N=pq.
\]
One uniform algorithm in time $\exp(O((\log\log N)^2))$ has the same per-input guarantee on $X^{2-o(1)}$ such semiprimes. A reported factor is always verified. These are counts of inputs, **not** density-one estimates or an expected polynomial time bound over uniformly random semiprimes. An individual fixed polynomial does not get the full exponent from this proof.

**The public curve list.** Write $n=\operatorname{bitlength}(N)$. Use $B=n^C$ in the polynomial version, and $B=2^{\operatorname{bitlength}(n)^2}$ in the quasipolynomial version. Each dominates the corresponding $y$ in [[squarefree-smooth-hasse-j-supply]] for sufficiently large $X$ (logarithms there are natural). Take $Q$ to be the primes in $(7X/4,2X)$; there are $\gg X/\log X$. Apply [[balanced-public-seed-transport]] with the sets of good invariants from the supply lemma and all other sets empty. Its $X^{11/8+o(1)}$ exception and polynomial list multiplicity preserve the claimed exponents. Thus on each counted input the *publicly enumerated* list contains at least one $j$ such that, at $p$, one quadratic twist has odd, squarefree, $B$-smooth cardinality $m$. No local invariant, curve, success flag or hint about either factor is supplied. Neither the smooth-order count nor the extractor by itself implies this per-input success guarantee.

**One-sided order readout.** Run through the list. For a candidate $j$ use $a=3k,b=2k$, $k=j/(1728-j)$, giving the model $y^2=f(x)=x^3+ax+b$ of invariant $j$. Test $j$, $1728-j$, and the discriminant for common divisors of $N$, returning a proper gcd or skipping a globally exceptional candidate. For each trial take fresh $x\bmod N$, put $D=f(x)$, and check its gcd likewise. Use the curve and point
\[
 E_D:y^2=x^3+D^2ax+D^3b,\qquad P=(Dx,D^2).
\]
At the good prime $p$, fix a representative $d$ of the good twist. Pairs of opposite generators on $E_d(\mathbb F_p)$ give exactly $\varphi(m)/2$ distinct trial values: set $x=x(P_d)/d$. For their $D$ we have $D/d$ square, and scaling the two coordinates by $D/d$ and $(D/d)^{3/2}$ sends one of the two generators to the displayed point on $E_D$. Conversely its pullback gives that pair. Here the group is cyclic because its cardinality is squarefree, and $m>2$ is odd. Thus uniform $x\bmod p$ produces a generator on the good twist with probability at least $\varphi(m)/(2p)\gg1/\log\log(3p)$, by the classical lower bound for $\varphi(m)/m$ and Hasse. No condition at all is placed on the curve or point at $q$. One can use a uniform $2n$-bit integer reduced modulo $N$ instead of exact rejection sampling: the total variation error is at most $N/2^{2n}$. Using $n^2$ trials per candidate more than suffices to reach $2/3$ for all sufficiently large inputs.

Form the *known and factored* squarefree integer $H=\prod_{l\le B,\;l\mathrm{\ prime}}l$. Use affine elliptic group arithmetic with a distinguished infinity and gcds at **every** equality/zero test and inversion. A nonzero nonunit gives a proper factor. Otherwise, for squarefree $N=pq$, identical branches specialize to the ordinary field computations, including vertical lines, doubling at 2-torsion, and infinity. If $[H]P\ne O$ everywhere, abandon this trial. If it is zero, compute $[H/l]P$ for each $l\mid H$. In the absence of a factor the common order in the two reductions equals
\[
 m'=\prod_{l\mid H:\ [H/l]P\ne O} l.
\]
On a generator trial $m'=m$ whenever no earlier gcd split $N$. This second outcome matters: ECM annihilating the point at **both** primes need not be a wasted trial. Nothing needs to certify that the common order equals a cardinality on other trials.

**Unknown-divisor endpoint.** A true $m$ gives $|p-m|\le2\sqrt p+1<4N^{1/4}+2$. Cover this interval about the computed $m'$ by a constant number of integer windows $[A,A+W]$, $W=\lfloor N^{1/4}/64\rfloor$. Bounded $N$ are handled directly. For completeness, the following is the known-high-bits attack of [Coppersmith](https://doi.org/10.1007/s001459900030), with constants for either balanced prime. Set $u=n$. Take coefficient vectors after substituting $z\mapsto Wz$ in
\[
 N^{u-i}(A+z)^i\quad(0\le i<u),\qquad z^{i-u}(A+z)^u\quad(u\le i<2u).
\]
The triangular determinant is $N^{u(u+1)/2}W^{u(2u-1)}$. The first LLL vector, with column scales undone, is a nonzero polynomial $h$. On $|z|\le W$,
\[
 |h(z)|\le\sqrt{2u}\,2^{(2u-1)/4}N^{(u+1)/4}W^{u-1/2}<p^u
\]
for large $N$ since $p\ge\sqrt N/2$, $u\ge\log_2 N$ and $W\le N^{1/4}/64$. If $p=A+z$, every input row evaluated at $z$ is divisible by $p^u$, so $h(z)=0$ over the integers. Find its integer roots by polynomial factorization over $\mathbb Q$ and verify proper divisibility of $N$ by the candidates $A+z$. If none pass, continue. Implausibly large orders outside the Hasse-expanded balanced range may be skipped. The dimension is $O(n)$ and on the required windows the entries have $O(n^2)$ bits. The prime sieve, scalar trials, and exact order readout cost polynomially in $n,B$; there are only polynomially many addresses and trials. This proves the two running times, including on failures.

The mechanism here is an input-dependent choice of ECM parameters and recovery from equal local point orders, not a faster generic ECM smoothness bound. It does not construct a prime-to-three point on [[planted-cubic-prime-to-three-points]]. In particular the proof provides no way to steer a fixed, unpromised $N$ to a good $j$. [Arithmetic controls for twists, local discrepancies, and order-only recovery](../checks/smooth_curve_cardinality_readout.py); [public address controls](../checks/balanced_seed_transport.py).
