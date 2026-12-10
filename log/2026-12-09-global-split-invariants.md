# Incomplete characters cut the query degree to a power of the double logarithm

Let $n=\lceil\log_2(2N)\rceil$. For every fixed $\epsilon>0$, randomized polynomial-time factoring of **every** integer reduces to separable root decisions of degree $O_\epsilon((\log n)^{1+\epsilon})$. On odd distinct-prime semiprimes the same bound holds for the degrees of fields queried about **one rational conic per batch**. The new step is to recover a prime power from lists of possible residues, without learning its residue at any single target prime. Alford–Granville–Pomerance (AGP) counts auxiliary primes, not primes dividing the input. There is no density restriction on $N$.

There is also a constant-gap analytic test for each decision. For the conic it compares the special fibres of two projective conic models attached to orders of the same discriminant; for the root decision it compares finite étale algebras. Both tests can be stated using only finite schemes. The presentations, evaluation points and precision are public. I do not know a polynomial-time evaluation algorithm, or a reduction to constant degree.

## Enough partial residues

Fix a positive rational $\epsilon$ (a smaller rational suffices for a given real exponent), and put
\[
 B=\left\lceil\frac{2(1+\epsilon)}\epsilon\right\rceil,\quad
 X=n^{4B},\quad y\asymp(\log n)^{1+\epsilon},\quad
 k=\left\lfloor\frac{B\log n}{\log y}\right\rfloor.
\]
Take an integer $y$, for instance using an integer rational power root and the bit length of $n$. Find $k$ by comparing integer powers. For asymptotics take $n$ large. The pool consists of the $m$ primes $y/2<r\le y$. They are odd, and $m\asymp y/\log y$ by the prime number theorem. Products $s$ of $k$ distinct pool primes satisfy
\[
 n^B/(y2^k)<s\le n^B,\qquad
 \binom{m}{k}\ge(m/k)^k=n^{B\epsilon/(1+\epsilon)+o(1)}\quad\text{as a lower bound}.
\]
Indeed $k\sim B\log n/((1+\epsilon)\log\log n)$ and $\log(m/k)=(\epsilon+o(1))\log\log n$. In particular $y2^k=n^{o(1)}$.

Use [AGP, Theorem 2.1, printed p. 712](../papers/alford-granville-pomerance.pdf#page=10) with their $x=X$, $A=3>12/5$, $\delta=1/42$, and relative error $1/20$. Their density-hypothesis parameter $A$ is admissible unconditionally, as stated above (2.2) on the same page. For the two endpoints $z=X,2X$ the smaller allowed bound $\min(X^{1/A-\delta},z/X^{1-1/A+\delta})$ equals $X^{13/42}>X^{1/4}=n^B$. One common exceptional set has bounded cardinality and all its integers exceed $\log X$. If an exceptional integer divides any $s$, fix one of its prime divisors in the pool. At most $\binom{m-1}{k-1}$ subsets contain that prime. The lost fraction is $O(k/m)=o(1)$. Subtraction at the endpoints gives for every remaining $s$
\[
 \sum_{X<\ell\le2X,\ \ell\equiv1\bmod s}^{\ell\text{ prime}}\log\ell
 \ \ge\ \frac{17X}{20\varphi(s)}.
\]
A given $\ell$ has at most $\log(2X)/\log(y/2)=(4+o(1))k$ distinct pool factors in $\ell-1$. Its incidence multiplicity is at most $2^{(4+o(1))k}=n^{o(1)}$. Retain every $\ell$ in the octave with at least $k$ such factors and choose any $k$ to give $s_\ell$. Write $P=\prod\ell$ over the retained primes and $S=\max_\ell(\ell-1)/s_\ell$. These public integers satisfy
\[
 \log P\ \ge\ X n^{-B+B\epsilon/(1+\epsilon)-o(1)},\qquad
 S\ \le\ 2X n^{-B+o(1)},\qquad
 \frac{\log P}{S n}\ \ge\ n^{1-o(1)}.
 \tag{1}
\]
The algorithm sieves the octave and trial-divides $\ell-1$; it never needs an exceptional divisor. Every search bound is polynomial in $n$ for fixed $\epsilon$.

## From a decision to the lists, including repeated prime factors

Follow [the separable-root reduction](../claims/separable-root-decision-factoring.md) through its weighted-column step, **not** its final full-character CRT. Strip full powers of small primes through a fixed polynomial in $n$ covering the targets, degrees and original discriminant-gcd cutoff. Let $A$ be the cofactor. Take the same anchors and masks over $\mathbb Z/A$. Each $p_i\mid A$ is alone in an occupied bin with the original high batch probability. The polynomial $G$ is a product of $O(\log n)$ quadratics; at a selected prime every factor lacks roots. Elsewhere at least one quadratic has a simple root. Thus $G f_T$ tests a single bin's zero translation for a cyclic torsor. Simple roots lift to $p_i^{e_i}$ irrespective of $e_i$. For semiprimes a single Jacobi-negative quadratic selector suffices to distinguish the two labels (use reciprocal selectors, or one selector and the public aggregate).

At each $r\mid s_\ell$ use an **order-$r$** character, never an order-$r^{v_r(\ell-1)}$ character. With $g$ a primitive root at the public prime $\ell$, the orientation $\xi_r=g^{(\ell-1)/r}$ makes $L_{\ell,r}(x)=\log_g(x)\bmod r$. Include the auxiliary [full-rank rows](../claims/public-character-row-span.md) at this odd prime degree; the [compact construction](../claims/compact-prime-conductor-torsor.md) counts the bit length rather than the value of an auxiliary conductor. For each occupied bin use all localized relations $L_t(p_i)=jL_v(p_i)$, $j\in\mathbb F_r$, and the public aggregates $\sum_i x_{it}=L_t(A)$. On the full-rank event some row has nonzero entry at $p_i$; the relations force $x_{it}=c_iL_t(p_i)$ for all $t$. An invertible minor in the aggregate equations forces $c_i=e_i\bmod r$. If $r\mid e_i$, this entire weighted column is zero and the bin remains occupied. No step divides by $e_i$. The anchors, not the row entries, keep the bins aligned across $r,\ell$. One high-probability batch suffices: the number of rows and targets is polynomial and the failure bounds can be amplified to cover them all.

Write $W_i=p_i^{e_i}\le N$. The output for each $(\ell,r)$ is $\log_g W_i\bmod r$. CRT **only over the chosen marks** specifies one exponent modulo $s_\ell$, hence a list of $c_\ell=(\ell-1)/s_\ell$ possible residues of $W_i\bmod\ell$. Equivalently it specifies the binomial equation $T^{c_\ell}=h_{i\ell}$ over $\mathbb F_\ell$. From $v_r=\xi_r^{x_{i\ell}}$ one obtains $h_{i\ell}=\prod_{r\mid s_\ell}v_r^{(s_\ell/r)^{-1}\bmod r}$: the sum of the CRT projectors is $1\bmod s_\ell$. The list, when explicitly wanted, can be enumerated since $\ell\le2n^{4B}$. Only the masking quadratics use degree two. No higher two-primary row occurs.

For the [single-conic reduction](../claims/single-conic-semiprime-base-change.md), keep its common rational quaternion, paired labels, and random zero-relation probes. It supplies the same localized relations for the odd order-$r$ rows, with field degree at most $4r$. Quadratic-root packing instead uses degree $r+O(\log n)$. Nothing in either construction requires a target's *entire* $r$-primary subgroup to be read.

## Short polynomial and integer recovery

For one occupied bin put $D=2S$. On $H\in\mathbb Z[T]$ of degree at most $D$, impose vanishing at each listed residue modulo its prime. The rank-$(D+1)$ coefficient lattice has determinant at most $P^S$ by counting congruences. A triangular basis is explicit. In row $j$, use leading coefficient $b_j=\prod_{\ell:c_\ell>j}\ell$. For each $\ell$ with $c_\ell\le j$, cancel the remainder of $b_jT^j$ modulo $T^{c_\ell}-h_{i\ell}$ by a coefficient at $j\bmod c_\ell$; it equals $-b_j h_{i\ell}^{\lfloor j/c_\ell\rfloor}\bmod\ell$. Set other lower coefficients to zero modulo that prime; when $c_\ell>j$ all lower coefficients are zero modulo $\ell$. CRT constructs the lower row. The determinant $\prod_j b_j=\prod_\ell\ell^{c_\ell}$ is the exact index since reduction modulo the monic binomial imposes $c_\ell$ independent conditions. On a bad batch the algebraic congruences may have no desired integer solution; this does not affect the rank or cost.

LLL supplies nonzero $H$ with coefficient norm at most $2^{D/4}P^{S/(D+1)}<2^{D/4}\sqrt P$. Then $|H(W_i)|\le\sqrt{D+1}\,N^D 2^{D/4}\sqrt P<P$ by (1) for large $n$. Since $P\mid H(W_i)$, this is an integer zero. Factor $H$ over $\mathbb Q$ and check its integer roots. Test roots for prime powers dividing $N$, collect the certified prime bases across bins, and divide out their full powers. This deals with extra integer roots without a combinatorial matching step. Verify the entire product, including stripped factors; retry a failed batch. The lattice rank, $\log P$, and coefficient bit lengths are polynomial. No hidden factor is used to construct the lattice. One may check the short-vector certificate numerically with exact integers and trial-divide on its failure during target setup: analytic (1) confines this branch to finitely many $n$ at each fixed $\epsilon$. The bound on query degree follows. The interpolation principle itself is [already in the repository](../claims/anonymous-large-prime-frobenius-factors-semiprimes.md); there the residue list came from one *large* prime degree.

### Why stopping at constant degree takes another idea

Consider the plain first-order CRT interpolation certificate, even allowing adaptive target choices and all cyclic projections up to a cap $Y$ at every target. Let $L=n^C$ bound the target primes, for any fixed $C$, and $M=\operatorname{lcm}(1,\ldots,Y)$. The largest numerical index of the observable subgroup at $\ell$ is $g_\ell=\gcd(\ell-1,M)$, so the list has at least $a_\ell=(\ell-1)/g_\ell$ members. For dimension $d+1$, the exact index costs $\ell^{\min(a_\ell,d+1)}$. Even using the usual favorable column scaling $N^j$, the determinant certificate on $[0,N]$ needs
\[
 \frac d2\log N < \sum_\ell \max(0,1-a_\ell/(d+1))\log\ell
 \ \le\ \frac{d+1}{4}\sum_{\ell\le L}\frac{\log\ell}{a_\ell}.
\]
We dropped the positive LLL and evaluation losses. The last inequality is $u(1-u)\le1/4$. For $d\ge1$ this requires $\Omega(n)$ in the last sum *before* the factor $(d+1)/4$. But $g_\ell=\sum_{b\mid M,\,b\mid\ell-1}\varphi(b)$. Writing $\ell-1=bh$ and dropping the primality condition gives
\[
 \sum_{\ell\le L}\frac{\log\ell}{a_\ell}
 \ \le (\log L)(1+\log L)\!\sum_{b\le L,\ b\mid M}\!\frac{\varphi(b)}b
 \ \le (\log L)(1+\log L)\Psi(L,Y),
\]
where $\Psi$ counts all $Y$-smooth positive integers up to $L$. If $Y=(\log n)^{1+o(1)}$, then $\Psi(L,Y)=n^{o(1)}$: for every fixed $0<\sigma<1$, Rankin's bound is $L^\sigma\prod_{r\le Y}(1-r^{-\sigma})^{-1}$ over primes; its log Euler product is $O_\sigma(Y^{1-\sigma})=o(\log n)$. Now let $\sigma$ decrease to zero. In particular a constant cap cannot work through this certificate. For fixed $K>2$ the same argument yields $\Psi(n^K,(\log n)^c)\le n^{K(1-1/c)+o(1)}$ for fixed $c>1$, excluding $n^2$ subsets when $c<K/(K-2)$. No near-endpoint constant is asserted by this exponent comparison.

This lower bound is uniform over subsets of polynomially bounded targets. It concerns exactly the coefficient-lattice determinant guarantee for ordinary cosets and an interval of $\Theta(N)$ size (or any height with log $\Theta(n)$). It says nothing about specially short actual vectors, a different decoder, arbitrary bounded-degree extensions, or exploiting $N$ to narrow the candidate interval or individual residue lists.

## A fixed-gap zeta quotient sees precisely the ramified places

Use the clean single-conic queries: $a>0$ is prime to the odd squarefree $N$, $F$ is unramified above $N$, and $(a,N)_F$ is split away from $N$. Unramifiedness follows from the unit discriminant of the first algebra at $p,q$ and the later square roots of units in odd residue characteristic. Let $D_F=[F:\mathbb Q]$, $w\mid N$, $Q_w=\#k_w$ and $\lambda_w=(a/k_w)\in\{1,-1\}$. The odd-local Hilbert formula gives $(a,N)_w=\lambda_w$ because $v_w(N)=1$. Let $t$ count the $w$ with $\lambda_w=-1$. The algebra splits iff $t=0$. Without the hypotheses this can fail: adjoining $\sqrt N$ splits the quaternion even if a residue field over $N$ still sees nonsquare $a$.

Compare the orders on $1,i,j,ij$ in $(a,N)$ and $(1,aN)$. The latter is explicitly split: take $i=\operatorname{diag}(1,-1)$ and $j=\left(\begin{smallmatrix}0&aN\\1&0\end{smallmatrix}\right)$. Both trace-pairing determinants are $-(4aN)^2$, so the **global reduced order discriminants agree**, including the dyadic factor. Over $U=\operatorname{Spec}\mathcal O_F[1/(2a)]$ consider their respective projective conic models
\[
 C_a:\ X^2-aY^2=NZ^2,\qquad C_0:\ X^2-Y^2=aNZ^2.
\]
At every closed point of $U$ away from $N$, each fibre is a smooth conic over a finite field; both have $Q^m+1$ points over its degree-$m$ extension. At $w\mid N$ the lines meet at $[0:0:1]$. On $Y=1$ there are $1+\lambda_w^m$ choices of $X$ and $Q_w^m$ of $Z$. Thus the two counts are $1+Q_w^m(1+\lambda_w^m)$ and $1+2Q_w^m$. From the defining Euler factors one gets
\[
 R(s)=\frac{Z(C_a/U,s)}{Z(C_0/U,s)}
 =\prod_{w:\lambda_w=-1}\frac{1-Q_w^{1-s}}{1+Q_w^{1-s}}.
 \tag{2}
\]
Here $Z(C/U,s)$ is the Hasse–Weil zeta of the total scheme. The quotient initially holds in the common half-plane of absolute convergence and the finite formula continues it. In particular one must not separately divide two numerically vanishing global zetas. There is a simpler public specification with **no analytic continuation**: let $S_F=\operatorname{Spec}(\mathcal O_F/N)$ and $E=S_F[\sqrt a]$ denote the quadratic étale cover. Then $R(1+v)=Z(E,v)/Z(S_F,v)^2$ for real $v>0$. These are finite schemes. For the reduction, $S_F$ need not be computed from a maximal-order oracle: reduce the image in $F$ of the explicit monogenic order and the two integral radicals. Locally at $N$ the construction was finite étale throughout, so this image has the full integer rings there. Equivalently a characteristic-zero direct factor of the étale $\mathbb Z_{(p)}$-algebra is already cut out by an integral idempotent at $p\mid N$. An integer basis of the image lattice of the finite presentation is computable by rational linear algebra and Hermite form.

Equation (2) gives $\operatorname{ord}_{s=1}R=t$, yet $R(2-s)=(-1)^t R(s)=R(s)$ by Hilbert reciprocity. Thus the *reflection sign of this ratio* is blind. Its value is not: at $s_*=1+1/(D_F n)$, $Q_w\le N^{D_F}$ gives $Q_w^{1-s_*}\ge1/2$. Hence $R(s_*)=1$ when split, and $0<R(s_*)\le1/3$ otherwise. An additive $1/4$ estimate separates the cases. Ordinary good-prime Euler data cannot account for the gap: truncating by norm below $\min_{p\mid N}p$ leaves just 1 for either algebra. This does not exclude other analytic evaluation methods. With the factorization, local finite-field polynomial factorization and logarithms at polynomial precision evaluate this promised ratio to the required accuracy in randomized polynomial time.

Some other invariants can now be compared without guessing what their information content is:

* At $w\mid N$ the reduced order has square-zero ideal $(j)$ of dimension two and quotient $k_w[i]$, which is a quadratic field or a split pair. The number of left ideals of additive quotient dimension one in this residual algebra is $1+\lambda_w$: a cyclic one-dimensional module is a character, it kills $j$ and chooses a root of $i^2=a$. The matching split order has two. Reduced norm mod $w$ is just the norm of the $i$-coordinate in $k_w[i]$; the two nilpotent coordinates are free. Thus the norm-one group has $Q_w^2(Q_w-\lambda_w)$ elements, versus $Q_w^2(Q_w-1)$. Their split-to-test global quotient at $N$ is exactly $R(2)$. The local norm on **units** is surjective in either case, so its unweighted index is 1. The cardinality ratio differs from 1 by an exponentially small amount at large residue fields; (2) gives a constant-gap evaluation point instead.
* Let $g_N(F)$ count primes of $F$ over $N$, using the sum over components for an étale algebra. Then $t=2g_N(F)-g_N(F[\sqrt a])$. Equivalently $g_N(F)$ is the rank gain from ordinary units to $N$-units: the valuation image has finite index in $\mathbb Z^{g_N(F)}$ because the class group is finite. This rank difference really sees the class. Computing the valuation coordinates already asks for primes of $F$ over the unfactored boundary. The class-group 2-rank alone has no such rank formula here. The primitive field zetas of $F$ and $F[\sqrt a]$ alone do not even involve $N$: for $F=\mathbb Q,a=17$, the two rational primes of $77$ are both nonsquares for $17$, while both primes of $247$ are squares. At $2,17$ these two examples split by the local formula. Removing Euler factors at the **specified boundary** is essential.
* The usual positive-definite Epstein theta construction cannot simply be applied to $X^2-aY^2-NZ^2$: it is indefinite at real places. Likewise the totally definite quaternion mass formula does not apply directly to this algebra, which splits at every real place. The finite volume factor $Q_w-\lambda_w$ above gives a direct comparison without a definite twist or enumeration of Brandt classes. I found no way to compute the needed local contribution from a polynomial set of good Hecke traces, or to attach a representation whose publicly computable root number separates the two cases. The reflection identity proves no impossibility theorem for other root numbers, Selmer computations, or regularized theta lifts.

## A zero-dimensional zeta test directly for polynomial roots

Write $S_0=\operatorname{Spec}(\mathbb Z/N)$, $A=S_0[X]/(X^2-u)$ and $T=S_0[X]/f_T$, interpreting quotients as spectra. These are quadratic and cyclic rank-$d$ torsors; assume the unit-discriminant promise. At each $p\mid N$ and each $m\ge1$, $A_p(m)=\#A(\mathbb F_{p^m})$ is 0 or 2 and $T_p(m)$ is 0 or $d$: a translation has a fixed point iff it is the identity. Form the quotient of zetas of explicit finite schemes
\[
 J(s)=\frac{Z(A,s)^d Z(T,s)^2}{Z(S_0,s)^{2d}\,Z(A\times_{S_0} T,s)}.
\]
For $s>0$ its defining series converges and
\[
 \log J(s)=-\sum_{p\mid N}\sum_{m\ge1}(2-A_p(m))(d-T_p(m))\,p^{-ms}/m.
\]
Every term has the same sign. If the product polynomial has a root mod $N$, at each $p$ at least one torsor splits, hence one factor vanishes for **all** $m$. Conversely a NO instance has a prime where both torsors lack a point, by separability, Hensel and CRT, also at repeated prime powers. The $m=1$ term alone there gives $J(1/n)\le e^{-d}$, whereas YES gives 1. For the full bin polynomial replace $(2-A_p(m))$ by the product of the corresponding differences over its $O(\log n)$ quadratic masks. Expansion gives $2^{O(\log n)}$ zeta factors of tensor ranks at most $2^{O(\log n)}d$ and polynomial-size exponents. Nilpotents in $\mathbb Z/N$ do not alter finite-field point counts, exactly as required by simple-root lifting. No product separation assumption between different primes is used. Factoring still supplies the straightforward evaluator; the constant gap is not an algorithm to evaluate an Euler factor at an unknown prime.

## Reproducible controls

[Standalone Python/PARI check](../checks/global_split_invariants.py): `python3 checks/global_split_invariants.py`. The finite band has $X=180000$, $y=300$, $k=2$. The code computes actual order-$r$ residues in the fixture generator; the interpolator receives only these residues and a bound. It checks its determinant and LLL height inequality in integers and extracts all integer roots of the resulting polynomial. A separate order-three linear system tests a zero weighted column and a conductor with $9\mid\ell-1$. For the fixed quaternion $(17,77)$, PARI's `nfhilbert` is an independent reference on four quadratic fields; it is **not** a factorization-free subroutine. Explicit cubic and biquadratic congruences test the finite zeta ratio against ordinary root search at the prime powers. These are finite checks of the algebra and decoder, not a verification of the asymptotic distribution theorem.

The check passed with CPython 3.14.8, fpylll 0.6.4, SymPy 1.14.0 and PARI 2.19.0. The 351 products of two marks supplied 121 target primes, all with non-singleton residue lists (maximum length 12). LLL recovered $17^3,23^2,29$ at $N=75370333$. Four degree caps gave the exact harmonic divisor expansion. The ramified-place counts over $\mathbb Q(\sqrt{-1}),\mathbb Q(\sqrt2),\mathbb Q(\sqrt{37}),\mathbb Q(\sqrt{17})$ were $0,2,4,0$. All twelve dense-polynomial root checks matched the zeta gap.
