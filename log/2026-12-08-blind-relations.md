# What a shared integer parameter can add to a square relation

Fix the modulus first. In a polynomial family of norm rows, even making every row use the **same** random integer does not usually create a new rational-square dependency. With a power-saving exceptional probability, the entire dependency space after evaluation is the one over the rational function field. For roots given by rational formulas modulo the modulus, every dependency in that space has a CRT sign that can be tested *before drawing the parameter*. This includes the case where all the row roots are individually uniform but their signs cancel in the chosen relation.

This concerns polynomial-value rows, not the reduced ideal minimum in the [square-window sampler](../claims/square-root-window-modular-square-sampling.md). Its minimum need not be a fixed polynomial in the lift index. The [earlier edge bound](2026-12-05-paired-label-coupling.md) assumes fresh progression indices; the result below instead permits a shared index and polynomially many dependent labels. It uses no smoothness assumption.

## Specialization preserves the whole square-class kernel

Let $H$ be an integer, $h=\log(2H)$, and sample $\mathbf T=(T_1,\ldots,T_k)$ independently from integer intervals of length $H$. The intervals can have different centers. All centers, coefficients, and nonzero constants below have $h^{O(1)}$ bits. Take $h^{O(1)}$ nonzero integer polynomial labels

$$A_i=c_i\prod_j F_j^{m_{ij}},$$

where the $F_j$ are distinct up to sign, primitive, nonconstant and irreducible over $\mathbb Q$, and $c_i$ carries the sign of the content. The number of factors, the number of coordinates, and all total label degrees are $h^{O(1)}$. Suppose each $F_j$ has total degree at most $O(h^\lambda)$ for some fixed $0\le\lambda<1$. Every fixed-degree norm polynomial meets the degree condition; products made from such polynomials need not have bounded degree. The coefficients and intervals may depend on $N$ or on an earlier transcript, but are fixed before this draw.

There is $\delta>0$, depending only on these bounds, such that except with probability $H^{-\delta+o(1)}$, every $F_j(\mathbf T)$ has a prime of odd valuation dividing neither any $c_i$ nor any other $F_l(\mathbf T)$. We exclude zero evaluations. On this event, simultaneously for **all** $e\in\mathbb F_2^m$,

$$\prod_i A_i(\mathbf T)^{e_i}\in\mathbb Q^{\times2}
\quad\Longleftrightarrow\quad
\prod_i A_i^{e_i}\in\mathbb Q(\mathbf T)^{\times2}. \tag{1}$$

Indeed, the private primes force $\sum_i e_i m_{ij}$ even for each $j$. The remaining test is whether the signed constant $\prod_i c_i^{e_i}$ is a rational square. The converse follows by evaluation. Rational function labels reduce to this case: replace $P/Q$ by $PQ$ and multiply its proposed modular root by $Q$, at parameters with unit denominators.

### A private prime at one univariate factor

Let $f\in\mathbb Z[T]$ be primitive, nonconstant and squarefree over $\mathbb Q$, of degree $D=O(h^\lambda)$. It need not be irreducible. Let $S$ be any set of at most $O(h^C)$ primes for fixed $C\ge1$. We bound the probability that the signed squarefree part $s$ in $f(t)=s v^2\ne0$ is supported on $S$. The integer $t$ is uniform in the interval; $f$ has coefficients of $h^{O(1)}$ bits. In particular every nonzero $f(t)$ also has $h^{O(1)}$ bits. Zeros cost at most $D/H$.

First, uniformly in $0<|b|\le H^{1/6}$,

$$\Pr[b f(t)\text{ is a nonzero integer square}]\le H^{-1/3+o(1)}. \tag{2}$$

Use primes $\ell\in[H^{1/3},2H^{1/3}]$ not dividing the leading coefficient or discriminant of $f$ (take discriminant 1 in degree one). These two nonzero integers have $h^{O(1)}$ bits by the resultant determinant, so the number $M$ of remaining primes is $H^{1/3+o(1)}$. With $\chi_\ell$ the Legendre symbol extended by zero, set $Z=\sum_\ell\chi_\ell(bf(t))$. At a nonzero square, at most $h^{O(1)}$ of the symbols vanish, so $Z\ge M/2$ for large $H$. For distinct $\ell,r$, the average of the two-symbol product over a full $\ell r$ period factors. Its absolute value is at most $(D-1)^2/\sqrt{\ell r}$ by the [Weil character-sum bound](https://doi.org/10.1073/pnas.34.5.204): the reduction has full degree and is squarefree, and $b$ is a unit. Averaging instead on our interval changes the mean by at most $2\ell r/H$. The diagonal terms are at most 1. Thus $\mathbb E Z^2/M^2\le M^{-1}+H^{-1/3+o(1)}$, proving (2). For the quadratic norm case this needs no Weil estimate: the complete sum for a quadratic with leading coefficient $a$ and nonzero discriminant $d$ is $-\chi_\ell(a)$, since $(x-y)(x+y)=d$ has $\ell-1$ solutions. The complete nonconstant linear sum is zero. Summing (2) over signed $b$ shows that $|s|\le H^{1/6}$ costs $H^{-1/6+o(1)}$.

For the remaining $s$, a prime $\ell\in S$ larger than $H^{1/2}$ divides $f(t)$ with total probability at most $D|S|(H^{-1/2}+H^{-1})$. Primitivity ensures a nonzero polynomial modulo each prime. If no such prime divides $f(t)$ and $s$ is supported on $S$, multiply distinct primes of $|s|$ until their product $v_0$ first exceeds or equals $H^{1/6}$. Then $H^{1/6}\le v_0\le H^{2/3}$. By CRT, $f$ has at most $D^{\omega(v_0)}$ roots modulo $v_0$. Put $\theta=(1-\lambda)/(2C)>0$. A union bound for these divisors is at most

$$2H^{-\theta/6}\prod_{\ell\in S}(1+D\ell^{\theta-1})=H^{-\theta/6+o(1)}
\quad\text{as an upper bound}.$$

Here the probability for each divisor is at most $2D^{\omega(v_0)}/v_0$. The logarithm of the Euler product is $O_\theta(D(1+|S|^\theta))=o(h)$, even if $S$ contains the smallest primes. This proves the private-prime estimate with $\delta=\theta/6$. Neither the primes of $S$ nor the primes in the square sieve have to be listed by a factoring algorithm.

### Shared parameters and rejection

In one variable, put in $S_j$ all primes of the contents and of the nonzero resultants $\operatorname{Res}(F_j,F_l)$, $l\ne j$. Their combined bit length is $h^{O(1)}$. Any prime common to two values divides their resultant. Applying the estimate to each $j$ and taking a union bound, rather than summing over $2^m$ possible relations, gives (1).

For several variables, fix $j$, choose one variable $T$ in which $F_j$ has positive degree, and condition on all the others $\mathbf u$. Over $\mathbb Q(\mathbf u)[T]$ the polynomial $F_j$ is squarefree and has no common factor with any $F_l$: Gauss's lemma applies because the original irreducibles are distinct. An $F_l$ independent of $T$ is a nonzero scalar in that field. The leading coefficient of $F_j$, its discriminant in $T$, and its resultants with the others are therefore nonzero polynomials in $\mathbf u$ of total degree $h^{O(1)}$. The integer-grid polynomial zero bound loses only $h^{O(1)}/H$ for vanishing of any of them. After fixing other coordinates outside this exception, the specialized $F_j$ may have a nontrivial integer content. Put its primes, those of the $c_i$, and those of the specialized resultants in $S_j$; divide out the content before the univariate estimate. The specialized integers still have $h^{O(1)}$ bits. A private prime outside this set divides the original $F_j(T,\mathbf u)$ to odd order and no other value (use the resultant Bézout identity, even if another polynomial drops degree). Sum over $j$.

In particular take $n=\lceil\log_2(3N)\rceil$ and $H=N^{\Theta(1)}$ up to rounding. Neither an arbitrary selector applied to the whole sample nor conditioning on a public event of inverse-polynomial probability in $n$ defeats (1). Raw polynomially many trials are covered by a union bound. Each fresh batch can even include earlier integer labels as constant rows: condition on the history before its polynomial chart is chosen and the fresh parameters drawn. This does not assert a prime density for prescribed translates, or cover parameters deliberately chosen from the power-sparse exceptional set.

## Which sign is free?

Let $N=pq$ for distinct odd primes. Let $a_h$ be independent uniform secret units, $\tau_h=a_h^2\bmod N$. The public computation sees only their squares and independent coins. Suppose its chart supplies rational functions $W_i=P_i/Q_i$ and mask incidences $E_{ih}\in\{0,1\}$ satisfying, as polynomial identities after clearing denominators,

$$W_i^2=A_i\prod_h\tau_h^{E_{ih}} \pmod N. \tag{3}$$

Require the labels and denominators to be nonzero polynomials modulo each prime; at evaluation use only unit values. Polynomial content gcds can already expose a factor. The actual roots of the labels are $W_i/\prod_h a_h^{E_{ih}}$. Empty mask lists are allowed.

Rejection on the evaluated root equation does not ordinarily weaken (3). If its cleared discrepancy for a given row is a nonzero polynomial of total degree $d$ modulo $r\mid N$, the probability that this row even passes is at most $d(1/r+1/H)$. Indeed every residue of an interval coordinate has mass at most $1/r+1/H$; induction on the variables gives the polynomial zero bound with this maximum atom. Thus on balanced inputs, at $H=N^{\Theta(1)}$ and polynomial degrees, a row valid with inverse-polynomial raw probability must satisfy the identities at both primes for sufficiently large $N$. A fixed polynomial menu of invalid charts cannot avoid the bound by selecting a chart after evaluation.

For any *formal* dependency $e$, choose $D_e\in\mathbb Z[\mathbf T]$ with $D_e^2=\prod_i A_i^{e_i}$ using the above factorization; put $b_h=\sum_i e_i E_{ih}$. Then

$$C_e=\frac{\prod_i W_i^{e_i}}{D_e}\quad\text{is constant modulo }N,\qquad C_e^2=\prod_h\tau_h^{b_h}. \tag{4}$$

At $r=p,q$ its square is a nonzero constant square. The only two roots in the field $\mathbb F_r(\mathbf T)$ are the two scalar roots. CRT gives (4), without needing these roots to compute $C_e$. For example, write the quotient as $U/V$ with $U=\prod_i P_i^{e_i}$ and $V=D_e\prod_i Q_i^{e_i}$. The coefficients of $V$ together with $N$ have gcd one because $V$ is nonzero over both fields. Extended gcd gives coefficients $l_j$ with $\sum_j l_j V_j=1\bmod N$; then $C_e=\sum_j l_j U_j\bmod N$. No individual coefficient need be a unit.

The root of unity tested by the dependency is $C_e/\prod_h a_h^{b_h}$, up to global sign from the integer square root. If every $b_h$ is even, the denominator is the public $\prod_h\tau_h^{b_h/2}$. Any split is already in the chart coefficients; varying the parameters cannot change it. If some $b_h$ is odd, a relation chosen without the secret signs gives an exactly uniform CRT root of unity conditional on the public chart. This split succeeds with probability $1/2$, but (4) already supplies the root of the mask word **before** sampling the norm values. Uniform marginals for several roots are not the latter condition. For fixed masks the sign modulo $\{\pm1\}$ is a homomorphism on the formal kernel: multiplying two dependencies cancels repeated rows against their known squares, and the two choices for each $D_e$ differ by a global sign. Checking a basis therefore catches every useful formal relationship, even if the eventual selector sees the normalized roots.

Bit costs are polynomial in $n$ for polynomial-size public charts at the displayed $H$, counting degrees and evaluation bit lengths, not succinct exponential degrees. Given the polynomial factors with the chart, binary elimination on their multiplicities and the [integer gcd-free basis](../claims/unfiltered-square-probe-kernel.md) of the signed constants computes the formal kernel without factoring any evaluated label (use a separate sign coordinate). For dense univariate inputs, polynomial gcd, squarefree decomposition in characteristic zero and refinement to coprime squarefree blocks give the same kernel without being supplied irreducible factors. Polynomial gcds, coefficient arithmetic and the resulting products have polynomial bit cost in this model. For a fixed number of coordinates the coefficient extraction above also has polynomial size. For many coordinates with the displayed factor presentation, one need not expand a multivariate product: take $L=\sum_i\deg(A_i Q_i)$. Strip primes $\le4L+2$ by trial division. Draw a test tuple independently in $\{0,\ldots,4L+1\}^k$; each prime excludes at most $L/(4L+2)$ of the tuples by the polynomial zero bound. In expected at most two draws every numerator label and denominator is a unit, or a proper gcd is found. Ordinary evaluations, one integer square root per basis product and modular inverses compute (4) up to global signs on this *small* grid. All these operations use only public data, apart from the original private units in the final comparison.

## A control with identical marginals

Take $\alpha=T+U\sqrt{-N}$ and $\beta=T+U+U\sqrt{-N}$. Use the three generators $\alpha,\beta,\alpha\bar\beta$, with labels $F,G,FG$ equal to their norms. Their respective roots are $T,T+U,T(T+U)+NU^2$. The product divided by $FG$ is $1\bmod N$ at every unit evaluation. With public scalar lifts $c_1,c_2$, multiply these three roots by $c_1,c_2,c_1c_2$ and divide by private lifts $a_1,a_2,a_1a_2$ of the same square words. Each resulting row root is uniform in its own four-element fiber. Their product still gives $+1$ because both mask incidences are even. Use independent $c_3,a_3$ on the last row instead: now the sign is $c_1c_2c_3/(a_1a_2a_3)$ and can be read before either $T$ or $U$ is chosen. The $c_i$ in this control are supplied first roots, not a procedure for finding second roots.

[Standalone check](../checks/blind_relations_dec08.py), run with `python3 checks/blind_relations_dec08.py`, CPython 3.14.8, standard library. At $N=77$, the shared-mask case split 0/16 times and the independent-mask case 32/64, with exactly uniform individual marginals in both cases, at each of three parameter pairs. On a separate grid of 1,544 integer pairs, 1,432 had both private-prime witnesses and none of these gained a relation; 100 other pairs gained one. The exception $T=2,U=1$ gives $F=81$ and $\gcd(9-2,77)=7$, so a deliberately selected parameter *can* work. The script also checks two cubic factors and the coefficient extraction when neither denominator coefficient is a unit. These finite counts do not prove the asymptotic bound.

A search for a mixed sign should therefore target either an exceptional parameter selected by arithmetic at $N$, or a root selection that is not a rational function on a fixed public chart. In the latter case a useful test is to keep the same integer labels and resample algebraic branches without a known transporter. The [class-transport example](2026-12-05-paired-label-coupling.md) fails that test. No such resampler or all-input polynomial factorer follows here.
