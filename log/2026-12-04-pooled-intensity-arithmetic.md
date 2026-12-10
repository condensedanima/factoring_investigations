# Reciprocal quadratic sums cannot hide the pooled intensity in a short quotient

4 December 2026. Let $N=rb$ be a product of distinct odd primes, with $D$ split at $r$ and inert at $b$. From [the pooled intensity identity](../claims/salie-torus-proper-conductor.md), at every unit $t$ we have

$$F_D(t)=2+Y+Y^{-1},\qquad X=e_N(t),\quad Y=e_N(ft),\quad f=4\pmod r,\quad f=0\pmod b,$$

where $e_N(x)=\exp(2\pi i x/N)$. We use $X,Y$ on all residues as auxiliary characters, without making any claim about $F_D$ at nonunits.

Consider an evaluator $A(t)/B(t)$, with $B(t)\ne0$ on units. Both $A$ and $B$ are linear combinations of explicitly listed functions

$$W_{a,c,e}(t)=J(t)^e e_N(at+c\bar t),\qquad \bar t=t^{-1}\pmod N,\quad J(t)=(t/N),\quad e\in\{0,1\}.$$

The coefficients may be arbitrary complex numbers independent of $t$. Let $m=m_A+m_B$ count the terms in numerator and denominator. Form three public sets modulo $N$: the linear slopes $L=\{a\}$ from both lists; $R=L\cup\{a-4,a+4:(a,c,e)\text{ occurs in }B\}$; and the inverse slopes $V=\{c\}$ from both lists. Test the gcd with $N$ of the difference of each pair of distinct residues within each set.

**Result.** If $r,b\ge7$ and $m\le\sqrt N/100$, then either these gcds split $N$, or the quotient has absolute error **greater than $1/2$** at some unit scale. This rules out a polynomial-bit evaluator of the displayed form at the required $1/50$ precision unless its labels already give a factor in $O(m^2)$ gcds. The test does not evaluate the quotient, learn its coefficients or bound its denominator away from zero. For $c=e=0$ there is **no term-count restriction**: without a splitting gcd, the maximum error is at least $\sqrt{2(1-3/r-3/b)}$ whenever the radicand is positive.

## Exact unit-scale norm

Write a finite Laurent polynomial as $P(X,Y)=\sum_{a,k}u_{a,k}X^aY^k$. Collect identical pairs modulo $N$. Regard $(a,k)$ as an edge from the label $a$ to the label $C=a+4k\bmod N$. The edge is determined by its two labels since $4$ is invertible. Suppose differences of distinct left labels and differences of distinct right labels all have gcd one with $N$. The actual additive frequency $a+fk$ reduces to $a$ modulo $b$ and to $C$ modulo $r$. The gcd condition makes these local label maps injective, hence distinct edges have distinct frequencies modulo $N$.

With $\|P\|_U^2=N^{-1}\sum_{(t,N)=1}|P(X(t),Y(t))|^2$, additive orthogonality gives

$$\|P\|_U^2=\sum_{a,k}|u_{a,k}|^2
-\frac1r\sum_a\left|\sum_k u_{a,k}\right|^2
-\frac1b\sum_C\left|\sum_{a+4k=C}u_{a,k}\right|^2
+\frac1N\left|\sum_{a,k}u_{a,k}\right|^2.$$

Indeed, the full sum gives the first term. At $t=rj$ the character of an edge is $e_b(aj)$, so removing those scales costs the left-label term. At $t=bj$ the analogous character is $e_r(Cj)$. Add back the twice-removed $t=0$. If the largest numbers of edges at a left and right label are $d_L,d_R$, Cauchy–Schwarz gives

$$\|P\|_U^2\ \ge\ (1-d_L/r-d_R/b)\sum_{a,k}|u_{a,k}|^2. \tag{1}$$

For ordinary Laurent polynomials $A(X),B(X)$ use $P=A-B(2+Y+Y^{-1})$. Both degrees $d_L,d_R$ are at most three: for each $k\in\{-1,0,1\}$ and either endpoint, the other endpoint is determined. The coefficient square sum of $P$ is $\|A-2B\|_{\rm coeff}^2+2\|B\|_{\rm coeff}^2$. A uniform error $\epsilon$ would give $\|P\|_U^2\le\epsilon^2\|B\|_U^2\le\epsilon^2\|B\|_{\rm coeff}^2$, the last step by orthogonality on all residues. This proves the term-count-free bound.

There is also a test for exact polynomial eliminations. If a Laurent relation uses $h$ distinct hidden exponents $k$, then $d_L,d_R\le h$, however large the exponents are. If $h(1/r+1/b)<1$, (1) forces any relation on all unit scales either to return a factor among the label differences or to vanish formally after $X^N=Y^N=1$. For coefficients in $\mathbb Q(\zeta_M)$ with $(M,N)=1$, an exact relation at one unit scale suffices: cyclotomic automorphisms fixing $\zeta_M$ carry that scale to every other one. This applies to a sparse resultant after expansion, or to neighbouring multiplicative scales through $F_D(jt)=2+Y^j+Y^{-j}$ for $(j,N)=1$. To compare two public negative-Jacobi parameters, substitute either $Y$ or $X^4/Y$ for the second parameter's phase and check the two label lists. One substitution is correct because switching the split prime replaces $f$ by $4-f$. An identity formal under the correct substitution is no obstruction and supplies no new relation there.

## Reciprocal phases, including completed Gaussians

Group the residual $A-BF_D$ by $(c,e)$. Inside one group the prefactor $J(t)^e e_N(c\bar t)$ has modulus one on units, so (1) still bounds that group's norm. Between two different groups, the absolute inner product of any pair of individual residual terms, with normalization $1/N$, is at most $4/\sqrt N$ if the stated gcd tests found nothing.

To see this, if the inverse slopes differ, their difference is a unit. CRT gives one local sum at each $\ell\in\{r,b\}$ of the form $\sum_{x\ne0}\chi_\ell(x)^j e_\ell(ux+v/x)$ with $v\ne0$; the possibly unknown linear coefficient includes the shift $fk$. For $u\ne0$ apply the finite-field twisted Kloosterman bound $2\sqrt\ell$ ([Bruin, §1, (1.2)](../papers/bruin-kloosterman.pdf), nontrivial additive character, nonzero product). For $u=0$, inversion leaves a Gauss sum or a sum of magnitude one. If the inverse slopes agree, the parities differ, and both local sums are quadratic-character Gauss sums, of magnitude $0$ or $\sqrt\ell$. Multiplication and division by $N$ give the asserted bound.

Let $s\le m_A+3m_B$ count residual terms after collecting within groups. The sum of the absolute off-group contributions to its squared norm is at most $4(s-1)\sum|u_{a,k,c,e}|^2/\sqrt N$, since $(\sum|u|)^2\le s\sum|u|^2$. For $B$ the within-group *upper* bound is the coefficient square sum, by orthogonality of its $X$ monomials on all residues after stripping the unit-modulus prefactor. Thus any uniform error $\epsilon$ satisfies

$$\epsilon^2\ \ge\ \frac{2[1-3/r-3/b-4(s-1)/\sqrt N]_+}{1+4(m_B-1)/\sqrt N}.$$

Here $[z]_+=\max(z,0)$. The two copies of the denominator coefficients at $k=1,-1$ account for the factor $2$; cancellations at $k=0$ cannot remove them. Distinct primes at least seven have $1-3/r-3/b\ge23/77$. With $m\le\sqrt N/100$ the right side exceeds $1/4$.

For an example of the formula class, take a complete sum on $x\in(\mathbb Z/N)^n$ with phase

$$t(x^THx+\lambda^Tx+h_1)+\mu^Tx+h_0+h_{-1}\bar t,$$

where $H$ is symmetric and $\det H$ a unit. Completing the square gives a single $W_{a,c,n\bmod2}$ times a constant. The public slopes are $a=h_1-\lambda^TH^{-1}\lambda/4$ and $c=h_{-1}-\mu^TH^{-1}\mu/4$; the constant phase is $h_0-\lambda^TH^{-1}\mu/2$. Diagonalize at the two odd primes for the proof: the $n$ one-variable Gauss sums change by the factor $J(t)^n$ relative to scale one. Computing the slopes uses only inversion of units modulo $N$. The result therefore covers quotients of short sums of such nondegenerate quadratic kernels, even with an unscaled linear source. It does not deny that the kernels themselves are cheap ([quadratic sum algorithm](../papers/cubic-exponential-sums.md)).

The restrictions matter. A succinct circuit or a resultant can have an exponentially long Laurent expansion. An algorithm may change its kernels at each $t$, use a different modulus with a $t$-dependent coefficient, or impose constraints that leave a nonquadratic or incomplete sum. Nor does a bound on all unit scales obstruct a formula promised only on particular queried scales. No pointwise evaluator for the general pooled intensity follows here.

## Finite controls

[Standalone check](../checks/pooled_intensity_arithmetic.py), run with `python3 checks/pooled_intensity_arithmetic.py`; standard library only, no seed. The factorizations are supplied to the diagnostic, not to the proposed difference test. At $N=77$ the script enumerates all units for $A=3-X^4+2X^8$, $B=2+X^4$, checks both orientations and tests the exact numerator $X(2+X^f+X^{-f})$ against denominator $X$. For the cross terms it takes every linear difference $0\le h<77$ and $(\Delta c,\Delta e)=(0,1),(1,0),(1,1)$. Its Gaussian example is $t(3x^2+4x+5)+10x+7$ for all $x\bmod77$ and all units $t$. The split prime three is a boundary control: here $F_D$ is constant on units. Output:

```
Python 3.14.8
r=7 b=11 f=11 units=60 graph_energy_sum=1080 exact_ratio_gcds=[7, 11]
r=11 b=7 f=70 units=60 graph_energy_sum=1160 exact_ratio_gcds=[7, 11]
N=77 cross_peak=0.394064 bound=0.455842 Gaussian_(a,d,c)=(55, 26, 43)
r=3 b=5 all 8 unit values equal 1
```

These cases check normalizations and exceptions. The inequalities above prove the obstruction independently of them.
