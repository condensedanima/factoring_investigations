# Sampling prime values of diagonal cubics; a first point for paired coefficients

Let \(B_2(x,y)=x^3+2y^3\). For fixed \(k\ge5\), nonzero integers \(b_1,\ldots,b_k\) with \(\gcd(b_1,\ldots,b_k)=1\), the diagonal cubic
\[
 B_2(x_0,y_0)+\sum_{i=1}^k b_i B_2(x_i,y_i)=0                                      \tag{1}
\]
has a factor-free Las Vegas first-point algorithm polynomial in the coefficient bit length. In particular, 12 variables suffice on this family. The \(b_i\) need not be pairwise coprime. Clearing the input's common rational scalar or undoing supplied coordinate cube scalings preserves the result. The coefficient pattern and primitivity of the *tail*, after normalizing the head to \(B_2\), are hypotheses. I do not obtain the same conclusion for arbitrary 12-variable forms.

The analytic subroutine has a broader input: it samples a vector \(t\) on an **arbitrary primitive diagonal cubic** in five or more fixed variables for which \(\sum b_i t_i^3\) is a known prime \(2\bmod3\). The sampler chooses the coordinates, not a target prime whose representation must be found afterwards. In (1) the remaining arithmetic can then be done in one fixed pure cubic field. Neither factorization of a coefficient nor an oracle for principal ideals, units, or norms is an input.

For distinct odd primes \(b_i\), no two of the \(2k+2\) coefficients have cube ratio, so two-coordinate cancellation does not explain the algorithm. There is not even a rational generic point of (1) with independent indeterminates for the \(b_i\). Use the ordered monomial valuation from the [general reduction](../claims/constructive-cubic-to-diagonal-reduction.md), with residue field \(\mathbb Q\). Each nonzero \(B_2(x,y)\) has valuation \(3\min(v(x),v(y))\): in case of a tie, 2 is not a rational cube. The nonzero weighted blocks have distinct valuations modulo \(3\mathbb Z^k\).

## The arithmetic at the accepted prime

Let \(p>3\) be prime, \(p\equiv2\pmod3\), and \(K=\mathbb Q(\theta)\), \(\theta^3=2\). Compute \(r=2^{(2p-1)/3}\bmod p\). The map \(\theta\mapsto r\) has kernel the prime ideal of index \(p\) with coefficient lattice
\[
 I=\langle(p,0,0),(-r,1,0),(-(r^2\bmod p),0,1)\rangle.
\]
Indeed \(\mathcal O_K=\mathbb Z[\theta]\): only 2 and 3 can divide the index by the power-basis discriminant \(-108\); the polynomial is Eisenstein at 2, and the polynomial of \(\theta+1\) is Eisenstein at 3. In each case the uniformizer generates the local ring of integers. Minkowski's ideal-class bound is \((4/\pi)(6/27)\sqrt{108}<3\). The only ideal of norm 2 is the principal ideal \((\theta)\), since it has norm 2 and \((2)=(\theta)^3\). Thus \(I\) is principal. Class number one alone would not give a bit bound for finding its generator.

Put \(R=p^{1/3}\). A generator can be chosen with norm \(p\) by a sign. Multiplication by the fixed norm-one unit \(\varepsilon=1+\theta+\theta^2=(\theta-1)^{-1}\) puts its positive real embedding in \([R,\varepsilon R)\). Its two complex embeddings then have modulus at most \(R\). Inverting the three embedding coordinates gives absolute values below \((\varepsilon+2)R/3<2R\) for its three power-basis coefficients. Conversely every nonzero vector \(z\) in \(I\) has \(p\mid\operatorname{Nm}z\), so \(\|z\|_\infty\ge R/\varepsilon\). In dimension three these two bounds give a polynomial-bit search: LLL-reduce the displayed basis and enumerate lattice vectors in the coefficient box of radius \(2\lceil R\rceil\). Its shortest vector has length \(\gg R\); the LLL Gram–Schmidt lengths are all \(\gg R\) by the Lovász and size conditions, and all \(\ll R\) by determinant \(p\). Only a bounded number of coefficient vectors in the reduced basis need examination. This step never enumerates an ambient box of volume proportional to \(p\).

For the generator \(g=u+v\theta+w\theta^2\), multiply by \(v-w\theta\). The \(\theta^2\)-coefficient disappears, giving
\[
 B_2(uv-2w^2,\ v^2-uw)=p\,B_2(v,-w)\ne0.                      \tag{2}
\]
The multiplier is nonzero since a rational integer cannot have norm \(p\). In particular (2) solves the four-variable subfamily \(\langle1,2,-p,-2p\rangle\) in deterministic polynomial bit time at a supplied prime. Arbitrary extra coordinates, including three for a seven-variable input, may be set to zero. More generally for \(\theta^3=a\) irreducible, **any** norm certificate \(g\) gives this binary-norm ratio: the two planes \(\langle1,\theta\rangle\) and \(g\langle1,\theta\rangle\) in a three-space intersect. A point on the ratio surface conversely gives a norm certificate by division. The choice \(a=2\) and the sampled prime above implement that certificate rather than assuming one for a variable field or an unfactored target.

Given \(p=\sum b_i t_i^3\), take the head of (1) from the left of (2) and \((x_i,y_i)=(-v t_i,w t_i)\). No bounded-height search on (1) occurs. With only two tail blocks the same algorithm works *if* a primitive irreducible binary cubic supplies prime values in the stated class with inverse-polynomial probability at a polynomial-bit scale. A reducible primitive binary diagonal already has a rational zero. The five-variable estimate below does not establish the uniform two-variable assertion.

## A uniform prime-value sampler

Change coordinate signs to make the weights \(a_i=|b_i|\) positive. Write \(H=\max(2,\max_i a_i)\) and \(L=\lceil\log_2(2H)\rceil\). In a trial choose \(J\ge0\) by counting fair coin flips before the first heads. Set
\[
 B=2^{(1+L+J)^3},\qquad X_i=(B/a_i)^{1/3}.
\]
Choose the \(t_i\) independently and uniformly in \([0,\lfloor X_i\rfloor]\), taking the original signs back on output. Accept when \(h=\sum a_i t_i^3\in[B,2B]\) is prime and \(h\equiv2\pmod3\). Integer cube roots, exact uniform integer sampling and polynomial-time primality testing suffice. The random additive slack avoids having to determine a numerical cutoff in a classical estimate. For the proof it suffices to condition on one sufficiently large *constant* \(J=J_0(k)\); moments of the trial's bit cost without conditioning are polynomial in \(L\).

### Counts in the balanced box

For fixed \(k\ge5\) take \(H^k\le B^{10^{-6}}\), obtainable by increasing the fixed slack in the proof. Write \(V=\prod_i X_i\) and let \(R(h)\) count the representations in the box. For any subset \(\mathcal H\subseteq [B,2B]\cap\mathbb Z\) we have
\[
 \sum_{h\in\mathcal H}R(h)=\frac{V}{B}\sum_{h\in\mathcal H}\mathcal J(h/B)\mathfrak S(h)+O_k(V B^{-1/1000}).       \tag{3}
\]
Constants in (3) do not depend on the coefficients or the subset. This is an additive error for the **sum**, not an asymptotic for a prescribed prime. The singular integral has a positive minimum on \([1,2]\), while individual singular series may vanish. We use Weyl's cubic inequality for \(S(\alpha;X)=\sum_{0\le t\le X}e(\alpha t^3)\):
\[
 |S|\ll_\epsilon X^{1+\epsilon}(d^{-1}+X^{-1}+dX^{-3})^{1/4},\qquad |\alpha-c/d|\le d^{-2},\quad(c,d)=1,
\]
and Hua's eighth-moment lemma \(\int_0^1|S(\alpha;X)|^8d\alpha\ll_\epsilon X^{5+\epsilon}\). Including zero and rounding \(X\) changes neither estimate in the ranges used here. The moment is unchanged after replacing \(\alpha\) by \(a_i\alpha\).

Take the arcs \(|\alpha-c/q|\le Q/B\), \(q\le Q=B^{1/32}\), \((c,q)=1\), on the circle; these arcs are disjoint for large \(B\). On their complement \(\mathfrak m\), approximate \(a_i\alpha\) by a reduced fraction of denominator \(d\le\lfloor X_i^3 B^{-1/100}\rfloor\) using Dirichlet's theorem. If \(d<B^{1/100}\), division by \(a_i\) puts \(\alpha\) within \(2B^{-1+1/100}\) of a fraction of denominator at most \(H B^{1/100}<Q\), a contradiction. Weyl's inequality with \(\epsilon=10^{-4}\) gives \(|S(a_i\alpha;X_i)|\ll X_i B^{-1/500}\).

Write \(S_i=S(a_i\alpha;X_i)\). Hölder and Hua on the first four squared sums save \((\prod_{i\le4}X_i)^{-3/4}\le H/B\) relative to \(\prod_{i\le4} X_i^2\), apart from \(B^{\epsilon/3}\). Use the minor-arc saving on the fifth and trivial bounds on any further sums. Therefore
\[
 \int_{\mathfrak m}\left|\prod_i S_i\right|^2d\alpha
   \ll_k V^2 B^{-2/500}(H/B)B^{\epsilon/3}.
\]
The squared Fourier coefficients of the minor-arc integrand sum to this bound. Cauchy–Schwarz over at most \(2B\) target integers gives total absolute minor-arc error \(O_k(V B^{-1/1000})\). With \(k\ge9\), Hölder on eight unsquared sums followed by the ninth Weyl saving instead gives \(O_k((V/B)B^{-1/1000})\) at each individual target.

On an arc \(\alpha=c/q+\beta\), the sum for index \(i\) is
\[
 q^{-1}S_q(ca_i) X_i I(B\beta)+O(q(1+B|\beta|)),\qquad
 S_q(d)=\sum_{z\bmod q} e(dz^3/q),\quad I(t)=\int_0^1e(tu^3)\,du.
\]
This follows by summing on residue classes, with the total variation of the phase bounded by \(2\pi B|\beta|\). On summing over arcs, the error at each target, divided by \(V/B\), is \(O_k(Q^5/\min X_i)\). Set
\[
 A(q;h)=\sum_{c\bmod q}^{*}e(-ch/q)\prod_i q^{-1}S_q(ca_i),\qquad \mathfrak S(h)=\sum_{q\ge1}A(q;h).
\]
To sum the tails already at \(k=5\), put \(T_m(d)=\ell^{-m}S_{\ell^m}(d)\) at a prime \(\ell\ge5\), with \(T_0=1\). For unit \(d\), \(|T_1|\le2\ell^{-1/2}\): the sum is zero if cubing is bijective, and otherwise the nonconstant terms are two cubic-character Gauss sums. For \(m\ge2\) unit arguments of the phase cancel under translations by \(\ell^{m-1}\); the multiples of \(\ell\) give \(T_2=\ell^{-1}\) and \(T_m=\ell^{-1}T_{m-3}\) for \(m\ge3\). Thus \(|T_m|\le 2\ell^{-\gamma(m)}\), where \(\gamma(3t+r)=t+r/2\) for \(r=0,1,2\). Valuation \(s\) in \(d\) replaces \(m\) by \((m-s)_+\), costing at most \(\ell^s\) in this bound.

Consequently \(\sum_q q^{1/16}|A(q;h)|\ll_k H^k\). Indeed \(A\) is multiplicative, and the costs from all coefficient valuations on any single \(q\) multiply to at most \(\prod_i a_i\). After removing them, the terms in the Euler majorant at \(\ell\ge5\), \(m=1,2,3\), are \(O_k(\ell^{m(1+1/16)-k\gamma(m)})\), all summable over primes even at \(k=5\); shifting \(m\) by three multiplies the bound by \(\ell^{3(1+1/16)-k}\). At 2 and 3 use Weyl with reduced denominator, saving exponent \(1/4-10^{-3}\) per unit coefficient; \(5(1/4-10^{-3})>1+1/16\) makes each fixed-prime sum converge after the valuation costs. The \(q\)-tail is therefore \(O_k(H^k Q^{-1/16})\). Also \(|I(t)|\ll(1+|t|)^{-1/3}\), so the angular tail costs \(O_k(H^k Q^{1-k/3})\). Both save more than \(B^{-1/1000}\). Fourier inversion identifies \(\mathcal J\) with the density of the sum of \(k\) independent cubes of uniform \([0,1]\) variables. It is continuous and strictly positive on \((0,k)\). The major arcs now give the displayed main term and an error \(O_k((V/B) B^{-1/1000})\) per target. Adding the summed minor-arc error proves (3).

### The average over primes, including the bad coefficients

For the proof only put \(D=9\prod_{\ell\mid\prod_i a_i,\ \ell\ne3}\ell\), using distinct primes in the product. The algorithm neither forms \(D\) nor factors an integer. The multiplicative series in (3) is the product of \(\sigma_\ell(h)=\lim_m \ell^{-m(k-1)}R_{\ell^m}(h)\), where \(R_d(h)\) counts residue vectors modulo \(d\). This follows by additive orthogonality at each prime power and absolute convergence.

The product for \(\ell\nmid D\) is bounded below by a positive constant depending only on \(k\), uniformly in \(h\). At large such primes the preceding bounds at all prime powers give \(\sigma_\ell=1+O_k(\ell^{-3/2})\) for \(k\ge5\). At each remaining good prime fix one unit coordinate to 1. Three other cube images suffice to reach every remaining residue by Cauchy–Davenport: each has at least \(1+(\ell-1)/3\) elements. The fixed coordinate is a Hensel pivot, including when \(\ell=2\). This argument also applies at a good prime dividing \(h\).

For \((h,D)=1\) the other factors have the exact product
\[
 \prod_{\ell\mid D}\sigma_\ell(h)=D^{1-k}R_D(h).                         \tag{4}
\]
At \(\ell\ne3\), every solution modulo \(\ell\) has some \(a_i t_i\) a unit and is regular. At 3 write \(t=u+3v\) on a vector class modulo 3. It contributes precisely if \(\sum a_i u_i^3\equiv h\pmod9\). After translation and division by 9 the linear part in \(v\) has a unit pivot modulo 3; the higher terms vanish modulo 3. Thus the normalized count is already constant at modulus 9. CRT proves (4).

On uniform vectors modulo \(D\), the probability that \(h\) is a unit and \(h\equiv2\pmod3\) is \(\gg(1+\log D)^{-6}\). At least one coefficient is a unit at each prime by primitivity. Conditioning on the other coordinates gives unit probability at least \(1-3/\ell\) for \(\ell\ge5\), exactly \(1/2\) at 2 if present, and probability \(1/3\) for the specified residue at 3. Use \(1-3/\ell\ge(1-1/\ell)^6\) and \(\prod_{\ell\mid D}(1-1/\ell)\ge(1+\log_2D)^{-1}\).

Apply [Thorner–Zaman, Theorem 1.4, p. 3](../papers/thorner-zaman-chebotarev.pdf#page=3) to the cyclotomic field, with the whole abelian group, fixed field \(\mathbb Q\) and maximum conductor at most \(D\). For each reduced class \(c\) there are \(\gg B/(\varphi(D)\log B)\) primes in \([B,2B]\) in that class if there is no exceptional character, or if the exceptional real character has \(\chi(c)=-1\). In the latter classes the possible exceptional term adds; the theorem's relative error tends uniformly to zero as \(\log B/\log D\) and \(\sqrt{\log B}\) tend to infinity, so subtracting the estimates at the two endpoints preserves this bound. Our size choice has \(D\le9H^k\) and \(\log B\gg_k(1+\log D)^2\) for sufficiently large fixed slack. This is the same progression theorem used for [unconditional quinary isotropy](../claims/unconditional-five-variable-isotropy.md), without a uniform-primes assumption on unfavorable classes.

At least half of the unit vector mass with \(h\equiv2\pmod3\) remains in favorable classes. If \(\chi\) factors modulo 3, that whole set is favorable. Otherwise take a unit \(s\equiv1\pmod3\) with \(\chi(s)=-1\); the bijection \(t\mapsto st\) replaces the value by \(s^3h\), reversing the sign exactly. Take \(\mathcal H\) in (3) to be the primes in all favorable classes with residue 2 modulo 3 and use (4). After dividing by the size of the sampling box, the main term is at least a constant times
\[
 \frac{D}{\varphi(D)\log B}\Pr_{t\bmod D}\big[\text{unit, }h\equiv2\pmod3,\text{ favorable}\big].
\]
The total additive error after normalization is \(O_k(B^{-1/1000})\) by (3). For the fixed slack \(J_0\) this yields a success probability \(\gg_k [(1+\log D)^6\log B]^{-1}\), hence \(\gg_k(1+L)^{-9}\). Choosing \(J_0\) only in the proof costs the constant probability \(2^{-J_0-1}\). Independent trials give the asserted expected polynomial bit bound. In particular the proof tolerates a prime dividing all but one coefficient: its accessible values may be sparse in residue classes, but the sampler weights those classes by their actual representation counts.

## Reducing unpaired coefficients to known primes

Suppose an integral diagonal cubic has \(t\) disjoint coordinate sets \(I_j\), each of size at least five and each with coefficient gcd 1. Apply the prime sampler independently to the restrictions; the resulting vectors \(v_j\) have disjoint support and values \(p_j\equiv2\pmod3\). A point on \(\sum_{j=1}^t p_j z_j^3=0\) gives the nonzero point \(\sum_j z_j v_j\) on the original form. One can exclude finitely many previous primes in each trial: the favorable progression counts above are \(\gg B/(\varphi(D)\log B)\), so removing a fixed number costs at most half the lower bound for sufficiently large slack. Thus the \(p_j\) can even be required distinct. On this family the reduced input has known prime coefficients; it does not ask an oracle to factor any coefficient or to realize a prescribed prime as a value.

In particular any diagonal cubic in at least 35 variables with pairwise coprime integral coefficients reduces in expected polynomial bit time to the seven-variable problem on **distinct primes \(2\bmod3\)**. The original coefficients need not come in pairs. Rational inputs for which integer representatives with this property are supplied have the same reduction. At each coefficient prime of the new form cubing is a bijection on the residue field; local root extraction there introduces no composite modulus. We still do not know how to find the global seven-variable point for those primes.

For a set of content \(g_j>1\) the same substitution yields \(g_jp_j\), not \(p_j\). The condition cannot just be checked on the whole input instead of on the groups: taking \(a_i=\prod_{\nu\ne i}\ell_\nu\) for distinct primes \(\ell_\nu\) gives a primitive list, but every proper subset has nontrivial content. This example concerns the displayed grouping, not all changes of diagonal coordinates.

## The nonary family and the missing rank conditions

The [nine-variable record](2026-12-09-nine-var-smooth-cubic-points.md) compares Baker and H. Li's seven-variable existence/height theorem with unrestricted point search, and explains why a tame ternary inert norm cannot be a diagonal three-unit block. There is a closer diagonal model of the **six-variable norm section**, but it retains two equations.

Over \(E=\mathbb Q(\zeta_3)\), the two cyclic cubic fields in the [valuation lock](../claims/complementary-norm-valuation-lock.md) become Kummer fields with \(\theta^3=a,\eta^3=b\). These coordinates are computable: take eigenvectors of the order-three automorphisms with eigenvalue \(\zeta_3\); their cubes are in \(E\). For \(B_a(u)=u_0^3+a u_1^3\), the two-plane intersection used in (2) expresses every nonzero \(K E\)-element as a ratio of two binary elements, and likewise for \(L E\). Hence the equation \(\operatorname{Nm}_{KE/E}X=N\operatorname{Nm}_{LE/E}Y\) is equivalent, for point search, to
\[
 D(A)=N D(C),\quad \det A=\det C=0,\qquad
 D(A)=A_{00}^3+b A_{01}^3+a A_{10}^3+ab A_{11}^3.                    \tag{5}
\]
Indeed \(D(u\otimes z)=B_a(u)B_b(z)\). Cross-multiply the two binary ratios in one direction. In the other direction factor each rank-one matrix by a nonzero pivot and divide back. A rank-one nonzero matrix cannot have zero value over \(E\), since both norm algebras are fields. Both matrices of a nontrivial solution are therefore nonzero. Such an \(E\)-point gives the factor by the quadratic norm transfer in the nonary record. The conversion does not require a rational point before the oracle call.

The unconstrained eight-cube equation in (5) drops more than notation. At either hidden tame prime one of the Kummer classes splits. If \(a=c^3\) locally, the matrix with rows \((1,1)\) and \((-1/c,-\zeta_3/c)\) has \(D=0\) and nonzero determinant; transpose the construction when \(b\) splits. Locally choose unit Kummer representatives since the extensions are unramified there. These give full-rank unit-determinant local zeros at both orientations; they cannot be decoded as the binary ratios. This is a local obstruction to dropping the two minors, not a proof that every global eight-cube solver fails to disclose a factor by some other extraction. In particular (1) does not cover the locked nine-variable cubic, nor does its prime-value sampler search for a zero on an arbitrary diagonal seven-variable cubic.

## Finite arithmetic controls

Run `python3 checks/diagonal_search_wave.py` ([script](../checks/diagonal_search_wave.py)). It constructs the prime-ideal lattice and norm generator, not just a precomputed point; the local histogram includes a prime dividing eight of nine coefficients. Observed output:

```text
Python 3.14.8
pure-cubic norms and four-coordinate points: 86 primes from 5 to 999
12-variable control: trial=225, p=295277, t=[9, -1, 23, -3, 21], first pair=(-644, 2861)
20-variable control: trial=7, p=293207, t=[12, -17, 10, -16, 6, -11, 18, -2, 9], first pair=(-4043, 1433)
D=315: unit mass at 2 mod 3 and equal quadratic-sign halves: 8/35
full-rank local matrices (prime, determinant): [(7, 6), (13, 11)]
```

The two examples use \(B=200000\), seed 20261209 and respectively the first five and all nine entries of the signed tail \((5,-7,11,-13,17,-19,23,-29,31)\). They check the cubic exactly; they do not measure the asymptotic probability or establish (3).
