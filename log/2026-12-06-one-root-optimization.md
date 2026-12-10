# A one-coordinate root at the common-base terminal bound

Write $G=(64/9)^{1/3}$. Keeping KeyBreak III's two main-box types, uniform preliminary test, **public pivots with rational and algebraic terminal base $A$**, and square certificate, the infimum of the coefficient certificates after the root replacement below is $G$. For each fixed $0<\varepsilon\le 10^{-3}$ there is a finite schedule of cost at most $G+\varepsilon$. Taking $\varepsilon=10^{-8}$ gives a coefficient **below 1.9229995**, hence below the rounded decimal 1.9230, but above classical GNFS's actual heuristic coefficient. No replacement confined to the private row can go below $G$ in this public-cost model. If all of Table 4 is held fixed rather than reoptimized, its public-pivot charge alone remains $1.943136523798923759$.

The factoring conclusion assumes Dirichlet GRH and the cited results of the [pinned KeyBreak III PDF](../papers/keybreak-multilevel.pdf), including its Part II inputs. The other input is the raw ideal sampler in [one-coordinate cohort factoring descent](../claims/one-coordinate-cohort-factoring-descent.md) and its [construction](2026-12-07-smooth-label-construction.md#proposal-and-rare-event-count). I prove the private profile estimates needed for the transfer below. Neither the single-octave probability in that claim nor total variation $o(1)$ relative to a uniform label would suffice. Constants below describe a family of algorithms, one for each fixed reserve, not a claim that a fixed positive-reserve schedule attains equality.

## What the public pivot forces

Set $P=C-A$. Definition 7.1, p. 12, retains necessary inequalities even after dropping reserves:
\[
 2e_u\ge A+s_u,\qquad 3As_u\ge 2/\delta_u+\delta_u e_u,
 \qquad 0\le s_u\le P.
\]
Eliminate $e_u$. Since $(3A-\delta_u/2)s_u\ge 2/\delta_u+\delta_u A/2>0$, we can replace $s_u$ by $P$. Consequently
\[
 3AP\ge 2/\delta_u+\delta_u C/2\ge 2\sqrt C,
 \qquad AP\le C^2/4.
\]
Thus $C^3\ge64/9$, irrespective of the number of private coordinates, their mass, or a recursive induction constant. Equality in these relaxed inequalities forces $A=P=G/2$, $\delta_u=2/\sqrt G=\sqrt[3]{3}$ and $e_u=s_u=A$. The strict population margins in a finite search preclude equality there. This is the auxiliary part of Lemma 7.2, not an application of the two-completion lower bound to a one-coordinate algorithm.

## A private proposal with upper as well as lower counts

Use $l=\log N$, $\lambda=\log l$, $D=l/\lambda$, $H=D^{1/3}\lambda$, $W=D^{2/3}\lambda$, $n=\operatorname{bitlength}(N)$. On the rough branch $\log Y_0\sim W/(2x)$, $x=\delta\kappa$, $q=x/3$. Thus $g=2^{\omega(N)}\le\exp(O(D^{1/3}))=\exp(o(H))$. The main-field good event of Proposition D.1 gives at least three quarters clean good primes in each prescribed dyadic band, simultaneously in one field. Appendix D.3 allows the union over $O(\log Y_0)$ bands. All bands below are routed to main **rational sources**, not to arbitrary linear factors of the main polynomial.

Use the raw square-seed proposal from the cohort construction with $s=1$, for odd $N$ not a prime power. Namely use an admissible prime $k\asymp n^{12}$, discriminant $D_k=-kN\equiv1\pmod4$, large split primes lifting $h,v^2/h$ for independent uniform units, and the raw factored-ideal proposal $J$. Reduce $IJ^2$, where $I$ is the oriented product of the two prime ideals, and retain the odd unit minimum $2\le a_\mathrm{out}\le X_0=\sqrt N/2$, coprime to $k$. The norm/evaluation formula supplies a sealed $w$ with $w^2=a_\mathrm{out}\bmod N$. Gcd discoveries can return a verified factor instead. The raw operation costs expected polynomial bits. The sign mask $v$ is uniform on its root fibre given the primes, orientations, $J$ and reduced minimum: they use $v$ only through $v^2$. Do not disclose $v$ or $w$ to the row selector. Sampling $v$ by a fixed-size rank block (reject out-of-range ranks) and padding the polynomial-time operations that handle its unsquared value preserves this property for the public counters. Other variable-time operations can depend on the square and independent coins. These are the sampler's own identities; they do not assume that $a_\mathrm{out}$ is a uniform modular square.

Here are the raw mass estimates used. Under Dirichlet GRH the square seed succeeds with inverse-polynomial probability uniformly in an admissible $k$ (large-seed prime estimate in [the arbitrary-twist proof, §1](../claims/arbitrary-twist-square-window-dirichlet-grh.md)). By the count of ideals prime to $N$ per proper class, and squaring classes in the identity genus, the mass of **each** class in that genus is between $g/(n^{O(1)}\sqrt N)$ and $n^{O(1)}g/\sqrt N$. These inequalities come from the raw finite ideal counts, before conditioning on a rare output; the conductor and repeated prime factors of $N$ are included in [the cohort construction](2026-12-07-smooth-label-construction.md#proposal-and-rare-event-count). The genus has the prescribed quadratic norm symbols at all primes dividing $N$. If $a$ is squarefree, $a\le X_0$, all its primes split in $D_k$, and $a$ is a unit square modulo $N$, then at least one of these classes has minimum $a$. Indeed a root of $D_k$ modulo $4a$ gives a primitive form $[a,b,(b^2-D_k)/(4a)]$ with $|b|\le a$ and last coefficient $>a$. Its genus is determined by the symbols of $a$. For an arbitrary accepted odd label $a$ coprime to $kN$, at most $O(2^{\omega(a)})$ classes give that minimum, by counting possible middle coefficients modulo $2a$. In particular
\[
 \Pr(\text{raw label }a)\le n^{O(1)}g\,\tau(a)/\sqrt N.                 \tag{1}
\]
The factor $\tau(a)$ cannot be dropped pointwise. We only need (1) on the rough branch. All raw trial and visit counts are capped on the other branch.

Fix finitely many distinct exponents $0<\rho_i\le1$ away from routing and prime-denominator boundaries (the top exponent 1 is treated as in Appendix A.3). Prescribe masses $z_i>0$, $\sum z_i=1$, on the scale $l/2$. Write $Y_i^*=2^{\lfloor\rho_i\log_2Y_0\rfloor}$, $m_b=\operatorname{bitlength}(n)$, $v_N=1/m_b$. For this paragraph $Y_i^*$ is a private cutoff, not the paper's notation for a main level. Use the complete dyadic bands in $[(Y_i^*)^{1-v_N},Y_i^*]$. The annuli are eventually disjoint and stay within their assigned sources. The cohort event concerns factors at any of the bands in an annulus. Its lower bound is
\[
 \Pr(\text{all masses occur, all prime factors clean and distinct})
 \ \ge\ \exp[-(S+o(1))H],\qquad S=\sum_i qz_i/\rho_i.               \tag{2}
\]
For every index set $J$ (in particular a prefix), the corresponding *publicly verified* distinct factors give the converse upper bound
\[
 \Pr(\text{masses in }J\text{ verified})
 \ \le\ \exp[-(\sum_{i\in J}qz_i/\rho_i+o(1))H].                   \tag{3}
\]
Here the public test in annulus $i$ requires a product of distinct verified prime divisors at least $N^{z_i/2}/(n+1)^{64}$. It need not know which primes are clean. Both estimates are uniform given the previous proposals' public history on a good rough setup; (3) needs only roughness.

To prove (2), fix an admissible $k$. Every such dyadic band contains $(1/2+o(1))$ split primes by quadratic Dirichlet GRH: the prime-sum error $O(\sqrt B\log^2(4kNB))$ at scale $B=\exp(\Theta(W))$ is $o(B/\log B)$. Intersection with a three-quarters cohort leaves at least a fixed positive fraction. No independence assumption between splitting and the cohort is needed. Construct half-products in the count, not in the algorithm. In annulus $i$ set $Y=Y_i^*$, $X_i=N^{z_i/4}/2$, $K=8m_b$. Use free factors from the complete bands between $Y^{1-3v_N/4}$ and $Y^{1-v_N/2}$; their clean split primes have reciprocal mass $\gg v_N$. Multiply in ordered free factors until the logarithm $L$ of the remaining target $X_i/(\text{product})$ first falls below $K(1-v_N/4)\log Y$. For large $N$ the starting target is above this threshold. Then
\[
 (1-v_N/4-1/K)\log Y\le L/K\le(1-v_N/4)\log Y.
\]
Take $K$ finishing factors from one dyadic band with upper endpoint between $e^{L/K}/2$ and $e^{L/K}$. That entire band is inside the annulus, has clean split reciprocal mass $\gg1/\log Y$, and finishes within $[4^{-K}X_i,X_i]$. Multiplicities are allowed temporarily.

Give each ordered word weight the reciprocal of its product. Normalizing the free-prime reciprocal weights to probabilities up to the stopping rule shows the total stopped free-word weight is at least $\min(1,c v_N)^{J_i}$, where $J_i=O(D^{1/3})$ bounds its length. The $K$ final slots cost at most $O(K\log\log Y)$ in negative log weight. Over the fixed list of annuli the half-word mass is therefore $M\ge\exp(-o(H))$. Classify half-words by their square coset modulo $N$. The harmonic mass of pairs in matching cosets is at least $M^2/g$ by Cauchy–Schwarz. We can delete all repeated primes, including across halves: the unrestricted union of the annuli has bounded reciprocal prime mass, the two words together have $O(D^{1/3})$ positions, and a repeated pair replaces two independent sums by $\sum_{p\ge p_{\min}}1/p^2\ll1/p_{\min}$. With the polynomial length and cut-position choices the lost mass is $\exp(-\Omega(W)+O(D^{1/3}+\log n))=o(M^2/g)$. Thus no planted extra prime or parity condition is needed. Two independent half-words do not need identical lengths.

The resulting integers $a$ are between $\sqrt N\exp(-O(m_b))$ and $\sqrt N/2$, meet the public lower bounds in every annulus, and are squares modulo $N$. The total number of factor positions is at most
\[
 k_{\max}\le (x\sum_i z_i/\rho_i+o(1))D^{1/3},
\]
by the lower endpoint of each annulus and the upper size of the half-products. An integer has at most $k_{\max}!\,(k_{\max}+1)^{O(1)}$ ordered representations, allowing all cut positions. Since $\log k_{\max}!\le (S+o(1))H$, converting harmonic mass to counts yields at least $(\sqrt N/g)\exp[-(S+o(1))H]$ distinct labels. The class lower bound gives (2). A single dyadic octave per mass would lose the reciprocal-width gain in the free slots.

For (3), let $d_i$ be the certified squarefree product. The windows are disjoint, so $d=\prod_{i\in J}d_i$ divides the label. By (1), $\tau(db)\le\tau(d)\tau(b)$ and $\sum_{b\le x}\tau(b)\le x(1+\log x)$, the probability is bounded by $g\,n^{O(1)}\prod_i\sum_{d_i}\tau(d_i)/d_i$. Each $d_i$ has at least $(xz_i/\rho_i+o(1))D^{1/3}$ factors. If $H_i$ is the bounded reciprocal prime mass of the annulus, the sum is at most $\sum_{k\ge k_{\min}}(2H_i)^k/k!$. Stirling gives (3), including the arbitrary, potentially highly composite, unscreened cofactor. The bound is on counts per fresh **raw block**, not a statement of independence between successive tests of one label.

## A finite private chain

Use $m=16$, $T=7/8$, terminal mass $r=1/10$. For $1\le j\le16$ put
\[
 t_j=7j/128,\quad \rho_j=t_j^2,\qquad z_j=\frac{(1-r)j^2}{1496},
 \qquad \sum_{j=1}^{16}j^2=1496.
\]
The seventeenth mass $r$ is at exponent 1. At step $j$ use the bounded extractor of Appendix E.2 through $(Y_0)^{\rho_j}$ with dyadic rounding. Check the distinct factors in its scheduled annulus, reject a failed mass test, and divide out the verified divisor. After the sixteenth test the remaining integer is at most $N^{r/2}(n+1)^{1024}$; check the size before calling for its complete factorization. Pay for this call **on every reached proposal**, including those later rejected. Verify that the remaining factors are distinct and in the top annulus and pass the same mass gate; check the exact product of all factors against $a_\mathrm{out}$. Use the signed row $a_\mathrm{out}/1$ and its sealed root $w$. Only then launch the main trees. Clean numerical primes have the stated recognition confidence in Appendix E.2 even when larger factors remain. A good completed profile has only polynomially many top requests and each can use Appendix E's $2^{-n}$-scale error.

At $x=.71$, take $h=.970$ (an upper bound for the extractor) and $q=x/3$. Each nonterminal inverse density is the same number $D_s=qz_j/\rho_j=54528/1145375$. Equations (2)–(3) give
\[
 \begin{array}{ll}
 \text{raw proposals, per retained row:}& S=16D_s+qr=863573/1099560<.786,\\
 \text{screen }j:& ht_j+(17-j)D_s+qr\le20232427/21991200<.921,\\
 \text{complete the remaining integer:}& 2(r/2)^{1/3}+qr<.761.
 \end{array}
\]
The coefficient 2 in the last line suffices: one can use the verified complete factorization consequence of the pinned Theorem 1.1 (Appendix H.2) on all smaller arguments. This avoids a new circular recurrence. Its cost for the other, $N^{o(1)}$-size, arguments remains $\exp(o(H))$ per reached slot. Alternatively the same inequalities allow the paper's induction with envelope 2.

For a fixed small positive $\tau$, give the raw cap leading exponent $A+S+\tau/4$ and a prefix-visit cap $A+S-\sum_{i\in J}qz_i/\rho_i+\tau/2$. Take integer powers of two using Appendix A.2's $t/\delta$ scale. By (3) and Markov the caps overflow with probability $o(1)$ on rough inputs. In particular **all** complete profiles attempted as trees, including ones with bad descendants, cost at most $A+\tau/2$ in their count. By (2), the clean-profile lower bound and the local confidence bounds, fresh trials conditioned on the good setup before imposing caps produce the required $M_{\rm row}$ accepted rows with probability $1-o(1)$, by the stopped conditional binomial bound of Appendix F.1. This is why a rarity estimate alone would not give the time bound. Bad rough setups and erroneous passes of the preliminary filter still obey the deterministic quotas, with the smaller-input costs charged conditionally when reached.

## Main costs at the terminal limit

Take $d=\sqrt[3]{3}$, $A=2/d^2$, so $2A=G$. The following decimals are exact rationals:
\[
 \delta=.82,\quad x=.71,\quad\kappa=71/82,\quad a=.501,
 \quad\theta_H=1.22,\quad R=1000,\quad\gamma=1.415,\quad\alpha_E=.7071.
\]
Here $a$ is the paper's **box parameter**, not the private label. Use $\epsilon_0=\epsilon_E=10^{-6},\ \mu_0=1/32$ in the original A.1 formulas for $\eta,\eta_E,\eta_P,w,\theta_L,s_I,s_T,a_H,a_L,d_H,d_L$. The reserve $\mu_0$ makes $1.0031<w<1.0033$: taking only the minimum box width without checking $w>1$ would not work here. For cost upper bounds take $h_1=.623$, $h_U=1.372$; all three displayed recognizer bounds strictly dominate the required radicals. Also $\gamma>\alpha_E+1/(2\alpha_E)+4\epsilon_E$.

The following are rational comparisons, with $0.961499<A<0.961500$ and $1.442249<d<1.442250$. The [exact certificate](../checks/one_root_schedule.py) includes their algebraic enclosures.

| Main quantity | Bound |
| --- | ---: |
| $\delta d_L$ (also bounds $\delta a_L$) | $<.943$ |
| $\delta d_H$ | $<.335$ |
| $\delta a_H+h_1$ | $<.957$ |
| $2a-2u-u^2$, $u=a/\theta_H$ | $>.012$ |
| Appendix B.1 source progression exponent | $<-.207$ |
| B.1 internal progression exponent | $<-.279$ |
| $(33\eta_P-15(\eta_E+wA/\delta))/32$ in (C.3) | $<-.023$ |
| $(2w-1)A/\delta-a_L-\rho_0$ | $>.03$ |

In particular $2\kappa>1$, $d>2x$, $1/2<a<1$, $a/(2\kappa)<1$, $a>u$, and $\eta_E-\eta_P>1$. The low cutoff contracts since $(\theta_L-w)A/\delta>\eta$; the input-to-child width guard is $w(\theta_L-1)A/\delta>\eta$. The other B.1 inequalities are $(2w-1)A/\delta>\rho_0$, $A>\max(\delta\rho_0,s_I,s_T)$, $wA>\delta\rho_0$. The table verifies the signed exponents needed in the C.1 proof, including the pair-root Gaussian width and progression error. The remaining scale comparisons there use $d_f\asymp D^{1/3}$, the finite cutoffs, and the same separation of $H,W,\log N$ as in the PDF. Thus Appendices B–E apply with strict margins. For routing, $u=501/1220$ has 61-adic valuation $-1$; $\rho_j$ is dyadic. No $\rho_j$ equals $u^i$ or $a u^i$ for $i\ge1$; also $\rho_j\ne a,1$. These are finitely many interior positions, so their shrinking annuli stay strictly off the boundary and the denominator. The top cluster approaches 1 from below, above $a,u$, and $1<2a$. All these finitely many root levels are eventually high. Taking all complete dyadic bands within each annulus still uses at most $O(\log Y_0)$ bands.

## The full auxiliary list, not just its last inequality

Given $0<\varepsilon\le10^{-3}$, use $\delta_u=d$, $\Delta=\varepsilon/3$, $\tau=\varepsilon/1000$, $c_u=A+\Delta$, $\mu_u=\epsilon_u=\zeta=\xi=\tau$. Round upward on an auxiliary coefficient grid of width $g_0=\tau/100$. Algebraic constants, ceilings and dyadic box cutoffs are computable by integer comparisons for rational $\varepsilon$. Use Appendix A.4's source and parent recurrences with that grid. Here
\[
 s_R=1/(3dA)=d/6,\qquad D_a=3(c_u-s_R-\tau)=3d/2+3(\Delta-\tau),
 \qquad 3d/2<D_a<2d.
\]
At a parent $T$ set $e=\lceil(T+c_u+\tau)/2\rceil_{g_0}$, $T'=\max(A,\lceil(1/d+de)/D_a\rceil_{g_0})$. Internal losses are at most $c_u-\tau$. The mean has strict excess $2e-T-s\ge2\tau$. For the source use $T_0=\lceil [1/d+d(R+c_u+\tau)/2]/(D_a-d/2)\rceil_{g_0}$ and $e_0=\lceil(R+T_0+c_u+\tau)/2\rceil_{g_0}$. Rounding $e_0$ can raise its loss by at most $d g_0/(3T_0)<\tau/2$; the *source* mean after paying **both** $R$ and $T_0$ has excess $>\tau$. The source satisfies $A<T_0<3R/4$, hence $e_0>T_0$.

Before rounding, the internal child map is affine of slope $d/(2D_a)<1/3$. Its deficit below $A$ at $T=A$, multiplied by $D_a$, is
\[
 D_aA-1/d-d(A+c_u+\tau)/2=d(3\Delta/2-5\tau/2).
\]
Rounding the parent box and child costs at most $(d+D_a)g_0<3dg_0$ in these units. Thus the map before clamping is at most $A+(T-A)/3-\beta$ with fixed $\beta>0$. It reaches the common base in finitely many steps and has a strict parent-to-child drop. The remaining width condition $e>T'$ holds: $e>A$, and $(D_a-d)A=1/d+3A(\Delta-\tau)>1/d+D_a g_0$. Also $A>s_R$, $e>s_R$, and $d^2e\ge d^2A=2$. The latter supplies the auxiliary scalar progression saving $18-15d^2e<0$ and the finite-pattern endpoint gap. The auxiliary denominators and all cutoffs have log $O(H)=o(W)$ on this finite list. This verifies the density, ordinary/incoming source, coefficient-height and positivity conditions used by B–E for the fixed-prime pivots. The number of stages can depend on $\varepsilon$, which was fixed before $N$ tends to infinity.

Finally use $b_*=A+\zeta$, $E=4\delta\xi$. Table 6's public-pivot charge is $2A+\Delta+3\tau+4d\tau<G+\varepsilon$, and its solve/product charge is $2A+(6+4\delta)\tau<G+\varepsilon$. All private, high and low charges above fit $b_*+.957+E<G$. The preliminary procedure costs at most $1.372+E<G$; the two probe charges are $d/3+2\zeta$ and $\delta/3+E$, both $<G$. Setup and the polynomial field pool are included. Keeping only $M_{\rm row}$ completed rows before building the pivot list preserves the original row dimension. All the new square identities are modular roots of rational products, so the private quadratic-order sampler introduces **no columns** in the public square certificate.

On a rough input the marked dependence and exact square reconstruction of §5 and Appendix F.2 apply to the accepted public rows. Conditional on that transcript and all other private roots, the marked root is still uniform on its own fibre. The gcd therefore splits with probability $1-2^{1-\omega(N)}\ge1/2$ once the square certificate succeeds. The same preliminary small-factor guarantee, bounded epochs, exact integer checks and interleaved trial division as in Appendix H cover arbitrary composite inputs, including prime powers and erroneous rough passes. This proves the expected bound for **verified proper divisors**, not just for collecting rows. All substantive costing uses fixed coefficients on operations the algorithm actually reaches.

Separate interface for a *changed* public construction: at $A=.92$ the same private chain costs $<.921$ per row, the same A.1 main choices give $1.0490<w<1.0492$, $\delta d_L<.985$, $\delta a_H+h_1<.957$, and the scalar coefficient in (C.3) is $<-.023$. These fit a proposed $C=1.922$, $P=1.002$ on the **private/main** side, with $\delta_u>1.42$ required where the original $Q_u<Y_0$ guard is used. This calculation does not certify any modified pivots.

The [separate two-tier pivot analysis](2026-12-06-public-pivot-escape.md#public-construction) uses this same $A,x,R$, with $U=.934$, $c=1.001$, low/high degrees $1.43,1.44$, and **$\eta=.075$, $B=.845$**. The reported low-tier mean excess exceeds $.001$; even $2A+\eta=1.915<1.922$ for square reconstruction. The forked-field probability and column bounds belong to that analysis, not to the common-base optimization above.

Finite certificate run: `python3 checks/one_root_schedule.py`, CPython 3.14.8, standard library. It returned the two exact private fractions above and passed every comparison. The certificate checks coefficients; (1)–(3) and the source-to-factor transfer are the mathematical inputs.
