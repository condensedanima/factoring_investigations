# One square-window coordinate in the KeyBreak private rows

The private-row loss is the sum of the actual screen losses, with total coordinate mass **one** instead of two. For the three cohorts below, two screens and one call to the published GRH factorer give a private charge below **1.874 including the number of rows**. This replaces private initialization, not the public pivots or the main searches. The unchanged auxiliary terminal inequalities already imply $C^3\ge64/9$ without any private-row hypothesis.

I use the [pinned Dec. 2 Part III](../papers/keybreak-multilevel.pdf), especially §§3, 5 and Appendices A.2–A.3, D.1–D.3, E.2, F and H. I take its GRH clean-source and numerical recognition statements as inputs. The [one-coordinate construction](../claims/one-coordinate-cohort-factoring-descent.md) counts primes in one octave; simply repeating that count in each cluster would pay the wrong leading coefficient. The [raw square-window class law](../claims/short-square-smooth-relation-law.md) supplies the proposal below, not a total-variation estimate.

## The profile and the public conditioning

Write $L=\log N$, $\lambda=\log L$, $D=L/\lambda$, $H=D^{1/3}\lambda$, $W=D^{2/3}\lambda$, $X=\lfloor\sqrt N\rfloor$. In the paper's notation $x=\delta\kappa$, $q=x/3$, $\log Y_0\sim W/(2x)$ and $e_0=\log_2Y_0$. Work on odd $Y_0$-rough $N$. Fix a finite list $0<\rho_1<\cdots<\rho_s=1$, positive masses $z_i$ with sum 1, and put

$$y_i=2^{\lfloor\rho_i e_0\rfloor},\qquad Z_j=\sum_{i\le j}z_i,\qquad \sigma_j=q\sum_{i\le j}\frac{z_i}{\rho_i},\qquad S=\sigma_s.$$

The first $s-1$ cutoffs are screens, the last mass $r=z_s$ is a recursive completion. Use disjoint windows just below each cutoff: $I_i=(y_i^{1-\xi},y_i]$ for a sufficiently small fixed $\xi>0$. Take their full binary dyadic bands. Require each window to stay in its certified source level and away from its prime-denominator interval. For A.3 mesh supports, this follows from its strict separation, treating the upper endpoint 1 as in A.3. There are $O(\log Y_0)$ bands in all. The proof of D.1 in D.3 takes a union over this many *preassigned* bands. Its B.1 and C.1 estimates apply throughout a routed band: $Y_{i+1}<P<2P\le Y_i$ (here $i$ is the level index), the band avoids the denominator interval, and its prime scale has logarithm $\asymp W$. There is no conditioning on an already chosen prime. The example below checks these range requirements directly for just three windows.

Fix any usable main field. In every required band at least $3/4$ of its primes are clean in this **same** field, including the numerical good-prime condition (D.1, D.3, E.2 and F.1). More generally give the primes in window $i$ arbitrary weights $w_i(p)\in[0,1]$ of mean at least a fixed $\beta>0$ on every such dyadic band. The weights may depend on $N$, on the entire field and on prior blocks; they are fixed before this proposal's multiplier and coins. Write $w(a)=\prod_i\prod_{p^e\parallel a,\ p\in I_i}w_i(p)^e$. No membership test is needed to generate $a$.

One raw proposal has the following weighted mass, uniformly in these data:

$$\mathbb E\!\left[w(a)\,\mathbf1_{\rm profile}\right]=\exp[-(S+o(1))H]. \tag{1}$$

More precisely the logarithm in (1) is $-SH+O_{\beta,\mathrm{mesh}}(D^{1/3}\log\lambda)$ at the pinned integer cutoffs. A failed proposal contributes zero. The profile consists of positive odd squarefree unit labels $a$ with all primes in the indicated windows, and with the product $D_j(a)$ of its factors from the first $j$ windows satisfying

$$X^{Z_j}/16\ \le D_j(a)\le X^{Z_j}\qquad(1\le j\le s). \tag{2}$$

In particular $X/16\le a\le X$ and the output has a sealed $w$ with $w^2=a\bmod N$. For the actual factorer take $w_i$ to be the indicator of the clean primes. Equation (1) then counts a joint event, not a product of hypothetical probabilities that individual primes are good. The prime-counting part of (1) for supplied cohorts does not need GRH if the multiplier is mixed as below; getting the KeyBreak cohorts and testing them uses the paper's Dirichlet GRH, including RH.

## The multiplier and its raw masses

Use one square seed and one factored-ideal proposal, not a loop conditioned on outputting a label. Choose a prime $k\asymp L^{12}$, $k\equiv-N\pmod4$, $k\nmid N$, uniformly from that list in a fixed octave. In the order of discriminant $-kN$ take independent uniform units $b,v$ and lift $b,v^2/b$ independently to $[N^4,2N^4)$. Require distinct split primes and orient them. Their product ideal $I$ lies in the principal genus. Use the factored ideal $J$ with norm bound a power of two $\asymp(2kN)^4$; reduce $IJ^2$, retaining the shortest norm label $a$ as in the [square-window sampler](../claims/square-root-window-modular-square-sampling.md). Reject nonunits, even labels and labels sharing $k$.

For an eligible square label and fixed $k$ the raw mass, counting failed seeds and failed ideals, is

$$e_k\frac{\pi Fg}{(1+\log_2 Z)\sqrt{kN}}(1+o(1))R_k(a),\quad R_k(a)=\prod_{p\mid a}(1+(-kN/p)),\quad F=\varphi(N)/N,\quad g=2^{\omega(N)}. \tag{3}$$

Here $Z$ is the ideal norm bound and $e_k$ is the seed probability. The [odd-order disk count and genus lemma](../claims/odd-order-factor-excluded-disk-count.md) gives relative class error $O(g\sqrt{kN/Z}/F)$, including repeated prime divisors of $N$. Roughness gives $F=1-o(1)$ and $\log g=O(D^{1/3})=o(H)$. Each split label coprime to $2kN$ contributes at least one reduced class when its genus is right, since $kN>4X^2$. Formula (3) always gives the upper bound $L^{O(1)}g2^{\omega(a)}/X$.

For each needed band use its uniform prime measure. For distinct multipliers the functions $f_k(p)=(k/p)$ have inner product $O_A((\log P)^{-A})$ for every fixed $A$ by Siegel–Walfisz: their product is nonprincipal, of conductor at most $4kk'$, a fixed power of $\log P$. The smallest $\log P\asymp W$. The Gram row-sum bound gives operator norm $1+o(1)$. Bessel applied to $w_i(p)(-N/p)$ excludes at most $O(\beta^{-2})$ multipliers on this band for which the weighted split mass is less than $\beta/4$. Indeed weighted split mass is half the mean weight plus half this correlation, apart from ramification. Use weight 1 also on the seed octave and on the large filler-prime bands used below; deleting primes of $kN$ there costs a negligible fraction. Even all binary dyadics at those scales number $O(L)$, against $\gg L^{12}/\log L$ multipliers. Thus $1-o(1)$ of the multipliers work simultaneously. For the specific three-quarter sets under GRH one can instead fix $k=7$ if $N\equiv1\pmod4$ and $k=5$ otherwise: the nonprincipal quadratic field character has split proportion $1/2+o(1)$ in each band by the GRH prime sum $O(\sqrt P\log^2(kNP))$. Its intersection with a three-quarter set has proportion at least $1/4-o(1)$. This simpler fixed-$k$ argument does not work for arbitrary small $\beta$.

For a good $k$, $e_k\gg L^{-2}$. Each lift marginal is uniform on units in the octave, so its split-prime probability is $\gg L^{-1}$. Conditional on their shared *square coset*, the lifts are independent with identical conditional success probabilities. Jensen gives the square of the marginal bound for joint success; identical lifts cost at most $N^{-3}$. Nothing assumes an individual progression mod $N$ contains primes. Conditional on the seed primes, $v$ is exactly uniform over the $g$ roots of their product mod $N$. The final root is $\operatorname{ev}_N(\alpha)/(v\operatorname{Norm}J)$ for the chosen shortest element $\alpha$. All ideal choices use $v$ only through $v^2$. Generate a candidate $v$ with a fixed-width block and reject out-of-range/nonunits (a fixed acceptance factor on rough inputs). Pad every operation that reads $v$ before selection, including its unit test and squaring, to polynomial worst-case time; the final inversion may be deferred until after selection. No selector or public timing uses which lift $v$ is. Other randomized computations, including the factored-integer sampler, need only expected polynomial bit cost; their coins and their durations given the public squares do not inspect the root. This keeps the exact marked-row fibre, not just approximate uniformity of a marginal root.

## Counting each window without a density-independence assumption

Take $\eta=1/\lambda$; eventually $\eta<\xi$. We only use full dyadics inside $(y_i^{1-\eta},y_i]$. In one half of the construction window $i$ must contribute an integer $m_i$ in $[U/4,U]$, where $X^{z_i/2}\le U\le4X^{z_i/2}$. Set $y=y_i$ and

$$d=\left\lceil\frac{(z_i/2)\log X}{(1-\eta/2)\log y}\right\rceil,\qquad E=\lfloor(\log_2 U)/d\rfloor,\qquad B=\lfloor\eta(\log_2 y)/10\rfloor.$$

Use $d-1$ dyadic indices $E+b_t$ with $|b_t|\le B$ and $\sum b_t=0$. At least $(2B+1)^{d-1}/(2(d-1)B+1)$ ordered choices meet the last equality. The convolution of symmetric uniforms on $[-B,B]$ is maximal at zero: the difference of adjacent convolution entries at $n,n+1$ is $f(n-B)-f(n+B+1)\ge0$ for $n\ge0$ when $f$ is symmetric unimodal. From each bin $(2^{e-1},2^e]$ take a split prime; the **sum of weights** of choices is $\gg_\beta 2^e/\log y$. For their product $M$ take the last prime in the full dyadic with upper binary index $\lfloor\log_2(U/M)\rfloor$. This puts $m_i$ in $[U/4,U]$. The final index lies between $E$ and $E+2d$ since $\sum b_t=0$. All bins used are in the window: $E=(1-\eta/2+O(1/d))\log_2 y+O(1)$, $1/d=o(\eta)$ and $d=o(\eta\log y)$. This last adjustment prevents loss $\exp(-\Theta(W))$ from rounding a product to the wrong size.

For fixed initial bin indices the ordered weight is at least $U 2^{-O(d)}(c_\beta/\log y)^d$: the first $d-1$ upper exponents sum to $(d-1)E$, the last upper scale is at least $2^E$, and $U<2^{d(E+1)}$. Distinct bin lists give disjoint ordered lists. Divide by at most $d!$ orderings per integer. With $B\asymp\eta\log y$ the resulting sum of multiplicative weights of distinct $m_i$ is at least

$$ U\exp\{-d\log d-O_\beta(d(1+\log(1/\eta))+\log(d\log y))\}.
\tag{4}$$

For the pinned cutoffs, $\log y_i=(\rho_i W/(2x))(1+O(1/\lambda))$: in A.2, $\mathrm b(n)=(\lambda+O(1))/\log2$, the odd field degree is $\delta D^{1/3}(1+O(1/\lambda))+O(1)$, and rounding $\kappa d_{\rm field}$ and $e_0$ has smaller relative error. Hence $d=(xz_i/(2\rho_i))D^{1/3}(1+O(1/\lambda))$, and $d\log d=qz_i H/(2\rho_i)+O(D^{1/3}\log\lambda)$. The weight and window losses in (4) fit the latter error as well.

In contrast, **one fixed octave** has only $O(y/\log y)$ primes. If the product-size and prime-count constraints are compatible at all, counting unordered products in just that octave costs the extra $d\log\log y$ per half, up to $O(d+\log L)$. Indeed the number of multisets is at most $\binom{O(y/\log y)+d}{d}$, and a viable target is $y^d 2^{-O(d)}$. Since $\log\log y\sim 2\lambda/3$, the one-octave inverse-mass coefficient is at least $3qz_i/\rho_i$ instead of $qz_i/\rho_i$ for that window. An octave chosen without aligning the product can miss the target altogether.

For a half prefix $m$ already in $[X^{Z_{i-1}/2}/4,X^{Z_{i-1}/2}]$, use $U=X^{Z_i/2}/m$ in (4), starting at $m=1$. The prime windows are disjoint, so the final integer determines every component; summing weights does not overcount distinct prefix factorizations. The full half-integers have total weight at least $\sqrt X\exp[-(S/2+o(1))H]$ and every prefix meets its target within a factor four. Partition them by square coset modulo $N$. Cauchy–Schwarz applied to the $g$ coset weight sums gives at least $X\exp[-(S+o(1))H]/g$ in ordered pairs of equal coset. Multiplying such halves makes a square label satisfying (2), regardless of the coset biases of the primes. Repetitions have total weight $O(X/P_{\min})$: summing $1/p^2$ bounds each of a square dividing either half or a prime dividing both, even if one drops the profile restrictions. Here $P_{\min}=\exp(\Omega(W))$, so this is negligible *after* the coset match. Each squarefree label has at most $2^{O(D^{1/3})}$ ordered half factorizations. Its weight is independent of that factorization. The $g$ in (3) cancels the coset division exactly. The seed and class prefactors cost only powers of $L$ beyond $1/X$. This proves the lower bound in (1).

## Prefixes, including the unsuccessful attempts

The machine sees a label, not its factors. On $X/16\le a\le X$ run the recognizer in E.2 at each nonterminal cutoff with fresh coins. Only credit verified prime powers in the new window, with their valuations in $a$ checked by division. Keep the product $D_j$ credited so far, check $D_j\mid a$ and both bounds of (2) at each stage. The windows are disjoint. After stage $s-1$ the remaining argument $a/D_{s-1}$ is at most $16X^r$. Obtain its **entire verified prime list** by smaller-input factoring. Check the remaining factors are in the last window and the complete numerical profile before starting *any* descent tree. One can check squarefreeness too. These are numerical tests, not tests of membership in the hidden clean sets. Floors at rational power comparisons can equivalently be implemented by integer powering.

Write $E_0$ for a raw slot, $E_j$ for passing the first $j$ numerical gates, and $E_s$ for the complete numerical profile before the top searches. Consider an uncapped fresh block, conditionally on the public history $\mathcal F$ before it. Every passing block exhibits disjoint verified divisors $d_i\ge X^{z_i}/16$ with $P^+(d_i)\le y_i$ for $i\le j$; this follows by dividing the lower cumulative gate by the preceding upper gate. Dropping the remaining conditions and using (3), submultiplicativity of $2^{\omega}$, and $\sum_{b\le T}2^{\omega(b)}\le T(1+\log T)$ gives

$$\Pr(E_j\mid\mathcal F)\le L^{O(1)}g\prod_{i\le j}\sum_{d\ge X^{z_i}/16,\ P^+(d)\le y_i}\frac{2^{\omega(d)}}d
\le \exp[-(\sigma_j+o(1))H]. \tag{5}$$

For the last bound let $v=D^{1/3}$, $\alpha=(\log v-2\log\log v)/\log y_i$. The logarithm of the product bounding $\sum 2^{\omega(d)}d^{\alpha-1}$ over $y_i$-smooth $d$ is $O(y_i^\alpha\log\log y_i)=O(v/\lambda)$ by the prime reciprocal sum ($\alpha=o(1)$). The threshold contributes $-\alpha z_i\log X=-qz_i H/\rho_i+O(v\log\lambda)$. This proves the stated upper error in (1) as well. Bounding $2^{\omega(a)}$ pointwise by $\exp(o(H))$ on arbitrary survivors would not justify (5).

There is also a matching **prefix lower bound**. Stop the half construction at $j<s$ and fill each half with just one split prime in the full dyadic immediately below $\sqrt X/m$. This scale is $\asymp X^{(1-Z_j)/2}\gg Y_0$ for each fixed positive remaining mass; there are $\gg (\sqrt X/m)/\log N$ eligible primes. No subsequent smoothness or descent requirement is imposed on that filler. Repeat the same weighted count and coset matching. The filler costs only $O(\log L)$ in logarithm; all actual small factors through $y_j$ are clean. Lemma E.7 of Part II *as used in Part III E.2* explicitly covers a clean smooth part with larger primes still present. Its uniform per-call failure is $O(n e^{-64n})$ for $n=\mathrm b(N)$; the finite mesh does not change the exponent. Thus, on a clean field and before global caps, (5) is an equality on the logarithmic scale. For $j=s$ use (1), without fillers. For $0\le i<j\le s$ this proves

$$\Pr(E_j\mid E_i,\mathcal F)=\exp[-(\sigma_j-\sigma_i+o(1))H]. \tag{6}$$

This conditions on *reaching a gate*, not on the current block's full transcript. Conditioning further on a particular $a$ can make the next success probability zero: the prefix fillers above exceed every screen cutoff. Once a full clean label is obtained, E.2's local bound holds given the field, each particular good request and earlier local history. A union bound over $O(\log N)$ top requests makes the probability of obtaining a completed row **or an earlier divisor** $1-o(1)$ on that family. No claim that marginal prime success probabilities multiply is needed.

## Executed work and the remaining obstruction

Let $c_0$ be a valid uniform smaller-input splitting coefficient (in particular use the paper's $c_0>C_*$ and its Theorem 1.1 as a black box). Fresh calls and at most $O(\log N)$ verified splits give conditional expected list time $\exp[(c_0(r/2)^{1/3}+o(1))H]$ on *every* reached residual, including rejected ones. At screen $j<s$ the E.2 test costs $\exp[(h\sqrt{\rho_j}+o(1))H]$, where $h$ is the paper's upward approximation to $\gamma/\sqrt{3x}$. The private charge per retained row is bounded by

$$\max\left\{S,\ \max_{j<s}(S-\sigma_{j-1}+h\sqrt{\rho_j}),\ qr+c_0(r/2)^{1/3}\right\}. \tag{7}$$

For rational masses and cutoffs the following are integer counters. Take the paper's actual row quota $M_{\rm row}$, $t=d_{\rm field}\,\mathrm b(n)$ and $b_N=d_{\rm field}\lceil\sqrt{\mathrm b(n)}\rceil$. Allow $M_{\rm row}2^{\lceil St/\delta\rceil+b_N}$ raw slots. After gate $i$ allow $M_{\rm row}2^{\lceil(S-\sigma_i)t/\delta\rceil+2b_N}$ visits, in particular to exact-list calls and to complete numerical profiles allowed to open trees. From A.2, $(\log2)t/\delta=H+O(D^{1/3})$ and $b_N\asymp D^{1/3}\sqrt\lambda$; the slack therefore dominates the $O(D^{1/3}\log\lambda)$ log-probability error while adding $o(H)$ to costs. Equation (5) and Markov before imposing caps bound each overflow probability by $2^{-b_N}\exp(O(D^{1/3}\log\lambda))=o(1)$ on rough inputs. On a usable tuple each fresh slot conditional on its past has probability at least $\exp[-SH-O(D^{1/3}\log\lambda)]$ of a completed row or a divisor before caps. The raw cap times this lower bound exceeds $M_{\rm row}$ by a factor tending to infinity. Padding successes after stopping and using F.1's exponential moment fills the quota with probability $1-o(1)$.

At most $M_{\rm row}2^{2b_N}\le\exp[(A+o(1))H]$ complete numerical profiles can open trees, each with only polynomially many top primes. They fit the positive row-count reserve in the original local quotas. Charging trees already at the final *screen* would incorrectly add $qr$ to their exponent. The marked public square certificate now applies to the signed integer row $a/1$. Given the other roots and the public trace, its marked root is uniform; F.2's verified gcd succeeds with probability $1-2/g$. This uses the paper's unaltered field and probe hypotheses.

For false passes of the preliminary $Y_0$ test these counters and the residual size guard still give $\exp(O(H))$ expected work, even though the rough-input probability estimates need not hold. E.2 bounds the probability of such a pass by $2ne^{-64n}$. Use the paper's parity, primality and perfect-power handling and interleaved deterministic trial division for termination on every random tape; a fixed time cutoff on each rare successful ideal sample is neither assumed nor needed. The other time charges are separate from (7).

**Concrete routed profile.** In Table 4 let $t_1$ denote the first completion time of the *published* two-coordinate schedule. Use only its first-mesh indices $m/2,7m/8$ ($m=2^{72}$) and its terminal cluster. Take

$$ (\sqrt{\rho_1},\sqrt{\rho_2},\sqrt{\rho_3})=(t_1/2,7t_1/8,1),\qquad (z_1,z_2,r)=(3/20,3/5,1/4).$$

The top $1\%$ of the logarithmic range under each cutoff stays in the required high level (levels $1,0,0$) and avoids $a u^i$ in the paper's box notation. Thus any sufficiently thin profile used in (4) is admissible. The verified residual is at most $16N^{1/8}$, so even the existing solver costs coefficient $c_0/2$ per reached list. [Exact rational arithmetic for (7) and the routing inequalities](../checks/profiled_square_root.py), run with Python 3.14.8, gives these upward bounds for the leading coefficients:

| Raw proposals | First screen | Second screen | Recursive lists | Maximum plus $A$ |
|---:|---:|---:|---:|---:|
| 0.544889 | 0.939417 | 1.021161 | 1.022595 | 1.873187 |

The private total, with the integer counters above, has coefficient below 1.874. This is a costing of actual recognised or factored slots under the pinned theorem, not a measured running time or a 1.874 factoring result.

With the published public parameters, Table 6 still charges $1.943136523798923759$ for public pivots; the low main charges also exceed the GNFS comparison. More generally, retain only the *auxiliary* terminal inequalities of Definition 7.1. With $P=C-A$, they read $2e_u\ge A+s_u$, $3As_u\ge2/\delta_u+\delta_u e_u$, $s_u\le P$. Substitution gives $3A-\delta_u/2>0$ and hence

$$3AP\ge 2/\delta_u+\delta_u C/2\ge2\sqrt C.$$

Since $AP\le C^2/4$, these conditions alone force $C\ge(64/9)^{1/3}$. At a proposed $C$ below it one has to remove a deficit of at least $2\sqrt C-3C^2/4$ in this inequality, or cease paying the modeled pivot-row count. The frozen pivot charge would need a decrease greater than $0.02013709$ to cross the comparison. This obstruction does not invoke the two-coordinate mass assumption of Theorem 1.2. Changing only the private sampler cannot remove it.
