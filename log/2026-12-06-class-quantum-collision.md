# A conic samples the displaced collision, but not the factor-bearing Fourier label

Let $N=pq$ for distinct odd primes and $U=(\mathbb Z/N)^\times$. From $N$ alone one can generate a subgroup $H$ whose **additive Fourier measurement factors $N$ with probability greater than $1/2$**. I get an exact classical simulator for every individual translation Hadamard test of this state, including tests with a public phase. The simulator can return the collision point and square witnesses at both ends of any unit displacement. On Blum integers it also samples an actual joint genus-quotient Fourier record for pairs of ring classes with affinely related norms.

This does not give a general classical factorer. The complete Fourier measurement spreads the useful mass over an unknown prime grid. For the conic method the failure is sharper: setting the displacement to zero in its *witness* sampler would factor even when the unphased overlap is promised to be one.

## A known subgroup selecting one hidden prime

Choose a unit $D$ with Jacobi symbol $-1$ by rejection. For notation only, call the prime at which $D$ is square $p$, the other $q$. Put $A_D=(\mathbb Z/N)[T]/(T^2-D)$. Then

$$H_D=U\cap A_D^{\times 2}=U^2\sqcup D U^2=\{x\in U:(x/p)=1\}.$$

At $p$ the algebra is a product of two fields, so a scalar has to be a square; at $q$ it is a quadratic field extension and every base unit is a square. A fair bit $i$ and uniform $u\in U$ give exactly uniform $D^iu^2\in H_D$. This specializes the [étale square-subgroup probe](../claims/cyclic-frobenius-square-subgroup-probe.md) to its scalar intersection. The sampling formula does not test membership of a specified unit.

Prepare $|H_D\rangle$ as a pure subgroup state, apply the additive QFT of $\mathbb Z/N$, and read $K$. This is a direct quantum experiment: use $D$ and independent random squared units as generators, then [Watrous, Theorem 1](../papers/watrous-quantum-solvable-groups.md). Until the list generates the group of squares, a fresh square increases the subgroup with probability at least $1/2$; $O(\log N+\log(1/\epsilon))$ samples suffice at error $\epsilon$. Classical generation of $D^iu^2$ does not prepare the pure state.

The CRT factor states are uniform on the nonzero squares at $p$ and all units at $q$. The zero-frequency probabilities are $(p-1)/(2p)$ and $(q-1)/q$. The frequencies are otherwise independent between primes, up to the CRT unit scalings. Hence

$$\Pr(1<\gcd(K,N)<N)=\frac{p-1+(p+1)(q-1)}{2N}=\frac12+\frac{q-2}{2N}. \tag{1}$$

There is an exact benchmark for full-label simulation. Output zero with probability $1/2$, a uniform unit otherwise. Its TV error is **exactly (1)**, optimal among laws supported only on zero and units. Indeed the quantum zero mass is $\varphi(N)/(2N)$. At nonzero local frequencies the sum on the squares at $p$ is $(-1+\chi_p(k')\tau_p)/2$, $|\tau_p|=\sqrt p$, where $k'$ includes the CRT scaling; the unit sum at $q$ is $-1$. Thus at any unit $k$ the true mass is at most $(1+\sqrt p)^2/(2N\varphi(N))\le1/(2\varphi(N))$. The simple proposal dominates on its entire support. Any full sampler improving that error by $\eta$ must return a verifiable proper gcd with probability at least $\eta$. This is an event bound, not a complexity lower bound.

## Exact, phase-sensitive simulation for affine displacement

Take two Jacobi-negative marks $D,E$, possibly equal. Write $H=H_D$, $K_0=H_E$, so $|H|=|K_0|=\varphi(N)/2$. For arbitrary units $s,t$ consider the coherent two-arm test of $|K_0\rangle$ against $|H\rangle$ under $|x\rangle\mapsto z(x)|sx+t\rangle$, where $z(x)$ is a public unit complex phase. Its control in the $X$ basis has mean

$$\Re\,\frac{1}{|H|}\sum_{x\in H,\ sx+t\in K_0}z(x). \tag{2}$$

The following classical algorithm generates that control bit. With $z=1$ all coins are exact integer coins. A computable phase can use a lazy comparison to draw a coin of mean $\Re z(x)$, or evaluation to prescribed precision at the corresponding TV cost. No period, class number, local sign or count is supplied.

Choose $a$ from $\{1,D\}$ and $b$ from $\{1,E\}$ independently and uniformly. On the projective conic

$$b v^2-sa u^2=t w^2 \tag{3}$$

choose a uniform projective point over $\mathbb Z/N$. Here is how. First find one point $P=(u_0,v_0,1)$ by [Adleman–Estes–McCurley](https://doi.org/10.1090/S0025-5718-1987-0866095-8) on $v^2-(sa/b)u^2=t/b$; both coefficients and 2 are units. This is the unconditional random polynomial-time theorem, not a guess that its solution is uniform. Draw a uniform primitive direction $(h,k)$ by rejection of $\gcd(h,k,N)\ne1$. There are equally many vectors per projective direction. For $V=(h,k,0)$, $Q$ the quadratic polynomial in (3) with right side subtracted, and $B(P,V)=Q(P+V)-Q(P)-Q(V)$, return the projective point

$$Q(V)P-B(P,V)V.$$

At each prime the pencil of lines through $P$ is in bijection with the smooth conic by second intersection, with the tangent returning $P$. The vector above never vanishes locally: otherwise the entire line would lie on that smooth conic. This proves uniformity by CRT and works even when an individual coordinate is a nonunit.

Retain a slot only when $u,v,w$ are all units. It supplies $x=a(u/w)^2$ and the two witnesses $u/w,v/w$. Write $C=|\{x\in H:sx+t\in K_0\}|$ and $S=(p+1)(q+1)$. Each admissible $x$ fixes $a,b$ uniquely, and has four independent root choices for each endpoint. Hence the raw hit probability is

$$A=\frac{16C}{4S}=\frac{4C}{S}.$$

Conditional on a hit, $x$ is exactly uniform in the collision, with independent uniform roots in its forced charts. For $p,q>7$ this is a constant-rate witness sampler; the counts below show this uniformly. Small factors can be trial-divided first. In particular a private conic point chosen by the solver cannot bias one orientation at a hidden prime.

**Removing the unknown normalizer.** Put $B_0=\varphi(N)/S$. Thin hits independently with probability $1/(2B_0)$. This changes the hit probability to $C/|H|$ as needed. The thinning coin has an exact expected-constant-cost implementation, without a Bernoulli-factory oracle. Trial-divide through 7 first; a known factor permits direct local simulation. Use eight projective directions $0,\ldots,7$, disjoint at both remaining primes. On a fresh uniform direction let $E_j$ mean that *at some prime* it is in pair $\{2j,2j+1\}$, $0\le j<4$. These are public gcd tests on $h-ck$. Each has probability $1-B_0$, the product count of avoiding two points being $(p-1)(q-1)$. Both $E_0\cap E_1$ and $E_2\cap E_3$ have eight slots, and the latter misses $E_0\cup E_1$. Thus

$$\mathbf1_{(E_0\cup E_1)\,\cup\,(E_2\cap E_3)}$$

is a coin of mean $2(1-B_0)$. Toss a fair coin until the first tail and let $j$ be the number of heads. Require $j$ independent successes of the displayed coin. The success probability is $\sum_{j\ge0}2^{-j-1}[2(1-B_0)]^j=1/(2B_0)$, and $\mathbb E j=1$. On a surviving conic hit output a sign of mean $\Re z(x)$; otherwise use a fair sign. This proves (2). It is an arithmetic evaluation of a normalized collision **as a measurement bit**, not exact numerical point counting.

For the original state $D=E$, $s=1$, the unphased test at $t=0$ has mean 1. A proper $\gcd(t,N)$ gives the factors directly. Thus the construction covers the translation test at **every** $t$ of the factoring QFT above. More generally for a state with amplitudes $f(x)/\sqrt{|H|}$ on $H$, $|f|=1$ public, use $z(x)=f(x)\overline{f(x+t)}$ in its translation test. Its spectral characteristic function can be probed at chosen arguments without implementing a joint Fourier draw. On a balanced modulus the probabilities on the main factor axis have individual size $O(1/p)$, despite their total in (1).

## The singular fiber is not a limit of the regular readouts

For $t$ a unit the unphased mean can be calculated locally for comparison. If both marks select $p$, let $\chi=(\cdot/p)$. Then

$$4C=(p-2-\chi(-t/s)-\chi(t)-\chi(s))(q-2). \tag{4}$$

At $p$ sum $(1+\chi(x))(1+\chi(sx+t))$ excluding $0,-t/s$. The cross sum is $-\chi(s)$ by counting $y^2=x(x+t/s)$ as a split hyperbola. At $q$ only the two endpoints are excluded. If $D$ selects $p$ and $E$ selects $q$, instead

$$4C=(p-2-\chi_p(-t/s))(q-2-\chi_q(t)). \tag{5}$$

Consequently all regular unphased overlaps are $1/2+O(1/p+1/q)$, uniformly in the marks, multiplier and nonzero unit offset. Replacing each regular unphased control by a $+1$ bit of probability $3/4$ changes $m$ adaptive such outcomes by TV $O(m(1/p+1/q))$, by conditional coupling, as long as only these bits are reported. This estimate does not apply to released witnesses or general phases, which the sampler above handles separately.

In contrast, **one exact numerical overlap at the regular translation $x\mapsto x+1$ factors every such $N$**. Set $D=E$, $s=t=1$, and let $R$ be twice the mean in (2), with phase 1. Equation (4) gives $R=(p-a)(q-2)/((p-1)(q-1))$ with $a=4+\chi_p(-1)\in\{3,5\}$. Therefore

$$(2-R)p+(a-R)q=(1-R)N+2a-R.$$

Try both $a$, substitute $q=N/p$, and test the integral roots of the two quadratics for divisibility. The true choice always works and $R<1$. The same calculation works with the integer collision count since $4C=(p-a)(q-2)$. An approximation to $R$ within $1/(2N^2)$ suffices by rational reconstruction (denominator at most $N$). This is an explicit precision distinction for this particular *regular* conic. Its exact measurement coin above is not a polynomial-cost way to evaluate its mean to $2\log_2 N+O(1)$ bits. Even counting the slots of the unrestricted smooth projective conic would give $S=N+p+q+1$.

At $t=0$ and equal marks the overlap is $\mathbf1_{s\in H_D}$, a proper-conductor Legendre decision. At $t=0$, $s=1$ and two mixed marks it is 1 when the selected primes agree and $1/2$ otherwise. The former occurs exactly when $DE$ is square modulo $N$. In (3) the constant has become zero: the conic is now two geometric lines. There is a direct factoring obstruction to the same **witness** algorithm, even in the yes case. Give it $s=v_0^2$ for a concealed uniform $v_0\in U$, with $D=E$. Any unit witness has $a=b$, since $s$ is square and $D$ is not; it gives $(v/u)^2=s$. The concealed $v_0$ is uniform over all four roots conditional on the entire public input. Comparing the returned root with $v_0$ splits with probability $1/2$, whatever distribution the solver used. Lifting $t$ to a nonzero multiple of $N$ at modulus $N^2$ does not evade this reduction: reduce a proposed unit witness back modulo $N$.

The étale algebra isolates the same lost choice. For $h=D^i u^2$ a uniform root of $h$ in $A_D$ has eight possibilities. At $q$ the global chart (scalar or $T$ times scalar) is forced by $i$. At $p$ half the roots use that chart, half use the other. Our planted $T^iu$ samples exactly the agreeing half conditional on $h$. In the other half a root $x+yT$ has one coefficient zero at just one prime and exposes a proper gcd. Likewise *any* nontrivial idempotent of $A_D$ splits $N$: its $T$ coefficient is zero at $q$; if it also vanishes at $p$ the idempotent is a nontrivial scalar one, otherwise take the gcd of that coefficient. Knowing the polynomial $T^2-D$ is not knowing one of these components.

## A joint genus Fourier record and a Tate comparison

On Blum integers ($p,q\equiv3\pmod4$), the four representatives $\mathcal B=\{1,-1,D,-D\}$ have **known, different** local square classes in the naming convention above. For a single uniform unit this transversal gives the familiar labeled sample by multiplying a representative by a random square; compare [Corrigan-Gibbs–Wu, Lemma 3.4](https://www.cs.utexas.edu/~dwu4/papers/LegendrePRG.pdf#page=10). It does not label a submitted unit. The conic gives more: for any specified units $s,t$, generate a uniform $x$ conditional on $x,sx+t\in U$, and output the actual local signs at **both** primes of **both** values. Use (3) with $a,b$ independently uniform in $\mathcal B$ and keep the first good slot. Exactly 16 roots per $x$ and 16 charts give raw mass $1/S$ per admissible $x$, hence acceptance $(p-2)(q-2)/S$. Use the same mark for a batch with adaptively specified offsets and fresh $x$ each time. There is no fresh call conditioned on a previous $x$.

One can use these numbers as norms of actual ring classes, not just names for two abstract bits. Take the order $\mathcal O=\mathbb Z+N\mathbb Z[i]$ of discriminant $-4N^2$. Its Picard group is

$$G\simeq (\mathbb Z[i]/N)^\times/(U\,\mathbb Z[i]^\times).$$

For a residue $w$, the inverse image of $w(\mathbb Z/N)$ in $\mathbb Z[i]$ is the corresponding explicit ideal. Locally at each conductor prime it is a unit times the order, and elsewhere it is the maximal order, so these ideals multiply as the lines do. Every invertible ideal can be scaled to extend to the unit ideal of the Gaussian PID. It then contains $N\mathbb Z[i]$ (multiply its extension by the conductor), and local freeness gives exactly one such unit line at each conductor prime. A principal equivalence after this normalization is a Gaussian unit. This proves the presentation used here.

Locally before quotienting Gaussian units the two cyclic groups have orders $p+1,q+1$. In each, $w\mapsto\chi_r(w\bar w)$ is the surjective square-class sign: the finite-field norm is onto and scalar units have square norm. Gaussian units have norm 1, so both signs survive and identify $G/G^2$ with $\{\pm1\}^2$. For each generated $h=x$ or $sx+t$ obtain $w\bar w=h\pmod N$ by the same binary norm solver, now on $u^2+v^2=h$. Choose these norm lifts using just $h$, not its private labels. This produces publicly represented classes with the required correlated norms.

For a batch of these classes $g_j$, the experiment controls translation of $|G^2\rangle$ by $\prod g_j^{e_j}$, $e\in\mathbb F_2^d$ uniform in superposition, and Hadamard-measures the controls. Its law is uniform on the row space of the two sign rows, in bit notation: the branch overlap is 1 exactly when their difference is in the kernel of the sign matrix. Thus draw **one common fair pair** of bits and take the corresponding linear combination of the two recorded rows. This is an exact joint classical simulator, including the correlated norm and class inputs generated as specified. The quantum subgroup state, if wanted, is prepared from random squared group generators as above; uniform Gaussian residues conditioned to have unit norm project uniformly to the group. A different experiment supplies $h$ externally: include norm anchors $D,-1$ and postselect the sampled character taking values $+1,-1$ on them. This selects $\chi_p$ with probability $1/4$, so the resulting bit at an assigned $h$ would decide quadratic residuosity for a Jacobi-positive challenge. The conic construction only has a prescribed **offset**, not such an assigned $x$. For the usual discriminant $-N$ on mixed semiprimes, [genus theory and the earlier order extraction](../claims/theta-bit-genus-generation.md) also distinguish characters of the quotient from explicit ambiguous classes.

[Galbraith–McKee, §§7–8, Theorems 3–4](https://www.math.auckland.ac.nz/~sgal018/pair-mod-n.pdf#page=13) already give the decisive Tate test. On $y^2=x(x-1)(x-h)$ with $h,h-1$ units, the raw 2-Tate self-pairing at $(0,0)$ is represented by $h$. Their Definition 1 reduces it to the **CRT residue** with components $\chi_p(h),\chi_q(h)$; triviality on a Jacobi-positive challenge is QR. The two ordinary sign bits in our generated record do not encode that CRT residue as an integer. On a Jacobi-negative $h$, publishing the latter gives a mixed root of 1 and a factor immediately. Miller evaluation of the raw pairing only computes the class modulo squares. The prior paper gives no classical algorithm for the reduced pairing without the factors.

## The one-sided Boolean-degree shortcut fails for the natural label

Even allowing arbitrary values on nonunits and padding, the proper Legendre **bit** on the canonical binary representatives has degree at least $\log_2\min(p,q)-7$ over $\mathbb F_2$ for $\min(p,q)\ge128$. This concerns the local sign at either prime, on all units. Thus the [one-sided dyadic hidden-shift algorithm](../claims/dyadic-one-sided-degree-hidden-shift.md) does not acquire its logarithmic-degree promise from this encoding.

Write $r$ for the sign prime, $l$ for the other, $K=2^{\lceil\log_2 r\rceil}$ and $L$ the largest power of two at most $\min(r,l)/64$. For $0\le x<r$, the $L$ inputs $x+jK$ form a Boolean subcube on $\log_2 L$ bits; all are $<N$. Put $P(x)=\prod_{j=0}^{L-1}\chi_r(x+jK)$ on $\mathbb F_r$. Outside at most $L+1$ exceptional residues,

$$P(x)P(x+K)=\chi_r\bigl(x(x+LK)\bigr).$$

The right side is negative at exactly $(r-1)/2$ residues by the same hyperbola sum as in (4), since $LK\ne0\bmod r$. Each negative endpoint can account for at most two edges, so $P(x)=-1$ at least $((r-1)/2-L-1)/2$ times. At most $L(1+r/l)\le r/32$ choices of the low part $x$ have any corner divisible by $l$. A negative subcube of units remains. Its odd bit parity is incompatible with degree below its dimension, since each lower-degree monomial has even support on that cube. This is a bound on exact Boolean degree, not on approximate predictors or on all possible encodings.

[Standalone finite control](../checks/2026-12-06-class-quantum-collision.py), `python3 checks/2026-12-06-class-quantum-collision.py`: every retained affine witness multiplicity, the normalizer coin and the direct additive DFT agreed at $N=209,221$. The observed proper-gcd masses were $113/209$ and $118/221$. The script exhausts small conics to get its first point; polynomial cost in the construction uses the cited norm theorem. The obstruction is the undisplaced, factor-bearing support or an independently supplied local orientation, not randomization of a regular conic.
