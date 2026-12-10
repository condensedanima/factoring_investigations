# Keeping the prime center and most of the reciprocal frequency

Let $N=pq$, $p<q$ distinct odd primes, $H=\lfloor\sqrt N\rfloor$, $n=\lceil\log_2(3N)\rceil$. Write $R_A=\{s:s^2=A\bmod N\}$ for the four roots of a unit square and $M_A(k)=\tfrac14\sum_{s\in R_A}e_N(ks)$. Representatives of $k$ are in $[0,N)$; $|x|_N$ is the distance to $N\mathbb Z$. All periods and strides below are public.

There are two classical computations here. One simulates a coherent readout reporting the full center and all but $O(\log\log N)$ bits of the frequency. The other approximates a specified progression average of the signed amplitude, even after frequency modulation, without sampling a root. Neither predicts $M_A(k)$ at a fresh specified $k$. A square sieve below proves that even unlimited computation of an $A$-periodic function of $k$ has power-saving correlation on the prime-center law.

## A coherent readout with only a polylogarithmic ambiguity

Suppose the ideal center is uniform on a set $\mathcal A$ of $L$ admissible labels in $[1,H]$. At a measured $A$ start with the pure four-root state, optionally measure a public class $C=f(A,s)$ of its root, give each surviving root a public phase $z_{A,s}$ of modulus one, then measure the additive QFT at $K$. Without the class measurement its density relative to the uniform law is

$$D_A(k)=\tfrac14\left|\sum_{s\in R_A}z_{A,s}e_N(ks)\right|^2.$$

Fix $c\in\{1,2,4\}$, so $m=cA$ also includes the usual $4A$ level. Fix an integer $1\le W\le H$. Report

$$(A,C,\ K\bmod m,\ \lfloor K/(mW)\rfloor).\tag{1}$$

A cell contains at most $W$ possible $K$, spaced $m$ apart. In particular the discarded part is not a contiguous low-bit interval. There is a simulator using **one** sampled $(A,s)$, with exactly uniform roots conditional on $A$. Compute $C=f(A,s)$ and let $E=\{s,-s\}\cap f(A,\cdot)^{-1}(C)$. Draw the QFT of the known state on $E$ with its phases: propose a uniform $k$ and accept with probability $|\sum_{t\in E}z_{A,t}e_N(kt)|^2/(2|E|)$. Acceptance averages $1/2$. Report (1). This remains valid for singleton $E$; omitting the class means using a constant $f$. The TV error on the ideal law is

$$\ll_c\frac{H(1+\log(2W))/W+(\sqrt p+\sqrt q)\log^2(2N)}{L}.\tag{2}$$

Sampler TV error and arithmetic precision error add to (2). In particular for the [prime-center sampler under quadratic Dirichlet GRH](../claims/arbitrary-twist-square-window-dirichlet-grh.md), $L\asymp H/\log H$ in $(H/2,H]$. For any fixed $J$, take $W=\lceil n^{J+3}\rceil$ on sufficiently large inputs, and trial divide through $\lceil n^{2J+8}\rceil$ first. If this splits $N$, enumerate the roots with the factors and simulate the exact coherent law to the required precision instead. Otherwise (2) is $O_J(n^{-J})$. The reported cell leaves at most $O_J(\log n)$ frequency bits unspecified. Runtime is expected polynomial in $n$, including evaluation of the given efficient class and phases. On [all odd square labels](../claims/square-root-window-modular-square-sampling.md), $L\asymp H$ unconditionally; use the corresponding sampler error. These statements concern joint laws, not a prescribed exceptionally bad center.

**Which terms need simulation.** In the joint density for $(C,k)$ the normalization is $1/4$, with ordered pairs restricted to the same class. Conditional on $A$, sign-orbit sampling puts $|E|/4$ mass on each nonempty piece $E$ of a sign orbit intersected with a class. This gives exactly the four diagonal terms and every surviving opposite-sign term, with the correct phases. The missing ordered pairs are $(s,t)$ equal at one prime and opposite at the other. No class factor multiplies the total variation bound: each ordered pair belongs to at most one reported class. For each of the two possible nonzero-component primes $r$ there are at most two ordered pairs per choice of that component's sign.

Put $g=N/r$. A mixed difference $h=s-t$ that vanishes at $g$ has $mh=gb\bmod N$, with $b\ne0\bmod r$, and

$$A=u^2,\qquad b=2c\,g^{-1}u^3\pmod r,\qquad u=s\bmod r.\tag{3}$$

For each cell, the geometric sum of $e_N(kh)$ has absolute value at most $N/(2|mh|_N)=r/(2|b|_r)$. There are at most $m\lceil N/(mW)\rceil\le N/W+cH\le(1+c)N/W$ cells. The sum of the absolute geometric sums is also at most $N$. After dividing by $N$, one mixed line therefore costs at most $O_c(\min(1,r/(W|b|_r)))$ in the TV bound.

Here is the uniform estimate for (3). For any interval of residues $b$ of length $B$, the number of pairs $(1\le a\le H,u\bmod r)$ with $a=u^2\bmod r$ and $2cg^{-1}u^3$ in that interval is

$$\ll HB/r+\sqrt r\log^2(2r).\tag{4}$$

A complete $a$ period contributes at most $3B$ by the cubic equation in $u$. On the remaining two intervals in $a,b$, use additive Fourier completion. The constant term contributes at most $HB/r$. Every nonconstant complete sum $\sum_{u\bmod r}e_r(j u^2+l\,2cg^{-1}u^3)$ has modulus at most $2\sqrt r$ for $r>3$: the polynomial is nonconstant of degree two or three, strictly below the characteristic, so the classical [Weil additive-polynomial bound](https://doi.org/10.1073/pnas.34.5.204) applies. The normalized Fourier coefficients of either interval have absolute sum $O(\log(2r))$ by the geometric-series bound. The prime $3$ obeys (4) directly since a remainder has at most three choices of $u$. This proves (4) without requiring $H$ comparable to $r$.

Group $0<|b|_r\le r/W$ in one centered interval (dropping zero); then group larger distances in doubling shells. On the $i$-th outer shell the weight is $O(2^{-i})$. Multiplying (4) by these weights gives $O(H(1+\log(2W))/W+\sqrt r\log^2(2r))$ in total. If $r/W<1$, start with distance $1$ and initial weight $O(r/W)$. Sum at the two primes and divide by $L$. The count intentionally ranges over *all* positive $a\le H$, so it also bounds the sum over eligible primes. This proves (2).

On balanced inputs there is an elementary alternative with no Weil estimate. For $gb\equiv mh$ as above, $(gb)^2=4c^2A^3\bmod r$ allows at most $3(1+H/r)$ labels per fixed nonzero $b$. Summing $1/|b|_r$ gives TV $\ll_c (N/W+cH)\log(2N)/(pL)$. The character-sum version gains uniformity in the aspect ratio.

## A pointwise computation on long progressions

For any unit $d$, start $k_0$, length $1\le l\le N$, and chosen modulation $e_N(-vj)$ with $v$ an arbitrary residue, one can approximate

$$\frac1l\sum_{0\le j<l} M_A(k_0+dj)e_N(-vj)\tag{5}$$

to absolute error $\epsilon$ in polynomial time in $n,1/\epsilon,1+\sqrt N/l$. **Only $N,A$ and the progression are required**, not a root, the factorization of $A$, or the small-center restriction. For $v=0$ this is the conditional signed amplitude at an assigned reciprocal residue class of $k$ when $d=cA$ and $l$ is its length. With $k_0=0$ the modulation can bring an arbitrary band of root frequencies into view.

Take $T=\lceil4N/(l\epsilon)\rceil$. After the geometric sum, roots with $|ds-v|_N>T$ contribute at most $N/(2lT)$ in total to (5). In the arc $|x-v|_N\le T$ list every root of $x^2-d^2A=0\bmod N$ by the quadratic small-root algorithm below. Use $s=d^{-1}x$ and evaluate the at most four retained geometric sums exactly up to the remaining precision. If the arc covers the entire circle, take each residue only once. For the unmodulated case there is an easier listing: enumerate ordinary squares $x^2=[d^2A]_N+jN\le T^2$, including both signs, in $O(1+N/(l^2\epsilon^2))$ square tests when $T<N/2$ (cap the radius at $\lfloor N/2\rfloor$ otherwise).

Given **any one** root $s_0$, there is also a pointwise computation of the progression mean of $D_A$ (without the optional class) in the same polynomial bound, for arbitrary efficiently evaluable $z_{A,s}$. For each difference $h=s-t$, look for $x=dh$ in the centered short arc; for a modulated mean use the arc about $v$. Opposite pairs give $x^2=4d^2A$. For mixed pairs one local component of $x$ is zero, the other is a component of $\pm 2d s_0$. Hence the two monic quadratics

$$x(x-2d s_0)=0,\qquad x(x+2d s_0)=0\pmod N\tag{6}$$

contain every mixed difference. If a short root in (6) has a proper gcd, both primes are known and $s_0$ gives all four roots by flipping the CRT signs. Otherwise all short nonzero differences are units. A unit $h$ fixes the unique ordered pair $(h/2,-h/2)$, checked by $(h/2)^2=A$. The $h=0$ contribution has known coefficient 1. Omitting all far differences costs at most $3N/(2lT)$ since the twelve ordered weights have magnitude $1/4$ each. There is no special-value coefficient oracle here. The denominators of nonconstant geometric sums have magnitude at least $4/N$ in the form $1-e_N(x)$, so $O(n+\log(1/\epsilon))$ guard bits suffice. If $1<\gcd(d,N)<N$, the gcd already splits the input; a zero stride has no long-progression guarantee.

For example, fix an arbitrarily chosen $d_0\le\sqrt N\,\mathrm{poly}(n)$ coprime to $N$ and report all of $A$ and $k\bmod d_0$. On **every** center, one supplied root suffices to draw this readout, with any unit affine permutation of $k$ before reduction as well. Propose a uniform $k$ and compute the mean intensity on its cell by (6), using $l=\lfloor N/d_0\rfloor$ or $\lceil N/d_0\rceil$ and the transformed stride. Accept with the clipped approximate mean divided by 4. The true mean lies in $[0,4]$ and the average acceptance is $1/4$ before approximation. Thus error $\eta<1/2$ in every cell mean costs at most $\eta/(1-\eta)$ in the normalized law; repeat the proposal for the same $(A,s_0)$ on rejection. The same proof works for an efficiently identified partition into long progressions of different strides if the progression describing the proposed point's entire cell is available. This pointwise result and (2) differ: (2) can leave cells with only polylogarithmically many representatives by averaging over the small labels.

**Quadratic small roots at the endpoint used here.** For completeness, take $X=\lfloor\sqrt N/8\rfloor$, using direct enumeration for bounded $N$. Translate the given arc into $O(1+T/\sqrt N)$ intervals of radius $X$; take a monic integral lift $f$ of the translated quadratic in each. For $m\ge2$ use the coefficient rows of

$$N^{m-1-j} y^i f(y)^j,\qquad 0\le j<m,\quad i=0,1,$$

scaling column $k$ by $X^k$. The triangular determinant is $N^{m(m-1)}X^{m(2m-1)}$. LLL with parameter $3/4$ returns a nonzero row of norm at most $2^{(2m-1)/4}N^{(m-1)/2}X^{(2m-1)/2}$. Choose the first $m$ with $(2m)^2 2^{2m-1}X^{4m-2}<N^{2m-2}$; $m=O(n)$ suffices by $X\le\sqrt N/8$. Unscale the row to an integer polynomial $g$. At any root $|y|\le X$ of $f\bmod N$, $N^{m-1}\mid g(y)$, while Cauchy–Schwarz gives $|g(y)|\le\sqrt{2m}\|\mathrm{row}\|_2<N^{m-1}$. Thus $g(y)=0$ over the integers. Isolate its integer roots in polynomial bit cost and check the original congruence. The dimension is $O(n)$ and entries have $O(n^2)$ bits. This is the degree-two case of [Coppersmith's univariate construction](https://doi.org/10.1007/s001459900030); no heuristic algebraic independence is involved.

## Why transposing the modulus loses signed prediction

Consider *any* predictor bounded by 1 that can use $A,N$, unlimited precomputation, and the residue of $k$ modulo $cA$, but no other information about $k$. This includes every bounded normalized reciprocal prime-modulus sum whose frequency enters only modulo $A$ or $4A$. On uniform prime centers its fresh-label cosine correlation is $O(H^{-1/64})$ under the same Dirichlet GRH used for their abundance. On the uniform ensemble of all odd square labels the bound is unconditional. The proof does not suppose that the modular square roots of $N$ at $A$ are hard; even granting them all does not help such a predictor.

Group the $k$-sum for a fixed $s$ by the $m=cA$ residue classes. The average against a bounded $m$-periodic function is at most $\min(1,cA/(2|cAs|_N))$. Write $B=H^{1/64}$. Unless some $|cAs|_N\le BH$, the absolute correlation at the center is $O_c(1/B)$. In the exceptional case, an actual integer square equals

$$[c^2A^3]_N+jN,\qquad 0\le j\le B^2.\tag{7}$$

Here $[\,]_N$ denotes the least nonnegative remainder. For the opposite difference in the coherent density one gets $4c^2A^3$ instead. The following bound on (7) is stronger than testing a few examples:

$$\#\{1\le a\le H:\ [Ca^3]_N+jN\text{ is a positive square}\}\ \ll_C H^{1-1/20+o(1)}\tag{8}$$

for each fixed positive $C$, uniformly for integer $0\le j\le H$. A zero remainder at $j=0$ does not occur on our unit labels for $C=c^2,4c^2$ and odd $N$. Here is an elementary square-sieve proof of (8).

Take distinct primes $u,v$ in $[H^{1/20},2H^{1/20}]$ not dividing $2CN$, $Q=uv$, and $\chi=(\cdot/Q)$. We show that the mean of $\chi([Ca^3]_N+jN)$ on $1\le a\le H$ is $O_C(H^{-3/40+o(1)})$. Fix $a=a_0+Qt$; the length $D$ of the $t$ interval is $\asymp H/Q\asymp H^{9/10}$. On $\mathbb Z/(NQ)$ the function

$$G(x)=\chi(Ca_0^3+N(j-\lfloor[x]_{NQ}/N\rfloor))$$

has mean zero, since the $Q$ blocks of length $N$ exhaust the character argument modulo $Q$. At $x=Ca^3$ it equals the required symbol: the block index is $\lfloor Ca^3/N\rfloor\bmod Q$. Its normalized Fourier coefficients satisfy $|\widehat G(h)|\ll\min(1,Q/|h|_{NQ})$ for $h\ne0$ by summation by parts over its jumps; their absolute sum is $O(Q\log(2NQ))$.

For the mode $h$, the cubic phase $hC(a_0+Qt)^3/(NQ)$ has leading coefficient $\alpha=hCQ^2/N$. Put $q'=N/\gcd(N,6hC)$, the denominator of $6\alpha$. Two Weyl differences, followed by the finite geometric sum, bound the fourth power of the normalized $t$ sum by

$$\ll D^{-1}+D^{-3+o(1)}\sum_{m\le D^2}\min(D,\|6\alpha m\|^{-1})
\ll H^{o(1)}(1/q'+1/D+q'/D^3).$$

The first inequality uses that a product of the two nonzero shifts has $D^{o(1)}$ factorizations. In the second, each complete denominator period costs $O(D+q'\log(2q'))$, and one additional period bounds the remainder. When $q'\ge H^{7/10}$ this gives $O(H^{-7/40+o(1)})$ for the normalized sum, since $q'\le N\asymp H^2$. Multiplying by the Fourier absolute sum gives the promised $H^{-3/40+o(1)}$. In the other modes $h$ is divisible by a divisor of $N$ larger than a constant times $H^{13/10}/C$ since $\gcd(h,N)\ge\gcd(6hC,N)/(6C)$. There are only four divisors of $N$; the sum of the Fourier magnitudes on these nonzero multiples is $O_C(Q\log(2NQ)/H^{13/10})$. This proves the character estimate uniformly in $a_0,j$ and hence on the entire window.

There are $P=H^{1/20+o(1)}$ available sieve primes. A positive square in (8) is $O(H^3)$, so all but $O(1)$ of these primes give Legendre symbol $+1$. Square the sum of the $P$ Legendre symbols and sum over all $a$. The diagonal costs at most $PH$, and each off-diagonal costs $O_C(H^{1-3/40+o(1)})$ by the pair-character estimate. Dividing by $(P-O(1))^2$ proves (8). Summing (8) over (7) loses $H^{1/32}$; the exceptional fraction on $L\gg H/\log H$ labels is $H^{-3/160+o(1)}$. Since $3/160>1/64$, the stated correlation bound follows. Sampler TV error perturbs bounded-test correlations by at most twice that error. More generally a partition of each residue class into $J$ consecutive progression pieces costs $O_c(J/B)$ on the ordinary labels: the argument makes no claim about the fully resolved $k$.

For balanced moduli (8) with $C=4c^2$, and the elementary mixed-line count from (3) at $|b|\le BH/g$, also show that $(A,K\bmod cA)$ *without* a root-class report has TV $O_c(H^{-1/64})$ from $(A,U\bmod cA)$ for independent uniform $U$. Indeed the small mixed lines exclude at most $O_c(B(1+H/p))$ further centers. The sign-orbit simulator is needed for the much finer report (1), where opposite lines can survive.

## What the theta or trace formula would still have to compute

Additive orthogonality gives $4M_A(k)=N^{-1}\sum_b e_N(-bA)G(b,k)$, where $G(b,k)=\sum_xe_N(bx^2+kx)$. At a unit $k$, $G=0$ on nonunit $b$; at a unit $b$ it is $\epsilon_N\sqrt N\,(b/N)e_N(-k^2\overline{4b})$. Thus every inner complete quadratic sum is already computable, with the sign, even without the factors (compare [Cai–Chen–Lipton–Lu, Thm. 1.1](../papers/cai-chen-lipton-lu.pdf)). The outer phase has a modular inverse. Fast evaluation of an incomplete *quadratic polynomial* sum does not evaluate it. For a uniform $b$ the unbiased estimator $e_N(-bA)G(b,k)/4$ has complex variance exactly $\varphi(N)/16-|M_A(k)|^2$. Even optimal importance sampling of individual terms has second moment $\varphi(N)^2/(16N)$. Neither variance is inverse-polynomial in the normalized units of the target.

A separable trace truncation has a separate obstruction. The $L$ rows $M_A(\cdot)$ have pairwise disjoint Fourier supports and squared norm $1/4$ in uniform $k$. With uniform centers their singular values are all $1/(2\sqrt L)$ in the probability-normalized matrix. Any rank-$R$ predictor of $L^2$ norm at most one therefore has correlation at most $\sqrt{R/(4L)}$. This does not apply to a Bessel weight coupling $A$ and $k$ unless its separation rank or its approximation error is bounded. Nor does (8) cover a transposition keeping an additional rapidly varying archimedean phase depending on the unreduced $k$. Formula (5) computes the long-progression projection after a specified linear modulation, not the missing high-resolution phase. The [normalized coefficient simulator](../claims/salie-normalized-coefficient-simulator.md) concerns the other Fourier direction, and [the binary theta note](2026-12-04-salie-analytic-construction.md) has a varying level or a compressed index. Neither is a pointwise Salié evaluator.

[Finite controls](../checks/2026-12-06-metaplectic-reciprocity.py), Python 3.14.8 and SymPy 1.14.0, no randomness. `python3 checks/2026-12-06-metaplectic-reciprocity.py` produced:

```
N=11413 A=97 stride=79: short mixed modes = [-101, 101]; modulated cutoff passed
N=391 A=13 stride=52 W=3: class-resolved comb residual = mixed terms only
```

The first control uses actual translated LLL intervals, including one away from zero, and CRT only for the reference answer. The second compares the complete modest-size fiber law to the sign-orbit mixture with a nontrivial class and phases. Neither control estimates an asymptotic density.
