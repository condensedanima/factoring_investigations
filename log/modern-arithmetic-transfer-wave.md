# Reciprocal coordinates for two Fourier experiments

At every prescribed unit square, a classical sampler can report all but $O(1+\log(1/\epsilon))$ bits of the **reciprocal** four-root Fourier frequency, to total variation error $\epsilon$, without being given a root. For the two-register short logarithm, a different sampler retains the **entire second Fourier register** and almost all the first register in an injective reciprocal coordinate when the second window is short. Neither sampler estimates the missing phase. The coordinate change is public and reversible before rounding. The distinction from rounding the original integer matters even at the square 1 and the logarithm 1.

## Four roots, an externally prescribed square

Put $N=pq$ for distinct odd primes; $e_n(t)=\exp(2\pi it/n)$. Define $I_N(k)$ by inversion at each nonzero prime-field coordinate, fixing zero in each. This involution is computable from $(k,N)$: if $d=\gcd(k,N)=N$ return 0; otherwise set $t=N/d$ and return $d(k^{-1}d^{-1}\bmod t)$. The inverses here are modulo $t$; on units the formula is ordinary inversion modulo $N$.

Let $R=\{x:x^2=y\bmod N\}$ for any prescribed unit square $y$. After arbitrary unit phases $z_x$, the Fourier outcome has density $D(k)=\tfrac14|\sum_{x\in R}z_xe_N(kx)|^2$ relative to uniform. Let $\mathcal B$ be any public partition into at most $\lceil N/H\rceil$ cyclic intervals, $1\le H\le N$. **Report** $\mathcal B(I_N(K))$. The simulator draws a uniform residue $u$ and returns $\mathcal B(u)$. It needs neither the factors, the phases, nor a sample from the root state. Its TV error is at most

$$\min\!\left(1,\frac{15(9+4\log_2H)}{2\sqrt H}\right).\tag{1}$$

In particular one may pick the first dyadic $H$ attaining the requested accuracy and use a single bin if this exceeds $N$. The standard width-$H$ bins discard $O(1+\log(1/\epsilon))$ low bits. Uniform sampling and the bin map take polynomial bit time for any efficient partition. An invertible affine rescaling of the reciprocal word only permutes the frequencies within each conductor, so (1) is unchanged.

To prove this write $B_r(a,b)=r^{-1}\sum_k e_r(ak+bI_r(k))$ at a prime $r$. Its value is 1 at $(0,0)$, zero if exactly one argument vanishes, and at most $3/\sqrt r$ in modulus otherwise. Indeed the last case is one term at zero plus a Kloosterman sum bounded by $2\sqrt r$ ([Katz, Theorem 1.3, $r_1=b/x$](../papers/modern-arithmetic-conductor-and-spectrum.md)). The axes are **exactly** zero because $I_r$ permutes the field. CRT multiplies the two kernels with unit rescalings of their arguments.

An off-diagonal pair in $D$ has frequency $a=x-x'$. It can contribute to the characteristic function at $b$ of the reciprocal word only if $a,b$ have the same nonzero CRT components. For each of the conductors $d=p,q,N$ there are exactly four ordered pairs of that type: relative to each of the four roots flip one prescribed nonempty set of its two signs. The total of their coefficient magnitudes is one at each conductor. The characteristic-function difference from uniform at a frequency of order $d$ is therefore bounded by $3^{\omega(d)}/\sqrt d$.

For clarity, the interval estimate from the [rounded signed-square calculation](../claims/rounded-signed-square-label-sampler.md) applies to any such bounds. A test $|f|\le1$ constant on the bins has at most $\lceil N/H\rceil$ boundaries. Fold it to $f_d$ on residues mod $d$ by conditional averaging. Then $\|f_d(\cdot+j)-f_d\|_2^2\le8j/H$. On a dyadic octave $T\le |b|_d<2T$, average this inequality over $1\le j\le\lceil d/T\rceil$; the average of $|e_d(bj)-1|^2$ is at least one by the geometric-series bound. Cauchy–Schwarz and Parseval bound the octave's normalized Fourier $\ell^1$ mass by $\min(\sqrt{2T},4\sqrt{d/H})$. Their sum is at most $(9+4\log_2 H)\sqrt{d/H}$. The test discrepancy is at most this times the corresponding characteristic bound, summed over the three conductors. The constants sum to $3+3+9=15$. Divide by two for TV. This is a per-square statement, with no averaging over centers or choice of bin origin.

Two limits are visible without any asymptotics. At full precision the inverse map preserves TV; with no phases a mixed difference has Fourier coefficient $1/2$, so uniform sampling is at least $1/4$ away. On the *unpermuted* word at $y=1$, the unit difference 2 has coefficient $1/4$. For ordinary bins of width at most $H$, evaluating $e_N(2k)$ at one representative of each bin changes its value by at most $4\pi H/N$. Consequently native rounding stays at least $1/8-4\pi H/N$ from uniform. An external root tag is a separate output; revealing the tag $f(x)=x$ would reveal a root, which this algorithm has not sampled.

There is also a transfer to the square **label** measured by the [signed-square phase QFT](../claims/signed-square-amplitude-flat-spectrum.md). Here $P(y)=|\sum_{z^2=y}e_N(z)|^2/\varphi(N)$, not the preceding prescribed-square experiment. In CRT this is a product of local laws; at $r$, the root phase is $e_r(az)$ with $a=(N/r)^{-1}\bmod r$. In the characteristic function of $I_r(Y)$ at $b\ne0$, count equal and opposite pairs, subtracting their overlap at zero. The numerator, over denominator $r-1$, is

$$1+\sum_{z\ne0}e_r(b/z^2)+\sum_{z\ne0}e_r(b/z^2+2az).$$

The first two terms together form a quadratic Gauss sum of magnitude $\sqrt r$, by inversion on units. Katz's same theorem with pole order 2 bounds the last by $3\sqrt r$ in odd characteristic. Thus the characteristic function is at most $6/\sqrt r$ at $b\ne0$ and is one at zero. The uniform-bin simulator (1) works also here with 15 replaced by $6+6+36=48$. It neither produces an unrounded square nor predicts a sign at an assigned square.

## Two Fourier registers, including the interfering control

Prepare $(AB)^{-1/2}\sum_{a<A,b<B}|a,b,g^a x^{-b}\bmod N\rangle$, apply the positive $A$- and $B$-point Fourier transforms and trace out the work register. Denote the outcomes by $(J,K)$. Windows start at zero. Assume only $A\le\operatorname{ord}_N(g)$ for the comparison below. Take $A\ge2$, an odd public prime $A\le P\le2A$, and $1\le M\le P$. On the first output compute $i=I_P(J)$, using representatives $0\le i<P$. Use **either** of these public records:

$$W(J)=i\bmod M,\qquad W(J)=\lfloor Mi/P\rfloor.$$

The first reports the low bits for dyadic $M$, the second reports a uniform-grid bin in the normalized reciprocal coordinate. Every reported cell leaves at most $\lceil P/M\rceil$ possible $J$'s. Given $P$ the pre-rounding map is injective with an efficient inverse. If a prime is not supplied, draw random integers in $[A,2A]$ until deterministic primality testing succeeds. The prime number theorem gives expected polynomial bit time, treating bounded windows separately. All the following bounds hold conditional on each such prime.

Let $U_A$ be uniform and let $K_0$ have the **true second marginal**, independently of $U_A$. Then

$$d_{\rm TV}\big((W(J),K),(W(U_A),K_0)\big)
 \le 3(3+\log P)^2\sqrt{(M-1)B/A}.\tag{2}$$

If $B\le\operatorname{ord}_N(x)$, $K_0$ is exactly uniform, so the entire classical sampler uses modular inversion, integer arithmetic and two uniform draws. If $B$ is polynomial in the input bit length, no order promise on $x$ is needed: tabulate $x^b$, group by equal residue and sample its Fourier marginal. Its probability at $k$ is $B^{-2}\sum_C|\sum_{b\in C} e_B(kb)|^2$, where $C$ runs over the groups. Computing these $B$ nonnegative weights with coordinate errors $O(\epsilon/B)$ and normalizing costs polynomial in $B,\log N,\log(1/\epsilon)$ bit operations and adds $O(\epsilon)$ TV. In the one-bit case $x=1$ gives $K_0=0$ exactly, and every $x\ne1$ gives a fair bit. A public relative phase $i$ before the one-bit Fourier transform measures the other quadrature and keeps the same bound; in the case $x=1$ that quadrature is fair.

Choose $M$ dyadic with $M\lesssim \epsilon^2 A/[B(3+\log P)^4]$, using $M=1$ when needed. In the nontrivial range the lost index information is at most $\log_2 B+2\log_2(1/\epsilon)+4\log_2(3+\log P)+O(1)$ bits. In particular the complete interfering control and all but logarithmically many first-register bits (in the input bit length, at inverse-polynomial accuracy) are simulated **together**. These are bits after inversion, not the same digits used by a short-log decoder. If $B$ is large and $x$ has unknown order less than $B$, (2) does not by itself compute its marginal.

**The exponential-sum estimate.** Put $L_P=3+\log P$. On $\mathbb F_P$ the normalized additive Fourier coefficients of $1_{0\le j<D}e(\theta j)$, $D\le P$, have $\ell^1$ norm at most $L_P$ for every real $\theta$. Indeed each magnitude is at most $\min(1,(2P\|\theta-h/P\|)^{-1})$; each distance shell of width $1/P$ contains at most two frequencies. In particular this applies to $E(j)=1_{j<A} e_A(tj)$ and $G(i)=e_M(\ell(i\bmod M))$. For the leading-digit report use instead

$$G(i)=e_M(\ell\lfloor Mi/P\rfloor)=e_P(\ell i)\,e\!\left(-\ell[Mi]_P/(MP)\right).$$

For $M<P$, dilation by $M$ permutes the Fourier coefficients and modulation translates them, so the same bound holds; at $M=P$ this is an ordinary character. For $t\ne0\bmod A$, $\widehat E(0)=0$. In the double Fourier completion of $A^{-1}\sum_{j<A}e_A(tj)G(I_P(j))$, terms on either axis therefore vanish, using the reciprocal kernel above. The others are bounded by $3/\sqrt P$. Since $P/A\le2$,

$$\left|\mathbb E_{j<A} e_A(tj)e_M(\ell W(j))\right|
 \le \eta:=6L_P^2/\sqrt A\qquad(t\ne0\bmod A).\tag{3}$$

**The joint law.** Write $w_D(t)=1-|t|/D$ for $|t|<D$. Its density relative to uniform $(j,k)$ is

$$\sum_{|h|<B} w_B(h)e_B(kh)\sum_{|t|<A:\,g^t=x^h} w_A(t)e_A(jt).\tag{4}$$

For a fixed $h$, the inner weights sum to at most 1. Valid lags differ by the order $r\ge A$; if there are two they straddle zero and their weights sum to $2-r/A\le1$. This handles $r=A$ and the end terms without a no-wrap condition. Averaging $j$ keeps precisely $t=0$, giving the marginal just used. Subtract the product law in (2), test one character $e_M(\ell W)e_B(vk)$, and use (3) on the remaining $t\ne0$. At any fixed $v$, the surviving $h\equiv-v\bmod B$ have total triangular weight **one**, not $B$. Each joint Fourier coefficient of the difference is consequently at most $\eta$ in magnitude, and those with $\ell=0$ vanish. Parseval on $\mathbb Z/M\times\mathbb Z/B$ and Cauchy–Schwarz give (2). A known linear phase on the one-bit register only multiplies each cross term by a scalar of absolute value one. The $K_0$ marginal for $x=1$ must then use that phase.

As a noninvertible alternative, report $m$ shifted Legendre signs of $J$ modulo $P$, at distinct shifts, assigning $+1$ to a zero. Every nonempty Walsh product over $s\le m$ shifts has each normalized additive Fourier coefficient bounded by $2s/\sqrt P$: use the ordinary quadratic-character Weil bound at frequency zero, [Katz, Theorem 1.1](../papers/modern-arithmetic-conductor-and-spectrum.md) at a nonzero frequency, and change at most $s$ zero values. Single completion against $E$ gives $4mL_P/\sqrt A$, **including** $t=0$. The same argument on Walsh characters thus compares the sign word to independent fair bits times the true $K_0$, with TV at most $2mL_P\sqrt{(2^m-1)B/A}$. The reciprocal record above has the additional feature that its full-precision coordinate retains $J$ exactly.

## What is still missing at a chosen dyadic label

A related bound tests a concrete proposal for the [quadratic work-register estimator](../claims/quadratic-work-register-erasure.md). Set $W=(I_N(s)+N I_N(v))\bmod M$ for a power of two $M\le N^2$. This is a low-bit readout of an injective encoding of **both** uniform seeds, not re-randomized labels. Put $c_N=9(3+\log N)/\sqrt N$. For any unit $t\bmod N$ and any real $\theta$,

$$|\mathbb E_s e_N(ts)e(\theta I_N(s))|\le c_N.$$

The normalized Fourier $\ell^1$ bound for the linear phase on canonical representatives is the same as above at modulus $N$. The composite reciprocal kernel for unit $t$ vanishes unless its other argument is a unit, when its magnitude is $\le9/\sqrt N$. Now $g^a$ and $g^{2a}$ are both units. In the correlation of $H_j(s,v)=A^{-1/2}\sum_{a<A}e_A(ja)e_N(sg^a+vg^{2a})$ with $e_M(\ell W)$ the two seed sums separate, each bounded by $c_N$. Fourier expansion on the $M$ output words gives, for every $|T|\le1$,

$$|\mathbb E H_j(s,v)\overline{T(W)}|\le c_N^2\sqrt{AM}.\tag{5}$$

This excludes the requested $1/64$ RMS error from this word alone when $8c_N^2\sqrt{AM}\le1/2$. Indeed on an injective window $\|H_j\|_2=1$ and $\mathbb E|H_j|^4\le4$. Radial clipping at 8 costs the true $H_j$ at most $1/4$ in $L^2$. Clipping a hypothetical estimator of RMS error $1/64$ gives an answer $Z$ of norm at most 8 pointwise and $\|H_j-Z\|_2\le17/64$. Consequently $\Re\mathbb E H_j\bar Z\ge47/64$, contradicting (5) even if the estimator uses private independent coins. At $A\asymp\sqrt N$, about $\tfrac32\log_2N-O(\log\log N)$ genuine seed bits can still be present in this obstruction. An algorithm reading the full seeds, or estimating the product mean directly, falls outside it.

[Primary sources, an equivalent spectral scalar for factoring, and the small-characteristic obstruction](../papers/modern-arithmetic-conductor-and-spectrum.md). [Standalone finite controls and samplers](../checks/modern_arithmetic_transfer.py).

## Finite comparison

`python3 checks/modern_arithmetic_transfer.py` ran with CPython 3.14.8 and no external packages. At $N=101\cdot103$, $y=1$ and width 64, the TV distances to binned uniform were 0.249831 in the original coordinate and 0.041289 after inversion; the full-word distance was 0.463917. At $N=3\cdot97$, width 16, they were 0.151856, 0.093000 and 0.406020. With $A=4096$, $B=2$, $x=g=3\bmod(5\cdot65537)$, $P=4099$ and $M=64$, the joint distances were 0.318232 for native high bins, 0.027011 for reciprocal high bins, and 0.042436 for reciprocal low bits. These are finite comparisons, not estimates of an asymptotic constant.

The program also compared (4) to a direct gate sum including $r=A$, a missing relation, $x=1$ and the other control quadrature. At $N=85$, $A=8$, $B=6$, $g=2$, $x=4$, the second marginal was $(5,2,2,5,2,2)/18$, not uniform; the polynomial-$B$ branch retains that difference. On $N=77,A=8,g=2,j=3$, the optimal squared error after keeping the low 6 or 10 packed reciprocal seed bits was 0.990700 or 0.838535 respectively, by averaging $H_j$ on each word. The general exclusion is (5), not these examples.
