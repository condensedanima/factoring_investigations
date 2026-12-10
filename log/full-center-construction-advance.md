# A full-frequency signed-probe transcript, and a rootless refinement at every center

Let $N=pq$ with distinct odd primes, $a$ a unit square, $R=\{x:x^2=a\pmod N\}$ and $e(h)=\exp(2\pi i h/N)$. All Fourier transforms below use the positive sign. One experiment starts with a **single** four-root state $\frac12\sum_{x\in R}|x\rangle$. It probes that state $m$ times before its final additive QFT. The probe frequencies, probe signs and final frequency are all observed. The choice $m=0$ recovers the unmodified four-root Fourier experiment.

There are two ways to sample the new measurement:

1. On a classically sampled rooted center, return **every word at full resolution**. Given a uniform conditional root, the error is at most $(7/8)^m/2$ at each center, with an exact formula below. No factor-size hypothesis and no averaging of the error over centers are needed.
2. Given **any externally assigned $a$, without a root**, keep all signs, the native coarse block of each Fourier word, and enough additional digits to leave at most $W=\mathrm{poly}(\log N,m,1/\epsilon)$ candidates for each word. Native block length $L=\lceil\sqrt N\rceil$ works. For $m\ge\lceil\log(1/\epsilon)/\log(8/7)\rceil$ this is an $\epsilon$-TV sampler in time polynomial in $\log N,m,1/\epsilon$. Its only root search is a list of **ordinary integer squares**. A separate application of the same refinement works for $m=0$ with the earlier, longer witness-free progression lengths.

The second report refines the original native block on the same shot. It does not claim that the extra digits are consecutive native digits. The input square is promised in the prescribed-center statement; no test of that promise is needed. Neither construction gives a classical factorer.

## The measurement and its sign-pair simulator

For probe $j$, prepare a path qubit in $|+\rangle$ and a fresh $N$-dimensional register in $|0\rangle$. In the $|1\rangle$ path add the still-coherent root $x$ into that register. Fourier-measure the register at $k_j$ and measure the path in the $X$ basis at $b_j\in\{+1,-1\}$. Leave the root register alone. After all probes, Fourier-measure it at $k_0$. This uses controlled modular addition, not a root oracle, another copy of the state, or a measurement of $x$. Approximate QFTs add their ordinary circuit approximation error.

Use uniform measure for each frequency and counting measure for each sign. Write
\[
 A_x=\prod_{j=1}^m(1+b_j e(k_j x))/2,\qquad B=\prod_j b_j,\quad S=\sum_j k_j.
\]
The joint density is $\frac14|\sum_{x\in R}A_x e(k_0x)|^2$. The $k_j$ for $j\ge1$ are independent uniform words; conditional on them and the center, the signs have joint mass $\frac14\sum_x |A_x|^2$. In particular
\[
 \mathbb E[b_1\mid a,k_1]=\tfrac14\sum_{x\in R}\cos(2\pi k_1x/N),\qquad
 \mathbb E[\prod_{j\in T}b_j\mid a,\mathbf k]=\tfrac14\sum_{x\in R}\prod_{j\in T}\cos(2\pi k_jx/N).
\]
This is a signed contrast, not the square of an amplitude. The full-word conditional mean in this *joint sampling identity* is not a classical procedure for evaluating it at a caller's assigned $(a,k_1)$.

Draw one root $w$ uniformly conditional on the sampled center. Keep its global sign pair coherent. Draw uniform $k_1,\ldots,k_m$. Independently given these and $w$, draw $b_j$ with mean $\cos(2\pi w k_j/N)$. Finally draw $k_0$ with density
\[
 1+B\Re e\big(w(2k_0+S)\big).                                             \tag{1}
\]
Uniform rejection costs two proposals on average, including when $S=0$. The identity $A_{-w}=B e(-wS)A_w$ proves (1) by adding the two surviving amplitudes. Zero-probability sign histories need no division. The implementation compares a lazy binary threshold to certified cosine bounds. It has expected polynomial bit cost and includes a standalone sampler for uniform unit-square centers: draw a uniform unit $w$ and set $a=w^2$. For the short-center law use the existing [rooted sampler](../claims/square-root-window-modular-square-sampling.md). Its joint TV error $\delta$ adds **once**, not $m$ times. The unconditional short-window precision and its separate Dirichlet-GRH improvement are exactly those of that result. A particular root handed to the simulator with a biased orientation is not the uniform-root guarantee.

The joint phase matters. Let $v$ be either member of the other global sign pair, and $P_x$ the one-probe law of $(k,b)$ for a single root $x$. The true two-probe marginal minus that obtained by choosing independent roots at the two probes is $(P_w-P_v)^{\otimes2}/4$. Its TV norm is $d_{\rm TV}(P_w,P_v)^2/2\ge1/32$: $\mathbb E_k(\cos_w-\cos_v)^2=1$ by orthogonality, $|\cos_w-\cos_v|\le2$, and $d_{\rm TV}(P_w,P_v)=\mathbb E_k|\cos_w-\cos_v|/2$. Also a uniform independent final word misses an unsuppressed fringe. At any positive-mass history, the conditional coefficient at $2w$ has magnitude $\theta/2$, with $\theta$ the posterior weight of $\{w,-w\}$. At $2v$ its magnitude is $(1-\theta)/2$. No mixed difference is a unit and the two frequencies are distinct even up to sign. Thus the conditional TV from a uniform final word is at least $1/8$ in the **ideal** experiment as well.

## Full-word error

The only omitted terms are between the two different sign pairs. At a fixed history let $u=\sum_{x=\pm w}A_x|x\rangle$ and $v'=\sum_{x=\pm v}A_x|x\rangle$. Before the final QFT the difference of unnormalized density matrices is $(|u\rangle\langle v'|+|v'\rangle\langle u|)/4$. The vectors are orthogonal, so its half trace norm is $\|u\|\|v'\|/4=|A_wA_v|/2$. Integrate over the reported histories: this is $\rho^m/2$, with $\rho=\sum_{k,b}\sqrt{P_w(k,b)P_v(k,b)}$ the one-probe affinity. This bound holds even before the last measurement. For two Bernoulli laws of means $c,c'$ on signs, $1-\mathrm{affinity}\ge(c-c')^2/8$ by Cauchy–Schwarz applied to the difference of the square roots. At uniform $k$ the mean-square difference of the two cosines is one. Hence $\rho\le7/8$ at every $N,a$.

For the specified final QFT one can compute TV exactly. Set
\[
 c=\mathbb E_t|\Re e(wt)\Re e(vt)|,\qquad s=\mathbb E_t|\Im e(wt)\Im e(vt)|.
\]
Then $\rho=c+s$ (substitute $k=2t$ in the two sign terms), and the full transcript error on a shared exact center law is
\[
 d_m=\tfrac12\big[(c+s)^{m+1}+(c-s)^{m+1}\big].                      \tag{2}
\]
To see this, put $t_j=k_j/2\bmod N$ for $j\ge1$, $t_0=k_0+\sum_{j\ge1} t_j$; the transformation preserves the full product uniform measure. Each $(1+b_j e(2xt_j))/2$ is $e(xt_j)$ times $\Re e(xt_j)$ for $b_j=1$, or $-i\Im e(xt_j)$ for $b_j=-1$. The amplitude on a sign orbit is twice the real part of $A_x e(k_0x)$. Taking the absolute mixed term and the $1/2$ in TV leaves a product of $m+1$ absolute cosine products or sine products, one per $t_j$. With $b_0=\prod_{j\ge1}b_j$, use sine exactly at the minus signs, including $j=0$. All sign strings of even minus parity occur once. Integrate the independent $t_j$ and sum that parity binomial to obtain (2). Scaling all frequencies by the unit $w$ shows $c,s$ do not depend on the center. For $m=0$, $d_0=c$ is exactly the [old phase-free one-root discrepancy](../claims/full-center-rooted-rejection-threshold.md). When both primes tend to infinity, the two local CRT phases converge to independent Haar angles; their sum and difference are again jointly Haar. Thus $c,s\to4/\pi^2$ and, for fixed $m$, $d_m\to(8/\pi^2)^{m+1}/2$.

There is also a direct comparison with [native Fourier rounding](../claims/full-center-native-fourier-rounding.md) when only a few probes are wanted. Keep all $(\mathbf k,\mathbf b)$ at full resolution and bin just $k_0$ as in that theorem. For an omitted pair $x,y$, its geometric interval-sum bound $g_r$ is unchanged even if the boundaries depend on the prefix, and $\mathbb E_{\mathbf k}\sum_{\mathbf b}|A_xA_y|=\rho^m$. Multiplying its proper-conductor count by this factor gives $\delta+O(\rho^m (H/L_c)[\log(2B_0)/B_0+\sqrt q\log^2(2q)/H])$ in that theorem's notation (here $L_c$ counts centers, $B_0$ is the final bin width). With many probes there is no need to round even this last word, by (2).

## A deterministic refinement inside each native block

Partition $[0,N)$ into native blocks of length at least $L$ (for instance lengths $L$, merging the last short block with its neighbor). In a block $I$ with start $k_I$ and length $\ell$, put $j=k-k_I$, $Q=2^{\lceil\log_2\ell\rceil}$. For a dyadic width $W$ report
\[
   \mathcal R(k)=\left(I,\ \left\lfloor\frac{\pi_Q(j)}W\right\rfloor\right),
   \qquad \pi_Q(j)=(j+2j^2)\bmod Q.                                     \tag{3}
\]
This is a permutation before binning: $\pi_Q(x)-\pi_Q(y)=(x-y)(1+2x+2y)$ with odd second factor. Its inverse is computable one bit at a time by lifting either $x$ or $x+2^i$ at step $i$. A reported cell has at most $W$ compatible actual words, enumerable in polynomial time if $W$ is polynomial. The construction works when $\ell$ is not a power of two and when $W\ge Q$.

Here is the estimate used to sample (3). Set $n=\lceil\log_2(2N)\rceil$ and $\Gamma=256n^3/\sqrt W$. For a single cosine with any shift $\phi$ and nonzero frequency $h$, replacing it within every native block by its mean incurs
\[
 \frac1{2N}\sum_{C\text{ in (3)}}\left|\sum_{k\in C}\big(e(hk)-\overline e_I\big)\right|\le\Gamma,
 \quad \overline e_I=|I|^{-1}\sum_{k\in I}e(hk).                       \tag{4}
\]
The complex inequality implies the real shifted one. Consequently the TV from the uniform reference, for either a frequency law $1+\Re(e^{i\phi}e(hk))$ or uniform $k$ with a sign of this conditional mean, is at most $\Gamma+N/(2L|h|_N)$ after the report. For the latter experiment the reference sign is independent and fair. This follows from the interval geometric sum $|\overline e_I|\le N/(2L|h|_N)$, and remains true for a phase chosen from a previously generated history.

**Proof of (4).** On $\mathbb Z/Q$ pad the block by zero and consider $E(j)=\mathbf1_{j<\ell}(e(h(k_I+j))-\overline e_I)$. It has mean zero and normalized Fourier $\ell^1$ norm $A\le8(1+\log(2Q))$. For a truncated off-grid exponential $e^{2\pi i\alpha j}\mathbf1_{j<\ell}$ each Fourier coefficient is bounded by $\min(1,(2|Q\alpha-z|_Q)^{-1})$ at $z$ (use 1 at zero distance), whose sum is at most $4(1+\log(2Q))$ by the harmonic series. The constant-on-the-interval term obeys the same bound.

Write $G(y)=E(\pi_Q^{-1}(y))$. At a frequency $t\ne0$ of additive order $d=Q/(t,Q)$,
\[
 |\widehat G(t)|\le 2A/\sqrt d.                                        \tag{5}
\]
Indeed each Fourier mode $h'$ of $E$ contributes the normalized complete sum of $e_Q(h'j-t(j+2j^2))$. It vanishes unless $Q/d\mid h'$ by splitting $j$ modulo $d$. On division by $Q/d$ the quadratic coefficient is $-2t'$ with $t'$ odd modulo $d$. Squaring the magnitude and translating by $s'$ kills the inner linear sum unless $d\mid 4t's'$. At most four shifts remain, giving squared magnitude at most $4/d$. This includes $d=2,4$, where the bound can be trivial.

If $Q\le W$ the whole block contributes zero. Otherwise put $M=Q/W$ and let $G_*(u)$ be the mean of $G$ on $Wu+[0,W)$. Its normalized Fourier coefficient at $j$ is a sum over $t=j+lM$, $0\le l<W$, of $\widehat G(t)$ times $\beta_W(t)=W^{-1}\sum_{i<W}e_Q(ti)$. For $j\ne0$ all aliases have the same order $d_j=Q/(j,M)$ since $M$ is dyadic. Uniformly in $j$, $\sum_l|\beta_W(j+lM)|\le4(1+\log(2W))$: sum $\min(1,1/(2|l+j/M|_W))$ using the geometric series. At $j=0$ the mean is zero. There are $M/2^{v+1}$ indices of 2-adic valuation $v$ for $0\le v<\log_2 M$, whence $\sum_{j=1}^{M-1}1/d_j=(\log_2 M)/(2W)$. Parseval now gives
\[
 \|G_*\|_1\le\|G_*\|_2\le 8 A(1+\log(2W))\sqrt{\frac{\log_2 M}{2W}}
\]
with probability-normalized norms. Weight each contributing block by $Q/(2N)$; $\sum_I Q\le2N$. With $W<Q\le2N$ in every nontrivial block the stated $\Gamma$ follows (the exponent three on $n$ is deliberately loose). The argument averages signed bin sums, not a purported pointwise equidistribution of all inverse images. It also works within an arithmetic progression: replace $h$ by its frequency in the progression index.

## Rootless many-probe sampler at an externally assigned center

Fix $0<\epsilon\le1$, a minimum native block length $L$, and take
\[
 T=\min\!\left(\lfloor N/2\rfloor,\left\lceil 4(m+1)N/(L\epsilon)\right\rceil\right),
 \qquad \sqrt W\ge4096(m+1)n^3/\epsilon
\]
with the least sufficient dyadic $W$. List every $x\in R$ for which $|x|_N\le T$ or $|2x|_N\le T$. For $d=1,2$ enumerate $[d^2a]_N+jN\le T^2$, $j\ge0$, test if it is an integer square $h^2$, and insert both $\pm h/d\bmod N$. This is exactly the list, including any root near $N/2$ seen only after doubling. It costs $O(1+T^2/N)$ integer square tests. There is no assumption about which prime is smaller.

Give each listed root probability $1/4$. On selecting it, run (1) and apply (3) to every frequency. With the remaining probability, draw $m+1$ independent uniform words and $m$ independent fair signs, and apply (3) to the words. The branch weight is known, since $|R|=4$. No root is needed on the unlisted branch.

For the proof first replace the true four-root law by the exact sign-pair mixture; this costs at most $(7/8)^m/2$ even before rounding. Fix any unlisted root $x$. At each prefix word the sign mean is $\Re e(xk_j)$; at the last word the density correction is $B\Re e(x(2k_0+S))$. Both relevant frequencies exceed $T$ in centered absolute value. By (4) the **last report conditional even on the raw, unrounded prefix** differs from its independent uniform reference by at most $\Gamma+N/(2LT)$. Replace it first. The preceding $m$ word/sign pairs are independent given $x$ and can now be replaced one at a time at that same cost. This order does not assume that conditioning on rounded words preserves an unrounded phase. Average over roots. If $T=\lfloor N/2\rfloor$ there are no unlisted roots at all. Otherwise the total error is bounded by
\[
 (7/8)^m/2 + (m+1)\big(\Gamma+N/(2LT)\big)<\epsilon
\]
for $m\ge\lceil\log(1/\epsilon)/\log(8/7)\rceil$. For any other parameters the individual bounds above still apply. The list takes $O(1+(m+1)^2N/(L^2\epsilon^2))$ square tests. In particular $L=\lceil\sqrt N\rceil$ (or $\sqrt N$ divided by any fixed input polynomial) gives a uniform polynomial. The sampler preserves the whole native block index of **each** word, as well as the extra digits in (3). Its number of missing bits per word is $O(\log(n(m+1)/\epsilon))$.

The retained sign can have a constant, accessible effect. At $a=1$, against the first sign, the public score $\cos(2\pi k_1/N)$ has correlation exactly $1/4$ by additive orthogonality. Replacing $k_1$ by its retained native block start changes that correlation by at most $4\pi L/N$ for the merge-last construction. This checks that merely drawing every flag fairly would not prove the prescribed-center theorem. It does not claim nonnegligible signed prediction at arbitrary assigned $(a,k)$.

## Refining the original, unprobed Fourier readout

For $m=0$ one need not use the nonvanishing $d_0$ error. Given an assigned unit square and arbitrary efficient root phases $z_x$, the original density $D(k)=\frac14|\sum_x z_xe(kx)|^2$ has Fourier absolute mass at most four. Apply (4) to its individual modes. The law on (3) is within $4\Gamma$ of drawing the **true native coarse cell**, then a uniform index in that cell and its (3) report. Add the TV error of the coarse sampler just once. This works for the progression index with a unit stride as well.

There is an actual rootless coarse sampler here. Propose uniform $k$, approximate the mean intensity on its coarse progression, and accept with that clipped mean divided by four. The [cubic arc algorithm](../claims/prescribed-square-progression-fourier-sampling.md) has polynomial cost at $L\ge N^{2/3}/\mathrm{poly}(n)$ on all semiprimes. It lists $h(h^2-4d^2a)=0\bmod N$ near zero in the stride-$d$ coordinate; a unit listed difference determines its ordered pair and a nonzero nonunit gives the factors. On balanced semiprimes the [weighted progression algorithm](../claims/weighted-square-fourier-progression.md) also applies with its stated lengths and its unmodulated shortcut. Each proposal is already uniform *within* its coarse cell because the coin depends only on that cell; use its own index in (3). Thus the new sampler strictly refines the same old report and leaves at most polynomially many candidates even for the original unprobed measurement at every assigned square. The code implements the all-semiprime native version with the existing cubic routine. This does not simulate a polylogarithmic-size interval **in the original coordinate** at every assigned center. Nor is this the [square-label measurement](../claims/rounded-signed-square-label-sampler.md), which Fourier-transforms a different input state.

## Reproduction and limits

Run `python3 checks/full_center_construction_advance.py` ([source](../checks/full_center_construction_advance.py)). With CPython 3.14.8, SymPy 1.14.0 and mpmath 1.4.1 the full TVs at $N=15,a=4$, $m=0,1,2$ were $0.400000000$, $0.332837973$, $0.271405567$. The $m=1$ errors at $35$ and the unbalanced $87$ were $0.329465194$ and $0.329765641$. The program checks (2) against direct four-root joint amplitudes. Separately it checks (1) by **integer Laurent-polynomial identities**, including repeated frequencies, opposite frequencies and zero-probability histories, and checks quadratic differencing in the dyadic cyclotomic ring with exact integer counts.

At $N=77,a=1$, four native cells split into 29 phased-Born refined cells at test width four; their maximum preimage size was four and the measured TV from native-mean refinement was $0.248552594$. At $N=35,a=4$ the prescribed two-probe direct comparison gave TV $0.079753270$ against a finite bound $0.474519098$ when the known branch used only $\{2,33\}$. The script separately checks the list with no slow roots, all slow roots, and a sign pair visible only on doubling. These narrow test widths are not claimed sufficient for a requested small $\epsilon$. The cosine sampler uses certified rational comparisons; the coarse-density demonstration uses guarded mpmath arithmetic. Neither kind of finite check proves the asymptotic estimates.

The prescribed sampler also ran with its sufficient parameters at $N=(2^{127}-1)(2^{521}-1)$, $m=12$ and $\epsilon=1/4$. On $a=1$ exactly one sign orbit was listed. On $a=\lfloor((2^{521}-1)-1)/4\rfloor^2\bmod N$ none was listed, since even the residues of its roots and their doubles at the larger prime are too far from zero. Neither prime enters the sampling call. In each case the sampler returned 12 signs and 13 refined words; the native block length had 324 bits, whereas $\log_2 W=92$.

Repeated probes alter the final root state: they statistically distinguish the two global sign orbits while retaining the coherence *inside* each orbit. Discarding their signs and frequencies does not undo that measurement. Neither the exact-word result nor its prescribed-center refinement samples the unprobed full Fourier word below its known one-root threshold. No new root-extraction, order-finding, or chosen-frequency signed-prediction algorithm follows.
