# Two native shears of a shared Fourier record

On the 212-bit Ekerå–Håstad fixture, a blind classical sampler produces **two shots together**, retaining their full work labels, their shared primary orbit, and all 32 reported bits of **both** shears on each shot. Its TV error is less than 0.000834. At three shots, the *same proposal* has TV error greater than 0.99929. These inequalities concern the original fixed offsets, not two independent single-shear experiments. I do not have a polynomial sampler for the seven-shot factoring record.

There is also a sampler for arbitrary short logarithms at coarser resolution: it tests explicit linear congruences and keeps the correlations common to all the slopes it could not distinguish. Its expected time is polynomial in the number of bins for a fixed number of shots, even when the work fibers are exponentially large. The last sections give a full-word simulation for piecewise-quadratic graphs and a cast bound for the literal multiregister graph with Pilatte's randomized small primes.

[Standalone algorithms, finite Fourier comparisons, and exact certificate](../checks/non_weyl_quantum_sim.py). The two original controls are [the same-shot decoder](../checks/joint_short_log_construction.py) and [the long-period Dirichlet-law comparison](../checks/long_period_shor_bins.py). They have different work measurements.

## The experiment and its ideal angles

Use the [short-log rectangle](joint-short-log-construction.md): $A=MB$, all clocks dyadic, $x=g^d$, $0\le d<M$, $r=\operatorname{ord}(g)\ge A$. Read $Y=g^a x^b$ in the computational basis and apply the positive QFTs to the exponent registers, giving $(J,K)$. Let $T$ be the number of independent shots and $H\mid B$ the bin width, $m=B/H$. We know the parity of $d$; $c=1-(d\bmod 2)$ and $w=d+c$ is odd. Keep all $Y_i$, the orbit $[\mathbf J]$ under one common odd scalar mod $A$, and the two vectors of bins of
\[
 (K_i+\lfloor c'BJ_i/A\rfloor)\bmod B,\qquad c'=c,\ c+2.
\]
At each offset the published coupling replaces the bin by $\lfloor m\{(d+c')J_i/A\}\rfloor$ at cost $b_H=[4+8(1+\ln H)]/H$ per shot. Its proof gives the same bound for *any* $c'$ of the prescribed parity: the floor error is less than one and $(d+c')J_i\bmod A$ is uniform. The bound includes work fibers with two integer lifts. The $J_i$ are uniform independently of the $Y_i$. Thus all comparisons below cost at most $2T b_H$ extra for the actual Born record; none assumes the two bin errors independent. One can cap all TV upper bounds at one.

Draw independent $X_i$ uniform mod $A$ and one independent uniform odd $u$. Then $J_i=uX_i\bmod A$ has the correct joint law and $[\mathbf J]=[\mathbf X]$. Writing angles on $\mathbb T=\mathbb R/\mathbb Z$, the ideal bin coordinates are those of
\[
  \big((wuX_i/A)_i,\ ((w+2)uX_i/A)_i\big).                                             \tag{1}
\]
The first blind proposal samples the $Y_i$ by public modular powers, reports $[\mathbf X]$, and draws $2T$ independent uniform bins. It never computes $w$. The proofs can condition on the more informative $\mathbf X$ and then forget its scale.

### One shot at the native resolution

For $T=1$ the orbit gives exactly $v_2(J)$, with zero kept separate. Set $a_0=\log_2 A$. Conditional on $v_2(J)=v<a_0$, $J/A$ is uniform on the midpoints of a regular grid of step $2^{v+1}/A$. Round a uniform $\theta\in\mathbb T$ to those midpoints. For $s=w,w+2$, the angular error is at most $s2^v/A$. The continuous $s\theta$ is uniform, so its bin changes with probability at most $2ms2^v/A$. Weight by $2^{-v-1}$ and sum over $v$ and the two coordinates. Charge $1/A$ for $J=0$.

Now $U=\{w\theta\}$ is uniform independently of $L=\lfloor w\theta\rfloor$, uniform on $[0,w)\cap\mathbb Z$. Conditional on $U$, $\{(w+2)\theta\}=\{(1+2/w)U+2L/w\}$ runs through a shifted uniform $w$-grid, because $w$ is odd. In $m$ equal bins its distance from uniform is $\rho(m-\rho)/(mw)\le m/(4w)$, $\rho=w\bmod m$. Thus even with $Y$ and the full one-shot orbit, the Born TV of the first proposal is at most
\[
        2b_H+\frac1A+\frac{a_0m(2w+2)}A+\frac{m}{4w}.                                \tag{2}
\]
For $B\le w\le M$ a polynomial $H$ suffices for inverse-polynomial error while keeping $\log_2 B-O(\log\log A)$ bits in *both* shears. This promise is broad for the ordinary RSA prime-sum logarithm, which is at least $\sqrt N-1$; the order/window requirement still applies. Small $w$ is a real exception to the independent-bin rule, not to the repaired sampler below.

## Shared orbit: an arithmetic certificate

Put $D=A/2$. For integer frequency vectors $k,l\in\mathbb Z^T$, the conditional Fourier coefficient of (1), before binning, is the average over odd $u$ of $e_A(u\sum_i h_i X_i)$, where
\[
 h_i=w k_i+(w+2)l_i,\qquad e_A(t)=\exp(2\pi i t/A).
\]
It is $+1$ at zero mod $A$, $-1$ at $D$ mod $A$, and zero otherwise. Its expected absolute value over $\mathbf X$ is exactly $\gcd(D,h_1,\ldots,h_T)/D$: the linear form on independent uniform residues is uniform on its image. This calculation is for the common multiplier, not one multiplier per coordinate.

Add independent circular noise to each coordinate with density
\[
  K_f(t)=\left|\sum_{j=0}^{f-1}e^{2\pi i jt}\right|^4/Z_f,\qquad Z_f=(2f^3+f)/3,\quad f\ge2.
\]
Orthogonality gives $Z_f=\sum_{h=1-f}^{f-1}(f-|h|)^2$. The spectrum vanishes outside $|k|\le L=2f-2$. Its coefficients have magnitude at most one. For circular distance $\|t\|$, the first moment satisfies
\[
             \mathbb E\|t\|\le 1/(3f)+6/f^3 =: e_f.                                       \tag{3}
\]
Indeed on $0<t\le1/6$ the fourth power is at most $\min(f,1/(3t))^4$, using $\sin(\pi t)\ge3t$. Its $2t\,dt$ integral, extending this bound to infinity, is $2f^2/9$. On $[1/6,1/2]$ the corresponding integral is at most $32/9$, since the fourth power is at most 16. Divide by $Z_f\ge2f^3/3$. Each unconditioned grid angle in (1) is uniform on $A$ points; for a fixed shift $t$ at most a fraction $m(\|t\|+1/A)$ cross a bin edge. Dithering costs at most $2Tm(e_f+1/A)$; the independent continuous uniform proposal is unchanged by dithering and has the desired bin law.

For a continuous bin $I$, $m|\widehat{1_I}(k)|\le\min(1,m/(2|k|))$ with value one at zero. Let $b(k)$ bound this on $[-L,L]$ and vanish outside, with $b(0)=1$. On the dithered density expand the bin indicators and sum the absolute errors over all bins. The normalized factors $m$ above account for the $m^{2T}$ possible outcomes. The zero mode is the uniform mass. The resulting TV bound for the dithered records is
\[
 \frac{1}{2D}\sum_{j=0}^{\log_2 D}\varphi(2^j)(S_j^T-1),\qquad
 S_j=\sum_{a,b:\ 2^j\mid wa+(w+2)b} b(a)b(b).                                           \tag{4}
\]
Here the argument $b$ inside $b(b)$ denotes the second frequency. The identity $\gcd(D,h_1,\ldots,h_T)=\sum_{s\mid D,\ s\mid h_i\ \forall i}\varphi(s)$ factors the sum into $T$ copies, and the $-1$ removes the all-zero frequency tuple. Conditional projection to the orbit cannot increase the error.

No spectral table of size $m$ is needed to certify (4) given a reference slope. Use the envelope equal to one on $|k|\le m$, then $2^{-v}$ on $2^{v-1}m<|k|\le2^v m$, intersected with the support. It is a convex combination of nested interval indicators: subtract each successive height, retaining the final height at the cutoff. For radii $a,b$ in two layers, put $s=2^j$, $z=(w+2)w^{-1}\bmod s$. The count in their rectangle is
\[
 \sum_{t=-b}^{b}\left(\left\lfloor(a+zt)/s\right\rfloor-\left\lfloor(-a-1+zt)/s\right\rfloor\right).
\]
The Euclidean floor-sum algorithm evaluates it in polynomial bit time. The implementation uses integers and rationals throughout (4). The certificate may depend on $w$; the draw `blind_pair` does not access the certificate or $w$.

For $p=6\cdot3^{64}+1$, $q=177\cdot2^{100}+1$, $N=pq$, $g=7$, $x=7^{(N-1)/2}\bmod N$, the verifier checks the original prime/order certificates: at each prime divisor of the proposed $p$ or $q$ the corresponding $3^{64}$ or $2^{100}$ divides the order of 7, and exceeds the square root of the proposed prime. The order exceeds $A+Bd$ at the fixture. Here $A=2^{159}$, $B=2^{52}$, $H=2^{20}$, $m=2^{32}$, $w=d=(p+q-2)/2$. Take $f=4096m$. At $T=2$ the spectral and dither bounds are respectively $0.000035362$ and $0.000325521$ rounded upwards. Adding $4\cdot124/H$ bounds the Born TV by $0.000834$. This retains the *ratio information between both primary shots*. It is not the product of two one-shot orbit samplers.

Conversely, given the orbit of any primary vector, its ideal bin tuples occupy at most $A/2$ of the $m^{2T}$ cells. Membership in that support has true Born probability at least $1-2Tb_H$, versus at most $A/(2m^{2T})$ for the independent-bin proposal. At three fixture shots its TV therefore exceeds $0.99929$. This is a transition for that proposal, not a proof that three shots suffice for efficient factoring. The [seven-shot decoder](joint-short-log-construction.md#two-shears-of-the-same-reading-restore-the-slope) needs neither these bounds nor the reference $w$ to verify a recovered factor.

### A uniform theorem if the reported offset is randomized

Make one change to the experiment: sample and report an offset $c'$ uniformly in its parity coset mod $A$, independently of all shots. Use $c'$ and $c'+2$ on the *same* shots. Thus $w'=d+c'$ is uniform odd mod $A$; the offset is public, not averaged out of the reported record. For every short-log input the Born TV of the same independent-bin rule, **including $c'$**, is bounded by
\[
  2Tb_H+2Tm(e_f+1/A)+16(1+\log_2 A)(3L)^{2T}/A.                                        \tag{5}
\]
To see this, condition on $c',\mathbf X$. If no nonzero frequency pair in the $L$-box survives the odd average, the smoothed angles are exactly Haar on $\mathbb T^{2T}$. For a particular nonzero tuple let $s$ be the smallest 2-adic valuation of any entry of $k,l$. Choose a row attaining it. The chance over $w'$ that $2^j\mid w'(k_i+l_i)+2l_i$ is at most $\min(1,2^{s+2-j})$: if $2^{s+2}\mid k_i+l_i$ the other term has valuation $s+1$; otherwise solve the linear congruence in the odd variable. The divisor-sum formula bounds the mean gcd by $4(1+\log_2 A)2^s$. Over the nonzero tuples, $\sum 2^s\le\sum_{j\le\log_2 L}2^j(3L/2^j)^{2T}\le2(3L)^{2T}$. Union bound and $D=A/2$ give (5). The proof bounds the frequency of bad *public instances*, not just the TV after hiding the offset.

In particular for fixed $T$, $M=B^k$, one can keep $\log_2B-O(\log\log A)$ bits per shear with inverse-polynomial TV whenever $2T\le k+1$: choose $f/m$ a sufficiently large polynomial in $\log A$ for the desired accuracy, and $H$ a sufficiently larger polynomial. This is the half-entropy range, below the existing factor decoder. With a fixed offset and $L<w\le M$, a simpler uniform bound replaces the last term in (5) by $(2L+1)^{2T}(2w+2)L/D$: any nonzero row has $0<|wk_i+(w+2)l_i|\le(2w+2)L$, since $(w+2,-w)$ generates its integer kernel. This weaker bound still gives exponentially many bins for fixed $T$ and exponentially large $B,w$. It need not be sharp; the fixed fixture used (4) instead.

## A repair for exceptional slopes, using only public inputs

The following sampler works on *all* the original fixed-offset inputs above, without a genericity hypothesis on $d$ or a test for membership in a hidden class. Its time depends on the resolution $m$, not on the number of arms $B$. Draw $\mathbf X$ as above and enumerate $|k_i|,|l_i|\le L$ with $k+l\ne0$ as a vector. Put $\alpha=\sum_i(k_i+l_i)X_i$, $\beta=-2\sum_i l_iX_i$. Solve the **linear** congruence
\[
                   (d'+c)\alpha=\beta\pmod D,	 0\le d'<M.                                \tag{6}
\]
Test the solutions of the required parity by $g^{d'}=x$. At most one distinct candidate can verify since $r\ge A\ge M$. On a hit, draw the true ideal record (1). No quantum shots are needed to test (6).

On no hit, still draw the *same* odd $u$ across the batch. Take independent continuous uniform $V_i$ and return the bins of $(V_i,V_i+2uX_i/A)_i$ together with $[\mathbf X]$ and the work labels. The bins have exactly the same law if each $V_i$ is sampled on the $A$-grid: both coordinates' bin boundaries lie on that grid. Conditional on $\mathbf X$ the continuous baseline has zero Fourier coefficient unless $k+l=0$ coordinatewise. On those modes it agrees with (1) exactly. All the remaining low modes of (1) vanish or (6) would have found $d$. After the noise (3), the two *conditional joint laws* therefore coincide. We need not bound the probability of a rare work label or estimate any of its conditional probabilities. Comparing before and after noise on both sides costs at most $4Tm(e_f+1/A)$ on averaging (dropping the no-hit restriction can only enlarge the summed bin-crossing probabilities). The Born cost remains $2Tb_H$.

The candidate count per mode is at most $1+M\gcd(D,\alpha)/D$. For $s=\gcd(D,(k_i+l_i)_i)$, $\alpha$ is uniform on $s\mathbb Z/D$, so $\mathbb E\gcd(D,\alpha)\le s(1+\log_2 D)\le2L(1+\log_2 A)$. This remains an upper bound if some searches stop early. Thus the expected arithmetic cost apart from polynomial bit factors is
\[
           (2L+1)^{2T}\big(1+4L(1+\log_2 A)/B\big).
\]
`repaired_pair` uses $f=\lceil32Tm/\epsilon\rceil$, and directly verifies the short range when $A\le16Tm/\epsilon$. In the latter branch $M\le A$ is within the stated runtime. Otherwise the extra TV above $2Tb_H$ is at most $\epsilon$. Markov truncation with an additional inverse-error factor gives a worst-case time cap at another $\epsilon$ TV. In particular the sampler is polynomial for fixed $T$ and polynomial $m,1/\epsilon$, or subexponential in $n=\lceil\log_2 N\rceil$ if $T\log(2Tm/\epsilon)=o(n)$ and the public word lengths are polynomial in $n$. The exponent does **not** make the seven 32-bit shears a polynomial regime. A useful difference from two independent orientations is that the no-hit sampler preserves every low Fourier mode of the difference angles conditioned on the single shared orbit.

## A full-word chirp sampler across a nonlinear arithmetic graph

Let $N$ be any odd modulus. Partition $\mathbb Z/N$ into $K$ public disjoint cyclic intervals. On interval $I_a$, suppose $F(x)$ is a given quadratic polynomial mod $N$. Form the flat graph $N^{-1/2}\sum_x |x,F(x)\rangle$ and measure the **complete** positive additive QFT of both registers. There is a factor-free sampler to TV $\epsilon$ in time polynomial in $K,\log N,1/\epsilon$. No graph preparation or output binning is involved. Vector tags with the same partition work as well: use a uniform vector work frequency and take the resulting linear combination of polynomials.

The work frequency $t$ is exactly uniform; conditional on $t$ the clock is the Fourier transform of $N^{-1/2}e_N(tF(x))$. Multiply each chirp branch by the Fourier expansion of its interval indicator, truncated to centered $|h|\le L$. For $0<|h|\le N/2$ the normalized coefficient has absolute value at most $1/(N|\sin(\pi h/N)|)\le1/(2|h|)$. Parseval gives **squared** normalized $\ell^2$ mask error $\le\tfrac12\sum_{h>L}h^{-2}\le1/(2L)$ for $L\ge1$. Multiplying by any chirp is an isometry. The triangle inequality, without assuming the truncated branches orthogonal, bounds the ket error by **$K/\sqrt{2L}$**. It is zero when the entire finite spectrum is kept. Normalizing the resulting ket costs at most the same error once more; its measurement TV from the true normalized ket is at most $2K/\sqrt{2L}$. For example $L=\lceil32K^2/\epsilon^2\rceil$ leaves ample numerical slack.

For completeness the clock amplitude of a single complete chirp is
\[
 A_{a,b}(j)=N^{-1}\sum_x e_N(ax^2+(b+j)x).
\]
Write $v=\gcd(a,N)$ and $n'=N/v$. The amplitude vanishes unless $v\mid b+j$ (translate by $n'$). Otherwise, writing $s=(b+j)/v$, it equals
\[
 (n')^{-1/2}\epsilon_{n'}\left(\frac{a/v}{n'}\right)e_{n'}(-s^2(4a/v)^{-1}),
\]
with value one for $n'=1$, $\epsilon_{n'}=1$ for $n'\equiv1\pmod4$ and $i$ otherwise. This is completion of the square and the [odd quadratic Gauss sum](https://mast.queensu.ca/~murty/quadratic2.pdf). The Jacobi symbol and inverse require no factorization. The chirp's computational sampler is uniform on $j\equiv-b\bmod v$.

Let $s_0$ be the number of retained terms (at most $K(2L+1)$), $A_j^{(i)}$ their normalized chirp amplitudes, and $c_i$ the interval coefficient times the constant phase. By Parseval and the original partition, $\sum_i |c_i|^2\le\sum_a |I_a|/N=1$. Pick a term uniformly and draw its $j$, giving proposal mass $q_j/s_0$ for $q_j=\sum_i|A_j^{(i)}|^2$. Accept with probability $|\sum_i c_i A_j^{(i)}|^2/q_j\le1$. The mean acceptance is the approximate ket norm squared divided by $s_0$. Keeping the complex *sum* retains interference between patches. All $q_j$ on proposals are at least $1/N$; the explicit sine denominators are $\gg1/N$. Rounded trigonometric functions at $O(\log N+\log(s_0/\epsilon))$ bits with a sufficiently large absolute constant give coin errors $O(\epsilon/s_0)$, hence $O(\epsilon)$ TV after rejection. One can truncate the geometric number of proposals at $O(s_0\log(1/\epsilon))$ with the same error budget.

In particular the entire double-Fourier readout of modular squaring ($K=1$) is easy even though preparing its graph has large Weyl mass. For $a=1$ on the squaring graph, given $t$ the clock label is uniform on the multiples of $\gcd(t,N)$. A nonlinear selection among polynomially many different quadratics still admits the coherent sampler. This does not approximate a general modular-power graph by fiat: for $g,g-1$ units the third ordinary difference of $g^x$ is $(g-1)^3g^x\ne0\pmod N$, while a quadratic has zero third difference. An exact interval dictionary for that word needs at least $\lceil Q/3\rceil$ ordinary intervals on $[0,Q)$. The argument is not a lower bound on other or approximate dictionaries.

## Character bases, tensor cuts and published simulators

In a Mellin basis on a prime field, multiplication by a unit is diagonal, and pulling a multiplicative character back through squaring maps $\chi$ to $\chi^2$. This latter identity is a pullback, not a unitary squaring gate. Include $|0\rangle$ and the normalized characters on $\mathbb F_p^\times$ as a basis on the whole field. Addition by 1 sends the column of a nonprincipal $\chi$ to coefficients $\chi(-1)J(\chi,\bar\psi)/(p-1)$ at the other characters. At $\psi=1,\chi$ the absolute value is $1/(p-1)$; at the $p-3$ others it is $\sqrt p/(p-1)$. Extend every character by zero at zero: the first exceptional sum omits one unit, and in the inverse-character case $x/(1-x)$ permutes the field except the omitted value $-1$. For the generic case grouping the two-variable Gauss product by the sum of its arguments gives $J(\alpha,\beta)=\tau(\alpha)\tau(\beta)/\tau(\alpha\beta)$; character orthogonality gives $|\tau(\alpha)|=\sqrt p$ for nonprincipal $\alpha$. The separate zero-state output has modulus $1/\sqrt{p-1}$. Thus even this single translation has column mass $((p-3)\sqrt p+2)/(p-1)+1/\sqrt{p-1}$. The two local masses multiply on a semiprime in the CRT Mellin basis. Polynomially many columns or a small-norm change of charts is not a consequence of the character identities. The [black-box normalizer theorem](https://arxiv.org/abs/1409.4800) (Theorems 3 and 6) uses group-decomposition access for its positive classical result.

A tensor approximation separating the clock from the work has a different problem. For the ordinary length-$Q$ power graph the squared Schmidt coefficients are exactly the fiber sizes divided by $Q$. A Schmidt-rank-$s$ approximation across this cut has squared overlap at most $s\lceil Q/r\rceil/Q$ when $Q\ge r$ (sum the largest $s$ weights). This says nothing about a different tensor layout or the output distribution. The chirp sampler avoids even representing that cut. In the standard binary fermionic encoding a Toffoli sends $110$ to $111$, changing total parity, whereas nearest-neighbor matchgates preserve parity; this simple test does not address other encodings.

The 2025–26 simulation papers checked give different guarantees. [Projansky, Necaise and Whitfield (2025)](https://doi.org/10.1088/1751-8121/adcd15) treat Clifford/matchgate hybrids, distinguishing Pauli expectations from arbitrary bitstring marginals. [Camillo et al. (2026)](https://doi.org/10.1103/nnzz-481j) exploit symmetries of stabilizer decompositions and demonstrate speedups on the QFT; the QFT is already free in the [billed-cast experiment](../claims/billed-mixed-casts-operator-simulation.md). [Angrisani et al.](https://arxiv.org/abs/2501.13101) treat typical circuits with local noise, rather than an ideal worst-input order-finding marginal. [Ermakov, Lychkovskiy and Byrnes (2026)](https://doi.org/10.1140/epjqt/s40507-026-00557-0) relate numerical operator truncation to the spread of a chosen observable; they do not give a small-spread theorem for this arithmetic output. I found no cited theorem that supplies the missing fine joint characters or a low-cast factorer.

## The multiregister cast question

Here is a weighted extension of the [graph witness](../claims/shor-graph-cast-lower-bound.md). Let $N=pq$ with distinct odd primes and $s$ cyclic exponent clocks, using ordinary or centered consecutive integer representatives in each. Put $F(z)=\prod_i b_i^{z_i}\bmod N$ for units $b_i$. Give the graph any normalized amplitudes $\alpha_z$, $P_z=|\alpha_z|^2$. Let $\mu=\max_y\Pr_P[F=y]$ and $\gamma=\Pr_{z,z'\sim P}[\gcd(F(z)-F(z'),N)=1]$ for independent indices. Preparing its graph to reduced squared fidelity at least $1-\eta^2$ from a supplied stabilizer state in the Gaussian/billed-cast model requires
\[
              [C(1+\log D_{\max})]^k\,2^s\mu\ \ge\ \gamma-2\eta.                       \tag{7}
\]
Delete the entries of its rank-one projector except pairs appearing in $\gamma$. The remaining Hermitian witness has expectation $\gamma$ and operator norm at most one by entrywise domination by the rank-one projector on the absolute amplitudes. Fix a Weyl operator's clock lag and tag difference. Within each of at most $2^s$ wrap patterns its tag ratio $R=F(z')/F(z)$ is fixed. On retained pairs $R-1$ is a unit, so the tag difference fixes both $F(z)$ and $F(z')$. Cauchy–Schwarz along this partial bijection bounds its weighted trace contribution by $\sqrt{\Pr[F=y]\Pr[F=y']}\le\mu$. Other Weyl phases cannot enlarge it. Test the global output with this witness tensored with the workspace projector from the original fidelity proof. The total Weyl mass is at most $[C(1+\log D_{\max})]^k$, which proves (7). In bits the wrap penalty **subtracts $s$** from $\log_2(1/\mu)$, not a factor $2^s$ from that logarithm.

For independent uniform modular unit seeds with squared bases, there is an elementary estimate. For any nonzero difference $h$ in a box of side $D_0$, the exact collision probability over seeds is
\[
  \prod_{v\in\{p,q\}}\frac{\gcd(v-1,2h_1,\ldots,2h_s)}{v-1}\le\frac{4(D_0-1)^2}{(p-1)(q-1)}.
\]
The image of the exponent homomorphism on a local cyclic group has the indicated index; the two seed tuples are independent by CRT. The corresponding local bound uses only its one factor. Hence the mean global collision probability of $F(z),F(z')$ is at most $\sum_zP_z^2+4(D_0-1)^2/\varphi(N)$. For balanced primes, $D_0=2^{O(\sqrt n)}$, $s=\Theta(\sqrt n)$ and input collision $\sum P_z^2\le 2^{-c n}$, some fixed $c>0$, the global and both local bounds are exponentially small. Markov and $\mu^2\le\sum_y\Pr[F=y]^2$ give $\mu\le2^{-\Omega(n)}$, $\gamma=1-2^{-\Omega(n)}$ outside probability $2^{-\Omega(n)}$. Formula (7) then costs $\Omega(n/\log n)$ casts at fixed $\eta<1/2$ and polynomial-bit register orders. The Gaussian box below has the required input collision if $\log R=\Theta(\sqrt n)$: each coordinate probability is $O(1/R)$.

### The randomized *small-prime* version

One need not model Pilatte's small primes as uniform modular units. Use [Pilatte, Definition 3.6, Lemmas 3.4 and 3.11, Proposition 3.14, and §4.3](https://arxiv.org/html/2404.16450v3) ([local paper](../papers/pilatte.pdf), printed pp. 11–15, 23). Set $d=\lceil\sqrt{\log N}\rceil$ with natural log, $X=d^{1000d}$, and take the independent uniform primes $b_i<X$ not dividing $N$ as in Lemma 3.11. Using $\le X$ makes no difference for these composite $X$ at large $d$. Write $G=(\mathbb Z/N)^\times$. For $d>20$, $|G[h]|\le h^2<h^{d/10}$ for $h>1$ by the two cyclic factors. Thus **$M_*=1$** in Lemma 3.4. At every fixed integer $H_0\ge e^{10d}$, Proposition 3.14 applies to all characters of $G$ of order at least $e^{10d}$:
\[
 \sum_{\chi\ {\rm high}} (\mathbb E_b |F_{\chi,H_0}(b)|^2)^{1/2}
       \ll d^{-2d}H_0^d,\quad F_{\chi,H_0}(b)=\prod_i\sum_{|h|\le H_0}\chi(b_i)^h.
\]
The number of low-order characters is at most $\sum_{j\le e^{10d}}j^2=e^{O(d)}$, again using rank two. Divide by $(2H_0+1)^d$. By Cauchy–Schwarz and Markov the summed *absolute* normalized high part is at most one outside seed probability $O(d^{-2d})$. On this same event, character inversion bounds the **maximum** label probability under a uniform exponent box $[-H_0,H_0]^d$ by $(e^{O(d)}+1)/\varphi(N)$, simultaneously for all labels. No character phases or lattice bases have been supplied to a factorer.

For the centered truncated product Gaussian take $H_0=D_0/2\ge e^{10d}$, weights proportional to $e^{-2\pi z^2/R^2}$ on $[-D_0/2,D_0/2)$ in each axis, $D_0\asymp\sqrt{s}R$, $s=d+O(1)$. Its one-coordinate density is bounded by $C/R$ because the normalizing sum includes $\gg R$ weights bounded below. Relative to the comparison box its density ratio on the $d$ prime axes is therefore at most $(C'\sqrt{s})^d$. Extra independent exponent axes translate the label on conditioning, even if their bases depend on the prime list. If squaring is used, pushing a label through squaring costs at most four in the maximum mass. Hence $\mu\le e^{O(d\log d)}/\varphi(N)=N^{-1+o(1)}$. The local maximum masses are bounded by $(q-1)\mu$ and $(p-1)\mu$. In particular on balanced semiprimes $\gamma\ge1-(p+q-2)\mu=1-o(1)$. For these broad windows, (7) gives $\Omega(n/\log n)$ casts with high probability for the **literal Gaussian graph** used on this randomized small-prime family, including the extra unit axis in Pilatte's §4.3. Indeed $2^{d+O(1)}e^{O(d\log d)}=N^{o(1)}$. This conclusion does not cover every fixed list of small primes, a graph-free algorithm with the same output, or a circuit that solves factoring by another measurement.

[Pilatte's Theorem 1.1](https://arxiv.org/abs/2404.16450) counts quantum gates/calls, not canonical casts. [Van Kirk and Gidney's streaming variant](https://arxiv.org/abs/2610.06733) recycles control qubits but uses shared work and controlled powers. [Luo, Li and Le Gall](https://arxiv.org/abs/2609.36480) also use quantum joint group measurements for decomposition. The [one-reused-qubit construction](../claims/one-reused-qubit-gaussian-shor.md) treats qubit-controlled native Gaussians as extra gates: a qubit-controlled multiplication by a constant is not a free additive Gaussian in the billed model. Kitaev's separate one-bit means do not replace the common eigenphase across a run. I found no factoring circuit in the stated model with $o(n/\log n)$ casts. This would imply subexponential simulation for polynomial-bit orders; $O(\log n)$ casts alone would give a quasipolynomial bound, not BPP. Constant casts suffice for BPP. There is no all-circuits lower bound here.

## Near-alias fiber counts and the subexponential baseline

For $s_Q(0)=1+\lfloor(Q-1)/r\rfloor$, one would not need high relative precision at the quadratic Shor clock if **aliased clocks are selectable**. A relative error strictly below $1/5$ on just the promised domain $Q>r$ suffices for exact order recovery. Try all dyadic $S\le N$. At the correct scale $S\le r<2S$, every $Q\in[2S+1,4S+1]$ is on promise. Here $s_Q=2$ up through $Q=2r$ and $s_Q\ge3$ starting at $2r+1$. Threshold the estimate at $12/5$, and binary search for the first high result. Recover $r=(Q-1)/2$; verify every scale's candidate by powering and take the smallest positive verified one. No off-promise answer can verify below $r$. With probabilistic estimates, amplify on the good scale for its $O(\log N)$ queries and time-limit every scale. This gives a sharper target than computing one count at $N^2$; it is a decoder, not a blind estimator. At one quadratic clock high absolute precision still matters. See also the different [two-index collision-count decoder](../claims/shor-one-collision-decoder.md).

There is already an unconditional expected $2^{o(n)}$ route to the ordinary full Shor *index marginal* without a smoothness assumption on the input: [Lenstra–Pomerance, Theorem 10.5](../papers/lenstra-pomerance.md) can factor $N$ and its prime factors' $p-1$, after which order stripping is elementary. Draw uniform $h<r$ and use the conditional squared Dirichlet kernel centered at $Qh/r$. Keeping the $O(1/\epsilon)$ nearest grid points loses $O(\epsilon)$ by the reciprocal-square tail; the amplitudes there are finite geometric sums. For the ordinary RSA paired target, factors give $d$ as well. A forward work witness identifies an integer lift; enumerate the at most two lifts using $r$, then use [the two-arm formula (3) and averaged tail (4)](joint-short-log-construction.md#coupling-to-the-measured-work-fibers) to truncate $K$ similarly after drawing $J$ uniformly. This factor-first baseline is not a new quantum simulation speedup. The repair, the two-shot fixed-offset certificate, and the piecewise-chirp sampler do not factor first. None provides a blind factorer at the decodable resolution.

## Executed checks

`python3 checks/non_weyl_quantum_sim.py` uses CPython 3.14.8 and mpmath 1.4.1. The exact dyadic floor sums certify the two numbers at the start, without sampling a large Fourier table. The small wrapping $N=85$ control obtained a same-shot two-bin coupling mismatch of 0.322750 by direct Born summation. The interval-chirp Gauss amplitudes agreed with direct simultaneous Fourier readout for $t=0,1,3,5,15$ at $N=45$, including wrapped intervals and singular chirps; at $t=1$ the dephased shortcut missed by 0.266714 TV. The truncated $N=401$ ket had error 0.120228. Other tests compare the conditional paired moments, prime Mellin column masses, multiplicative collision kernels, weighted edge traces, and a count decoder given distorted values (deliberately arbitrary on the off-promise clocks). The finite controls do not prove the asymptotic estimates or certify a factor-recovering classical run.
