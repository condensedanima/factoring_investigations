# Short-log Fourier records without one common scale

There is a blind total-variation sampler for a quotient of several actual Ekerå–Håstad records. It keeps every measured work label, all primary Fourier labels up to **one common odd multiplier**, and all but a logarithmic number of bits of each secondary label after a public shear. The multiplier is lost once, not separately at each shot. A joint test distinguishes this law from the arm-dephased experiment with advantage tending to one in the fixed-tradeoff regime. Reporting two individually simulable shears of the same shots restores the short logarithm, even without any absolute primary label.

There is a second, additive simulator that leaves both Fourier coordinates untouched. It handles a cyclic interval in the secondary label whose endpoints are arbitrary efficient functions of the *complete* work and primary labels, even for exponentially many arms. Both algorithms, and the finite controls below, are in [checks/joint_short_log_construction.py](../checks/joint_short_log_construction.py). Neither algorithm factors an arbitrary semiprime.

## The recorded quantity

Take powers of two $A=MB$, $B$, and the flat rectangular graph of $F(a,b)=g^a x^b\pmod N$, $0\le a<A$, $0\le b<B$. Read the work label $Y$ and apply positive-sign QFTs to get $(J,K)$. [Ekerå–Håstad, §4.3](../papers/ekera-hastad.pdf#page=6) use $x^{-b}$. Reversing $b$ to $B-1-b$ sends our readout to theirs by the public relabeling $(Y,J,K)\mapsto(x^{1-B}Y,J,-K)$. In the proof $x=g^d$, $|d|\le M$, and $r=\operatorname{ord}_N(g)\ge A$. This permits wrapping: the paper's sufficient order is $A+B|d|$. The algorithm knows neither $d$ nor $r$.

With known parity of $d$, set $s=1$, $c=1-(d\bmod2)$. For the RSA target $x=g^{(N-1)/2}$ the parity is public: $d=(p+q-2)/2$ differs from $(N-1)/2$ by $(p-1)(q-1)/2$, an even integer. Subtract the public bucket offset from both exponents if using a recentered target. For an arbitrary short-log input with no parity information set $s=2,c=1$; this costs an extra doubling of $K$. In both cases $w=sd+c$ is odd. Define

$$R=(sK+c\lfloor BJ/A\rfloor)\bmod B.$$

At known odd $d$, $R=K$ without any relabeling. For $T$ independent shots at the same input, write $[\mathbf J]$ for the orbit under simultaneous multiplication by an odd unit of $\mathbb Z/A$. To encode it, pick the first nonzero entry of least 2-adic valuation $t$. Multiply every entry by the inverse of its odd part modulo $A/2^t$, taking the resulting entries mod $A$. All entries are divisible by $2^t$, so this is well defined, invariant, and itself a representative. Leave the zero vector alone. This deterministic map uses only the measured numbers.

For a dyadic $H\mid B$, the target is

$$\big(\mathbf Y,[\mathbf J],(\lfloor R_i/H\rfloor)_{i=1}^T\big). \tag{1}$$

The sampler draws the $Y_i$ by evaluating $F$ on independent uniform exponent pairs. Independently draw uniform $U_i\in\mathbb Z/A$ and return

$$\big(\mathbf Y,[\mathbf U],(\lfloor (B/H) U_i/A\rfloor)_{i=1}^T\big). \tag{2}$$

The TV error is at most $\min(1,T[4+8s(1+\ln H)]/H)$, and is zero for $H=B$. Double $H$ until this bound is at most $\epsilon$ or all secondary bits have been removed. This drops at most $\log_2(T/\epsilon)+O(1+\log\log(2T/\epsilon))$ bits per secondary label. The runtime is polynomial in the bit lengths and $T$. In particular, it has no dependence on the size of the measured fiber or on the number of possible slopes.

### Coupling to the measured work fibers

Before reducing modulo $r$ write $e=a+db$. The integer exponents fit in an interval of length $W=A+(B-1)|d|\le2A$. At a fixed work label $y$, let $E_y$ be the set of occupied integer lifts $e$ and put $m_y=|E_y|$. The lifts are congruent mod $r$, so $m_y\le2$ and $\sum_y m_y\le W$. At each lift the allowed $b$ form an interval $I_e$ because $0\le e-db<A$. Let $L_y=\sum_{e\in E_y}|I_e|$. Since $r\ge A$, each $b$ at $y$ has at most one $a$. Orthogonality after summing out $K$ gives $\Pr(Y=y)=L_y/(AB)$ and $J$ uniform independently of $Y$.

Writing $e(z)=\exp(2\pi i z)$, the full conditional law is

$$\Pr(K=k\mid y,j)=\frac1{B L_y}\left|\sum_{e'\in E_y} e(je'/A)\sum_{b\in I_{e'}}e\big(b(k/B-dj/A)\big)\right|^2. \tag{3}$$

The sums over different arms occur *before* taking the square. For $D\ge1$, sum over integers $k$ at circular distance at least $D$ from $Bdj/A$ on the circumference $B$. A geometric sum at distance $u>0$ has modulus at most $B/(2u)$. Each shell $[D+l,D+l+1)$ has at most two integer labels, and $2\sum_{l\ge0}(D+l)^{-2}\le4/D$. Thus the conditional tail is at most $m_y^2B/(L_y D)$. At **every** $j$, average over the independent $Y$:

$$\Pr\big(\operatorname{dist}_B(K,Bdj/A)\ge D\mid j\big)\le \frac1{AD}\sum_y m_y^2\le\frac4D. \tag{4}$$

This step pays for short edge fibers and takes account of interference between two lifts. We do not assume the typical fiber is a full interval of length $B$.

Couple an ideal $U$ by $U=wJ\bmod A$ in the true experiment. Since $w$ is an odd unit, the vector of $U_i$ has the independent uniform law, is independent of the work labels, and $[\mathbf U]=[\mathbf J]$ identically. Before binning, $R$ lies at circular distance at most $1+s\operatorname{dist}_B(K,Bdj/A)$ from $BU/A$. The latter point is uniform on a grid of mesh $1/M$. If $\rho$ is its distance to the nearest $H$-bin boundary, each shell $l\le\rho<l+1$ has probability at most $2/H$ (count grid sites in the two unit intervals per bin). For $l=0,1$ bound the failure probability by one. For $l\ge2$ use $\min(1,4s/(l-1))$ from (4), using the trivial bound whenever $(l-1)/s<1$. Sum the harmonic series and take the union bound over the $T$ shots. This proves the stated TV bound **including all $Y_i$**; we only averaged the probability that a coupled secondary bin was wrong.

### What survives, and what would factor

If the $b$ arms were dephased, $\mathbf K$ would be independent uniform even given $(\mathbf Y,\mathbf J)$, because each arm is injective. The sheared bins are uniform under this null when $s=1$. At $s=2$ the same holds for $H\ge2$: doubling leaves a uniform parity coset and every bin has equal numbers of both parities. For each reported primary representative $\mathbf z$, (2) lands in the set of bin tuples

$$\left\{\big(\lfloor (B/H)(h z_i\bmod A)/A\rfloor\big)_i:h\text{ odd mod }A\right\}.$$

For $A\ge2$ this set has at most $A/2$ elements. Its arm-dephased probability is at most $(A/2)(H/B)^T$. The actual TV distance from the null is therefore at least $1-(A/2)(H/B)^T-T[4+8s(1+\ln H)]/H$. Membership is a classical polynomial-time test for fixed $T$: ask for an odd $h$ and $T$ integer lifts satisfying the indicated linear interval inequalities; use [Lenstra's fixed-dimensional integer programming theorem](../papers/short-register-order-recovery.md). For $B\asymp M^{1/k}$, fixed $k$, polynomial $H$ in the bit length and fixed $T>k+1$, the null coverage tends to zero. This is a multishot correlation. A single primary label modulo odd scaling has only its valuation left.

For comparison, suppose the absolute primary labels were retained along with the same bins. Consider the known-parity case, $0\le d<M$. On the successful coupling, writing $b_i^*=\lfloor R_i/H\rfloor$ and $W_0=MH$, the true $d$ satisfies

$$b_i^* W_0\le(d+c)J_i-A t_i<(b_i^*+1)W_0\qquad (i=1,\ldots,T). \tag{5}$$

If another $d'$ passes on these ideal bins, $\|(d'-d)J_i/A\|\le H/B$ for each $i$. For $0<|d'-d|<M$, the point is uniform on a subgroup grid of spacing $\gcd(d'-d,A)/A\le1/B$. The chance is at most $((2H+1)/B)^T$. A union bound over $d'$ and the coupling give a unique correct feasible integer with probability at least

$$1-T[4+8(1+\ln H)]/H-M((2H+1)/B)^T.$$

At fixed $T$ solve (5) and $0\le d'<M$ by the same fixed-dimensional algorithm, and verify the candidate by modular powering or the semiprime quadratic. This works for $B\asymp M^{1/k}$ and fixed $T>k$ as above. Solving (5) on the *canonical* primary representative instead gives a common scale, not the RSA logarithm. Thus the bin resolution alone does not account for the failure to factor.

### Two shears of the same reading restore the slope

Even without the raw $\mathbf J$, reporting both rounded shears with offsets $c$ and $c+2$ on the **same shots** suffices in the fixed-tradeoff regime. In this paragraph the general shear is $(K+\lfloor c' BJ/A\rfloor)\bmod B$, using $c'=c,c+2$ and known parity. *Each of the two marginal readouts has the same blind simulator (2)*: $d+c'$ is odd and the flooring error remains below one. The independent simulated marginals do not give their joint distribution.

Put $\alpha=H/B$, $b_H=[4+8(1+\ln H)]/H$, and take $0\le d<M$, $M\ge2$, $B\ge4$. Except with probability $2^{-T}$ at least one $J_i$ is odd, so $J_i=u z_i\bmod A$ with $u$ odd and $(z_i)$ the reported canonical representative. With probability at least $1-2T b_H$, both bin vectors equal their ideal bins. For offset $c'$ the correct slope on $\mathbf z$ is $h=(d+c')u\bmod A$. Solve (5) with $z_i$ in place of $J_i$ and an unknown $0\le h<A$ in place of $d+c$. A false slope would imply $\|eJ_i/A\|\le\alpha$ for every $i$, for some nonzero $e\bmod A$ (multiply the slope error by $u^{-1}$). This event can be bounded on the original independent $J_i$; one need not condition on the pivot. Write $q=A/\gcd(e,A)$. If $q<1/\alpha$, the inequality forces $q\mid J_i$ for every $i$, impossible with an odd entry. Otherwise its probability at each independent row is at most $2\alpha+1/q\le3\alpha$. The same bad event controls uniqueness in both systems. Thus both slopes are unique except with probability at most

$$2T b_H+2^{-T}+A(3H/B)^T.$$

Their difference is $2u\bmod A$. Halving gives $u\bmod A/2$, an invertible residue. Divide the first slope by it modulo $A/2$ and subtract $c$ to recover $d$ in its known range. Verify the result. Fixed-dimensional integer programming works for both systems when $T$ is fixed. In particular, no second quantum circuit or chosen Fourier label is involved: the extra bin of a different public shear of the *same* raw label supplies the missing orientation. I do not have a blind sampler for this paired release.

In particular, sharing only the canonical primary vector between two blind samplers does not couple them correctly. Given a canonical vector with an odd pivot, the uniform preimage ranges over its $\varphi(A)$ odd scalars. In the ideal pair the first scale $h$ fixes the second as $h(d+c+2)/(d+c)\bmod A$. Drawing that second scale independently lands on the required one with probability $1/\varphi(A)$. Verifying a candidate using $x$ rejects failures but does not increase their chance of passing.

The main sampler covers every input in the original Ekerå–Håstad short-log window, and also $A\le r<A+B|d|$. The order bound is not guaranteed for arbitrary externally specified clocks. There is a public covering comparable to the [one-qubit buckets](../claims/short-log-one-qubit-coherences.md) for a secondary clock $B$ polynomial in the bit length: try dyadic $D$ and split $[D,2D)$ into $B$ buckets of width $M=D/B$ for $D\ge B$. At the correct scale and left endpoint $c_0\le (N-1)/2$, use $x=g^{(N-1)/2-c_0}$, $A=D$. The true residual is $<M$; a random base generating the larger prime's unit group has $r\ge q-1>d\ge D$ with probability at least $1/(1+\log_2 N)$. Small $d<2B$ can be verified directly. This ensures a good call on every semiprime, **not** accuracy of a mixture over the wrong buckets. Exponential $B$ cannot be covered by this polynomial bucket schedule.

## Unchanged labels: intervals chosen from the other two records

Assume only $r\ge A$; $x$ may now be any unit and $B$ may be exponential. Given a public efficient rule $I(y,j)$ returning the start and length of a cyclic interval in $\mathbb Z/B$, the algorithm `interval_estimate` estimates $\Pr[K\in I(Y,J)]$ to additive $\epsilon$, failure probability $\delta$, in time polynomial in $\log(NAB),1/\epsilon,\log(1/\delta)$ and the evaluation cost. No common multiplier or binning is applied here. The endpoints themselves must be computable; membership queries to an unknown tiny interval do not supply its start.

Let $m=\log_2 B\ge1$. Choose a nonzero secondary lag $v$ by picking uniformly one of the $m$ octaves of $\min(v,B-v)$, then uniformly a member of that octave. For its size $n_v$ we have $\pi(v)=1/(mn_v)$. The normalized positive Fourier coefficient of any cyclic interval satisfies $|\widehat{1_I}(v)|\le1/(2\min(v,B-v))\le1/n_v$. Given $y,v$ one can evaluate the bounded public function

$$H_{y,v}(j)=n_v\widehat{1_{I(y,j)}}(v)$$

by a geometric series whatever the dependence of the endpoints on $j$. Draw uniform $a,b$, set $y=F(a,b)$, $b'=(b-v)\bmod B$. Expanding Born's rule by ordinary representatives with cyclic lags, the desired probability is

$$\mathbb E_{a,b,j}|I(y,j)|/B + m\,\Re\mathbb E_{a,b,v}\sum_{a':F(a',b')=y}\widehat H_{y,v}(a-a'). \tag{6}$$

The zero-secondary-lag term uses injectivity on the $a$ arm. For each sampled $a,b,v$ the last sum has **at most one** entry, even if the measured fiber has exponential size. We need not find its discrete logarithm. List the heavy Fourier coefficients of $H_{y,v}$ at cutoff $\tau=\epsilon/(8m)$, and for each listed $h$ test $a'=(a-h)\bmod A$ by modular powering. For a hit, one fresh uniform $j$ gives an unbiased sample of the retained coefficient, $H_{y,v}(j)e(hj/A)$. Otherwise return zero for that part. A missed small coefficient costs at most $m\tau$ in expectation. A list failure with conditional probability $\le\tau$ costs at most another $m\tau$: verification excludes all wrong rows and the fresh estimate is independent of the list. Estimate the baseline with another independent $j$, take real parts, and average $O((m+1)^2\epsilon^{-2}\log(2/\delta))$ bounded trials. At $B=1$ only the baseline is needed.

For completeness the executable implements the dyadic learner. In a residue class $t\bmod 2^k$ its Fourier energy is exactly

$$\mathbb E_{j,l} H(j)\overline{H(j+Al/2^k)}e(-tl/2^k),\quad l\text{ uniform mod }2^k.$$

Estimate its real part with independent chosen queries. Bisect the surviving classes, keeping estimates $\ge3\tau^2/4$. Errors $\le\tau^2/4$ retain every heavy class, and Parseval permits at most $2/\tau^2$ survivors per stage. Cap the list there. Hoeffding and a union bound over the capped tree use $O(\tau^{-4}\log((1+\log A)/(\tau^2\beta)))$ samples per class for total failure $\beta$. The geometric series and phases have polynomial bit cost: reduce numerators modulo twice the denominator before evaluating the sine, whose nonzero denominator is of size at least $2/B$. Precision $O(\log(AB)+\log(1/\tau))$ bits with a sufficient constant suffices inside these normalized averages. This is one explicit instance of the [finite-abelian Fourier learning principle](../papers/akavia-goldwasser-safra.md).

In a nonwrapping window a verified nonzero-secondary-lag hit also gives $d=-(a-a')/(b-b')$ over the integers. If a public interval rule beats the arm-dephased baseline in either direction by $\eta$, (6) implies a row with a true coefficient of magnitude $\ge\eta/(2m)$ is drawn with probability at least $\eta/(2m)$. Use this cutoff and constant list success to extract the logarithm. This last implication alone would be an oracle target; (2) and (6) themselves are unconditional algorithms under their respective window hypotheses. I found no public interval rule with such a gap on all RSA inputs. For example (5) describes a narrow correct bin at each $j$, but its endpoint contains the unknown logarithm; fast verification of a proposed slope does not compute that endpoint.

## Comparison and finite checks

The [rounded-orbit sampler](../claims/rounded-orbit-fourier-sampler.md) keeps two full Fourier work frequencies of a different, one-index graph. It does not keep interference among $x^b$ arms. Here the work measurement is the original computational one; the separation above is against dephasing those very arms. The [sparse-fiber simulator](../claims/sparse-fiber-tested-fourier-simulation.md) permits arbitrary efficient tests, but for this rectangle $\kappa\ge(AB)/|\operatorname{im}F|\ge B/2$ when $|d|\le M$. Its bound on products then grows at least as $(B/2)^T$. The TV sampler (2) permits arbitrary subsequent tests on the quotient at polynomially many shots, even at exponential $B$. Formula (6) permits unmodified shots with nonlinear, work-dependent intervals and replaces the full multiplicity by the one surviving primary row. The [multiregister shift estimator](../claims/multiregister-shift-overlap.md) requires a samplable bound for the full test spectrum; (6) requires it only in the secondary coordinate. The [one-qubit coherence reduction](../claims/short-log-one-qubit-coherences.md) decodes from chosen Fourier labels. Neither construction here supplies that oracle.

`python3 checks/joint_short_log_construction.py` uses Python 3.14.8, NumPy 2.5.4, mpmath 1.4.1 and fpylll for one small-rank CVP control. Direct QFTs gave an adaptive interval acceptance $0.535681$ versus $0.281250$ after arm dephasing on $N=85,g=3,x=27,A=16,B=4$; the exact row sum (6) agreed within $10^{-11}$. This case has two integer lifts at some centers. At $H=2$ the coupling mismatch was $0.225228$; on the recentered even short log of $485$ it was $0.187500$. On a fixed primary orbit at $A=32,B=8,H=2,T=5$, exhaustive enumeration covered 16 of the 1,024 possible bin tuples.

The larger control uses $p=6\cdot3^{64}+1$, $q=177\cdot2^{100}+1$, $g=7$ and the ordinary target $x=7^{(N-1)/2}\bmod N$. The script checks Fermat and gcd certificates at each prime candidate: every prime divisor has a local order divisible by the specified prime power, which exceeds the square root of the candidate. Thus both candidates are prime and the product order is at least $3^{64}2^{100}>A+Bd$. Here $N$ has 212 bits, $A=2^{159}$, $B=2^{52}$, $H=2^{20}$ and $T=7$. The proved TV bound is below $0.000821$; the dephased feasible-tuple probability is at most $2^{-66}$. A rank-eight closest-vector calculation on one blind sample found the verified common scale $694036198739069639482995128398641475586357058881$. It fails the test $7^h=x$.

For the paired-shear control only, a numerical reference with the known logarithm generates seven ordinary $(Y,J,K)$ using (3). In this nonwrapping case $m_y=1$; the reference uses a dyadic rejection envelope for the squared geometric sum. The decoder receives the canonical primary vector and the two rounded shear vectors on those same shots, **not** the true logarithm, absolute $J_i$, or factors. It returned $122488129581075839486431780943619$ and the verified factors. The finite closest-vector routine checks its candidate against every bin inequality; unlike integer feasibility in fixed dimension, it is not claimed to find every feasible box. The known-log reference is separate from the blind sampler (2).
