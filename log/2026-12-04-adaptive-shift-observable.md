# Measuring a short shift against known displacements

A chosen-frequency comparison of *pairs* of work labels suffices. Its bias can be measured before using the target. On balanced Blum semiprimes a Burgess bound rules out **every base-independent bounded pair statistic** for this calibration through a linear number of bit positions, even with unlimited computation per comparison. I give one base-dependent rank test with polynomial-cost measurements. Its bias is unknown. The results concern this measurement, not a lower bound for classical factoring.

## A calibration that does not need the logarithm

Let $e(\theta)=\exp(2\pi i\theta)$, let $h$ be a unit modulo $N$, and suppose $z=h^v$ with $0\le v<U$. Choose a public, possibly base-dependent function $J_h(s,w)$ of absolute value at most one. The seed $s$ has any fixed, efficiently sampled distribution on $\mathbb Z/N$; one may also fix $s=1$. Define

$$C_h(a;\theta)=\mathbb E_{s,\,0\le t<T}e(-t\theta)J_h(s,a h^t s),$$

where $t$ is uniform. A product $J_h(s,w)=\overline{f(s)}f(w)$ gives an ordinary dilation autocorrelation. A general $J_h$ need not separate or be positive definite. Each trial uses one chosen frequency, modular powering at a known exponent of $O(\log T)$ bits, and one evaluation of $J_h$. It does not estimate any exponentially small outcome probability.

For every such kernel,

$$|C_h(z;\theta)-e(v\theta) C_h(1;\theta)|\le 2v/T. \tag{1}$$

Substitute $w=t+v$ in the first average. The two exponent intervals disagree on at most $2v$ terms; the seed law is unchanged. This also explains exactly where shortness enters. Neither a known order nor an assumption about an individual work-label phase enters (1).

Suppose $x=g^u$, $0\le u<B$, with $B$ a power of two. At bit $i$, given $b=u\bmod 2^i$, set $h=g^{2^i}$, $z=xg^{-b}$, $U=B/2^i$. Then $z=h^{(u-b)/2^i}$. Take $\theta=1/2$ and even $T\ge 8U/\eta$. For a real kernel, if $|C_h(1;1/2)|\ge\eta$, the sign of $C_h(z;1/2)C_h(1;1/2)$ is $(-1)^{(u-b)/2^i}$. Both signed means can be estimated to error $\eta/8$ with $O(\eta^{-2}\log(1/\delta))$ independent trials each. In selecting bases one can accept at empirical calibration magnitude $3\eta/4$: a true bias at least $\eta$ passes and every accepted bias is at least $5\eta/8$, apart from the stated estimation failure. This leaves margin in (1). Complex half-phases are unnecessary.

For $N=pq$ with distinct odd primes, use $E=(N-1)/2$, $d=(p+q-2)/2$, $x=g^{E-c}$ and $u=d-c$ in the correct public bucket $[c,c+B)$. Indeed $E-d=(p-1)(q-1)/2$ annihilates every unit as an exponent. One may use a **fresh base for each bit**: $u$ is the same integer for all of them. To specify a schedule, enumerate dyadic $S\le N$ and cover $[S,2S)$ by buckets with $B$ the largest power of two $\le\eta S/64$. If this bound is below one, enumerate the $O(1/\eta)$ candidates directly. Use the smallest power-of-two $T\ge8U/\eta$ (and $T\ge2$). There are $O(\eta^{-1}\log N)$ buckets. On a base of order at least $d$ in the correct scale, $T\le\operatorname{ord}(g^{2^i})/4$; we do not test this, and (1) itself holds without it. Verify the final integer by the roots of $X^2-(2d+2)X+N$. These are classical reductions from measurements with a demonstrated bias. [Ekerå and Håstad, *Quantum algorithms for computing short discrete logarithms and factoring RSA integers*, 1 Feb 2017, v1](https://arxiv.org/pdf/1702.00249v1#page=6), §4.3, pp. 6–7, instead measure a pair of Fourier registers in a coherent circuit; [§5.2.2, p. 13](https://arxiv.org/pdf/1702.00249v1#page=13) gives the RSA exponent identity. The [weak-phase reduction](../claims/weak-short-log-phase-predictor.md) assumes complex overlap with the graph amplitude. Here even a kernel that cannot be written as a product of a predictor and its translate can be tried directly.

## Why a fixed comparison loses a linear number of bits

Let $H$ be any cyclic subgroup of odd order $R$ in the units modulo $N$. Fix the kernel $J$ and seed law independently of the choice of generator $h$; they may depend on $N,T$ and even on the factors. For $h$ uniform among the generators of $H$,

$$\big(\mathbb E_h |C_h(1;1/2)|^2\big)^{1/2}
\ll_\epsilon R^\epsilon/T+ R^{3/16+\epsilon}/\sqrt T. \tag{2}$$

The cost, rank, and sign structure of $J$ are unrestricted. Fix a generator $h_0$ for the proof and put $F(w)=\mathbb E_s J(s,h_0^w s)$. Write $h=h_0^a$, $a$ uniform in $G=(\mathbb Z/R)^\times$. The calibration is $T^{-1}\sum_{0\le t<T}(-1)^t F(at)$. The $t=0$ term costs at most $1/T$. Split the positive terms by $d=(t,R)$, put $M=R/d$, and write $t=dj$. Since $R$ is odd the sign is $(-1)^j$. On this stratum $j$ is a unit modulo $M$, $F_d(w)=F(dw)$ is bounded on $(\mathbb Z/M)^\times$, and the reduction of uniform $a$ is uniform in this latter group. Characters diagonalize its multiplicative averaging operator on normalized $L^2$, with multipliers

$$T^{-1}\sum_{1\le j\le (T-1)/d}(-1)^j\chi(j),$$

where the characters vanish at nonunits. For the principal character, inclusion-exclusion over divisors of $M$ gives absolute value at most $\tau(M)/T$: all divisors are odd and each remaining alternating sum is bounded by one. This includes $M=1$. For any nonprincipal character the alternating sum to $L$ is $2\chi(2)\sum_{j\le L/2}\chi(j)-\sum_{j\le L}\chi(j)$. Burgess with parameter 2 gives $O_\epsilon(\sqrt L\,M^{3/16+\epsilon})$ for a primitive character. For conductor $f\mid M$, inclusion-exclusion removes the primes of $M$ not dividing $f$ from the primitive sum; there are at most $\tau(M)$ terms, all at lengths $\le L$ and with $f\le M$. The largest multiplier bounds the stratum's $L^2$ norm because $\|F_d\|_2\le1$. Sum these norms over $d\mid R$ by the triangle inequality; $\tau(R)^2\ll_\epsilon R^\epsilon$ (use a smaller $\epsilon$ in Burgess). This proves (2) without requiring $R$ to be prime, squarefree or rough. For $R=1$ the calibration is just an alternating constant. The Fourier calculation supplies no order to the algorithm.

Now let $N=pq$, $p,q\equiv3\bmod4$, $p<q\le2p$. For each $i\ge1$, $g\mapsto h=g^{2^i}$ sends a uniform unit to a uniform element of the group of squares, which has odd order. Conditional on $\langle h\rangle$, this is a uniform generator. Thus (2) holds after averaging over *all* bases with $R$ replaced on the right by $N$. At the correct dyadic scale above $T\asymp\sqrt N/2^i$. For fixed $i\ge1$ the RMS is at most $N^{-1/16+o(1)}$; throughout $1\le i\le(\log_2 N)/16$ it is at most $N^{-1/32+o(1)}$. Markov's inequality for the square and a union bound also exclude selecting from polynomially many preassigned kernels after seeing $g$. A fixed anchor such as $s=1$ is included. There are infinitely many balanced pairs of primes $3\bmod4$ by the prime number theorem in this fixed progression. The bound does not cover a kernel constructed anew from the arithmetic of $h$.

For two different quadratic tori with a public tuple $h=(h_1,h_2)$, (1) still holds if the two target components are $h_1^v,h_2^v$ for the same signed $v$: translate the common exponent interval, with error $2|v|/T$. This is true for a deterministic tuple. In contrast, (2) concerns an average over uniform generators of an odd-order cyclic subgroup and a kernel independent of the sampled generator. A single deterministic tuple is not such an average, and an order lower bound, however large, supplies no such distribution. Neither (2) nor the additive-Fourier calculation below bounds the proposed base-dependent rank kernel (3) on that paired action.

For the character estimate see D. A. Burgess, [*On Character Sums and L-Series. II*](https://doi.org/10.1112/plms/s3-13.1.524), Proc. London Math. Soc. 13 (1963), 524–536; the precise primitive-character inequality used here is displayed on [p. 1 of *Explicit Burgess inequalities for cubefree moduli*](https://arxiv.org/pdf/2511.17778v2#page=1), by Elchin Hasanalizade, Hua Lin, Andradis Luna Martínez, Greg Martin and Enrique Treviño (v1 21 Nov 2025, v2 29 Aug 2026; their explicit refinement is Thm. 1.1, p. 2). The character moduli in (2) divide the odd group order, **not necessarily** $N$. No GRH is needed for (1) or (2).

There is a separate restriction that allows $f$ to depend on $h$. Take $s$ uniform on all residues, $J_h(s,w)=\overline{f(s)}f(w)$, $|f|\le1$, $W=\sum_k|\widehat f(k)|$ in normalized additive Fourier coordinates. For even $T\le\operatorname{ord}_N(h)$ let $P_T=T^{-1}\sum_{t<T}(-1)^t D_h^t$, $D_hf(s)=f(hs)$. Each unit additive frequency has $T$ orthogonal dilates, so $\|P_T e_N(ks)\|_2=1/\sqrt T$ for unit $k$. The zero frequency vanishes. The unit and proper-nonunit frequency spaces are invariant and orthogonal, and $P_T$ is a contraction. Hence

$$|C_h(1;1/2)|=|\langle f,P_T f\rangle|\le W/\sqrt T+\sum_{1<(k,N)<N}|\widehat f(k)|^2.$$

If this bias exceeds $W/\sqrt T$ by $\rho>0$, some proper-nonunit Fourier coefficient has magnitude at least $\rho/W$. For polynomial $W,1/\rho$, [Akavia–Goldwasser–Safra, *Proving Hard-Core Predicates Using List Decoding*](https://doi.org/10.1109/SFCS.2003.1238189), FOCS, 11–14 Oct 2003, pp. 146–157 ([Thm. 5, authors' copy p. 10](https://www.cs.tau.ac.il/~safra/PapersAndTalks/hardcore.pdf#page=10)), finds its label among a polynomial list by randomized chosen queries on the *additive* group. A gcd then splits $N$. Thus an interval phase, or a fixed number of products of dilated interval phases, cannot cheaply acquire the needed bias on a long orbit merely by moving its unit frequencies. This statement is about separable kernels with bounded additive Fourier norm. Equation (2) has different hypotheses.

## A base-dependent measurement with no hidden oracle

Here is one specific arithmetic test left open by both estimates. Set $n=\lceil\log_2 N\rceil$. For a residue $y$, form the bits

$$b_{j,k}(y)=\mathbf1_{[1/2,1)}\!\left(\left\{2^k[h^j y]_N/N\right\}\right),\quad j\in\{0,1,2,4,\ldots,2^{n-1}\},\quad 0\le k<n.$$

These are half-interval signs of additive phases. Multiplying $y$ by a unit dilates their frequencies. Form $\Phi_h(y)\in\mathbb F_2^D$ from all the bits and all pairwise products of distinct bit coordinates. With $m=n(n+1)$ indexed bits, $D=m(m+1)/2$; repeated values need not be removed. Take $L=\max(1,\lfloor D/3\rfloor)$. At anchor $s$ construct two affine subspaces over $\mathbb F_2$,

$$V_{s,b}=\operatorname{aff}\{\Phi_h(h^{2j+b}s):0\le j<L\},\qquad b=0,1.$$

Use the signed membership comparison

$$J_h(s,w)=\mathbf1_{\Phi_h(w)\in V_{s,0}}-\mathbf1_{\Phi_h(w)\in V_{s,1}}. \tag{3}$$

Modular squaring, shifts and Gaussian elimination compute (3) **deterministically** in $\operatorname{poly}(n)$ bit operations. There is no character table, CRT input, or tally over the orbit. Both-membership and neither-membership score zero. One can amortize a fixed anchor's two eliminations across trials. The operation after computing the quadratic features is a rank comparison, not a bounded-weight sum of individual bit products. For $t<2L$ the same-parity space includes the training point by construction; this accounts for at most $2L/T$ of the calibration and cannot explain inverse-polynomial bias when $T$ is exponential.

An explicit conjecture to try to falsify is the following. For some fixed integer $C\ge1$, put $\eta=n^{-C}$ in the schedule above. For each sufficiently large distinct odd semiprime, its correct dyadic scale $S$, and each bit with $U>2L$ in that scale, at least an $\eta$ fraction of uniform units $g$ obey

$$|\mathbb E_{s,t}(-1)^t J_{g^{2^i}}(s,g^{2^i t}s)|\ge\eta, \tag{4}$$

with $s$ uniform modulo $N$ and $0\le t<T$ as above. All samples in (4) use **known** shifts. This is an untested conjecture about the ranks of binary features of modular powers, not a consequence of Burgess or GRH. One possible failure is that both short spans miss almost every new point. Another is that they cover the same points. Signed held-out membership at $t\ge2L$, recorded separately for even and odd shifts on bases with odd-order squares, distinguishes these failures. No numerical evidence is claimed.

Under (4), try independent bases at each bit until calibration passes, with a polynomial cutoff; assign errors per estimate by a union bound. Handle $U\le2L$ by directly testing the remaining candidates for $d$. Equation (1) and the verified quadratic roots give bounded-error **randomized** polynomial time on every distinct odd semiprime. The test does not assume one base works for all bits, or a relation between different bases' feature spaces.

For comparison there is a stronger, algebraic sufficient condition for a **deterministic** construction. At anchor $1$, require for a particular $(N,h,U)$ that $V_{1,0}$ and $V_{1,1}$ be disjoint and that $\Phi_h(h^t)\in V_{1,t\bmod2}$ for all $0\le t<U$. This says the even and odd prefix spans remain valid along one long public orbit; an escaping known exponent disproves that instance. Then (3) at $(1,z)$ gives the bit exactly, with no sampling. Disjointness of the two short spans is efficiently checkable; persistence along the long interval is a **separate unproved** requirement.

The same condition spells out what a general-composite theorem would need. For a public small prime base $g$ enumerate buckets for the unknown positive $r=\operatorname{ord}_N(g)$ in place of $d$. In a bucket starting at $c\ge1$, use $x=g^{-c}$, so in the correct bucket $x=g^{r-c}$. Persistent disjoint spans at each required bit there yield a positive $r'=c+u'$; accept only if $g^{r'}=1$. Small residual windows are enumerated. Even a different verified positive multiple works. If this deterministic condition holds on the correct order windows for more than a $1/2+\epsilon$ fraction of the primes in $(n^6/2,n^6]$ for each sufficiently large rough odd input with at least two different prime divisors, [the small-base splitting lemma](../claims/majority-order-relations-grh.md) gives a deterministic proper divisor using the available quadratic Dirichlet GRH. Small prime divisors and perfect powers can be removed directly. This quantifier is stronger than (4) in its access and input requirements. Nothing here proves it, so there is no deterministic polynomial factoring result.