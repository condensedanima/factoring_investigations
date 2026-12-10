# Fourier measurements on short square fibers

Let $N=pq$, $p<q$ distinct odd primes, $H=\lfloor\sqrt N\rfloor$, and let $\mathcal A$ be the odd unit squares in $[1,H]$, of cardinality $L$. For a prescribed unit square $t$, put $R_{t,a}=\{r\bmod N:r^2=ta\}$. Use a sampler for the uniform pairs $(a,r)$, allowing total variation error $\delta$. In the extraction below we distinguish uniformity of the label from uniformity of the four roots conditional on the label. The latter holds exactly for the masked construction in [the square-root window note](../claims/square-root-window-modular-square-sampling.md).

## A coherent measurement that loses its signal on pooling centers

Prepare uniform units $r$, measure $a=r^2/t\bmod N$, and condition on $a\in\mathcal A$. The measured $a$ is uniform and the remaining state is $\tfrac12\sum_{r\in R_{t,a}}|r\rangle$. On this state compute and measure any public class $c=f(a,r)$ with at most $m$ values. Apply arbitrary diagonal phases to the surviving terms, then take the additive QFT modulo $N$ and measure its frequency $K$. Report $(c,K)$, not the full $a$ unless $f$ included it. Measuring $a$ before pooling matters: a coherent superposition across different $a$ is a different experiment.

There is a classical simulator: draw $(a,r)$, report $f(a,r)$ and an **independent uniform frequency**. For an ideal sampler its total variation error is at most

$$\frac12\sqrt{\frac mL\left(\frac54+\frac H{2p}+\frac H{2q}\right)}.\tag{1}$$

An approximate sampler adds at most $\delta$. The phases may use $a$ and the measured class, with no restriction on their variation between different centers. The bound also permits a class of the *root*, such as its Jacobi sign, rather than just a bucket of center values.

To prove (1), let $D_c(k)=N\Pr(c,K=k)$, $P_c=\Pr(c)$, $e_N(x)=\exp(2\pi ix/N)$, and $|z_{a,r}|=1$ the selected phases. Then

$$D_c(k)=\frac1{4L}\sum_{a\in\mathcal A}\left|\sum_{r\in R_{t,a}:\, f(a,r)=c} z_{a,r} e_N(kr)\right|^2.$$

Its constant Fourier coefficient is $P_c$. Each ordered off-diagonal pair is $(r,\tau r)$ for exactly one of the three nonidentity roots $\tau$ of 1. Within one such type, the sum of the absolute Fourier coefficients is at most $P_c$: each first root counted in $P_c$ supplies at most one pair. The three frequency supports are disjoint.

* For $\tau=-1$, the difference is $2r$, a unit determining $r$ and hence $a$. Each coefficient has magnitude at most $1/(4L)$.
* For $\tau=1\bmod q$, $-1\bmod p$, a difference $h$ is a nonzero multiple of $q$ and fixes $r=h/2\bmod p$. Thus $a=t^{-1}(h/2)^2\bmod p$ has at most $1+H/p$ representatives in the window. At each such $a$ at most two roots have the specified $p$ component. Each coefficient has magnitude at most $(1+H/p)/(2L)$.
* The remaining type interchanges $p,q$.

Parseval and the bound on each type's absolute coefficient sum give $\mathbb E_k|D_c(k)-P_c|^2\le P_c(5/4+H/(2p)+H/(2q))/L$. Sum the square roots over $c$ and use $\sum_c\sqrt{P_c}\le\sqrt m$. In fact $(\sum_c\sqrt{P_c})^2$ can replace $m$ in (1).

Here $L\asymp H$ uniformly: expansion of the square indicators over odd units gives $L=H\varphi(N)/(8N)+O_\eta(H^{1/2}N^{3/16+\eta}+1)$ by Burgess with moment parameter 2, as in step 3 of the [window proof](../claims/square-root-window-modular-square-sampling.md). For e.g. $0<\eta<1/16$, $L\ge H/30$ for all sufficiently large $N$. Hence on balanced inputs the error in (1) is $O(\sqrt m\,N^{-1/4})$. On arbitrary inputs it is $O(\sqrt{m/p})$. For target error $\epsilon+\delta$ and $m,\epsilon^{-1}=\operatorname{poly}(\log N)$, trial divide through $\lceil128m/\epsilon^2\rceil$ first (finitely many small $N$ may be treated directly). If this splits $N$, sample the center using the known primes, choose the class using one uniform root, and enumerate at most four roots in that class. Their normalized Fourier density relative to uniform is at most 4, so rejection samples the frequency in expected polynomial time to the requested precision for efficiently evaluable phases. Otherwise use the independent uniform frequency. This simulates the statistics *conditional on the short-window event*, whose probability under direct unit squaring is $4L/\varphi(N)$.

In particular, on balanced inputs any such experiment separated by constant TV from the independent simulator must retain $\Omega(\sqrt N)$ distinguishable classes. Keeping only polynomially many multiplier, genus or bin labels cannot suffice for this additive measurement. The statement concerns this measurement and this reported transcript, not what a classical algorithm can do with all its internal data.

## With the full center, a testable one-number prediction suffices

There is a different use for the actual root sample. On the $t=1$ training law draw $(A,s)$ and an independent uniform $k\bmod N$. Record the feature $(A,k)$ and the real label $Y=\cos(2\pi k s/N)$. For each $A$, the conditional mean is $M_A(k)=\tfrac14\sum_{s^2=A}e_N(ks)$, which is real. Orthogonality gives $\mathbb E_k M_A(k)^2=1/4$, while $\mathbb E_{k,s}Y^2=1/2$. Thus the zero predictor has squared risk $1/2$ and the optimal one has risk $1/4$. The sampler supplies labeled examples and an independent test set without a second draw at any prescribed center.

Suppose an evaluable real predictor $P(A,k)$, bounded by 1, has $\mathbb E[P(A,k)Y]\ge\gamma>0$ on fresh examples. Risk $\le1/2-2\gamma$ is sufficient. The test costs $O(\gamma^{-2}\log(1/\beta))$ fresh examples at failure probability $\beta$ for a constant-fraction accuracy in $\gamma$. The predictor may use trained parameters and fresh coins, but does not see the root used to grade its example. Now a fresh draw at a **different** center on every Fourier query suffices to recover all four roots of a prescribed square $t$.

For a chosen $z\bmod N$, draw $(A,w)$ using target $t$ and return the observable $P(A,zw^{-1}\bmod N)$. Let $F_t(z)$ be its expectation. With $\widehat P_A(j)=\mathbb E_k P(A,k)e_N(-jk)$ (averaging predictor coins), the substitution $z=kw$ gives

$$\widehat F_t(h)=\mathbb E_{A,w}\widehat P_A(hw).$$

For **each** $h^2=t^{-1}$, $hw$ is uniform on the four roots of $A$ conditional on $A$. Consequently all four coefficients equal the same real number, the correlation of $P$ against $Y$ on that center marginal. This uses both the input twist and the independent root orientation: a single coefficient does not get stuck on the global-sign pair of one private root. Run the [chosen-query heavy Fourier learner, Theorem 5](../papers/akavia-goldwasser-safra.md) on $\mathbb Z/N$. Its bounded queries to $F_t$ can be estimated by independent draws to inverse-polynomial precision. With a known inverse-polynomial lower bound on the correlation, list all four $h$ with high probability, check $th^2=1\bmod N$, and invert. For $t=1$ a mixed $h$ gives $\gcd(h-1,N)$ directly. No sample-center collision and no square test over the integers is part of the extraction.

For factoring it suffices to train, validate and decode at $t=1$. Then **no accuracy of the center marginal at all is needed** if the conditional roots are uniform. For different $t$, if both center marginals are within $\delta$ of the same uniform law and roots are conditionally uniform, the correlation changes by at most $4\delta$. Thus $\delta\le\gamma/8$ works. More generally a joint TV guarantee without exact conditional uniformity perturbs each bounded-coefficient comparison to the corresponding ideal law by at most $2\delta$. For a predictor of negative correlation negate it, or use the coefficient magnitude.

There is a sharp limitation on ignoring the actual center during prediction. For uniform ideal pairs, if the predictor sees only a deterministic $m$-valued class $C=f(A,s)$ and $k$, let $Q_c$ be the conditional law of $s$. Distinct roots in this sampling space specify their own $A$, so $Q_c$ is uniform on a disjoint set of $4LP_c$ residues. Additive orthogonality yields

$$\mathbb E_{c,k}\left|\mathbb E[e_N(ks)\mid c,k]\right|^2=\sum_c P_c\sum_s Q_c(s)^2=\frac m{4L}$$

for $m$ nonempty classes. Even an unbounded-cost predictor using just those features and bounded by 1 has absolute cosine correlation at most $\sqrt{m/(4L)}$. This remains an upper bound if public coins choose the partition independently of the pair. In contrast the full center has a constant amount of predictable squared signal. Finding an efficient predictor with **any inverse-polynomial part of that signal on new centers** is the missing computational step. The sampler makes that step experimentally falsifiable; it does not perform it.

## Sharpness at the full-center scale; prime centers

Set every phase to 1 and report the entire center $a$. For any one root $s$ of $ta$ and a mixed root $u$ of 1, the conditional density $N\Pr(K=k\mid a)$ has Fourier coefficient $1/2$ at $h=(1-u)s\ne0$: exactly the pairs $(s,us)$ and $(-us,-s)$ have this difference. The two local signs verify the count even at the prime 3. Uniform frequency has coefficient zero there, so the conditional TV is at least $1/4$ for **every** center. Averaging gives the same lower bound with the full center reported. This is statistical distance; finding the indicated frequency would itself exhibit a proper gcd.

The proof of (1) never used compositeness of the labels or even that $t$ was a square: use any subset of the window for which $ta$ is square, with $L$ its size. In particular, [the arbitrary-twist theorem under quadratic Dirichlet GRH](../claims/arbitrary-twist-square-window-dirichlet-grh.md) supplies prime centers $\ell\in(H/2,H]$ with $L\asymp H/\log H$ on semiprimes. On balanced inputs the corresponding upper bound is $O(N^{-1/4}\sqrt{m\log N})$ and revealing the prime itself still has TV at least $1/4$ in the phase-free test. For square $t$ the weak-prediction extraction also applies to this prime-center distribution. Knowing the prime discriminant, when $\ell\equiv1\bmod4$, is compatible with both bounds: it does not supply an independent root of $\ell$ at the original modulus.