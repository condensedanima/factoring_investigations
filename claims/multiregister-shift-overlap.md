---
id: multiregister-shift-overlap
title: One classical shift estimates Fourier tests on a modular work graph without enumerating its lifts
kind: lemma
status: proved
quantifier: "every finite product of cyclic registers, public work map, and classically samplable amplitude and Fourier proposals as specified"
assumes: []
depends_on: []
superseded_by: null
tags: [Fourier-sampling, Regev, Ekera-Hastad, classical-estimation, importance-sampling]
---

Let $D=\prod_{i=1}^d\mathbb Z/Q_i$ with a fixed box of integer representatives. Write $\chi_k(z)=\exp(2\pi i\sum k_i z_i/Q_i)$. Prepare $\sum_z\alpha(z)|z,G(z)\rangle$ with orthonormal labels of a public function $G$, then apply positive-sign QFTs to the index registers and read $Y$. Let $f$ be a real test with a public randomized representation

$$f(y)=c_0+\mathbb E[C\,\overline{\chi_K(y)}],\qquad |C|\le B.$$

The joint proposal for $(K,C)$ is sampled directly; it need not evaluate a marginal proposal density. For example, importance-sampling an explicitly computable Fourier spectrum with a samplable, evaluable majorant gives such a representation. Merely knowing a bound on the Fourier $\ell^1$ norm does **not** suffice. Suppose $p(z)=|\alpha(z)|^2$ can be sampled and relative amplitudes at two public inputs computed to the required precision. Then $\mathbb E f(Y)$ has a classical estimator with $O(B^2\epsilon^{-2}\log(2/\delta))$ trials for additive error $\epsilon$ at confidence $1-\delta$. A trial uses one index sample, one cyclic shift and two work evaluations. It has **no $2^d$ factor**. This concerns an observable, not sampling the joint distribution.

**The trial.** Sample $(k,C)$ and $t\sim p$. With a fair coin set $z=t$ or $t+k$ in $D$, and set $z'=z-k$. Thus $z$ has mass $(p(z)+p(z'))/2$. Define, on the sampled support,

$$W(z,z')=\frac{2\alpha(z)\overline{\alpha(z')}}{p(z)+p(z')},\qquad |W|\le1.$$

Use $\operatorname{Re}(CW)\,1_{G(z)=G(z')}$ plus the known real constant $c_0$ (take its real part if needed). Unseen zero/zero pairs may be assigned weight zero. Tracing out the work label gives exactly $\mathbb E[\overline{\chi_k(Y)}]=\sum_z\alpha(z)\overline{\alpha(z-k)}1_{G(z)=G(z-k)}$ by Fourier orthogonality. Multiplication by the mixed proposal cancels the denominator in $W$. The magnitude bound is the arithmetic-geometric mean inequality; apply Hoeffding. With approximations, a proposal TV error $O(\epsilon/B)$ and weighted-value additive error $O(\epsilon)$ per trial fit by halving the statistical error budget. The two representatives may wrap separately in every coordinate: use the actual $z,z'$ when evaluating $G$. For $G(z)=\prod_i a_i^{z_i}\bmod N$ equality tests the **integer** difference $z-z'$, not an arbitrary fixed lift of $k$.

**Explicit families.** For uniform exponents $W=1$. This includes the rectangular index registers in [Ekerå–Håstad](../papers/ekera-hastad.md). For [Regev, §3, (4)–(5)](../papers/regev.pdf#page=4) the ideal truncated Gaussian has $\alpha(z)\propto e^{-\pi\|z\|^2/R^2}$ on the centered box of side $D_0=O(\sqrt d R)$, bounded below by a constant multiple of $R$ in side length. Independently sample each coordinate uniformly on the interval and accept with probability $e^{-2\pi z_i^2/R^2}$. A subinterval of length $\asymp R$ has acceptance bounded below by a constant, so the expected trial count per coordinate is $O(D_0/R)$. Normalize neither $p$ nor $\alpha$: $W=1/\cosh(\pi(\|z\|^2-\|z'\|^2)/R^2)$. Computable widths and standard bit-precision exponential evaluations suffice (the argument is $O(d^2)$ here). Any error of a physical approximate preparation is separate from this ideal graph statement.

For an interval in $\mathbb Z/2^m$ one may choose uniformly among the DC singleton and the at most $m$ nonempty dyadic bands of distances from zero, then uniformly within the chosen band. The DC coefficient is at most one; each nonzero coefficient at distance $s$ has modulus $\le1/(2s)$, and its band contains at most $2^{1+\lfloor\log_2s\rfloor}$ residues. The coefficient divided by proposal mass therefore has modulus at most $m+1$, including DC. Pulling a character back along any publicly given homomorphism $D\to\mathbb Z/2^m$ and translating the test preserves the bound; no surjectivity is required. For a product of $h$ affine interval tests, independently sample their characters, add the pulled-back frequencies and multiply their coefficients. This costs $B\le\prod_{j=1}^h(m_j+1)$, even if shifted axes coincide or a frequency is zero. A strip therefore costs $O(m^2/\epsilon^2)$ trials for fixed confidence, independently of how many index registers it touches. A growing number of interval conditions need not be efficient.

General overlap simulation for computationally tractable states is prior work: [Van den Nest, Theorem 3](../papers/van-den-nest-overlap.md). The shift proposal here gives a pointwise bound usable for factor extraction in [[regev-sign-control-bias]]. Compare the one-register [[shor-affine-interval-estimator]]. [Direct multidimensional QFT and weighted-law checks](../checks/multiregister_work_contrast.py).