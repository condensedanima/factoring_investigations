---
id: weak-short-log-phase-predictor
title: Inverse-polynomial overlap with a modular-power Fourier state suffices for semiprime factoring
kind: lemma
status: proved
quantifier: "all distinct odd semiprimes, randomized polynomial time relative to an evaluable bounded predictor with the stated average overlap on injective windows"
assumes: []
depends_on: [short-log-one-qubit-coherences, quadratic-work-register-erasure]
superseded_by: null
tags: [Ekerå-Håstad, Kitaev, Fourier-sampling, spectral-filter, weak-prediction]
---

Use $H(j,z)=A^{-1/2}\sum_{a<A} e_A(ja)e_N(sg^a+vg^{2a})$, $z=(s,v)$, $A$ a power of two. It is the amplitude, in uniform-measure normalization, of the product QFT of the efficiently preparable quantum graph state $A^{-1/2}\sum_{a<A}|a,g^a,g^{2a}\rangle$. The second work coordinate is reversible public arithmetic. In particular, measuring this state samples $|H(j,z)|^2/(AN^2)$; it does **not** provide the phase of $H$.

**Hypothesis.** In polynomial time on public $(N,g,A,j,z)$ evaluate a deterministic $F(j,z)$ with $|F|\le1$. For each dyadic $A$ with $2A\le\operatorname{ord}(g)$ assume

$$|\langle F,H\rangle|=|\mathbb E_{j,z}\overline{F(j,z)}H(j,z)|\ge\eta,$$

where $j,z$ are independent uniform and a known $1/\eta=\operatorname{poly}(\log N)$. Accuracy is required only on the useful windows/bases in the proof. **No accuracy guarantee at any individual $j$, no amplitude estimates, and no target $x$ in the predictor.** Then there is a randomized classical polynomial-time splitting reduction for all distinct odd semiprimes. In particular a sign predictor with that *weighted* correlation with $\Re H$ works. Unweighted sign accuracy is not asserted to suffice. The target is nonvacuous: on an injective window [[quadratic-work-register-erasure]] gives $\mathbb E|H|^2=1$, $\mathbb E|H|^4\le4$, hence the bounded phase of $H$ has overlap $\mathbb E|H|\ge1/2$ by interpolation. We have no efficient weak predictor.

**Build an almost-invariant vector.** Take $K=\lceil16/\eta^2\rceil$ and a power of two $L\ge64K/\eta^2$ less than twice that bound. As in [[short-log-one-qubit-coherences]], $d=(p+q-2)/2$, $E=(N-1)/2$ and $g^E=g^d$. For the scale $2A\le d<4A$, partition this range into public buckets of width $A/L$ if $A\ge L$, otherwise test all the $O(L)$ candidates directly. Set $x=g^{E-c}$ at a bucket's left endpoint $c\le E$. All scales and buckets are polynomial in number. In the correct bucket $u=d-c\ge0$, $Ku<A$, and with probability at least $1/(1+\log_2 N)$ a random unit has order $r\ge q-1>d$, so $A+Ku<2A\le r$. Handle very small $d$ directly.

Write $z_y=(sy,vy^2)$ and define the proof-only unitary $T f(j,z)=e_A(ju) f(j,z_x)$. Its unknown scalar phase is **not** queried. If $0\le h<K$, the vector $T^h H$ is exactly the same sum as $H$ with indices $[0,A)$ replaced by $[hu,A+hu)$. Distinct terms in the union are orthogonal (already in the linear seed). Thus $\|T^hH-H\|_2^2=2hu/A$. Set $P=K^{-1}\sum_{h<K}T^h$, the rectangular phase-estimation filter whose squared response is a Fejér kernel. By unitarity $\|P^*H-H\|_2\le\sqrt{2K/L}\le\eta/4$. Since $\|H\|=1$ and $\|F\|\le1$, $\|PF\|\ge|\langle F,P^*H\rangle|\ge3\eta/4$.

**Read the frequency, without applying $T$.** Expand

$$\|PF\|^2=\|F\|^2/K+(2/K^2)\sum_{h=1}^{K-1}(K-h)\Re\langle F,T^h F\rangle.$$

The diagonal term is at most $\eta^2/16$ and the total off-diagonal weight is below one. Some $1\le h<K$ therefore has $\Re\langle F,T^h F\rangle\ge\eta^2/4$. At this $h$, for a random seed $z$ the bounded **public** function $Q_{h,z}(j)=\overline{F(j,z)}F(j,z_{x^h})$ on $\mathbb Z/A$ has a Fourier coefficient at $-hu\bmod A$ of magnitude at least $\eta^2/8$ with probability at least $\eta^2/8$: its mean over $z$ has real part at least $\eta^2/4$. Run the classical [Akavia–Goldwasser–Safra learning theorem](../papers/akavia-goldwasser-safra.md) at each $h$ and polynomially many independent seeds. It makes chosen queries to $F$; its guarantee here uses only the global average overlap. Negate each listed label modulo $A$. As $hu<A$, try division by $h$ over the integers, then check the candidate $d'=c+u'$ against the factor discriminant. All wrong-window answers can be discarded by verification. Ordinary inverse-polynomial numerical errors with slack in the thresholds do not change the reduction.

**Interpretation.** The quantum ingredient being adapted is coherent translation on *the same* Fourier graph state and accumulation of its controlled powers, not the last gcd in order finding. Classical evaluation of $F$ permits estimating a translated autocorrelation without preparing that state. The Fejér argument makes weak overlap enough; it does not turn measured random labels into chosen labels. [[short-log-quadratic-test-obstruction]] rules out a natural family of candidate predictors. [Toy calculation](../checks/short_log_phase_filter.py).