---
id: one-pad-dilation-reveals-mixed-root
title: A heavy primitive checksum harmonic reveals the mixed square root after a second Fourier transform
kind: theorem
status: proved
quantifier: "all distinct odd primes N=rs (at least 5 for the scalar tag sampler); every nonzero harmonic of a fixed one-pad score"
assumes: []
depends_on: [scalar-hidden-prime-checksum, additive-window-fourier-factor-extraction]
superseded_by: null
tags: [factoring, fourier-learning, dilations, square-roots, checksum]
---

Use a single uniform unit $k$ and its public side packet $K$ from [[scalar-hidden-prime-checksum]], or just $K=k^2$ with no tags at all. The distinct primes of $N$ are $r,s$; in the tagged case $r$ is the selected prime. Let $T(K,c)\in[0,1]$ be a repeatable randomized score, $F(x)=\mathbb E_{k,K}T(K,x+k)$. If $|\widehat F(j)|\ge\tau$ for **any** $j\ne0$, a classical algorithm with chosen calls to $T$ splits $N$ in randomized time polynomial in $\log N,1/\tau$ and the score and sampling costs. The frequency is not supplied. In particular it may be a *unit*, for which taking its gcd gives nothing. The theorem does not infer a heavy coefficient from a total diffuse Fourier energy promise.

**Why a unit frequency helps.** Write $e_N(u)=\exp(2\pi i u/N)$, $U=(\mathbb Z/N)^\times$, $h=(1\bmod r,-1\bmod s)$. The algorithm does not know $h$. Two properties of the sampler are used: $(k,K)$ and $(hk,K)$ have exactly the same law, and for each $v\in U$, $(vk,v\cdot K)$ has the original law. Here $v\cdot k^2=v^2 k^2$; for tags multiply $(a,W)$ by $v$ and keep $\gamma$ fixed. In the scalar sampler the first property is precisely the inactive-sign symmetry, including all the tags. It holds also for untagged squares.

Use the known-clock learner of [[additive-window-fourier-factor-extraction]] on $F$ to list its heavy frequencies; its queries are made by sampling fresh $k,K$. Try each index. A nonunit nonzero index splits immediately. For a unit candidate $j$ draw a *fresh* packet $K$, privately retaining the planted $k$. On a new additive query clock $v\in\mathbb Z/N$ give the learner access to
\[
  B_{K,j}(v)=1_{v\in U}\,\mathbb E_{c\bmod N} T(v\cdot K,c)\,e_N(-jc).
\]
This is bounded and sample-evaluable. With $\widehat f(a)=\mathbb E_z f(z)e_N(-az)$, the transform of the checksum identity is $\widehat F(j)=\mathbb E_{k,K}\widehat T_K(j)e_N(jk)$. By scale invariance, and then inactive-sign symmetry,
\[
 \mathbb E_{k,K}\widehat B_{K,j}(-jk)
 =\frac{|U|}{N}\widehat F(j)
 =\mathbb E_{k,K}\widehat B_{K,j}(-jhk).
\]
The middle quantity has modulus at least $|U|\tau/N$. Since each coefficient is bounded by one and $|U|/N>1/2$ for distinct odd primes, a fresh packet has probability at least $\tau/4$ that the **other** coefficient has magnitude at least $\tau/4$. Complex scores are handled by applying the learner to real and imaginary parts and including both frequency signs. Some part has coefficient of magnitude at least half the complex magnitude. Use a smaller constant threshold to allow sampling error; the learner's weight threshold is the square of its magnitude threshold. Enumerate each returned $a$, set $w=-a/j\bmod N$, check $w^2=k^2$, then take $\gcd(w-k,N)$. The frequency $-jhk$ gives exactly $r$. Repetition amplifies the success probability. This needs no selected-prime frequency in the *first* transform, no estimate of $r$ and no test capable of inverting a discrete logarithm.

**One explicit public frequency, no orientation tags.** Fix any public unit $j$, even $j=1$. A bounded $b(K)$ correlated on uniform units with $\cos(2\pi jk/N)$ by $\eta$ already suffices: the same argument applied to $v\mapsto1_U(v)b(v^2K)$ directly lists the mixed root (equivalently use $T(K,c)=(1+b(K)\cos(2\pi jc/N))/2$). With the factors the best signed correlation is exactly $A_r A_s$, where $A_p=(p-1)^{-1}\sum_{z=1}^{p-1}|\cos(2\pi z/p)|$. Indeed the conditional mean of $e_N(jk)$ over the four roots of $K$ is the product of the two real local cosines, so use the sign of that product. Independence gives the formula; $A_r A_s\to4/\pi^2$ as both primes grow. This is a Rabin hard-core type criterion, not a factoring algorithm or a priority claim. A good public score for it remains unknown. It is a **signed amplitude** criterion: the corresponding Born intensity discards the sign.

For comparison with [[compact-checksum-random-window]], choose $j$ the smallest power of two at least $N/(4H)$ for $1\le H\le N/4$. It is always a unit, and the signed window multiplier has magnitude at least $2/\pi$ because $jH/N\in[1/4,1/2)$. For $t$ untagged pads the analogous fully informed score uses the product of their individual signs and has $F(x)=1/2+(A_r A_s)^t\cos(2\pi jx/N)/2$. The only nonconstant frequencies are $\pm j$: **neither exposes a factor by its gcd**, despite a constant-times-$(A_r A_s)^t$ random-origin RMS. Thus logarithmically many pads are necessary in scale for a *score-independent energy bound* suppressing every primitive signal below $\epsilon$. This is not a computational lower bound. For one pad exactly this example is covered by the second readout above. On the other hand [[one-pad-fixed-window-false-positive]] separates the specified short windows nearly perfectly without a heavy frequency. These hypotheses must not be interchanged.

[Direct signed-amplitude, primitive vs nonprimitive and mixed-root extraction controls](../checks/one_pad_mixed_fourier.py).

On the **public** clock one can instead take $H=\lfloor N/4\rfloor$ and a single *specified* origin zero, still with no tags. Any adjacent-window gap $\epsilon$ then forces some nonzero coefficient of magnitude $\gg\epsilon/(1+\log N)$: the sum of absolute two-window multipliers is $O((N/H)(1+\log N))$ by the elementary geometric series. The second transform above therefore factors. The factor-aware sign score at $j=1$ has gap $(A_r A_s/2)(4/\pi+O(1/N))$, tending to $8/\pi^3$. This fixed-origin statement is about width proportional to **$N$**, not $\sqrt N$. For an exact formula for the resulting signed amplitude and a tested computational candidate see [[signed-square-amplitude-flat-spectrum]].
