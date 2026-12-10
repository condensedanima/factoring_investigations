---
id: shor-first-informative-coin
title: One noisy next bit after a uniform Shor prefix contains an order harmonic of constant size
kind: theorem
status: proved
quantifier: "every odd N>1 and unit a; every nontrivial odd orbit order; both clocks and all dyadic window sizes can be tried publicly"
assumes: []
depends_on: []
superseded_by: null
tags: [Shor, online-simulation, phase-estimation, classical-sampling, heavy-Fourier]
---

There is a public menu of $O(\log N)$ ordinary dyadic order-finding circuits on modular multiplication, with at most a three-position clock added. At a good entry the output consists of an exactly uniform string $X$ and one noisy bit $B$. If a uniform classical procedure given the entry and $X$ agrees with an independent $B$ drawn conditionally on that same $X$ with probability $1/2+\eta$ or more, it yields a verified order multiple in time polynomial in $\log N,1/\eta$ (known lower bound). The promise is on uniform $X$ at one good entry, not pointwise. A procedure with this guarantee for every base gives randomized polynomial-time factoring. No predictor is assumed to have been built. A black box supplying independent *pairs* $(X,B)$ is a different interface.

**The physical circuit.** Put $n=\operatorname{bitlength}(N)$, $b=a^{2^n}\bmod N$, and $r=\operatorname{ord}_N(b)$, which is odd. If $b=1$ there is no unknown odd order. Otherwise choose $s=1$ or $3$. The reversible permutation on residues and a clock sends $(z,c)$ to $(b^{[c=s-1]}z,(c+1)\bmod s)$. Its $t$-th power multiplies $z$ by $b^{\lfloor(c+t)/s\rfloor}$, so controlled powers are efficient. The orbit through $(1,0)$ has order $R=sr$, *even if $3\mid r$*. Use the ordinary [Shor circuit](../papers/shor.md) at length $Q=2H$, $H$ a power of two. One menu entry satisfies $H<R\le3H/2$: write $r/h\in(1,2)$ for dyadic $h$; if $r/h\le3/2$, take $(1,h)$, else take $(3,4h)$. Thus $\alpha=1-R/Q\in[1/4,1/2)$; trying powers through $3N$ suffices.

After the orbit register is discarded, the probability of index $y$ is $Q^{-2}\sum_{u,v<Q}[R\mid u-v]e_Q((u-v)y)$, with $e_Q(z)=\exp(2\pi iz/Q)$ and $u,v\ge0$. Only lags $0,\pm R$ occur. Hence
$$P(y)=Q^{-1}\bigl(1+2\alpha\cos(2\pi R y/Q)\bigr).$$
Write $Y=X+HB$, $0\le X<H$. The oddness of $R$ makes the two cosine terms at $X$ and $X+H$ cancel. **A classical simulator can generate every bit of $X$ exactly as independent fair bits.** The remaining conditional sign has mean $f(x)=2\alpha\cos(2\pi R x/Q)$. These are the low output bits followed by the high bit, not a claim that replacing the low measurements by coin flips prepares the conditional quantum work state. Two independent true signs at the same random prefix agree with probability $1/2+\alpha^2\ge9/16$, since the half-grid cosine has mean square $1/2$.

In fact the fair **joint** sampler already has $d_{TV}(P,\mathrm{Unif})=(2\alpha/Q)\cot(\pi/Q)<1/\pi<1/3$: multiply frequencies by odd $R$ and sum the absolute cosines on the dyadic grid. Yet it has *zero* conditional prediction advantage. Thus merely improving a constant-error sampler or demonstrating that the output has two rows does not automatically feed the decoder below.

**Turning a noisy online simulator into a factor.** If the simulator sign has mean $g(x)\in[-1,1]$, put $G(y)=(-1)^{\lfloor y/H\rfloor}g(y\bmod H)$. The excess agreement is exactly $\alpha\Re\widehat G(R)$ in the normalized Fourier transform on $\mathbb Z/Q$. Thus $|\widehat G(R)|\ge2\eta$. The [Akavia–Goldwasser–Safra learning theorem](../papers/akavia-goldwasser-safra.md) applies; on this dyadic domain the following elementary algorithm suffices. For $M\mid Q$ dyadic and residue $c\bmod M$, orthogonality gives
$$\sum_{k\equiv c\ (M)}|\widehat G(k)|^2=\mathbb E_{y,j}G(y+jQ/M)\overline{G(y)}e^{-2\pi i cj/M},$$
where $y,j$ are independent uniform modulo $Q,M$. Estimate the real part by bounded samples using fresh simulator coins at both inputs, even when the inputs coincide. Split surviving buckets into their two children; keep estimated mass $\ge2\eta^2$. With accuracy $\eta^2$ all buckets containing $R$ survive and at most $1/\eta^2$ survive per level by Parseval. Cap the list accordingly on measurement failure; Hoeffding and a union bound give polynomial cost and arbitrarily small failure probability. Both arguments fed to the predictor are individually uniform, but **the decoder chooses their relative displacement**. Unrelated passive samples do not supply these tests. At singletons try both frequency signs, divide by $s$ when integral and verify $b^{k/s}=1$ on positive candidates. A verified multiple of the odd order gives an order multiple for $a$ after multiplication by $2^n$. Standard repeated squaring and gcd split when local 2-heights differ, which occurs for at least half the uniform unit bases on an odd non-prime-power; primality, perfect powers and recursion handle the other cases.

**Two explicit simulation attempts.** A plug-in odd guess $S$ returning mean $\cos(2\pi Sx/Q)$ has *exactly zero* excess unless $S\equiv\pm R\bmod Q$, by half-grid orthogonality. Even numerical error two is fatal except for a sign alias. For a direct path estimator, pick an even $u$ and odd $v$ uniformly in the exponent window. The statistic $H\,[V^u(1,0)=V^v(1,0)]\cos(2\pi(u-v)x/Q)$ has exactly the desired mean. But only $Q-R$ of the $H^2$ pairs collide, a probability $2\alpha/H$. Independent path sampling almost always returns zero on long orbits. This is a cost calculation for the specified simulator, not a lower bound on arithmetic algorithms.

[Standalone checks against the actual modular permutation and a direct QFT](../checks/shor_informative_coin.py). For the weaker passive sampling model see [[shor-passive-short-tail]].
