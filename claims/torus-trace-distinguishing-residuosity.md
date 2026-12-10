---
id: torus-trace-distinguishing-residuosity
title: Distinguishing tagged trace samples on semiprimes is equivalent to quadratic residuosity
kind: theorem
status: proved
quantifier: "every N=rb with distinct odd primes, every prescribed D of negative Jacobi symbol, any m>=1 and known distinguishing advantage delta>0"
assumes: []
depends_on: [torus-prefix-jacobi-projector]
superseded_by: null
tags: [quadratic-residuosity, quadratic-tori, distributional-reduction, conductor]
---

Fix $N,D$ as above. Let $r$ be the prime where $D$ is a square and $b$ the other prime. Let $P_+$ be the **tagged** trace law from the one-generator prefix in [[torus-prefix-jacobi-projector]] with $c=1$. The reference law $Q$ draws $S$ uniformly modulo $N$ and outputs the sign $J(S+2)$, or a fair sign if this is zero. Both laws are exactly classically samplable from $N,D$. Discarding the tag gives the sampler of [[classical-torus-trace-conductor-sampler]] and the ordinary uniform law, respectively.

Suppose a bit-valued classical algorithm on $m$ independent samples distinguishes $P_+^m$ from $Q^m$ with acceptance-probability gap at least $\delta$. Given its code, time polynomial in $\log N,m,1/\delta$ and its cost suffices to decide quadratic residuosity for **every** unit of this same modulus with bounded error. Conversely a quadratic-residuosity decision oracle on Jacobi-positive units gives a one-sample distinguisher of advantage $(r-1)/(2r)$, without reading the tag. No distributional assumption on $N$ is involved.

**Two accessible laws.** For a chosen unit $c$, sample from the tori with parameters $c$ and $cD$, using a fresh fair coin before each rejection trial as in the prefix theorem. Write $\epsilon=(c/r)$. The resulting law $P_\epsilon$ depends only on this sign. Its marginal numerator is $1+\epsilon\chi_r(s^2-4)$, and its signed numerator is $J(s+2)+\epsilon J(s-a)$, where $a=2\bmod r$, $a=-2\bmod b$. Their common denominator is $b(r-\epsilon)$. As a result the following identity holds for the **joint law**, including both outputs at each endpoint:

$$Q=\frac{r-1}{2r}P_+ + \frac{r+1}{2r}P_-.$$

Indeed the two terms with $\epsilon$ cancel while the constant and $J(s+2)$ terms remain. The algorithm never needs the weights.

**From arbitrary tests to decisions.** Turn the $m$-sample algorithm into a randomized single-sample test $T$ by choosing a position $j$ uniformly, filling earlier positions independently from $P_+$ and later ones from $Q$, and inserting the challenge at $j$. Telescoping gives $|\mathbb E_{P_+}T-\mathbb E_QT|\ge\delta/m$. By the mixture identity, $|\mathbb E_{P_+}T-\mathbb E_{P_-}T|\ge\delta/m$. For the given $c$, compare independent empirical means of $T$ on $P_+$ and on the publicly samplable $P_{(c/r)}$. The gap is either zero or at least $\delta/m$. Accuracy $\delta/(8m)$ for each mean suffices, at $O((m/\delta)^2\log(1/\beta))$ test calls for error probability $\beta$. This computes $(c/r)$. If $J(c)=-1$ the input is already a nonsquare; if $J(c)=1$ the two local symbols agree, so this decides residuosity. Truncating the geometric sampling loops at a polynomial cutoff preserves bounded error.

**From decisions to a test.** For a unit $w$, replace $w$ by $wD$ if $J(w)=-1$. The result has positive Jacobi symbol and is a square iff $(w/r)=1$. Apply this to $w=s^2-4$ and accept iff $\chi_r(w)\ne-1$. If $w=0\bmod N$ accept. A proper gcd already gives $r,b$ and their orientation is determined by $D$. Every sample from $P_+$ passes. Under $Q$ the excluded fraction is exactly $(r-1)/(2r)$ by the local trace-fiber count. The test works on the untagged law too, so the equivalence holds for either observation model. The same proof does not apply to a test that receives the sampler's private coins along with its output.

**Which part was nonlinear?** Where $s^2-4$ is a unit, the public map $u=(s-2)/(s+2)$ has inverse $s=2(1+u)/(1-u)$ and $\chi_r(s^2-4)=\chi_r(u)$. On a torus seed with $s^2-4$ a unit this is exactly $u=E(y/x)^2$. Thus on the regular chart the trace family and quadratic cosets differ by a fractional linear change of coordinate. The signed-mixture argument above handles the remaining residues exactly. This result concerns distinguishing ordinary samples. It neither evaluates the pooled Fourier intensity nor reduces classical factoring to quadratic residuosity.

[Exhaustive small-modulus signed mixture, both orientations, branch points and multi-sample hybrid checks](../checks/torus_prefix_projection.py).
