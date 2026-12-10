---
id: full-center-native-fourier-rounding
title: The full short-square center and all but the lowest Fourier digits can be sampled together
kind: theorem
status: audited
quantifier: "distinct odd primes N=pq, unit twist t, every bin width 1<=B<=N and fixed invertible affine frequency coordinate"
assumes: []
depends_on: [square-root-window-modular-square-sampling]
superseded_by: null
tags: [fourier-sampling, modular-squares, classical-simulation, incomplete-gauss-sums]
---

Put $p<q$, $n=\lceil\log_2(3N)\rceil$, $H=\lfloor\sqrt N\rfloor$. In the ideal experiment take $a$ uniformly from a nonempty set of $L$ eligible labels in $[1,H]$, so $ta$ is a unit square. On the four-root state $\frac12\sum_{x^2=ta}|x\rangle$ optionally measure a public tag $c=f(a,x)$ and apply unit phases $z_{a,c,x}$ before the additive Fourier measurement $K$. Keep the **whole** $a$ and $c$. Let $B\ge1$ be an integer. In the fixed affine coordinate $vK+j\bmod N$, $v$ a unit, report the bin containing that affine coordinate in a partition into at most $\lceil N/B\rceil$ cyclic intervals (in particular $\lfloor (vK+j\bmod N)/B\rfloor$). The partition and translation may depend on $a,c$; the slope $v$ does not. There is no bound on the number of tag values.

Given a joint sampler for $a$ and one root, within $\delta$ total variation of the uniform pairs, the following classical algorithm samples the reported record with error at most

$$\delta+O\!\left(\frac HL\left[\frac{\log(2B)}{B}+\frac{\sqrt q\,\log^2(2q)}H\right]\right).\tag{1}$$

The algorithm does not use $p,q$. Draw $(a,w)$, report $c=f(a,w)$. When $f(a,-w)\ne c$, draw $k$ uniformly. Otherwise draw it with density, relative to uniform,

$$1+\Re\{z_{a,c,w}\overline{z_{a,c,-w}}\,e_N(2wk)\},\qquad e_N(x)=\exp(2\pi i x/N).$$

The density lies in $[0,2]$ and has mean one, so rejection costs two proposals on average. Output the indicated bin. For polynomial-time use the tags, phases and bin map must be efficient; trigonometric probabilities can be evaluated to $b$ bits with $O(2^{-b})$ sampling error, or sampled by increasing precision with an independent uniform binary threshold when the evaluation cost is polynomial in precision. For the rest of the proof take ideal pairs; applying the same randomized map to approximate pairs costs at most $\delta$.

**Which modes are missing.** The joint density of $(c,k)$ at a fixed $a$ in the quantum experiment is

$$\frac14\sum_{x^2=y^2=ta\atop f(a,x)=f(a,y)=c}z_{a,c,x}\overline{z_{a,c,y}}\,e_N((x-y)k).$$

Averaging our algorithm over its uniform root includes exactly the diagonal and the $y=-x$ terms. Each remaining ordered pair agrees at one prime and has opposite signs at the other. For a difference of additive conductor $r\in\{p,q\}$ in the affine coordinate, write $(x-y)v^{-1}=(N/r)b\bmod N$, $b\ne0\bmod r$. Then

$$a=C_r b^2\pmod r,\qquad C_r=(vN/r)^2(4t)^{-1}\pmod r.$$

For each admissible $(a,b,r)$ there are at most two such ordered pairs: the opposite signs at $r$ are fixed by the difference, and the common root at the other prime has two choices. Summing over the reported tags costs nothing, because a pair survives in at most one tag. For one frequency the sum, over all bins, of the absolute geometric sums divided by $N$ is bounded by $g_r(b)=\min(1,2r/(B|b|_r))$, where $|b|_r$ is the least absolute residue. This uses both the trivial total length $N$ and the bound $1/|\sin(\pi b/r)|$ on each interval sum, including wrap-around. The translation affects only a phase.

**Count at the proper conductor.** For any interval $J\subset\mathbb F_r$,

$$\#\{(a,b):1\le a\le H,\ b\in J,\ a\equiv C_r b^2\pmod r\}=H|J|/r+O(\sqrt r\,\log^2(2r)).\tag{2}$$

Remove full blocks of $r$ from $[1,H]$. On the remaining interval $I$, expand both indicators in additive characters on $\mathbb F_r$. Terms of zero quadratic frequency give $|I||J|/r$. Every complete sum with nonzero quadratic frequency has magnitude $\sqrt r$ by completing the square and the quadratic Gauss identity. The normalized Fourier $\ell^1$ norm of each interval is $O(\log(2r))$ by the geometric sum bound. This proves (2), uniformly in the unit $C_r$ and both intervals. The main saving is at $r$, not $N$; a bound $O(\sqrt N)$ at the original modulus would be the size of the entire center window.

The nonzero superlevel sets of $g_r$ (with $b=0$ removed) are unions of at most two intervals. Integrate (2) over levels in $[0,1]$. The average of $g_r$ on $b\ne0$ with denominator $r$ is $O(\log(2B)/B)$ by summing the harmonic tail from $r/B$ to $r/2$ (also when $B>r$). Count **all** integers $a$ on the right; the eligible subset only decreases the bound on the nonnegative sum. Division by $L$ and summation over the two conductors proves (1).

**Accuracy and repetitions.** For the full odd-unit center set $L\asymp H$, by the Burgess count in [[square-root-window-modular-square-sampling]] (the three nonprincipal character terms only change signs for arbitrary $t$). The arithmetic remainder in (1) is $O(n^2/\sqrt p)$. Trial division up to $C n^4/\epsilon^2$ removes this term to accuracy $\epsilon$, with a sufficiently large absolute $C$: if it finds a prime, obtain the other, draw an eligible label by rejection from the odd window, compute its four roots, and sample its exact Fourier record from the bounded densities. Select $c$ by a uniform root. Given $a,c$, accept each independent uniform candidate $k$ with probability $|\sum_{x:f(a,x)=c}z_{a,c,x}e_N(kx)|^2/|\{x:f(a,x)=c\}|^2$. If trial division found no factor, (1) applies. For the all-center case, $B$ of order $\epsilon^{-1}\log(2/\epsilon)$ suffices up to absolute constants. Thus constant accuracy costs only a constant number of low binary digits; inverse-polynomial accuracy costs $O(\log n)$ of them. Taking a dyadic $B$ changes only a constant. If a proposed width exceeds $N$, one bin is exact. The unconditional pair sampler supplies its stated $\delta$ on square twists; for arbitrary unit twists and any fixed inverse-polynomial target use the separate Dirichlet-GRH sampler [[arbitrary-twist-square-window-dirichlet-grh]]. For prime-only centers that note has $H/L=O(n)$, giving the same $O(\log n)$ digit count at inverse-polynomial accuracy (with correspondingly higher trial bound or direct prime-label sampling if factored). For a polynomial sequence of fresh experiments, parameters chosen using only the already reported records, sum the uniform per-step errors by coupling. This is a joint **statistical** transcript simulator, even with exponentially many possible outputs per step.

**A boundary at exact integer frequencies.** Without phases or tag the excluded ordered pairs give Fourier coefficient $1/2$ at each mixed root difference for every center, so even this sign-pair sampler has TV distance at least $1/4$ at $B=1$. A related noise calculation rules out an arbitrarily fast decay of this discrepancy for all consecutive smoothing widths. If $U_B$ is uniform additive noise on $0,\ldots,B-1$, the same bound (1) holds for reporting the full noisy affine frequency: its Fourier multiplier has magnitude at most $g_r(b)$. With $P,S$ the ideal exact-frequency laws at any one such center, $(B+1)U_{B+1}-B U_B$ is a point mass. Consequently at least one of widths $B,B+1$ has $d_{\rm TV}(P*U_j,S*U_j)\ge1/[4(2B+1)]$. This lower bound concerns the specified simulator and noise, not all classical samplers. It does not assert an algorithm at $B=1$.

Unlike [[short-square-fiber-fourier-pooling]], the full center is revealed, and no balanced-prime assumption enters. [Finite phase, tag, affine, bin and noise checks](../checks/full_center_fourier_readouts.py).

Verified by the [independent rounding review](../log/2026-12-06-full-center-wave.md#review-record), treating the two rooted samplers as inputs with their respective precision guarantees.
