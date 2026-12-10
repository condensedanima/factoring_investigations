---
id: short-square-fiber-fourier-pooling
title: Additive Fourier interference washes out on pooling short square fibers, but not at a retained center
kind: theorem
status: proved
quantifier: "every odd semiprime with two distinct prime factors, every unit square t and every nonempty set of eligible centers in the window"
assumes: []
depends_on: [square-root-window-modular-square-sampling]
superseded_by: null
tags: [quantum-simulation, fourier-sampling, small-modular-squares]
---

Let $N=pq$, $H=\lfloor\sqrt N\rfloor$, and choose $a$ uniformly from $L$ eligible odd unit centers in $[1,H]$. At this **measured** center retain the state $\tfrac12\sum_{r^2=ta}|r\rangle$. Measure an arbitrary public class $c=f(a,r)$ with at most $m$ values, apply arbitrary diagonal phases to the surviving terms, take the additive Fourier transform modulo $N$ and measure $k$. Only $(c,k)$ is reported. Compared to the classical law which draws a uniform rooted pair, reports its class and chooses $k$ **independently uniformly**, total variation is at most

$$\frac12\sqrt{\frac mL\left(\frac54+\frac{H}{2p}+\frac{H}{2q}\right)}.$$

An approximate pair sampler adds its own total variation error $\delta$. For all eligible odd units, [[square-root-window-modular-square-sampling]] gives an actual expected-polynomial-time sampler and $L\asymp H$; evaluating $f$ must of course be efficient for that runtime claim. On balanced semiprimes the extra error is $O(\sqrt m\,N^{-1/4})$. If the full $a$ is retained and all phases are zero, independent uniform $k$ instead has distance **at least $1/4$** even for one center. The upper bound does not simulate coherence *between* centers, nor does the lower bound exclude a different simulator.

**Proof.** Set $D_c(k)=N\Pr(c,k)$ and $P_c=\Pr(c)$. The Fourier expansion of $D_c$ is obtained by expanding $(4L)^{-1}\sum_a|\sum_{r^2=ta, f(a,r)=c}z_{a,r} e^{2\pi i kr/N}|^2$ with $|z_{a,r}|=1$. Its constant term is $P_c$. Classify nonzero differences by the unique nonidentity root $u$ of $1$ for which the ordered pair is $(r,ur)$. Each type has total absolute coefficient mass at most $P_c$ since it supplies at most one ordered pair per starting root in class $c$. The three supports are disjoint: units, nonzero multiples of $p$, and nonzero multiples of $q$.

For $u=-1$ the difference determines $r$ and $a$, so the coefficient is at most $1/(4L)$. For $u=-1\bmod p$, $+1\bmod q$, it determines $r\bmod p$ and therefore $a\bmod p$. At most $1+H/p$ centers can contribute, with at most two ordered pairs per center. The coefficient is bounded by $(1+H/p)/(2L)$; interchange the primes for the third type. Parseval bounds $\mathbb E_k|D_c(k)-P_c|^2$ by $P_c/L$ times the parenthesis in the displayed bound. Apply Cauchy–Schwarz over frequencies and then classes, $\sum_c\sqrt{P_c}\le\sqrt m$.

For a fixed retained $a$ and phases one, select a mixed $u$ and a root $s$ of $ta$. The nonzero difference $(1-u)s$ occurs exactly twice among ordered pairs in the fiber: $(s,us)$ and $(-us,-s)$. The Fourier coefficient of the conditional density at that difference is $1/2$, versus zero for uniform. The difference between expectations of a function of modulus one is at most twice total variation. Conditioning on $a$ and averaging proves the lower bound.

[Exact finite checks of coefficient supports, Parseval bound and full-center obstruction](../checks/short_square_fourier_pooling.py). [Research note](../log/2026-12-05-small-square-applications.md) also gives a distinct, open prediction target on the retained centers.