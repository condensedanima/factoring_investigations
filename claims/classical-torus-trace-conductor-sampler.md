---
id: classical-torus-trace-conductor-sampler
title: A classical sampler cancels one local trace distribution without knowing either prime
kind: theorem
status: proved
quantifier: "all distinct odd primes r,b with N=rb and any unit D split at r and inert at b"
assumes: []
depends_on: [jacobi-twisted-torus-trace]
superseded_by: null
tags: [quadratic-tori, sampling, hidden-period, Fourier-sampling, quadratic-twists]
---

Let $(D/N)=-1$. Write $r$ for the prime factor at which $D$ is a square, $b$ for the other, and $\chi_r=(\cdot/r)$. From only $N,D$ there is an **exact classical sampler**, in expected polynomial bit time, of

$$\Pr[S=s]=\frac{1+\chi_r(s^2-4)}{b(r-1)},\qquad s\bmod N.$$

The density on the additive domain has least period $r$ and total variation distance $(r-1)/(2r)$ from uniform. No evaluation of an exponential sum is assumed. The theorem supplies random outputs, not pointwise density queries or a Fourier measurement.

**Sampler.** Draw $x,y\bmod N$ and one fair coin uniformly and independently. On heads require both $x,y$ to be units and output $x+x^{-1}$. On tails require $v=x^2-Dy^2$ to be a unit and output $2(x^2+Dy^2)/v$. Otherwise retry. Both formulas use only public arithmetic. The dummy $y$ on heads must pass its unit test: the two component distributions must be mixed by *unnormalized fiber counts*, not by a fair coin between already normalized group samples. Heads alone gives per-trial success at least $(8/15)^2/2$.

**Law.** Every ordinary unit on heads is represented by $\varphi(N)$ accepted pairs. On tails the pairs give all units $z=x+y\sqrt D$ in the quadratic algebra. Each projective class has exactly $\varphi(N)$ representatives. The output is the trace of $z/\bar z$. Put $d=s^2-4$. The ordinary local fiber size at $\ell$ is $1+\chi_\ell(d)$; the quadratic algebra gives $1+(D/\ell)\chi_\ell(d)$ by [[jacobi-twisted-torus-trace]], including $d=0$. Adding the two CRT products leaves $2(1+\chi_r(d))$. Since the split trace has $r-1$ inputs in total, normalization proves the displayed law. At $r$ exactly $(r-1)/2$ residues are excluded (the two endpoints have weight one and the $(r-3)/2$ double fibers weight two). Each supported residue has probability at least $1/[b(r-1)]>1/N$. The total variation equals the uniform mass of the excluded residues. The local profile is nonconstant, and $r$ is prime, which gives its exact period.

**Why this is not yet factoring.** There is an elementary baseline even without trace arithmetic: $D^j x^2\bmod N$ for uniform $x\bmod N$ and a fair bit $j$ has mass $(1+\chi_r(s))/N$. The same $+$/$-$ cancellation removes the $b$ coordinate. The trace construction realizes the nonlinear profile $\chi_r(s^2-4)$, not the first samplable hidden-prime period. For either distribution every empirical Fourier statistic $e_N(kS)$ at a **unit** $k$ has expectation zero: $S\bmod b$ is exactly uniform independently of $S\bmod r$. This is different from the constant-scale [pooled intensity](salie-torus-proper-conductor.md) at unit frequencies.

A coherent state $\sum_s\sqrt{\Pr[S=s]}|s\rangle$ *would* split $N$ with one additive QFT and probability at least $1/3$. It is constant across the $b$-coordinate, so frequencies are multiples of $b$. The zero frequency has probability at most the support fraction $(r+1)/(2r)\le2/3$ by Cauchy–Schwarz. Every other supported frequency gives $b$ by a gcd. Reversibly running the classical sampler while retaining its seeds yields a purification, not this state. This argument imposes no lower bound on all classical uses of the samples. [Exhaustive raw-coin and Fourier-state checks](../checks/torus_trace_distribution.py).