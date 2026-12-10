---
id: signed-square-amplitude-flat-spectrum
title: The signed square-root predictor has a public flat Fourier spectrum and an explicit sparse-score obstruction
kind: lemma
status: proved
quantifier: "all products N of two distinct odd primes, every bounded residue score"
assumes: []
depends_on: []
superseded_by: null
tags: [gauss-sums, salie, fourier, square-roots, quantum-measurement]
---

Put $e_N(x)=\exp(2\pi i x/N)$ and $L(y)=\sum_{z^2=y\bmod N}e_N(z)$. This is real by global negation. At a unit square $y$ the target conditional mean for [[one-pad-dilation-reveals-mixed-root]] is $L(y)/4$. On the whole ring its normalized additive Fourier coefficients are
\[
 \widehat L(t)=\begin{cases}N^{-1/2}\epsilon_N\big(\tfrac{-t}{N}\big)e_N(\overline{4t}),& (t,N)=1,\\0,&(t,N)>1,\end{cases}
\]
where $\epsilon_N=1$ for $N=1\bmod4$ and $i$ for $N=3\bmod4$. Indeed the sum is $N^{-1}\sum_z e_N(z-tz^2)$. If a prime divides $t$ its local linear sum vanishes. Otherwise complete the square and use the classical odd-modulus quadratic Gauss sum. All nonzero coefficients have exactly the same modulus and each phase is efficiently computable without the factors. This identity is the classical Salié transform, not a new Gauss-sum evaluation. Keeping any $B$ of its Fourier coefficients preserves at most $B/\varphi(N)$ of the full-ring squared norm; this does not in itself bound nonlinear reconstruction at a given input.

More directly, let $b$ be real and bounded by one on the public ring. For $N=rs$,
\[
 \left|\mathbb E_{k\in(\mathbb Z/N)^\times} b(k^2)\cos(2\pi k/N)\right|
 \le \frac{\|\widehat b\|_1}{(\sqrt r-1)(\sqrt s-1)}.
\]
Expand $b$ additively. At each prime the local sum of $e_p(ak^2+dk)$ over nonzero $k$ has $d\ne0$ and magnitude at most $\sqrt p+1$: include then subtract $k=0$. Multiply and normalize by $(r-1)(s-1)$. In particular a bounded score supported on $B$ additive Fourier modes in the frequency domain has correlation $O(\sqrt{B/N})$ if both primes grow, by Cauchy–Schwarz and Parseval. There is no hypothesis about how the public modes or coefficients were chosen. Clipping the resulting score to its sign need not preserve sparsity; the analytic bound does not dispose of that candidate.

**Quantum interpretation.** The QFT of a state with coefficient $\epsilon_N(-t/N)e_N(\overline{4t})/\sqrt{\varphi(N)}$ on units (zero elsewhere), using the positive-exponent transform, has coefficient $L(y)/\sqrt{\varphi(N)}$ at $y$. The Fourier input is preparable without the factors: start uniform, flag and postselect units (probability $\varphi(N)/N>1/2$) and apply the public phases. Efficient approximate QFT and rotations suffice to implement the experiment to inverse-polynomial precision. A computational-basis measurement returns probabilities proportional to **$L(y)^2$**, not its sign at a prescribed $y$. Independently, factor-free classical training examples for the *signed* target are trivial to generate: draw $k$ and return $(k^2,\cos(2\pi k/N))$. Learning an efficiently evaluable predictor from them is not trivial. No equality between classical point evaluation and quantum output sampling is asserted.

[Exact flatness at unit and nonunit frequencies, sparse-score controls and a held-out clipped inverse-transform experiment](../checks/signed_square_amplitude.py). No efficient method extracting an inverse-polynomial correlation at assigned squares is known from this calculation.

**The clipped low-frequency experiment also admits a proof.** If the retained modes are $\{\pm u,\ldots,\pm Mu\}$ or a subset, with $u$ a unit, their real sum as a function of $uy/N$ is a real trigonometric polynomial of degree at most $M$. If it is nonzero it has at most $2M$ zeros on the circle (multiply by $e^{2\pi iM\theta}$). Its threshold at zero, with either fixed tie convention, is therefore a union of $O(M+1)$ cyclic intervals in that coordinate, including singleton tangencies. Each interval has normalized Fourier $\ell^1$ norm $O(1+\log N)$ by the geometric series. The dilation only permutes frequencies. The correlation bound above is thus $O((M+1)(1+\log N)/[(\sqrt r-1)(\sqrt s-1)])$, *after* clipping, for arbitrary fitted coefficients and any chosen unit slope. A constant polynomial has the same bound. The exact bound applies to the first band tested in the control, and rules out this approximation with a polylogarithmic band on growing balanced inputs. It does not rule out nonlinear operations on widely separated bands.
