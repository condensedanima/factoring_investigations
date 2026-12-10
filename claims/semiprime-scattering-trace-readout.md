---
id: semiprime-scattering-trace-readout
title: One low-height scattering trace determines the two prime factors
kind: theorem
status: proved
quantifier: "odd distinct-prime semiprimes N; normalized standard scattering for Gamma_0(N)"
assumes: []
depends_on: []
superseded_by: null
tags: ["factoring","Eisenstein-series","scattering"]
---

Let $\Phi_N(s)$ be the width-normalized scattering matrix and $\phi_1$ the level-one entry. Put
$$D_N(s)=\frac{(p-1)(q-1)}{(p^{2s}-1)(q^{2s}-1)}.$$
The $\infty\infty$ entry is $\phi_1(s)D_N(s)$ and the trace is four times this entry. Finding $D_N(i/\log N)$ to sufficiently many $O(\log N)$ bits of precision is equivalent to factoring under polynomial-bit-time reductions. The theorem does not give an evaluator for the composite-level entry from $N$.

Averaging the primitive Eisenstein sum over one period gives $\sqrt\pi\Gamma(s-1/2)/\Gamma(s)$ times $\sum_{N\mid c}\varphi(c)c^{-2s}$; divide by the unrestricted sum and use Euler factors to get $D_N$. For the whole matrix, the leading-term map of $E_1(Bz,s)$ at cusp $1/f$ has entry $(\gcd(f,B)^2/B)^s$ before the width gauge $(N/f)^{-s}$. Invert its transpose and apply the level-one functional equation. The resulting matrix, in tensor divisor order, is $\phi_1D_N\bigotimes_{r=p,q}\left(\begin{smallmatrix}1&-a_r\\-a_r&1\end{smallmatrix}\right)$ with $a_r=(r-r^{2s})/(r^s(r-1))$. In particular $\det\Phi_N=\phi_1^4\prod_{r=p,q}((r^{2-2s}-1)/(r^{2s}-1))^2$. These expressions initially follow in the convergence half-plane and then by meromorphic continuation.

For precision let $L=\log N$, $\Delta=\log(q/p)$. The phase-corrected modulus at $s=i/L$ is
$$R(\Delta)=\frac{N+1-2\sqrt N\cosh(\Delta/2)}{2(\cos(\Delta/L)-\cos1)}=\frac{\sqrt N L}{2}\frac{\int_\Delta^L\sinh(x/2)\,dx}{\int_\Delta^L\sin(x/L)\,dx}.$$
The ratio is the weighted mean of the strictly increasing $f(x)=\sinh(x/2)/\sin(x/L)$. On $0\le x\le L$, $f'(x)\ge Lx/24$ by writing $f=(L/2)[\sinh(x/2)/(x/2)][(x/L)/\sin(x/L)]$ and using the positive series for the first factor and monotonicity of the second. For $\Delta\le L-2\log2$, at least half the weight is on the upper half of the interval, where $x\ge\Delta+\log2$, so the mean exceeds $f(\Delta)$ by $\gg L$. Differentiating the weighted mean gives $R'(\Delta)\gg\sqrt N\Delta$. Thus absolute error $N^{-C}$ for a sufficiently large fixed $C$ gives inverse-polynomial-in-$N$ error in $\Delta$ (integrate the derivative, including at 0); bisection and rounding $p=\sqrt N e^{-\Delta/2}$ suffice. Arithmetic on this range needs $O(\log N)$ precision bits. A two-query check is $e^{-itL}D_N(it)/(2D_N(2it))=\cos(tL)+\cos(t\Delta)$ at $t=1/L$.

[Source](../log/2026-12-09-gamma0-scattering-analytic.md#1-the-full-4times-4-scattering-matrix); [matrix controls](../checks/gamma0_scattering_analytic.py) and [conditioning controls](../checks/gamma0_scattering_transfer.py).
