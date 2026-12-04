---
id: cubic-quadratic-block-threshold
title: Six hidden cubic frequencies and a square-root lower bound for fixed quadratic blocks
kind: obstruction
status: proved
quantifier: "all N=pq with p,q distinct primes greater than 3; explicitly described quadratic blocks of the form below with arbitrary twist-independent coefficients"
assumes: []
depends_on: [cubic-intensity-heavy-divisor-frequencies]
superseded_by: null
tags: [stationary-phase, cubic-interference, Gaussian-sums, Gram-matrix]
---

For the cubic intensity $D$ of [[cubic-intensity-heavy-divisor-frequencies]], remove the public part

$$D_0(t)=4+2\cos(2\pi(2t/N-4/N^2)).$$

The residual $R=D-D_0$ has four coefficients of modulus 2 at $\pm(u-1),\pm(u+1)$ and two of modulus 1 at $\pm2u$, where $u$ is a mixed CRT square root of one. These last frequencies are units but $\gcd(k-2,N)$ is proper at either. Thus $\|R\|_2^2=18$, $\|\widehat R\|_1=10$. An oracle with uniform-twist RMS error $\le\sqrt{18}-\epsilon$ has a coefficient of modulus at least $\epsilon/\sqrt6$ at one of the six: restrict the Fourier error to these coordinates and use the reverse triangle inequality. After clipping to $[0,16]$, [classical heavy-frequency recovery](../papers/akavia-goldwasser-safra.md) lists it; test both $\gcd(k,N)$ and $\gcd(k-2,N)$. At RMS exactly $\sqrt{18}$ the public $D_0$ qualifies. This sharpens the sufficiency interface, not the time to evaluate a qualifying oracle.

**Block model.** A block with $M=N^e$, $e\ge1$, is a complete sum over any number of variables $x\bmod M$ with phase

$$e_M\big(Q(x)+(M/N)[tL(x)+a t^2]\big),$$

where $Q$ is quadratic, $L$ affine. Allow arbitrary complex scalar weights independent of $t$. For a sum $f$ of $K$ such explicitly given blocks, polynomial preprocessing in their descriptions and $e\log N$ either factors $N$, or, when $K+2<\sqrt N$,

$$\mathbb E_t |D(t)-f(t)|^2\ \ge\ 18-\frac{100K}{N-(K+2)\sqrt N}.$$

In particular attaining RMS $\le4$ without exposing a factor requires $K>\sqrt N-52$. A squared modulus of a sum of $b$ blocks expands after preprocessing into at most $b^2$ atoms of the same type (up to scaling), so it needs $b=\Omega(N^{1/4})$ in that regime.

**Normal form.** Complete squares at unit pivots, pulling out a $t$-independent Gauss factor, preserving the displayed form. Gcd-test every candidate pivot against $N$. If only an off-diagonal coefficient is a unit, and the diagonals vanish modulo $N$, making the sum of those basis vectors a variable direction gives a unit diagonal. If no quadratic pivot survives, all remaining quadratic coefficients are divisible by $N$ (or one has already split $N$). At $e>1$, sum over the top base-$N$ digit of every variable: the result is zero unless every residual non-twist linear coefficient is divisible by $N$. The twist-linear coefficients are already divisible by $N$. If divisible, descend to $N^{e-1}$ retaining the constant phase/scalar separately. At $e=1$, linear sums impose affine congruences on $t$. A nonunit coefficient either exposes a factor or vanishes mod $N$. Thus the surviving normal forms are zero, scalar times $e_N(bt^2+ct)$, or a point mass. See [Cai–Chen–Lipton–Lu, Theorem 1.1, §3](../papers/cubic-exponential-sums.md) for factor-free quadratic elimination. No approximate sampling of $x$ is used.

**Projection bound.** Include in the dictionary the three public characters at $0,\pm2$, remove duplicates, and $L^2$-normalize. Gcd-test differences of distinct quadratic slopes and, for every linear frequency $c$, both $c$ and $c-2$. Absent a split, different atoms have mutual inner product at most $N^{-1/2}$ by the elementary Gauss formula, character orthogonality, or point evaluation. Each of the original atoms has correlation at most $10/\sqrt N$ with $R$ (zero for a remaining linear character), the three public atoms exactly zero. Gershgorin gives Gram least eigenvalue at least $1-(K+2)/\sqrt N$. Divide the squared correlation-vector norm by this eigenvalue to bound the squared norm of the projection of $R$ onto the dictionary. Subtraction from 18 proves the inequality; products/conjugates of normal forms are again normal forms up to scalar. This argument does not cover a changing quadratic form, e.g. phase $(t+a)x^2$, or nonlinear use of the block outputs.

[Finite check of public subtraction, residual norm, the six gcds and block normal forms](../checks/cubic_gaussian_blocks.py).