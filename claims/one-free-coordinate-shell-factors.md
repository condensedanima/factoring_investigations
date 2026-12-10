---
id: one-free-coordinate-shell-factors
title: One unconstrained axis in a five-variable diagonal shell can encode semiprime factoring
kind: theorem
status: proved
quantifier: "every product N=pq of two distinct odd primes, without a balance or congruence assumption"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, quadratic-forms, sampling, four-squares]
---

For $N=pq$ put $D=N^2$. A uniform integral solution of
\[
 x^2+D(y_1^2+y_2^2+y_3^2+y_4^2)=4D^2+1
\]
produces a proper factor by $\gcd(x-1,N)$ with probability at least $1/[20(1+\log(4D+1))]$. In particular an expected polynomial-time uniform sampler on these **five-dimensional** diagonal shells would factor all odd semiprimes in expected polynomial time. A single solution is insufficient: $(1,2N,0,0,0)$ is public.

Indeed $x^2\equiv1\pmod D$ gives four classes, by the two signs at each odd prime power. For each class an even representative in $[-D,D]$ makes the residual $n=(4D^2+1-x^2)/D$ odd and at least $3D$, giving $r_4(n)=8\sigma(n)\ge24D$ completions. Each class has at most five representatives in $[-2D,2D]$, no residual is zero, and every residual has at most $8(4D+1)(1+\log(4D+1))$ representations by Jacobi and the harmonic bound on $\sigma$. The two mixed classes supply the claimed probability. Testing the gcd never requires a promised lower bound on the practical success rate.

Equivalently prescribe four ordinary-square coordinates to be multiples of $N$. There is a second version with four unrestricted unit coordinates but a *quadratic* prefix condition: at target $4N^2+1$, require $x^2\equiv1\pmod N$. The same count uses the four classes modulo $N$, even representatives of absolute value at most $N$ and odd residuals at least $3N^2$. Giving one linear residue class beforehand would be different: it selects a class rather than sampling all four. [[diagonal-shell-four-unrestricted-coordinates]] handles specified linear prefix classes, not either factoring experiment. This comparison makes no claim at two or three unrestricted axes.

[Derivation](../log/2026-12-08-many-square-sampler.md#congruences-that-recover-a-factor). [Small mixed-root control](../checks/many_square_sampler.py).
