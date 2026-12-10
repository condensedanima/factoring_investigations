---
id: pooled-torus-reciprocal-quotient-obstruction
title: Short quotients of completed quadratic phase sums cannot hide the pooled torus tone
kind: obstruction
status: proved
quantifier: "distinct primes r,b>=7, N=rb, every public negative-Jacobi parameter, at most sqrt(N)/100 listed numerator and denominator terms"
assumes: []
depends_on: [salie-torus-proper-conductor]
superseded_by: null
tags: [quadratic-tori, Salie-sums, approximation, Kloosterman-sums]
---

By [[salie-torus-proper-conductor]] the pooled intensity on units is $F=2+e_N(ft)+e_N(-ft)$, $f=4\bmod r$, $f=0\bmod b$. Suppose $A(t)/B(t)$, $B$ nonzero on units, approximates $F$ with uniform absolute error at most $1/2$. Allow $m\le\sqrt N/100$ listed terms in total, each $uJ(t)^e e_N(at+c/t)$ with fixed complex $u$ and $e=0,1$. Then pairwise differences of publicly available labels give a proper factor. Test the linear slopes of all terms together with $a\pm4$ for the denominator slopes, and separately test the inverse slopes $c$. Distinct labels here and below mean distinct modulo $N$.

Here is the norm argument; [full proof, resultant variant and quadratic-kernel application](../log/2026-12-04-pooled-intensity-arithmetic.md). In one fixed $(c,e)$ class, strip its unit-modulus prefactor from the residual $A-BF$. Each distinct monomial has frequency $a+kf$, $k=0,\pm1$. View it as an edge $(a,a+4k)$. In the absence of a splitting label gcd, distinct left endpoint labels stay distinct modulo $b$ and distinct right endpoint labels stay distinct modulo $r$. Thus all edges have distinct full frequencies. Parseval on all scales counts the coefficient square sum. Removing the multiples of $r$ subtracts $1/r$ times the sum of squared row sums over left labels, and removing the multiples of $b$ subtracts the analogous right-label term divided by $b$ (with nonnegative correction at zero). At most three edges meet either label. The unit-scale residual norm squared, normalized by $1/N$, is therefore at least $1-3/r-3/b$ times the coefficient square sum within that class.

Between different classes each pair of terms has inner product at most $4/\sqrt N$ in absolute value. Distinct inverse slopes have unit difference, so at each prime apply the twisted Kloosterman bound $2\sqrt p$ or, for zero linear slope, an ordinary Gauss bound. Equal inverse slopes in distinct classes leave a nontrivial quadratic character at both primes. If $s\le3m$ is the number of residual terms, the sum of off-class errors costs at most $4(s-1)/\sqrt N$ times the full coefficient square sum. For $B$ the analogous upper bound is $1+4(m-1)/\sqrt N$. In the residual the two copies of every denominator coefficient at $k=\pm1$ cannot be canceled within their class, so uniform error squared is at least

$$\frac{2(1-3/r-3/b-4(s-1)/\sqrt N)}{1+4(m-1)/\sqrt N}>1/4.$$

The last inequality uses $r,b\ge7$ distinct, hence $1-3/r-3/b\ge23/77$. This contradicts the proposed approximation. For ordinary Laurent quotients ($c=e=0$) no off-class error occurs and no term-count bound is needed, with squared error at least $2(1-3/r-3/b)$. The argument does not cover a short circuit whose expanded quotient has exponentially many terms, or an evaluator that varies its kernels with $t$. [Standalone checks](../checks/pooled_intensity_arithmetic.py).
