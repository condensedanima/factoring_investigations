---
id: inverse-leading-coefficient-class-sampler
title: Exact public sampling of reduced quadratic forms with probability proportional to the inverse leading coefficient
kind: theorem
status: proved
quantifier: "all odd squarefree N≥7 with N≡3 mod 4; expected polynomial bit complexity"
assumes: []
depends_on: []
superseded_by: null
tags: [quadratic-forms, CM, class-groups, constructive-sampling]
---

Given $N$ alone, one can sample the canonical positive reduced forms of discriminant $-N$ with exact mass $1/(aS)$ at $[a,b,c]$, where $S=\sum_{[a,b,c]}1/a$. Neither $S$, the class number, the factorization, nor a genus oracle is needed. In particular the principal class occurs with probability at least $1/(1+\lfloor\log_2\sqrt{N/3}\rfloor)^2$. Under uniform class sampling the probability would be $1/h(-N)$. This sampler does not restrict to a supplied genus.

Set $H=\lfloor\sqrt{N/3}\rfloor$, $t=1+\lfloor\log_2H\rfloor$. Choose one of the $t$ dyadic intervals $[2^i,2^{i+1})$ uniformly and use [Kalai's factored-integer sampler, Claims 2 and 3](https://www.microsoft.com/en-us/research/wp-content/uploads/2016/11/2003-Generating_Random_Factored_Numbers_Easily.pdf) to draw a uniform integer $u$ in it with its factorization, by rejection from $[1,2^{i+1}-1]$. Require $u\le H$ and retain it with probability $2^i/u$. The raw mass at $u$ is exactly $1/(tu)$. Take an independent $v$ the same way. Require $a=uv\le H$ and $\gcd(u,v)=1$.

Write $P(X)=X(X-1)+(N+1)/4$. For each prime power $\ell^j\parallel a$ pick one of the two roots of $P$ at a split prime according to whether the prime power came from $u$ or $v$, with a fixed ordering at $\ell$, then lift the simple root by Hensel. At 2 the two roots exist exactly for $-N\equiv1\pmod8$. Reject an inert prime. For a ramified prime allow only the first side and exponent one: the root at $\ell$ is unique and has no lift to $\ell^2$ because $-N$ has valuation one. The CRT root $z\bmod a$ determines the unique $b\in(-a,a]$ with $b=2z-1\bmod 2a$. Set $c=(b^2+N)/(4a)$ and accept exactly if $a\le c$ and $b\ge0$ whenever $a=c$. The form is primitive by squarefreeness. Conversely the middle coefficient of any canonical reduced form picks exactly these local orientations and reconstructs exactly one ordered pair $u,v$. This includes the principal form, both reduction ties and all ramified cases.

Each form has raw mass $1/(t^2 a)$. Thus acceptance is $S/t^2\ge1/t^2$ and rejection until success gives the stated normalized law. Known-prime root finding, Hensel lifts and CRT all cost expected polynomial bit time; Kalai's construction generates factorizations together with random integers rather than factoring submitted integers. [Executable sampler with exact coins, and exhaustive finite bijection controls](../checks/grh_mechanism_wave.py).

**Why this weight.** For a mixed semiprime $N=pq\equiv3\pmod4$, let $g$ be the nontrivial genus character and label $p\equiv1\pmod4$. Write $L_d=L(1,\chi_d)$. The [genus Chowla–Selberg formula](https://matwbn.icm.edu.pl/ksiazki/aa/aa73/aa7334.pdf#page=25) together with [Humphries, Proposition 6.3](https://arxiv.org/pdf/1705.05488v2#page=28) gives
\[
 \sum_{[a,b,c]}\frac{g([a,b,c])}{a}
 =\frac{6}{\pi^2}L_p L_{-q}+O_\eta(L_{-N}N^{-1/36+\eta}).
\]
The exact sampler theorem above does not need this asymptotic. It explains the choice of $1/a$: after normalization by $S\le t^2$, a proper-conductor sign has at least inverse-polynomial bias in a public distribution, even though the sampler does not label it. The [analytic derivation and precision](../papers/grh-mechanism-height-proposal.md) use the hyperbolic height $\sqrt N/(2a)$; after adding $\pi/12$ times the height, the logarithmic CM period has only logarithmic cusp growth and admits the per-genus equidistribution estimate. The [discovery note](../log/grh-proof-mechanism-wave.md) distinguishes this result from the much harder task of sampling the same tilted law restricted to a specified genus, which on these semiprimes would decide quadratic residuosity. No implication from the public sampler alone to a factorization is known.
