---
id: unfactored-index-hecke-sampler
title: Exact sampling of sublattices of a specified unfactored index
kind: theorem
status: proved
quantifier: "every index M >= 1 and every rank r >= 1, with uniform polynomial cost in r and log(2M)"
assumes: []
depends_on: []
superseded_by: null
tags: [Hecke, sublattices, exact-sampling, Hermite-normal-form]
---

Given $M,r$, a classical algorithm samples **exactly uniformly** from all index-$M$ sublattices of $\mathbb Z^r$ in expected time polynomial in $r,\log(2M)$, without a factorization of $M$. The same algorithm samples a term of the normalized full index-$M$ Hecke correspondence on an input lattice with a given basis. It does not compute the degree of that correspondence.

Use upper triangular **column** Hermite normal forms. For prescribed diagonal $d_1\cdots d_r=M$, entries strictly right of diagonal entry $d_i$ range independently over $[0,d_i)$, giving $\prod_i d_i^{r-i}$ matrices. For $i=2,\ldots,r$ sample independent $d_i\in[1,M]$ with probabilities proportional to $d_i^{-(i-1)}$. Restart unless their product divides $M$. Fill in $d_1$ by division and sample the entries as above. Since
\[
 \prod_i d_i^{r-i}=M^{r-1}\prod_{i=2}^r d_i^{-(i-1)},
\]
every individual HNF has the same probability.

There is no zeta oracle. Put $L=\operatorname{bitlen}(M)$. To draw with exponent $s\ge1$, choose $j$ uniformly in $\{0,\ldots,L-1\}$, set $h=2^j$ and choose $d$ uniformly in $[h,2h)$. For $d\le M$ accept with probability $h/d^s$ by an integer draw. The raw mass of $d$ is $1/(Ld^s)$; normalization thus takes at most $L$ trials in expectation. The outer test accepts at least when all sampled $d_i=1$, with probability at least $1/((1+\log M)\prod_{s\ge2}\zeta(s))$ for $r\ge2$. The product is finite since $\sum_{s\ge2}(\zeta(s)-1)=\sum_{j\ge2}1/(j(j-1))=1$. All integer draws need at most $O(r\log(2M))$ bits per uniform variate and expected constant rejection overhead. For $r=1$ return $(M)$. The matrix itself has polynomial output length.

For $r=2$ there is a useful **unnormalized** version. Take $L\ge\operatorname{bitlen}(M)$, make only *one* dyadic draw for $s=1$; keep it only if $d\mid M$, and choose $b$ uniformly in $[0,M/d)$. Each HNF $\left(\begin{smallmatrix}M/d&b\\0&d\end{smallmatrix}\right)$ then has raw mass exactly $1/(LM)$. This gives an equal-mass proposal across different indices after an explicit rescaling. It includes noncyclic quotients (e.g. the diagonal $(3,3)$ at index 9).

For $M=pq$ with different primes the all-ones tail chart ($d_2=\cdots=d_r=1$) contains $M^{r-1}$ of $(1+\cdots+p^{r-1})(1+\cdots+q^{r-1})$ sublattices. The count follows by independently choosing a hyperplane at each prime. Uniform on that single public chart is at total variation distance at most $1/p+1/q$ from the full law, **independently of the rank**: each local chart fraction is $(1-r_0^{-1})/(1-r_0^{-r})\ge1-r_0^{-1}$ for $r_0=p,q$. This is not a lower bound on processing an actual HNF arithmetically.

[Hu et al., §3 and Algorithm 1](https://doi.org/10.3390/e23111509) consider a determinant **bounded by** an input, not this fixed determinant. No priority claim. Used in [[uniform-integral-four-square-shell]]. [Implementation and controls](../checks/uniform_hecke_shell.py).
