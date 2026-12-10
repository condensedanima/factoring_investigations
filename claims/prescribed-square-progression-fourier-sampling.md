---
id: prescribed-square-progression-fourier-sampling
title: Long-progression Fourier readouts at a prescribed square without a root witness
kind: theorem
status: proved
quantifier: "each prescribed unit square at every distinct odd-prime semiprime, every unit stride and modulation"
assumes: []
depends_on: []
superseded_by: null
tags: [classical-simulation, Fourier-sampling, Coppersmith, modular-squares]
---

Let $R=\{x:x^2=a\pmod N\}$ with $a$ an externally prescribed unit square and $N=pq$ as above (distinct odd primes). For computable phases $|z(x)|=1$ put

$$M(k)=\tfrac14\sum_{x\in R}z(x)e_N(kx),\qquad D(k)=4|M(k)|^2.$$

For unit stride $d$, starting index $k_0$, modulation $v$, length $1\le L\le N$ and additive error $\epsilon$, define $P(F)=L^{-1}\sum_{j<L} F(k_0+dj)e_N(-vj)$, $j=0,\ldots,L-1$. **No root is supplied.** There are algorithms for $P(M)$ in time polynomial in $\log N,1/\epsilon,1+N^{1/2}/L$, and for $P(D)$ in time polynomial in $\log N,1/\epsilon,1+N^{2/3}/L$ (plus phase-evaluation costs). If one root is supplied the exponent $2/3$ can be replaced by $1/2$. The approximation is of the *normalized mean on the selected progression*, even if its uniform probability is exponentially small. This differs from the global bounded tests of [[prescribed-square-fourier-readouts]].

Write $U_L(t)=L^{-1}\sum_{j<L}e_N(jt)$; it satisfies $|U_L(t)|\le\min(1,N/(2L|t|_N))$ for nonzero centered distance $|t|_N$. In $P(M)$ each root $s$ gives the term $z(s)e_N(k_0s)U_L(ds-v)/4$. Keep only $x=ds$ with $|x-v|_N\le T=\lceil 4N/(L\epsilon)\rceil$. They are precisely the roots in the arc of the **monic quadratic** $x^2-d^2a\pmod N$. The combined omission is at most $N/(2LT)$.

For $P(D)$ the difference $h=s-s'$ contributes the kernel $U_L(dh-v)$ times $z(s)\overline{z(s')}e_N(k_0h)/4$. The diagonal contribution is known for every $v$. With $x=dh$, every off-diagonal difference satisfies the **monic cubic**

$$x(x^2-4d^2a)=0\pmod N.$$

At each prime the roots have either equal or opposite signs. This cubic requires no root of $a$. List its roots in the same arc. A nonzero nonunit on that list factors $N$, whereupon all four roots and the entire mean are computable. For a unit on the list put $h=x/d$; its unique possible ordered pair is $(h/2,-h/2)$. Check $(h/2)^2=a$ before evaluating the phases. These tests suffice even if the list contains extra candidates. When a root $w$ is available, replace the cubic by the quadratics $x^2-4d^2a$ and $x(x\pm2dw)$: a mixed difference is zero at one prime and opposite with local value $\pm2dw$ at the other. There are twelve off-diagonal ordered pairs of weight $1/4$, so the total truncation error is at most $3N/(2LT)$. At a nonzero frequency the geometric-series denominator has magnitude $\gg 1/N$; $O(\log N+\log(1/\epsilon))$ guard bits suffice with modular phase arguments.

**Root listing with the needed endpoint.** For a monic polynomial of fixed degree $e=2$ or $3$, subdivide the arc into $O(1+T/N^{1/e})$ translated integer intervals of radius $X=\lfloor N^{1/e}/8\rfloor$ (bounded $N$ by enumeration). Cap an arc of length exceeding $N$ at a complete residue system. In each interval lift the translated monic polynomial to $f(y)\in\mathbb Z[y]$. This fixed-fraction endpoint follows from [Coppersmith's univariate construction](https://doi.org/10.1007/s001459900030): take the $m e$ coefficient rows $N^{m-1-j} y^i f(y)^j$, $0\le j<m$, $0\le i<e$, scaling column $k$ by $X^k$. Set $t=me$. The triangular determinant is $N^{t(m-1)/2}X^{t(t-1)/2}$. LLL supplies a nonzero row of Euclidean norm at most $2^{(t-1)/4}N^{(m-1)/2}X^{(t-1)/2}$. Choose $m\ge2$ with $t^2 2^{t-1}X^{2(t-1)}<N^{2(m-1)}$, possible with $m=O(\log N)$ since $X\le N^{1/e}/8$. Unscale the row to a polynomial $g$. At a root $|y|\le X$, $N^{m-1}\mid g(y)$ while $|g(y)|\le\sqrt t\,\|\mathrm{row}\|_2<N^{m-1}$. Isolate the integer roots of $g$ and verify the original congruence. The dimension and the entry bit lengths are polynomial in $\log N$. This proves the three time bounds without a root oracle.

**Sampling a long-cell readout.** Given an efficient partition into progressions of unit stride where the cell of a proposed point can be described efficiently, draw a uniform $k$ and compute the mean of $D$ on its cell with $v=0$. Accept with its clipped estimate in $[0,4]$ divided by four. The true average acceptance is $1/4$; a uniform absolute error $\xi<1/2$ in the means gives at most $\xi/(1-\xi)$ TV error after normalization. Thus *at every prescribed center without a witness* one can jointly sample the index modulo any public $m_0\le N^{1/3}\operatorname{poly}(\log N)$ coprime to $N$, to inverse-polynomial TV accuracy. Its cells have length $\lfloor N/m_0\rfloor$ or $\lceil N/m_0\rceil$. A nontrivial gcd with $m_0<N$ instead reveals the factors. Ordinary consecutive bins with minimum length $N^{2/3}/\operatorname{poly}(\log N)$ also qualify; merge a short leftover bin or account for its mass separately. On balanced inputs $p\asymp q$, and with $v=0$, mixed frequencies have $|dh|_N\ge p$. Their entire contribution to a cell mean is $O(N/(Lp))$ by the same bound. Thus on that promise $L\gg N/(p\epsilon)$ suffices to ignore them and keep only the one quadratic for opposite pairs, even without a root. These algorithms do not sample an exact Fourier word or estimate $M(k)$ at a chosen $k$ in polynomial time.

[Quadratic endpoint and reciprocal-coordinate construction](../log/2026-12-06-metaplectic-reciprocity.md); [quadratic fixtures](../checks/2026-12-06-metaplectic-reciprocity.py); [no-witness cubic arc and phased progression fixtures](../checks/prescribed_cubic_progression.py).

On balanced products, [[weighted-square-fourier-progression]] improves the witness-free density exponent from $2/3$ to $5/8$ for arbitrary modulation by using unequal multiplicities at the two unknown primes. The earlier bound still applies without balance.
