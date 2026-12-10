---
id: compact-shimura-curve-odd-walk-factoring
title: Two fixed cubics on the compact Shimura curve X^35/W_35 separate factors by odd closed walks
kind: theorem
status: proved
quantifier: "all odd distinct-prime semiprimes N = rs coprime to 210 with (-35/N) = -1 (r inert and s split in Q(sqrt(-35)))"
assumes: []
depends_on: ["fixed-hecke-path-nullstellensatz-factoring"]
superseded_by: null
tags: ["Shimura-curves","quaternionic-multiplication","Nullstellensatz","Ramanujan-graphs","factoring"]
---

On the compact Atkin–Lehner quotient $X^{35}/W_{35}\cong\mathbb P^1$, [Tu, Lemmas 22–23](https://msp.org/pjm/2014/269-2/pjm-v269-n2-p14-p.pdf#page=26) gives the degree-$2$ Hecke correspondence $X^{35}_0(2)/W_{35}\rightrightarrows X^{35}/W_{35}$ by the two **fixed cubic rational maps** $f(z)$ and $f(-z)$, where
$$f(z)=\frac{-2(z-1)(z^2-6z+25)}{z^3+3z^2+11z+25},$$
with CM point $\infty$ of discriminant $-35$ and good reduction outside $\{2,5,7\}$ (numerator/denominator resultant $-2^{14}5^4$, intermediate elliptic model $y^2=x^3+4x^2+144x+80$ of discriminant $-2^{12}5^3 7^3$).

For every odd distinct-prime semiprime $N=rs$ coprime to $210$ with $(-35/N)=-1$ ($r$ inert and $s$ split in $K=\mathbb Q(\sqrt{-35})$, $n=\operatorname{bitlength}(N)$), put $k=12(n+1)+1$ (odd). The projective $k$-step closed-walk system at $\infty$ ($B(z_1)=B(-z_k)=0$, $f(-z_i)=f(z_{i+1})$) has:
- **No geometric solution** over $\mathbb C$ or $\overline{\mathbb F}_s$: at split $s$, the abelian surface is ordinary with QM centralizer $K$; since $2$ is inert in $K$, every degree-$2$ QM Hecke step changes the parity of the $2$-conductor distance while $W_{35}$ preserves it, forbidding any odd closed walk;
- **A geometric solution** over $\overline{\mathbb F}_r$: at inert $r$, the supersingular locus is the $3$-regular Brandt graph of definite discriminant $35r$ (all stabilizer weights $1$, vertex count $\varphi(35r)/12=2(r-1)$); the Jacquet–Langlands Ramanujan bound $|\lambda|\le 2\sqrt 2$ on $T_2$ gives $(2\sqrt 2/3)^k < 1/(2(r-1))$ at $k=12(n+1)+1$, guaranteeing an odd closed walk from $\infty$ to $\infty$.

Consequently the leading-coefficient norm of the iterated bidegree-$(3,3)$ correspondence has gcd $r$ with $N$ at length $k=12(n+1)+1$, and the saturated path ideal modulo $N$ has constant ideal $(r)$. Evaluating that scalar in polynomial time remains open.

[Full proof](../log/2026-12-09-shimura-varieties-attack.md#4-two-cubics-on-the-compact-curve-x35); [Sage/PARI verification extracting 19 from 209 and 23 from 253 at length 5](../checks/shimura_varieties_attack.py).
