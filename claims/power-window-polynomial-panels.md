---
id: power-window-polynomial-panels
title: Even generator-adapted polynomial residue measurements lose the exponent-window signal on typical balanced semiprimes
kind: obstruction
status: proved
quantifier: "every distinct odd semiprime N=pq, unit g, adjacent exponent intervals of equal width, and list of residue polynomials of degree below both primes"
assumes: []
depends_on: []
superseded_by: null
tags: [modular-powers, character-sums, nonlinear-statistics, factoring, discrepancy]
---

Let $N=pq$ with $p<q$, and $r=\operatorname{ord}_N(g)$. At an actual residue $y$ a test computes any list $P_1(y),\ldots,P_k(y)$ modulo $N$, each of degree at most $d< p$, $d\ge1$. It applies a bounded function $\Phi$ on $(\mathbb Z/N)^k$ whose normalized additive Fourier coefficients have $\ell^1$ sum $B$. **The polynomials, outer function and interval origin may be chosen knowing $g$, any training data, and even the factors.** The absolute gap of the test between two adjacent exponent intervals of length $H$ is at most
\[
 \frac{2B}{H}\max\{d^2\sqrt N(1+\log r),\ q\}.
\]
In particular this holds for the raw high-bit/interval of a polynomial of the residue ($B=O(\log N)$), and for a box in any fixed number of such readings ($B=O(\log N)^k$). Coefficients may include arbitrarily high known powers of the generator; $d$ counts degree in the **unknown residue**. This does not cover arbitrary postprocessing of all its bits. In contrast to [[power-window-linear-dimension]], the polynomial functions themselves need not come from a generator-independent low-dimensional space of scores.

Consider one Fourier term, $e_N(P(y))$ for the corresponding linear combination $P$ with its frequency coefficients absorbed. If both reductions are constant the gap is zero. If just one is constant, along the orbit this phase has period at most the other prime minus one. Complete blocks of that period cancel in the difference; the gap is at most $2(q-1)/H$.

Otherwise its restriction to both primes has positive degree at most $d$. Each multiplicative Fourier coefficient of the orbit word $x\mapsto e_N(P(g^x))$ has magnitude at most $d^2\sqrt N/r$. In fact every character of the cyclic subgroup extends to $(\mathbb Z/N)^\times$. By orthogonality over all extensions, the **unnormalized** sum over the subgroup against that character is the average of the complete twisted sums over all these extensions. Under CRT each complete sum factors into local mixed sums $\sum_{z\ne0}\xi(z) e_s(cP(z))$, $s=p,q$, with $c\ne0$. Each has magnitude at most $d\sqrt{s}$. For nontrivial $\xi$, this is [Katz, *Estimates for mixed character sums*, Theorem 1.1](https://web.math.princeton.edu/~nmk/charsum15.pdf), with one variable and multiplicative polynomial $z$; its zero is simple, and the positive additive degree is prime to the characteristic. For the trivial twist the ordinary additive Weil bound is $(\deg(P)-1)\sqrt{s}$ on the full line; deleting zero costs at most one. The normalization on the original orbit is $1/r$, not $1/\varphi(N)$. Summing the geometric-progression weights of the two exponent intervals over nonzero harmonics costs at most $2(r/H)(1+\log r)$. This proves the displayed bound on one term; sum with weights of total magnitude $B$. Randomization over such tests with uniform bounds preserves it.

**Typical balanced inputs, without prime-pattern assumptions.** Choose distinct primes in $[X,2X]$ uniformly and a uniform unit base, with $H\ge r/R$. For any $D\ge2$, except on a set of probability $O(\log^2 X/D+\log^3 X/X)$, all three integers
\[
 \frac{p-1}{\operatorname{ord}_p(g)},\quad\frac{q-1}{\operatorname{ord}_q(g)},\quad\gcd(p-1,q-1)
\]
are at most $D$. For the first index, for each $b\mid p-1$ the chance it divides the index is $1/b$. Sum over $b>D$ and bound the number of candidate primes $p\equiv1\pmod b$ by $X/b+1$, dividing by $\gg X/\log X$ primes. This costs $O(\log X/D+\log^2 X/X)$. For the common divisor sum $(X/b+1)^2$ for $D<b\le2X$, then divide by the number of ordered distinct prime pairs. On the complement $r\ge(p-1)(q-1)/D^3$. For $d,B,R,1/\epsilon$ polynomial in $\log X$, take $D$ an arbitrarily large fixed power of $\log X$ to obtain negligible (smaller than every inverse polynomial in $\log X$) probability of a gap $\ge\epsilon$. Restricting the sampled bases to Shor-separating bases costs at most a factor two. The finite bound is unconditional and per base; this density argument is not a worst-case theorem about the orders on every modulus.

[Finite primitive and imprimitive frequencies, mixed-character and actual trained-window controls](../checks/power_window_score_geometry.py). The structure left open includes succinct high-degree powering of the unknown residue, large joint Fourier norm, and factoring-specific auxiliary registers tied to the hidden exponent.
