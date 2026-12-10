# Exact Gauss minima in the selectable reciprocal row

Use the parameters of the [selectable row](2026-12-07-selectable-reciprocal-rows.md). Suppose setup has returned a row rather than a divisor. Let $F$ be the set of primes at which the word negates $m+2$, put $s=\prod_{\ell\in F}\ell$, and write $d=rs$. For every sufficiently large input, the output at this word is exactly

$$e=d^2,\qquad w=\pm d\pmod N.$$

The sign is the global choice of sign of the shortest vector. This holds simultaneously for all the words and all the allowed shifts. Across words even the square-root comparison after dividing by the known rational square gives only a global sign. The integer labels are distinct within a row by unique factorization of $s$.

## The short line

Write $\theta^2=D$, and identify $x+y\theta$ with the point $(x,\sqrt D\,y)$ when measuring Euclidean length. Consider

$$\lambda=\frac{(r+km-k\theta)(m+2+\theta)}r=X+Y\theta,
\quad X=m+2+\frac{k(a+2m)}r,\quad Y=1-\frac{2k}r.$$

Its field norm is $M=bc$. At $N$, reduction $\rho$ means $\theta\mapsto0$; then $\rho(\lambda)=z$, since $h=m+ka/r\equiv m(1+km/r)\pmod N$. The denominator $r$ is a unit at $N$.

The vector $d\lambda$ belongs to the word lattice. Modulo $b$ evaluate $r\lambda$ at $\theta=-h$: the first factor becomes $r+k(m+h)=rb$. At $c/S$ and each unflipped prime the second factor vanishes. At a flipped prime $\ell$, $s$ already vanishes. Also $X>\sqrt D$ and $1/3\le Y\le1/2$, so

$$\frac{\|\lambda\|^2}{M}=\frac{X^2+DY^2}{X^2-DY^2}<\frac53.$$

The scaled lattice has determinant $M\sqrt D$. Since $d\le rS=N^{1/16+o(1)}$, we have $\|d\lambda\|^2<(5/3)d^2M<M\sqrt D$ eventually. Any lattice vector independent of $d\lambda$ spans at least one lattice determinant with it, hence is strictly longer.

A collinear lattice vector is $q\lambda$ for $q\in\mathbb Q$. Its norm divided by $M$ is the integer $q^2$, so $q\in\mathbb Z$. Its $\theta$ coefficient forces $r\mid q$ because $(r,r-2k)=1$. At a flipped $\ell$, evaluating $\lambda$ at $\theta=m+2$ gives $2(m+2)(r-2k)/r\equiv 2\pmod\ell$. Thus $\ell\mid q$ at each flip. This proves that the only shortest vectors are $\pm d\lambda$. Their labels and roots follow by norm and reduction at $N$. In particular, $(e,N)=1$ by the pretests at $3S$.

## The ideals in a word

Work in $O=\mathbb Z[\theta]$. For $v^2\equiv D\pmod j$, write $I(j,v)=(j,v+\theta)$, the lattice $x\equiv vy\pmod j$. Let $R=I(r,u)$ and $P_\ell=I(\ell,1)$. These ideals lie over split primes prime to the discriminant. Set $L_F=R\prod_{\ell\in F}\bar P_\ell$, so $L_F\bar L_F=(d)$. Then the full word ideal and the residual ideal of its minimum $\beta_F$ are

$$I_F=(\lambda)\frac{L_F^2}{(d)},\qquad J_F=(\beta_F)I_F^{-1}=\bar L_F^2.$$

To see the first identity, put $\lambda_b=(r+km-k\theta)/r$. We have $(h+\theta)/\lambda_b=m+\theta$ and $b/\lambda_b=\bar\lambda_b$. Hence $r\lambda_b^{-1}I(b,h)$ has integer basis $r(m+\theta),\ r+k(m+\theta)$. Both vanish at $\theta=-u\pmod{r^2}$ by the choice of $m$, and the basis has index $r^2$. The evaluation ideal $I(r^2,u)$ is $R^2$: use $(u+\theta)^2=2u(u+\theta)+(D-u^2)$, $r^2\mid D-u^2$ and $(2u,r)=1$. On the other block $I(c,m+2)=(m+2+\theta)$. Each flip replaces $P_\ell$ by $\bar P_\ell$, multiplying by $\bar P_\ell^2/(\ell)$. CRT on the coprime blocks now proves the identity, without a coprimality assumption on $b$ or $c$ with the conductor. The formula for $J_F$ follows from $\beta_F=\pm d\lambda$.

For fixed $N,D,S,r$, resampling $m,k$ merely replaces $\lambda$ in this description; the modular mask changes by exactly the residue of that scalar ratio. The ideals $J_F$ do not change. For example $J_FJ_G=J_{F\cap G}J_{F\cup G}$ is an equality of ideals whose roots also agree up to global sign. No independent row masks enter this relation.

## Which ambiguity could split

For clarity take $N$ squarefree. A principal relation among the squares above amounts to an ideal $A$ supported at the known split primes with $A/\bar A$ principal. Suppose we independently obtain a generator $\delta$ of norm $+1$. If $A=(\eta)$ already, its supplied generator $\eta/\bar\eta$ has residue $1$ at every $p\mid N$, since $\eta$ is a unit there. Another generator can differ by a norm-one unit, whose signs the planted relation does not give.

For a general such $\delta$, write $\delta=\eta/\bar\eta$ by taking $\eta=1+\delta$, or $\eta=\theta$ for $\delta=-1$. Now $T=A/(\eta)$ satisfies $T=\bar T$. At each $p\mid N$ the local order is a ramified DVR with uniformizer $\theta$, because $p$ is odd and $v_p(D)=1$. Writing $\eta=\theta^j u_p$ with $u_p$ a local unit gives

$$\rho(\delta)\equiv(-1)^j=(-1)^{v_{\mathfrak p}(T)}\pmod p.$$

Here conjugation is trivial on the residue field and $A$ is a local unit ideal. Thus a proper $\gcd(\rho(\delta)-1,N)$ needs different parities at the **original** primes of $N$. Ramified support confined to the multiplier, with even valuations at every original prime, gives no split. An independently obtained ambiguous relation or unit with mixed signs would suffice; the square ideals and their explicit scalar transports do not supply one.

## Early exits and scope

On balanced semiprimes $N=pq$, the small setup integers $3S,\mu$ have no original prime factor for large $N$. For each fixed admissible $k$, a uniform shift has at most six values of $j$ that can trigger the early gcd tests: modulo either original prime the only bad classes of $m$ are $0,-2,-r/k$, by $a\equiv m^2$, $h\equiv m(1+km/r)$, $b\equiv(1+km/r)^2$, and $c\equiv(m+2)^2$. The step $Q$ is invertible at both original primes, and $H=\lceil N^{1/32}\rceil<\min(p,q)$. The stated acceptance-or-factor probability $\gg n^{-2}$ bounds the eventual early-factor probability by $O(n^2/H)$ per completed setup. Any fixed polynomial number of these uniform setups still has negligible probability of a split by the specified gcds and root comparisons on balanced inputs.

The short-line proof uses the prescribed orientations on $b,c/S$ and the prescribed range of $k$. It does not analyze reversing just one of those two blocks, reducing longer vectors, or finding a separate relation among the split-prime classes. The numerical condition that suffices for the obstruction is $d^2\|\lambda\|^2/M<\sqrt D$.
