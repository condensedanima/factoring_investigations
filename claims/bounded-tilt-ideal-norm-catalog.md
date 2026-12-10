---
id: bounded-tilt-ideal-norm-catalog
title: Complete bounded-height norm search in one oriented quadratic ideal
kind: lemma
status: proved
quantifier: "every nonsquare integer D > 1, M >= 1 with specified h^2 = D mod M, integers K >= 1 and J >= 0"
assumes: []
depends_on: []
superseded_by: null
tags: [real-quadratic, norm, lattice, factoring]
---

Let $\theta=\sqrt D$, $I=\{x+y\theta:x\equiv hy\pmod M\}$ in $\mathbb Z[\theta]$. For $z=x+y\theta\ne0$ write $e(z)=(x^2-Dy^2)/M\in\mathbb Z$ and $t(z)=\tfrac12\log_2|(x+\theta y)/(x-\theta y)|$. Without factoring $D$ or $M$, one can list **all** $z$ up to global sign that are primitive in $I$ and satisfy
\[
 |e(z)|\le K\sqrt D,\qquad |t(z)|\le J.
\]
The algorithm tests $O((J+1)(K+1))$ lattice vectors and has bit cost polynomial in $J,K,\log(2DM)$. Primitivity is $\gcd((x-hy)/M,y)=1$, not necessarily $\gcd(x,y)=1$. This is fixed-dimensional lattice enumeration, not a new bound on the regulator or on factoring. It applies to nonprincipal ideals as given; no ideal-class or maximal-order computation is required.

**Cover the whole real interval.** At position $u$ use Euclidean coordinates $P_u(z)=(2^u(x+\theta y),2^{-u}(x-\theta y))$. At $u=-t(z)$ the squared length is $2M|e(z)|$. The covolume $2M\theta$ is independent of $u$. Choose the nearest integer $j$ to $u$; the squared length increases by at most a factor 2. At each $-J\le j\le J$ use the rational approximation $s=2^{-k}\lfloor 2^k\theta\rfloor$, $k=2|j|+4$, obtained by integer square root. Replacing $\theta$ by $s$ changes the length of *any* vector by at most $1/16$ of its original length: the relative operator error is bounded by $|s-\theta|(2^{2j}+2^{-2j})/(2\theta)$. Also $s\ge(15/16)\theta$. The rounded embedding, scaled to integers by $2^{k+|j|}$, has covolume $\Delta=2^{2(k+|j|)}2Ms$. Every desired vector occurs in the disk of squared radius $R^2=3K\Delta$ in at least one such cell, since $2(17/16)^2(16/15)<3$.

**Do not enumerate all the multiples of a short vector.** Gauss-reduce the integral image basis. Let its Gram entries be $A,B,C$, with $|2B|\le A\le C$ and $AC-B^2=\Delta^2$. Up to global sign the only primitive horizontal coefficient pair is $(1,0)$. At vertical coefficient $v\ge1$ one has
\[
 v\le R\sqrt A/\Delta,\qquad |Au+Bv|\le\sqrt{AR^2-\Delta^2v^2}.
\]
Enumerate that integer interval by an integer square root, retaining $\gcd(u,v)=1$. There are at most $O(\sqrt K)$ nonempty levels because $A\le 2\Delta/\sqrt3$. The total number tested off the horizontal is $O((R\sqrt A/\Delta)(1+R/\sqrt A))=O(\sqrt K+K)$. This remains true when one basis vector is extremely short. Basis reduction is two-dimensional Euclidean reduction on integers of $O(1+|j|+\log(2DM))$ bits. Transform candidates back to $(x,y)$, deduplicate and filter exactly. The height test is $(|x|+\theta|y|)^2\le2^{2J}|x^2-Dy^2|$, decidable by one integer sign check and squaring. Neither approximation nor a floating-point tie can remove boundary solutions.

**Factoring use.** Suppose $N$ is odd, $N\mid D$, $b=\pm M$ is a unit modulo $N$, and $w_b^2=b\bmod N$ is given. Each listed vector yields the signed label $(x^2-Dy^2)/b$ with root $x/w_b\bmod N$. Pool any number of these lists with the signed version of [[unfiltered-square-probe-kernel]]; unit labels permit an exact search for a factor on their rational-square dependencies. This use does not assert a useful dependency exists. The [single-child construction](../log/2026-12-07-single-child-packet.md) supplies actual $(b,h,w_b)$ from $N$ without a principality promise.

In particular consider *any* principal twist $(\alpha)I$ with the transported root $\rho(\alpha)w_b$, $\rho(\theta)=0\bmod N$, and all denominators used in the mask invertible. For an ordinary Gauss minimum $\beta$ there, $z=\beta/\alpha$ is primitive in $I$, and $|e(z)|\le2\sqrt{D/3}$ by the binary Gauss bound. Indeed $\|P_0(\beta)\|^2=2|\operatorname{Nm}\beta|\cosh(2\ln(2)t(\beta))$ and the covolume of this lattice is $2M\theta|\operatorname{Nm}\alpha|$. Thus $|t(\beta)|\le\tfrac12\log_2(4\sqrt{D/3})$, since $|e(z)|\ge1$. Its normalized root is exactly $\rho(z)/w_b$. Consequently **one list with $K=2$ covers every such minimum, ties included**, for all twists with $|t(\alpha)|\le J-\tfrac12\log_2(4\sqrt{D/3})$. The same list also includes small-norm vectors that are not minima. Changing the ideal class, supplying independent rather than transported masks, or reaching an exponentially large expanded logarithmic position is not covered by this conclusion.

Verified by [exact tilted cells versus an independent coordinate enumeration and an N-only factor search](../checks/tilted_ideal_catalog.py). For comparison, [ordinary continued fractions for primitive principal sources](../log/2026-12-07-principal_cycle_control.md); [Hallgren, Theorem 2 and Definition 2.1](../papers/hallgren-pell.md) concerns recovery of the unknown period, not enumeration of a specified interval in time polynomial in its width.
