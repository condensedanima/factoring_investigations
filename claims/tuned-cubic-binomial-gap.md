---
id: tuned-cubic-binomial-gap
title: The half-order binomial has split-prime sign gap three quarters up to inverse-prime error
kind: lemma
status: proved
quantifier: "every prime p >= 5 and each of the two indicated exponent classes modulo p-1"
assumes: []
depends_on: []
superseded_by: null
tags: [cubic-tori, character-sums, elliptic-curves, order-certificates]
---

Write $n=(p-1)/2$, $T=\{(x_0,x_1,x_2)\in(\mathbb F_p^\times)^3:\prod_i x_i=1\}$ and $(\sigma x)_i=x_{i-1}$, indices modulo three. For $e\equiv n$ or $n-1\pmod{p-1}$ set

$$F_e(x)=\operatorname{Nm}(1+x)\operatorname{Nm}(1+x^e/\sigma x).$$

Let $\Delta_p$ be the mean of $\chi(F_e)$ on $T^2$ minus its mean on $T$, **conditioning each on $F_e\ne0$**. For $a_p=p+1-\#E(\mathbb F_p)$ with $E:y^2=x^3-x$ one has

$$\Delta_p=\begin{cases}
\displaystyle\frac{3[n(n-2)-1+a_p^2/4]}{4n^2-9n+3},&p\equiv1\pmod4,\\[4pt]
\displaystyle\frac{3(n-1)(n-3)}{4n^2-9n+6},&p\equiv3\pmod4.
\end{cases}$$

In particular $\Delta_p=3/4+O(1/p)$ by the elliptic Hasse bound. The **local binary TV** tends to $3/8$, not $3/4$. Both gaps vanish at $p=5,7$. No inert-prime estimate is needed or implied; a mixed Jacobi mean still has an additional inert multiplier. The tuning is a real restriction: $p-1$ divides $2e$ or $2(e+1)$ in the respective cases.

**Proof.** Write $s_i=\chi(x_i)$, $s=\chi(-1)$. For $e=n$ the second norm has factors $1+s_i/x_{i-1}$, so $F_e=\prod_i(1+x_i)(x_i+s_{i+1})$. On the all-square coset this is $\operatorname{Nm}(1+x)^2$. It is nonzero on $H_0=n^2$ points if $s=-1$, and on $H_0=n^2-3n+3$ if $s=1$: in the latter case delete the three lines $x_i=-1$, with three distinct pair intersections and no triple intersection. On any one of the other three cosets label the square coordinate $x$ and its successor $y$; $y$ and $z=(xy)^{-1}$ are nonsquares. The product becomes

$$(x^2-1)(y^2-1)(1+z)^2.$$

For $s=1$, deleting $x=\pm1$ leaves $H_1=n(n-2)$ nonzeros: $y$ and $z$ cannot be $\pm1$. For $s=-1$, remove $x=1$, $y=-1$ and then the diagonal $y=-1/x$, with its $n-1$ remaining pairs, giving $H_1=(n-1)(n-2)$. For $e=n-1$, $M_i=s_i x_{i+1}$ instead; the two factors with negative adjacent sign are $1-x_i^2$ rather than $x_i^2-1$. Their signs cancel and reversing cyclic order reproduces the same law on each source.

Let $D_1$ be the sum of signs on one nontrivial coset, counting zeros as zero. Before deleting the diagonal, the sign sum factors because $x$ and $y$ vary independently through squares and nonsquares. Put $A=\sum_{t\ne0}\chi(t^2-1)=-1-s$, $B=\sum_t\chi(t^3-t)=-a_p$. The first identity follows by counting $(t-v)(t+v)=1$ and removing $t=0$; the second is the elliptic point count. The two one-variable sums are $(A+B)/2$ and $(A-B)/2$. If $s=1$ there is no diagonal, so $D_1=1-a_p^2/4$. If $s=-1$, odd symmetry gives $B=0$ and $A=0$; the $n-1$ removed diagonal pairs each contributed $\chi(-(x^2-1)^2/x^2)=-1$. Thus $D_1=n-1$. Substituting into $\Delta_p=1-(H_0+3D_1)/(H_0+3H_1)$ gives the formula. This calculation is for the binomial product, not the original three-term sign of [[three-term-torus-graph-obstruction]]. [Exact coset counts and both exponents](../checks/tuned_cubic_binomial.py).