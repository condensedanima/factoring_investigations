---
id: sharp-quartic-round-dimension
title: The optimal ambient dimension for exact Euclidean sections of real quartic forms has cubic order
kind: theorem
status: proved
quantifier: "all k >= 1 and arbitrary real quaternary-degree homogeneous polynomials in n real variables, with or without a positivity hypothesis"
assumes: []
depends_on: []
superseded_by: null
tags: [exact-polynomial-dvoretzky, gromov-milman, quartic-forms, harmonic-projection, sharp-asymptotics]
---

Let $n_4(k)$ be the least $n$ for which **every** real homogeneous quartic on $\mathbb R^n$ restricts to $c\|x\|^4$ on a $k$-dimensional linear subspace (the standard Euclidean norm, not a freely chosen metric). Then
\[
 k+\left\lceil\frac{\binom{k+3}{4}-1}{k}\right\rceil\ \le\ n_4(k)\ \le\ 2k+\binom{2k+1}{3}.
\]
In particular $n_4(k)=\Theta(k^3)$: the leading constants in the two bounds are $1/24$ and $4/3$. The lower bound holds even for positive definite quartics, since adding $c\|x\|^4$ does not affect roundness. [Dol’nikov–Karasev, Theorem 1](../papers/dolnikov-karasev-exact-roundness.md) proves existence, not this growth rate. Their §1 remark reports a conjecture of order $k^d$ for even degree $d$; the quartic upper bound is $o(k^4)$. If the conjecture is read only as an $O(k^d)$ upper bound, it proves and strengthens that quartic case instead. No optimal constant, sharp order in every higher degree, or factoring algorithm is asserted.

**Eliminate the highest harmonic by varying the frame.** For a positive integer $m$ let $H_e$ be the space of homogeneous degree-$e$ real polynomials on $\mathbb R^m$, and let $Q(x)=\|x\|^2$. With any fixed positive inner product on $H_e$ let $\pi_e$ be orthogonal projection onto the complement of $QH_{e-2}$ (take $H_j=0$ for $j<0$). Given $t$ forms $f_i$ of degree $e\ge2$ on $\mathbb R^n$, if
\[
 n>m+t\binom{m+e-2}{e-1},\tag{1}
\]
there is a real isometry $J:\mathbb R^m\hookrightarrow\mathbb R^n$ with every $f_i(Jx)$ divisible as a polynomial by $Q(x)$.

Minimize $E(J)=\sum_i\|\pi_e(f_i\circ J)\|^2$ on the compact Stiefel manifold. At a minimizing frame choose a unit $w\perp\operatorname{im}J$ with $Df_i(Jx)[w]\equiv0$ for every $i$. The coefficient of each monomial of degree $e-1$ in $x$ is one linear equation in $w$; (1) leaves a nonzero solution. For each $a=1,\ldots,m$ rotate just $Je_a$ to $\cos\theta\,Je_a+\sin\theta\,w$ and denote the resulting frame by $J_a(\theta)$. Put $F_i=f_i\circ J$. The first derivatives of all the restricted polynomials vanish identically at $\theta=0$. The second derivatives sum to
\[
 \sum_a \left.\frac{d^2}{d\theta^2} f_i(J_a(\theta)x)\right|_0
   =Q(x)D^2 f_i(Jx)[w,w]-\sum_a x_a Df_i(Jx)[Je_a]
   =Q(x)D^2 f_i(Jx)[w,w]-eF_i(x).
\]
The first summand is killed by $\pi_e$, and the vanishing first derivatives remove all squared-first-derivative terms in the energy Hessian. Therefore $\sum_a (E\circ J_a)''(0)=-2e E(J)$. Every term on the left is nonnegative at a minimum, so $E(J)=0$. No assumption on the signature, smoothness or genericity of $f_i$ is used.

**Quartic upper bound.** In (1) take $t=1,e=4,m=2k-1$. Write $f(Jx)=Q(x)g(x)$, with $g$ quadratic, including the possibility $g=0$. In an orthonormal eigenbasis of $g$, take its median eigenvalue $\lambda$. The nullspace of $g-\lambda Q$ together with pairings of negative and positive eigendirections contains a totally null $k$-plane: if the inertia is $(a,b,c)$, then $a,b\le k-1$ and $c+\min(a,b)=m-\max(a,b)\ge k$. On that plane $f(Jx)=\lambda Q(x)^2$. Substitution in (1) gives the displayed upper bound.

**Quartic lower bound.** For a fixed $k$-plane $U$, restriction onto the space of its quartics is surjective, since one may extend by orthogonal projection. Requiring the restriction to lie on the one-dimensional line $\mathbb R Q_U^2$ imposes $\binom{k+3}{4}-1$ independent real linear conditions. The Grassmannian has dimension $k(n-k)$. Whenever this is less than the number of conditions, the incidence space of pairs $(f,U)$ has smaller dimension than the space of all quartics. Its semialgebraic image cannot be everything; a generic real quartic has no such plane. This gives the integer lower bound. Adding a sufficiently large multiple of $Q^2$ makes any such counterexample positive without changing the conclusion.

**Other degrees.** (1) has the optimal order $\Theta_e(t m^{e-1})$ for its *single divisibility step* at fixed $e\ge2$, up to the low-dimensional boundary: the quotient $H_e/QH_{e-2}$ has dimension $\binom{m+e-1}{e}-\binom{m+e-3}{e-2}$, and the same incidence argument applies. Iterating (1) to round the quotient gives a polynomial bound for every fixed even degree. Without a sharper treatment of the lower harmonics, this iteration does not give optimal order beyond degree four. The separate colorful construction [[polynomial-exact-round-sections]] does not enter the proof.
