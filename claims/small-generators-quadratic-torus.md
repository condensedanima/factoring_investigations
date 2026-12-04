---
id: small-generators-quadratic-torus
title: Small algebraic integers generate a large subgroup of each quadratic norm-one torus
kind: lemma
status: proved
quantifier: "fixed rational A>1, fixed B>0 and κ>0; all large n, imaginary quadratic |Δ|≤n^B, odd unramified primes r with κn≤log r≤n/κ"
assumes: []
depends_on: []
superseded_by: null
tags: [quadratic-tori, multiplicative-order, imaginary-quadratic, deterministic-construction]
---

Let $K$ have discriminant $\Delta<0$, $\mathcal O=\mathcal O_K$, $Y=\lceil n^A\rceil$ and $C=\lceil2\sqrt{|\Delta|}\rceil$. Enumerate every nonzero $\beta\in\mathcal O$ of norm at most $C^2Y$. The elements $\beta/\bar\beta$ modulo $r\mathcal O$ generate a subgroup of the norm-one group of size at least $r^{1-1/A-o(1)}$, uniformly in the indicated range. The full group is cyclic of order $r-(\Delta/r)$: in the split case it consists of pairs $(t,t^{-1})$; in the inert case it is the norm kernel in $\mathbb F_{r^2}^{\times}$. Thus the **tuple** of the enumerated elements has order at least this bound. No single entry need have that order.

**Counting without computing a class group.** There are $L\gg Y/\log Y$ split rational primes in $(Y/2,Y]$. Apply the prime number theorem with the quadratic Dirichlet character of conductor $|\Delta|$: the error in the weighted count is $O(\sqrt Y\log^2(Y|\Delta|))=o(Y)$ by [Dirichlet GRH](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/#lean). For each prime fix *one* of its two prime ideals. Put $k=\lfloor\log(r/(4C))/\log Y\rfloor$. Products $I$ of $k$ distinct selected ideals have norm at most $r/(4C)$. The imaginary quadratic Minkowski bound supplies in each ideal class an integral representative of norm at most $C$. In particular the class number $h\le\sum_{j\le C}\tau(j)=O(C(1+\log C))$, since a quadratic field has at most $\tau(j)$ integral ideals of norm $j$.

For each prefix $I_j$ of such a product take a representative $A_j$ of its inverse class, using the same representative for each class and $A_0=\mathcal O$. Write $I_j A_j=(\alpha_j)$, $\alpha_0=1$. For the prime ideal $\mathfrak l_j$ added at this step, the element $\beta_j=\mathrm N(A_{j-1})\alpha_j/\alpha_{j-1}$ generates the integral ideal $\mathfrak l_j A_j\bar A_{j-1}$. Its norm is at most $YC^2$. The rational prefactor disappears in $\beta_j/\bar\beta_j$; multiplication telescopes. Hence every $\alpha_k/\bar\alpha_k$ belongs to our generated subgroup on reduction. Ideals and principal generators occur **only in this proof**. The algorithm enumerates the entire small norm ball using the standard integral basis and the positive definite norm form, in $n^{O_{A,B}(1)}$ bit operations.

At least $\binom Lk/h$ products have a common last representative $A$. For two of them put $(\alpha_I)=IA$, $(\alpha_J)=JA$. Equal torus reductions imply $\delta=\alpha_I\bar\alpha_J-\bar\alpha_I\alpha_J\in r\mathcal O$. In the complex embedding $|\delta|\le2\sqrt{\mathrm N(IA)\mathrm N(JA)}\le r/2$. A nonzero element of $r\mathcal O$ has absolute value at least $r$, so $\alpha_I/\alpha_J\in\mathbb Q$. The fractional ideal $I/J$ is then rational, which forces $I=J$: at each chosen split prime its conjugate has valuation zero. This argument uses equality in the **whole** split algebra when $r$ splits, not an unjustified small lift in just one prime ideal.

Finally $\log(L/k)\ge(A-1)\log n-O(1)$, $k\sim\log r/(A\log n)$ and $\log h=O(\log n)$. The bound follows from $\binom Lk\ge(L/k)^k$. All enumerated norms are smaller than $r$ eventually. For use modulo an unfactored integer, any noninvertible norm smaller than the modulus gives a proper gcd; it is not silently discarded.

Application: [[paired-torus-gap-logarithm]]. [Finite check](../checks/paired_torus_gap.py) includes a class bridge in the nonprincipal class of $\mathbb Q(\sqrt{-5})$; it does not test the asymptotic lower bound.