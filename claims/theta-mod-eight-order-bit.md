---
id: theta-mod-eight-order-bit
title: The first informative 2-adic bit of a compressed theta coefficient recovers a class order
kind: theorem
status: proved
quantifier: "every split prime class in the setting of compressed-theta-class-order; fixed oracle wrong on at most one tenth of a dyadic exponent domain in the robust version"
assumes: []
depends_on: [compressed-theta-class-order]
superseded_by: null
tags: [theta-series, order-finding, parity, Fourier-decoding, salie]
---

Use $A,\ell,r_N$ from [[compressed-theta-class-order]] and put $e=\operatorname{ord}(A^2)$, $n=\operatorname{bitlength}(N)$. For binary $m\ge0$, the coefficient $r_N(\ell^{2m})$ is always $2\bmod4$. Its residue **modulo 8** already suffices to recover $\operatorname{ord}(A)$. There are two versions:

* A deterministic decoder uses $2n+2$ one-bit answers, at the nonadaptively fixed exponents $m=1,2,4,\ldots,2^{2n+1}$.
* A randomized polynomial-time decoder only needs a fixed, queryable bit function correct on nine tenths of the integers $0\le m<D$, $D=2^{2n+6}$. Errors can be placed adversarially. Random examples without chosen-query access are not asserted to suffice.

For $N=pq$, $p\equiv3$, $q\equiv5\bmod8$, take $\ell=2$ and $A=[2,1,(N+1)/8]$. On this congruence class the decoder gives a factor without an additional smoothness assumption: the order is even and the reduced involution $A^{\operatorname{ord}(A)/2}$ exhibits a factor. These are reductions to a *specific coefficient bit*, not a claim that this bit has been computed in polynomial time on arbitrary $N$.

**Exact bits.** The [coefficient formula](compressed-theta-class-order.md) identifies the bit with $b(m)=\lfloor m/e\rfloor\bmod2$, and bounds $e\le N$. Write $Q_j=\lfloor 2^j/e\rfloor$. Then $Q_0=b(1)$, $Q_j=2Q_{j-1}+b(2^j)$. For $J=2n+1$ we have $Q_J>N$ and $2^J=eQ_J+s$ with $0\le s<e$. Thus $e=\lfloor 2^J/Q_J\rfloor$; one powering distinguishes $\operatorname{ord}(A)=e$ from $2e$. Knowing the order also computes the bit at all binary $m$. Modulo 4 has no such information at these indices.

**Noisy bits.** On the known additive group $\mathbb Z/D$, use the representatives $0,\dots,D-1$ and let $f(m)=(-1)^{b(m)}$. Let $k$ be the nearest integer to $D/(2e)$. On one period of length $2e$, the absolute normalized Fourier sum of this square wave at the real frequency $1/(2e)$ is $1/[e\sin(\pi/(2e))]\ge2/\pi$, also for $e=1$. Moving the frequency to $k/D$ changes this one-period average by at most $2\pi e/D$, since $|k/D-1/(2e)|\le1/(2D)$. Let $L=\lfloor D/(2e)\rfloor$. The full-period averages form a geometric sum with phase increment $2\pi(2ek/D-1)$. Its normalized absolute value is at least $2/\pi$, by the sine quotient and $L|2ek/D-1|\le1/2$ (value 1 for zero increment). Discarding the last incomplete period therefore gives

$$|\widehat f(k)|\ge (1-2e/D)(2/\pi-2\pi e/D)(2/\pi)-2e/D>0.39,$$

since $D\ge64N^2$, $e\le N$ and $N\ge15$. Corruption on one tenth of the domain reduces any coefficient in modulus by at most $0.2$. Apply [Akavia–Goldwasser–Safra, Theorem 5](../papers/akavia-goldwasser-safra.md) to the resulting $\{\pm1\}$ function, for example at squared threshold $0.18^2$. With high probability the polynomial-size list includes $k$. For each positive listed frequency $k'$ try $e'$ nearest to $D/(2k')$, keeping $1\le e'\le N$ and testing $A^{2e'}=1$. At the correct $k$, rounding gives $e$ since $|D/(2k)-e|\le e/(2k)<1/2$. Any passing $e'$ is a multiple of $e$; take the least passing candidate. A final class powering distinguishes $e$ from $2e$ as before. All queries describe the exponent in binary, never the expanded integer $\ell^{2m}$.

The period plays the same mathematical role as in Shor's order-finding step, but the Fourier learner here is **classical**. The input it would need is a parity of a count of principal ideals. Testing one ideal power for principality does not give the count: it supplies only the difference $\mathbf 1_{e\mid m}$, which may be exponentially sparse. [Exact small-discriminant and noisy Fourier checks](../checks/theta_mod_eight_order_bit.py).

**An actual evaluator and its size bottleneck.** In $\mathbb F_2[\langle B\rangle]$, $B=A^2$, track $B^t$ and the support of $C_t=B+B^2+\cdots+B^t$. The recurrences $C_{2t}=C_t+B^t C_t$, $C_{2t+1}=C_{2t}+B^{2t+1}$ evaluate the desired bit as membership of the principal form in the final support. This uses reduced-form operations starting with $N,A$, no class-order oracle. The cost is $O(e\log(m+2))$ form products with hashed support, not polynomial in $\log N$ in general. For $e\ge4$ some queried dyadic $t$ lies in $[e/4,e/2]$; the $t$ classes in this support are then all different. The literal mod-2 support algorithm must materialize $\Omega(e)$ entries even though only one output bit matters. A faster modular-form approach would have to represent the coefficient without expanding this support.