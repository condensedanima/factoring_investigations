---
id: constant-width-spinor-padding
title: A binary coefficient up to a constant fraction of the target in the Blum witness form
kind: theorem
status: proved
quantifier: "universal B; all positive binary n=1 mod 4 and h=0 mod 4 with sqrt(n/h) >= B"
assumes: []
depends_on: [class-first-gross-slot, dilated-squareclass-escape]
superseded_by: null
tags: [factoring, spinor-genus, Faltings, exact-sampling, binary-coefficients]
---

Let $G=2x^2+2y^2+5z^2+2xz+2yz$. There is an unconditional classical algorithm that samples exactly uniformly from
\[
 G(x,y,z)+h w^2=n,
 \qquad n\equiv1\pmod4,\quad 4\mid h,\quad n,h>0,
\]
in expected time polynomial in the **bit lengths** of both inputs whenever $\sqrt{n/h}\ge B$ for a single absolute constant $B$. Thus even if just a *constant* number of fourth-coordinate values is available (sufficiently many), $h$ can be of order $n$, not merely $(\log n)^C$. The value of $B$ need not be known to implement the algorithm. This is not the analogous theorem for zero room: when $n=N^2$, $h>N^2$ and $N$ is a Blum semiprime, every point gives a divisor by [[fixed-ternary-blum-equivalence]].

Put $T=\sqrt{n/h}$. Choose an integer $w$ uniformly in $[-T,T]$. At $m=n-hw^2$ draw one calibrated ordinary three-square trial at common cap $n$, retaining $(a,b,c)$ only if $c\equiv2(a-b)\pmod4$. Invert $(a,b,c)=(x+y+z,x-y,2z)$ and return the quadruple. A class-first Hamilton trial has unconditional polynomial expected bit cost by the exceptional-zero cancellation in [[class-first-gross-slot]]: equivalently take its Gross coordinates $2(a,b,c)$ at cap $4n$ and filter, or use the integral ternary class trial with the same single-or-pair prime search. Its common mass is $\gg1/(\sqrt n\log^3(2n))$. No operation below on a genus-two curve, no conductor, and no class number is an algorithm input. The implementation also interleaves a complete scan, one candidate per failure, to recognize empty shells off the promised range; a scanned witness is never used as the random answer.

Two exact arithmetic facts control retries.

1. On *nonsquare* $m\equiv1\pmod4$, $r_G(m)=r_3(m)/3$. The [Aygin–Doyle–Münkel–Pehlivan–Williams identity, Thm. 2.1(i), proof of Thm. 4.1](../papers/aygin-spinor-representation-numbers.pdf#page=30) gives $r_G(m)=\tfrac12r_{x^2+y^2+4z^2}(m)$ there, with an additional unary term **only on odd squares**. Exactly two of the three coordinates on an ordinary such shell are even. This step would be false at the target square that factors.
2. Among $0<m\le n$, apart from at most **one rational squareclass**, the field character of $\mathbb Q(\sqrt{-m})$ has no zero $>1-c/\log(8n)$ for a fixed sufficiently small $c>0$. Indeed two such distinct primitive characters of conductor $\le4n$ would violate the exceptional-zero uniqueness of [Thorner–Zaman preceding Thm. 1.4](../papers/thorner-zaman-chebotarev.pdf#page=3) at the least common multiple of their conductors, $\le(4n)^2$. For these nonexceptional fields there are $\gg X/\log X$ split primes in an octave at $X=(8n)^A$ with fixed sufficiently large $A$: Thm. 1.4 for the quadratic extension, including the exceptional term if a zero is farther from 1, gives this bound. For any (possibly nonmaximal) order of discriminant $D=-4m$ the split primes in this band give invertible ideals. Each class accounts for $O(X/\sqrt{|D|})$ ideals of norm at most $2X$ by the reduced binary-form rectangle bound, since $X\gg |D|$. Hence $h(D)\gg\sqrt m/\log(2n)$. The elementary three-square primitive class count in [[unfactored-ternary-shell]] then gives $r_3(m)\gg\sqrt m/\log(2n)$ for $m\equiv1\pmod4$. Only its algebraic count is used, not its GRH bound for arbitrary normalized shells.

Exclude the rational squareclass of squares and the one possible exceptional class. By [[dilated-squareclass-escape]] with $s=2$, at least $c_2 T$ positive $w\le T/2$ give residuals outside both, all $\ge3n/4$. Thus $\sum_w r_G(n-hw^2)\gg T\sqrt n/\log(2n)$ and the expected number of whole trials is $O(\log^4(2n))$. This bound is uniform in $h$; it does not run a computation polynomial in $h$. A failed small-radius trial gives no information about the possible magnitude of $B$.

For $n=N^2$ on balanced Blum inputs in this range, $w=0$ still has at most $O((p+q+2)\log(2N)/(T N))$ of the normalized mass. Consequently this **constructive** extension to large coefficients does not by itself give a factoring algorithm by waiting to see zero. [Sampler and exact checks](../checks/spinor_padding_sampler.py).
