---
id: untwisted-cubic-trace-low-bits
title: The first noncongruential bit of the untwisted cubic trace tests whether 2 is a square
kind: lemma
status: proved
quantifier: "all N=pq with distinct primes p,q both 1 mod 4"
assumes: []
depends_on: [quartic-trace-ratio]
superseded_by: null
tags: [quartic-interference, complex-multiplication, quadratic-residuosity]
---

Let $A=T_N(1)/4$ for the **integer cubic trace**, not the real-valued intensity. Define $h(1),h(5),h(9),h(13)=1,7,5,3$ on residues modulo 16, respectively. Then

$$A\equiv h(N)+4\,[p\equiv q\equiv5\pmod8]\pmod8.$$

Thus $T_N(1)\equiv4(2/N)\pmod{16}$ for all promised inputs. When $N\equiv5\bmod8$, $T_N(1)\bmod32$ is computable from $N\bmod16$ alone. When $N\equiv1\bmod8$, the one extra bit is **equivalent to deciding whether the fixed integer 2 is a square modulo $N$**: both primes are $1\bmod8$ or both are $5\bmod8$. No fixed rational modulus, however large, universally determines that bit. This is not a claim that deciding this restricted residuosity problem is as hard as factoring.

**Proof.** Put $u_r=(r+1-\#E(\mathbb F_r))/2=-T_r(1)/2$ for $E:y^2=x^3-x$. By [[quartic-trace-ratio]], $r=u_r^2+w_r^2$ with $u_r$ odd and $w_r$ even. The sign of $u_r\bmod4$ requires no choice of a Gaussian prime. The curve has all three nonzero points of order 2 rational, and if $i^2=-1$, the point $(i,1-i)$ doubles to $(0,0)$ by the doubling formula $x(2P)=(x(P)^2+1)^2/(4x(P)(x(P)^2-1))$. It thus generates a group of order 8 together with $(1,0)$. Hence $2u_r\equiv r+1\pmod8$. For $r\equiv1\bmod8$, $4\mid w_r$; for $r\equiv5\bmod8$, $w_r\equiv2\bmod4$. The square $u_r^2\equiv r-w_r^2\pmod{16}$ and the now known $u_r\bmod4$ uniquely give $u_r\equiv h(r)\pmod8$. CRT gives $A=u_pu_q$. Multiplying the four entries of $h$ gives the displayed formula.

For nonperiodicity take $m=\operatorname{lcm}(16,M)$ for any proposed modulus $M$. Choose distinct primes $p\equiv5,q\equiv13,q'\equiv9\pmod{16}$ coprime to $m$. Dirichlet supplies a distinct prime $p'\equiv pq(q')^{-1}\pmod m$, which is $9\bmod16$. The two products agree modulo $M$, but their $A$ values are respectively $5$ and $1\bmod8$. The [finite check](../checks/quartic_trace_ratio.py) includes an actual collision modulo 512 as well as both mixed classes. On arbitrary negative-Jacobi twists the corresponding valuation bit is described separately in [[quartic-trace-ratio]].
