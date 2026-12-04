---
id: public-powering-orbit-split
title: Odd short Nth-power cycles give deterministic splits on a fixed pair of residue classes
kind: theorem
status: proved
quantifier: "all N=pq, p=3 mod 4, q=5 mod 8, for which q^j=1 mod (p-1) for an odd 1<=j<=H"
assumes: []
depends_on: []
superseded_by: null
tags: [deterministic-factoring, cycling, explicit-exponent, prime-progressions]
---

On input just odd $N$ and a public iteration budget $H$, set $b_0=2$ and $b_j=b_{j-1}^{N}\bmod N$. At each odd $j\le H$ test $\gcd(b_j-2,N)$ and return a proper divisor when found. Otherwise report no split. The test is always sound, deterministic, and takes $O(H\log N)$ modular multiplications and $O(H)$ gcds on $O(\log N)$-bit operands. In particular the machine can fix $H=\lceil\log_2 N\rceil$. No exponent certificate, order, or witness base is an input.

**Guarantee.** Write $M_j=N^j-1$, without ever forming it. Modulo $p-1$ one has $N\equiv q$, so the cyclic permutation $y\mapsto y^q$ of $\mathbb F_p^\times$ has $j$th power the identity under the stated condition (which implies $\gcd(q,p-1)=1$). Thus $b_j=2\bmod p$. At $q$, $(2/q)=-1$ and $v_2(q-1)=2$, so $4\mid\operatorname{ord}_q(2)$. But $N\equiv3\bmod4$ and $j$ is odd, so $v_2(M_j)=1$ and $b_j\ne2\bmod q$. The gcd is exactly $p$. This is an ordinary powering-cycle algorithm in the tradition of [cycling and Pollard methods](../papers/powering-cycles-and-primes.md), not a new group operation or a speedup for arbitrary inputs.

[[long-hidden-powering-cycle-families]] proves unconditionally that the useful local *group* period can grow linearly in input length on polynomially many semiprimes with large factors and nonsmooth neighbors, including a quantified failure of shorter signed-exponent probes on random bases. A particular base can return early. [[polynomial-exponent-menu-obstruction]] explains why the menu $\{N^j-1:j\le H\}$ cannot cover all balanced inputs. [Finite checks](../checks/powering_orbit_family.py).