---
id: short-log-divisor-list
title: A known divisor of the half-totient bounds the short-log candidate list
kind: lemma
status: proved
quantifier: "all N = pq with distinct odd primes p < q <= 2p and each supplied positive divisor D of phi(N)/2"
assumes: []
depends_on: []
superseded_by: null
tags: [factoring, short-logarithms, semiprimes]
---

Let $N=pq$, with $p<q\le2p$ distinct odd primes, and suppose the integer $D\mid\varphi(N)/2$ is known. The factors can be recovered by inspecting at most

$$1+\bigl(\sqrt{9/8}-1\bigr)\sqrt N/D$$

integer candidates, each costing polynomial time in $\log N$. In particular $D\ge\sqrt N/(\log N)^C$ suffices for any fixed $C$. This asks for a **divisor** of the half-totient, not an order multiple, and not just a lower bound on an unknown group order.

**Proof.** Put $c=(p+q)/2$. Then $(N+1)/2-c=\varphi(N)/2$, so $c\equiv(N+1)/2\pmod D$. Writing $u=q/p\in[1,2]$ gives $c/\sqrt N=(\sqrt u+1/\sqrt u)/2\in[1,\sqrt{9/8}]$. Enumerate the progression in this interval, using integer square roots for its endpoints. Its length gives the stated bound. At $c$ the integer $c^2-N=((q-p)/2)^2$ is a square, and $c\pm\sqrt{c^2-N}$ are the factors. For these semiprimes the trivial pair $1,N$ lies outside the interval; any nontrivial pair suffices.

[The Ekerå–Håstad short logarithm](../papers/ekera-hastad.md) is $d=c-1$. Every unit order divides $\operatorname{lcm}(p-1,q-1)$, which divides $\varphi(N)/2$. Thus the lcm of **certified divisors** of any set of unit orders is eligible for $D$. The lemma does not produce those divisors. For example, on the input shape $p=2p'+1$, $q=2q'+1$ with distinct large odd primes $p',q'$, the half-totient is $2p'q'$; information at primes below $\min(p',q')$ can supply at most the factor 2. No infinitude assumption about such inputs is needed for this warning.