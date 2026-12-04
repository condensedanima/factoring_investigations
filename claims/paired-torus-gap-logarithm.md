---
id: paired-torus-gap-logarithm
title: Two public quadratic tori encode the prime gap in a deterministically long orbit
kind: theorem
status: proved
quantifier: "all sufficiently large N=pq with distinct odd primes p<q; uniform deterministic polynomial preprocessing in the bit length"
assumes: []
depends_on: [small-generators-quadratic-torus]
superseded_by: null
tags: [short-logarithms, quantum-factoring, Ekerå-Håstad, quadratic-tori, deterministic-construction]
---

There is a deterministic algorithm which, given $N$ alone, splits $N$ or produces a polynomial-size list of pairs $(G,X)$ in explicitly represented groups. On at least one pair

$$X=G^{d},\qquad |d|=(q-p)/2,\qquad \operatorname{ord}(G)\ge q^{7/4-o(1)}.$$

All powers, tuple comparisons and inverses on this list cost polynomially many bit operations. The machine need not identify the right pair or compute an order. Small inputs can be handled by trial division. The statement constructs the **encoding**, not a classical logarithm algorithm. It does not require that $p,q$ be balanced or that any neighbor $p\pm1,q\pm1$ be smooth.

**Two opposite shifts.** Write $n=\lceil\log_2 N\rceil$ and $a=(N-1)/2$. Enumerate $D=-\ell$ for primes $n^6<\ell\le 2n^6$ and keep those of Jacobi symbol $(D/N)=-1$ (take a proper gcd if found). Both local sign patterns $(+,-)$ and $(-,+)$ occur. Indeed the prime indicator for prescribed signs is $(1\pm(\ell/p))(1\pm(\ell/q))/4$ away from $p,q$, after accounting for $-1$. The three nonprincipal characters have conductors at most $N$; the [Dirichlet GRH](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/#lean) error $O(\sqrt{x}\log^2(Nx))$ is $o(x)$ at $x=n^6$. This only supplies the short public list, not the two hidden signs.

In the norm-one torus $T_D$ modulo $N$ the local groups have orders $p-\epsilon$ and $q+\epsilon$ for $\epsilon=(D/p)$. Their product is $N-1+\epsilon(p-q)$. Both orders are even, so their least common multiple divides half the product. Hence for **every** $g\in T_D$,

$$g^a=g^{\epsilon(q-p)/2}.$$

For each $D$, let $U_D$ be the entire tuple from [[small-generators-quadratic-torus]] for $K=\mathbb Q(\sqrt D)$, $A=8$, reduced modulo $N$. Its discriminant is $D$ or $4D$. Detect nonunit denominators by gcd of their positive norms; the enumerated bound is polynomial in $n$ and smaller than $N$ for all large $N$. The entries $\beta/\bar\beta$ are pairs of residues in an integral basis, computed using $\bar\beta^{-1}=\beta/\mathrm N(\beta)$. For every pair of distinct retained discriminants output

$$G=(U_{D_1},U_{D_2}),\qquad X=(U_{D_1}^{a},U_{D_2}^{-a}).$$

If the signs are opposite at $p$, they are opposite at $q$ as well. At $q$ the two tuple orders are each at least $q^{7/8-o(1)}$ by the lemma ($\log q\asymp n$). One divides $q-1$, the other $q+1$; their gcd is at most two. Their lcm is a lower bound on the order of the public product tuple. This proves the claim. No ray-class GRH or assumption about primitive roots of a fixed element is used.

**Actual short-log register.** Include $X^{-1}$ as a second target if a positive shift is required. Let $u=|d|$, $m=\lceil\log_2(u+1)\rceil$ and $l=\lceil m/2\rceil$. One can try all $m\le n$. The nonwrapping order requirement $2^{m+l}+2^l u$ of [Ekerå–Håstad §5.2.4](../papers/ekera-hastad.md) is $O(q^{3/2})$, strictly within the proved margin. For a power of two $A_0$ with $2u<A_0\le4(u+1)$ the one-control-qubit circuit has exact scaled coherence $(1-u/A_0)\exp(2\pi i j u/A_0)$: in the two exponent windows only pairs with difference $u$ collide. This is the same elementary QFT identity as [[short-log-one-qubit-coherences]], now with no random large-order base or interval recentering. An estimate at each chosen dyadic frequency with complex absolute error less than $1/4$ gives the bits of $u$ by successive rotations. The ordinary circuit gives a **random** frequency; these estimates are not available classically from the construction. A proposed $u$ is certified by testing whether $N+u^2=s^2$ and whether $s-u,s+u$ are proper factors. Knowing the gap when it is tiny is not an improvement on Fermat search.

[Scaled exhaustive checks](../checks/paired_torus_gap.py) compare opposite and identical orientations, the sign of the public target, local group orders and finite tuple orders. [Conic arithmetic and prior art](../papers/composite-torus-and-short-log.md).