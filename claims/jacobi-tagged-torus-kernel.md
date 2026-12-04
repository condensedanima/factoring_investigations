---
id: jacobi-tagged-torus-kernel
title: A Jacobi tag selects a mixed order-two kernel on every odd semiprime
kind: lemma
status: proved
quantifier: "distinct odd primes p,q; every unit D with Jacobi symbol (−D/pq)=−1"
assumes: []
depends_on: []
superseded_by: null
tags: [quadratic-tori, hidden-subgroup, Jacobi-symbol, two-descent]
---

Set $R=\mathbb Z/N$, $N=pq$, $S=R[t]/(t^2-D)$, and $T=S^\times/R^\times$. Conjugation sends $t$ to $-t$. The public homomorphism

$$[z]\longmapsto \big((z/\bar z)^2,\ (\mathrm{Nm}(z)/N)\big)$$

has a kernel of order exactly two. Its nonidentity element is $[t]$ at **one** prime and $[1]$ at the other. Thus every different pair in any single fiber yields a proper divisor; the surviving involution is the same on every fiber, not a fresh choice of component. A small suitable $D$ can be chosen by testing $D=-\ell$ with the ordinary negative Jacobi symbol $(\ell/N)=-1$; the Dirichlet prime bound used in [[paired-torus-gap-logarithm]] guarantees termination in polynomial time, or an earlier gcd splits $N$.

In each odd residue characteristic, $[z]\mapsto z/\bar z$ is injective on scalar classes (its kernel is the fixed, scalar units). Its value has square 1 exactly at the two classes $[1],[t]$: in the split norm-one group the two coordinates are inverses, and in the inert case the group lies in a field. The norm tag is well-defined since scalar rescaling changes the norm by a square. It is $+1$ on $[1]$ and $(-D/r)$ on $[t]$ at $r=p,q$. By the prescribed Jacobi sign exactly one local $[t]$ has negative tag. Of the four possible local involutions, the two in the joint kernel are the identity and the involution at the positive-tag prime alone. Concretely, for distinct projective inputs with the same output, $(z/\bar z)/(w/\bar w)$ has coordinates $(v,0)$ where $v=1$ at one prime and $v=-1$ at the other; $\gcd(v-1,N)$ splits. The map accepts arbitrary unit representatives; unlike an affine slope chart it does not discard mixed points at infinity.

This gives an explicit hiding function on a group with public operations, **not** a Fourier sampler on that group with a known cyclic decomposition. Two independent uniform torus elements have the same output and differ with probability $1/|T|$, not $1/2$. Conditioning on a known first preimage is the hard operation. The condition here is on $-D$; the signed-*gap* construction uses $(D/N)=-1$, a different requirement when $N\equiv3\pmod4$. [Conic and descent precedents](../papers/composite-torus-and-short-log.md). [All-fiber checks](../checks/paired_torus_gap.py).