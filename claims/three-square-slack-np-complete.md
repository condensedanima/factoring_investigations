---
id: three-square-slack-np-complete
title: Three unrestricted squares suffice to encode Exact Cover
kind: theorem
status: proved
quantifier: "variable dimension, positive binary diagonal coefficients, or all unit coefficients and one common power-of-two modulus on the constrained axes"
assumes: []
depends_on: []
superseded_by: null
tags: [complexity, three-squares, exact-cover, factoring, sampling]
---

Deciding if $\sum_i a_i x_i^2+y_1^2+y_2^2+y_3^2=m$ has an integral solution is NP-complete, even with **three unrestricted unit squares**, no prefix congruences, positive $a_i>1$ and an odd target. The same holds when every coefficient is one and the only prefix constraints are specified residues modulo one common power of two. This is weak NP-hardness (a pseudopolynomial energy DP is possible). In the four-free version [[diagonal-shell-four-unrestricted-coordinates]] gives an unconditional exact uniform sampler in polynomial time, including emptiness. Thus the number four in that variable-dimension theorem is sharp unless P=NP for decision, or NP=RP for the corresponding randomized search guarantee.

For Exact Cover with nonempty sets $S_i$ on $j=0,\dots,h-1$, take
\[
 W_j=3\cdot16^{2h-j}-16^j,\quad R=3\cdot16^h,\quad m=R+\sum_j W_j,\quad a_i=\sum_{j\in S_i}W_j.
\]
All integers have $O(h+\log(h+1))$ bits. Write $c_j=\sum_{i:j\in S_i}x_i^2$. Exact coverage gives suffix residual $R$, which has a representation with all three coordinates nonzero; in fact every representation is $4^h(\pm1,\pm1,\pm1)$. For any other prefix, take the *first* coverage error. If $c_j\ge2$, then $W_j>R+\sum_{k>j}W_k$ makes the residual negative, regardless of the later counts. If $c_j=0$, the residual is $-16^j\bmod16^{j+1}$. If positive, this is $4^{2j}(8b+7)$ and hence not a sum of three squares. Thus shell points encode exact covers; selected coordinates have magnitude one. NP membership follows from positivity. Here real size detects overcoverage and the dyadic obstruction detects undercoverage; neither permission to use enormous constant exponents nor knowing the prime factorization of the target was assumed in the reduction.

For all coefficients one, take $q=2^{2\lambda-1}>2m$, $K=2q=4^\lambda$, prescribe $z_i\equiv r_i=q/2-a_i\pmod q$, and use target $\sum_i r_i^2+Km$. Only $r_i$ or $r_i-q$ are affordable: the latter costs excess $Ka_i$, whereas the next two excesses are $2q(q-a_i)$ and $2q(q+2a_i)$, both above $Km$. Four-divisibility forces the suffix at scale $K$ to be a homothetic copy of the original three-square shell. This version gives each exact cover the same number of lifts. A new forced singleton at the first universe position makes the new target odd, if desired.

**Factoring consequence, not a factorer.** Reduce the Boolean predicate $(b,u,v)=(0,0,0)$ or $b=1,\ uv=N,\ 2\le u,v<N$ to Exact Cover, using an element per wire, one per gate, and two consistency tokens per incidence. A cover chooses one bit per wire, one satisfying tuple per gate, and covers each pair of tokens precisely when they agree ([full construction](../log/2026-12-08-three-slack-transfer.md#a-witness-preserving-reduction-from-factoring)). Deterministic gates give one equal-cardinality cover per accepted input, hence the same number of signed lifts. The dummy assignment gives a point before factoring. A uniform sample over the constructed shell yields a proper factor with probability $F/(F+1)$, where $F$ counts ordered proper factorizations: exactly $2/3$ for distinct-prime semiprimes. This family has *growing* dimension; it is not covered by the fixed-prefix algorithm. [Exact arithmetic controls](../checks/three_slack_transfer.py).
