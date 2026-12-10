---
id: elementary-balanced-seed-transport
title: An elementary polynomial-size address menu suffices for the full elliptic family count
kind: lemma
status: proved
quantifier: "all sufficiently large real X in the public seed transport setting"
assumes: []
depends_on: [balanced-public-seed-transport]
superseded_by: null
tags: [factoring, expanders, balanced-semiprimes]
---

In [[balanced-public-seed-transport]], one can replace the GUV extractor by binary polynomial hashing and a walk on binary strings. The weaker exceptional-pair bound $X^{15/8+o(1)}$ still gives both conclusions of [[balanced-elliptic-address-factoring]], since $15/8<2-1/16$. In particular the factoring algorithm has a directly implementable menu with no general-purpose extractor or table of seeds. The loss is in the exception estimate, not in the claimed factoring counts.

Use the same scale $Y=2^s$, CRT coordinates, integer ranks, and inverse shears. Write $t=\lceil\log_2 g_i\rceil=s/8+O(1)$, $m=\lfloor\log_2|G_{-i}|\rfloor=7s/8+O(1)$ at coordinate $i$. Put $b=5\operatorname{bitlength}(s)$ and $h=4\operatorname{bitlength}(s)$. A vertex is a $d=2t+b-1$ bit word: $t+b-1$ diagonals for a binary $t\times b$ Toeplitz matrix $T$ and $t$ bits for an independent shift $v$. At that vertex enumerate all $Tz+v$, $z\in\mathbb F_2^b$, reducing and unranking the $t$-bit result as in the first proof. For uniform vertex the words for distinct $z$ are pairwise independent uniform: $T(z-z')$ is uniform since the first nonzero entry of $z-z'$ gives a triangular full-rank map from $t$ consecutive diagonals, and $v$ supplies the shift. For any fixed translate of a target of density $\gg1/s$ in $G_i$, the mean hit count is $\gg 2^b/s$ and its variance is at most its mean. The fraction $\rho$ of vertices that miss is $O(s^{-4})$.

Use the low $d$ seed bits for the initial vertex. Each further block of $2h$ bits gives independent $a,c\in\mathbb F_{2^h}$. Add the word $(\langle a,c^i\rangle)_{0\le i<d}$ to the vertex, in binary coordinates; the brackets are the ordinary bit dot product in a fixed polynomial basis. This is the polynomial small-bias construction of [Alon–Goldreich–Håstad–Peralta](https://doi.org/10.1002/rsa.3240030308). For each nonempty Fourier support $I$, its eigenvalue is the probability that $\sum_{i\in I}c^i=0$: averaging over $a$ annihilates every nonzero vector. The polynomial is nonzero and has degree $<d$, so the nonconstant eigenvalues have absolute value $\le d/2^h=O(s^{-3})=: \lambda$. The field can be constructed by enumerating monic degree-$h$ binary polynomials and testing irreducibility (even trial polynomial division is polynomial in $s$ because $2^h=s^{O(1)}$).

Try all offsets at each of the $w+1$ visited vertices, $w=\lfloor(m-d)/(2h)\rfloor$. For a uniform $m$-bit seed all steps are independent labels, not independent vertices. If $P$ projects onto the missed vertices and $K$ is the normalized walk operator, $\|PKP\|\le\rho+\lambda$ by decomposing $K$ into its constant projection and the orthogonal remainder. Starting from stationarity, the probability that every visited vertex misses is at most $\rho(\rho+\lambda)^w$. Here $w=(5/64+o(1))s/\log_2 s$, so this bound is at most $2^{-(15/64-o(1))s}$, in particular $O(X^{-1/8})$. Using an actual ranked tuple for the source costs a factor of at most two because its rank is reduced modulo $2^m$. At bounded scales with $m<d$ one may use only the identity shear instead. The list per coordinate has $(w+1)2^b=s^{O(1)}$ entries. Substitute this failure bound into the prefix argument of [[balanced-public-seed-transport]]: its polynomial number of prefixes costs $X^{o(1)}$. This proves the claimed exception bound.

[Runnable public menu and integrated factoring controls](../checks/balanced_elliptic_address.py). The finite runs use reduced parameters: they test the address computation and factor readout, not the asymptotic count.
