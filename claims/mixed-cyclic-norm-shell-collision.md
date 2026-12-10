---
id: mixed-cyclic-norm-shell-collision
title: A rank d minus one collision constructs bounded mixed norm-shell witnesses
kind: theorem
status: proved
quantifier: "fixed odd prime d; prime conductor ell congruent to 1 mod d and coprime to N=sr; s splits and r is inert"
assumes: []
depends_on: []
superseded_by: null
tags: ["factoring","norm-forms","geometry-of-numbers"]
---

In the degree-$d$ subfield $K\subset\mathbb Q(\zeta_\ell)$ there is an $\alpha\in\mathcal O_K\setminus N^m\mathcal O_K$ with $\operatorname{Nm}\alpha=N^{dm}$ and $\max_\tau|\tau\alpha|\le B_dN^m$, where $1\le m=O_d(\sqrt\ell(1+\log\ell))$, $B_d=c_d^d\ell^{(d-1)/2}$. From any off-sublattice witness the reduced denominator $D$ of $\alpha/N^m$ is a nontrivial $s$-power (the inert norm forces valuation zero at $r$), so $\gcd(D,N)=s$. Conversely given $s$, the bounded point is computable in randomized time polynomial in $\ell,\log N$ for fixed $d$.

The period orbit sums form an integral basis by taking invariants in a permuted integral basis. Their trace Gram matrix is $\ell I-((\ell-1)/d)\mathbf1\mathbf1^t$ by counting zero exponent sums, so its determinant is $\ell^{d-1}$. At the split prime use $(s)=\prod_i P_i$ and the $(L+1)^{d-1}$ norm-one fractional ideals $I_e=\prod_{i<d}(P_i/P_d)^{e_i}$ with $0\le e_i\le L$. Minkowski supplies $a_e\in I_e\setminus0$ with embeddings bounded by $b=c_d\ell^{(d-1)/(2d)}$. The integral ideals $(a_e)I_e^{-1}$ have norm at most $B_d=b^d$. Bounding each local ideal count by the ordered $d$-fold divisor function gives at most $B_d(1+\log B_d)^{d-1}$ possible ideals. Thus $L=\lceil B_d^{1/(d-1)}(1+\log B_d)\rceil$ forces a collision. The ratio $u=\pm a_e/a_{e'}$ has norm one and each embedding is at most $B_d$ in either orientation, since $|\operatorname{Nm}a_e|\ge1$. Orient so the $P_d$ valuation is nonnegative. All others are at least $-L$ and some are negative; clear the largest deficiency by $N^m$.

Compute the split prime ideals over the known $\mathbb F_s$, then use HNF and fixed-dimensional exact shortest vectors for the trace form. Grid size and entry bit lengths are polynomial in the stated parameters. Public small-conductor coverage via effective Chebotarev uses GRH; neither direction on a given mixed field does.

At fixed $m$ there are at most $\binom{dm+d-1}{d-1}-1$ off-center ideal allocations. Each supports $O_d((1+\log B)^{d-1})$ generators under cutoff $BN^m$: the integer trace of a nonidentity norm-one unit squared is at least $d+1$, giving uniform log separation in fixed $d$. This bounds the number of candidates, not the cost of finding them without $s$. [Source](../log/2026-12-09-cubic-norm-shell-descent.md#which-integral-points-are-being-counted); [finite check](../checks/cubic_norm_shell_descent.py).
