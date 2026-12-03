# Bartosz Źrałek: A deterministic version of Pollard's p−1 algorithm

[arXiv:0707.4102](https://arxiv.org/abs/0707.4102) · [PDF](zralek-pollard.pdf).

Theorem 4.2: given units $a,b$ with known orders $s^v,s^w$ for a prime $s$, the deterministic procedure PH either returns a proper divisor or establishes that $\langle a,b\rangle$ is cyclic. Corollary 4.3 extends split-or-generator to a supplied list with **completely factored** orders. Corollary 4.6(i) obtains a deterministic $O(B(\ln n)^5)$ bound when a prime divisor $p$ has $B$-smooth $p-1$, for $B\ge\ln n$. The paper does not assert this promise for arbitrary composites.

For a single specified small prime one can extract just that primary component from supplied, even rank-deficient, integer relation rows: [[partial-relations-primary-split]] ([derivation](../claims/partial-relations-primary-split.md)). The unresolved task is to obtain rows on which the local reductions differ.