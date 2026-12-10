---
id: exact-controlled-linear-equations
title: Both exact commitment polarities for consistency of secretly selected linear equations
kind: lemma
status: proved
quantifier: "all polynomial-size systems over Z/h^f of polynomial numerical modulus, with complementary per-row tags on the stated good-mode domain"
assumes: []
depends_on: []
superseded_by: null
tags: [linear-algebra, square-cosets, perfect-zero-knowledge]
---

Let $S=\mathbb Z/h^f$ with $h$ prime, $h^f$ numerically polynomial. The rows $F_j(x)=y_j$ are public linear equations in $S^v$; each selection bit has two commitment tags, one binding and the other hiding, with the applicable orientation specified. Disjoint opening sets denote binding. A hiding tag has identical bit laws and, given the private witness, an opening-switch bijection in each commitment fibre. Then there are polynomial-size tags in **both** polarities for consistency of the selected system. When the incoming rails cease to be complementary outside the domain, the encodings are still well defined; correctness of these logical evaluations is only used on that domain.

To bind when inconsistent, encode $b$ by choosing uniform $x\in S^v$ and independently encoding every binary digit of $F_j(x)-b y_j$ with the tag binding iff $j$ is selected. Always-imposed rows may instead publish their residues. A common transcript openable to 0 and 1 gives a solution by subtracting the two $x$ values on each binding row. When a solution $x_0$ exists, switch $x$ to $x+(b'-b)x_0$. Binding row values stay unchanged; on hidden rows switch exactly the underlying openings whose digit changed. This is a bijection of the uniform coin spaces. It uses linear algebra on the known row labels only for the honest prover; no public algorithm selects the rows.

For the other polarity, build one system for each nonzero $a\in S$. Its variables are $\lambda_j$ and its constraints are $\sum_j\lambda_jF_j=0$, $\sum_j\lambda_jy_j=a$, and $\lambda_j=0$ for unselected rows. The last constraints use the complementary incoming tags. Apply the preceding inconsistency tag, then AND their binding bits over $a\ne0$: it binds iff the original system is consistent. Indeed a vector not in the image submodule admits an $S$-linear functional zero on the image and nonzero there. Smith reduction gives a direct sum of cyclic quotient modules; embed a summand $\mathbb Z/h^b$ in $S$ by $1\mapsto h^{f-b}$. Always-defined AND uses independent XOR shares of the bit and OR encodes the same bit in both children. If an AND hides, flipping just one hidden share switches its opening bijectively; a hidden OR switches both children. The output of this construction is again always of one of the two exact types even if input tags do not compute their intended predicates. Known factors allow computing the actual types and a switching map for the primal tag by solving its actual binding-row system, and recursively for its Boolean composites.

This is the exact analogue of the statistical construction [[statistical-difference-controlled-linear-solvability]], not an appeal to complement closure for PZK. [Reference decoding over nonfields](../checks/general_pzk_factor_record.py).
