---
id: statistical-difference-controlled-linear-solvability
title: A single Statistical Difference pair tests span membership with statistically controlled columns
kind: lemma
status: audited
quantifier: "every explicit polynomial-size additive matrix over Z/d, d>=2, with promised SD-controlled columns and an explicit right-hand side"
assumes: []
depends_on: []
superseded_by: null
tags: [statistical-zero-knowledge, linear-algebra, secret-sharing, statistical-distance]
---

Suppose the columns $v_j$ of a matrix over $R=\mathbb Z/d$ and a target $v$ are public. Column $j$ is enabled if its promised SD instance is **close**, disabled if it is **far**. The bit $v\in\langle v_j:j\text{ enabled}\rangle_R$ has a deterministic polynomial-time reduction to Statistical Difference, in either orientation. This does not require a field or a primitive target in the quotient. The input can include constant columns. The proof is a secret-sharing construction in this specific linear presentation. For the general relation between secret sharing and SZK see [Vaikuntanathan–Vasudevan](https://eprint.iacr.org/2015/281); we claim no novelty for that principle.

Polarize each pair $(P_{j,0},P_{j,1})$ to distance $<\epsilon$ or $>1-\epsilon$ by [Sahai–Vadhan, Lemma 3.3](../papers/sahai-vadhan-statistical-difference.pdf), taking $\epsilon<1/(100(1+u\lceil\log_2d\rceil))$ for $u$ columns. For a secret bit $b$ our circuit draws independent uniform $a_j\in R$ and emits

$$bv+\sum_j a_j v_j,\quad \big(P_{j,\operatorname{bit}_t(a_j)}\text{ on fresh coins}\big)_{j,\,0\le t<\lceil\log_2 d\rceil}.$$

Conceptually replace all enabled encodings by $P_{j,0}$, and give each disabled encoding disjoint bit supports. For the latter, partition outputs into $P_{j,0}\ge P_{j,1}$ and its complement and condition each bit-law on its own side. The sum of the two removed masses is $1-\mathrm{TV}(P_{j,0},P_{j,1})<\epsilon$. Each ideal conditional distribution is therefore within $\epsilon$ of its real counterpart even for a biased bit. These replacements are for the distance proof only; the two circuits need no decoder. A hybrid gives error $\le u\lceil\log_2 d\rceil\epsilon$ in each law. Uniform residues use capped binary rejection with an additional total error $<1/100$.

In the ideal law the disabled coefficients are determined by their encodings. The enabled encodings carry no information and the sum of their columns is exactly uniform on the enabled span. Subtract the disabled contribution: the two ideal distributions coincide if $v$ is in the span and are disjoint otherwise, for **any** submodule. The real instances have a constant promise gap (e.g. $<1/3$ or $>2/3$). Complement closure of SD can interchange the two answers; constant-depth or NC¹ conditions on earlier SD bits may themselves generate the column controls by [Sahai–Vadhan, Corollaries 4.14 and 5.19](../papers/sahai-vadhan-statistical-difference.pdf). A constant number of polynomial-size reduction compositions remains polynomial.

**Unknown matrix entries.** If every entry $B_{t,i}\in R$ of a rectangular matrix is specified by one-hot SD predicates for $B_{t,i}=c$, $d$ polynomially bounded in the input length, the consistency of $B\gamma=y$, with an optional constraint $\gamma_{i_0}=u_0$, also reduces to SD. Use an always-enabled column for each $\gamma_i$ and an enabled column for $x_{t,i,c}$ iff $B_{t,i}=c$, in the expanded fixed system

$$\sum_c x_{t,i,c}-\gamma_i=0,\qquad \sum_{i,c}c\,x_{t,i,c}=y_t,\qquad \gamma_{i_0}=u_0.$$

A missing column sets its variable to zero. Precisely one copy per cell survives. The fixed right-hand side is in the span iff the original constrained system is consistent. There is no computation of a determinant by an NC¹ combiner. [Exact coset, nonfield and gated-matrix fixtures](../checks/controlled_span_distance.py).
