---
id: disjoint-short-log-spans-no-persistence
title: Disjoint quadratic parity spans can miss every untrained point on every unit anchor
kind: counterexample
status: proved
quantifier: "single ordinary-unit instance N=130309, h=9, all unit anchors, exact quadratic features and prescribed training length"
assumes: []
depends_on: []
superseded_by: null
tags: [short-logarithms, parity, held-out-rank, finite-counterexample]
---

Disjointness of the two parity training spans in [the short-log calibration proposal, (3)](../log/2026-12-04-adaptive-shift-observable.md) does **not** imply that an untrained point belongs to either span. For $N=311\cdot419$ and $h=9$, with exactly the proposed features and training length, every unit anchor misses at every remaining point of its orbit.

The orbit length is $R=32395$ and the training interval is $0\le t<2L=31314$. In the augmented coordinate $(1,\Phi_h(sh^t))$ the orbit matrix has full column rank $R$ at both $s=1$ and $s=2$, by [the standalone exact GF(2) calculation](../checks/short_log_parity_spans.py) (`--case toy`; [recorded ranks and versions](../checks/short_log_parity_spans.json)). Thus no column is in the linear span of any disjoint subset of the others. The leading coordinate identifies the relevant affine combinations. In particular the two training spans are disjoint and every held-out point misses both.

Multiplying the anchor by a power of $h$ permutes the full orbit. Negating it complements all raw interval bits on units, inducing an invertible linear change on the augmented quadratic coordinates, since $(1+x_i)(1+x_j)=1+x_i+x_j+x_ix_j$ over $\mathbb F_2$. The certified order of $9$ equals the cardinality of the full square subgroup. Both primes are $3\bmod4$ and $(2/N)=-1$, so the four cosets are represented by $1,-1,2,-2$. This proves the statement for all unit anchors. The 1,081 held-out shifts comprise 541 even and 540 odd. The ordinary-unit bucket for this $N$ is inactive: **this does not refute** the asymptotic calibration conjecture (4), or assert anything about the two-torus orbit. [Full argument and independent large-orbit controls](../log/2026-12-04-short-log-parity-spans.md).
