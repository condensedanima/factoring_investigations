---
id: sharp-one-qubit-noise-threshold
title: Sharp thresholds for retaining one qubit against an arbitrary error space or a bounded environment
kind: theorem
status: proved
quantifier: "all admissible error dimensions and all input dimensions; no orthogonality, trace or commutativity promise on the arbitrary-error model"
assumes: []
depends_on: [rank-two-quantum-turan, dimension-zero-error-quantum-capacity]
superseded_by: null
tags: [quantum-information, zero-error, error-correction, extremal]
---

For arbitrary $e$-dimensional complex linear error spaces in $M_n$ ($1\le e\le n^2$), let $c(e,n)$ be the minimum over these spaces of their largest exact correcting code dimension. Then
\[
 c(e,n)=1\quad\Longleftrightarrow\quad n\le e^2+1,\qquad
 c(e,n)=2\quad\text{if }e^2+1<n\le2(e^2+1).
\]
In particular $c(2,6)=2$, an example left open by [Zhang, Theorem 1.1 and §7](../papers/zhang-tough-error-models-v2.md). For trace-preserving channels with **at most $R$ Kraus operators**, the corresponding thresholds are $R^2$ rather than $e^2+1$. More precisely, both the minimum one-use code rank and the minimum *regularized unassisted zero-error quantum capacity* are determined on the entire transition range:

| input dimension | minimum exact one-use rank | minimum capacity (qubits per use) |
|---|---:|---:|
| $n\le R^2$ | 1 | 0 |
| $R^2<n\le2R^2$ | 2 | 1 |

For $n>R^2$ the one-use rank is at least two irrespective of any other parameter. Thus just one extra input dimension, from $R^2$ to $R^2+1$, forces a **whole qubit per use**, not merely a positive asymptotic rate tending to zero. The previously available logarithmic rate guarantee $\log_2(n/R^2)$ tends to zero on this sequence and need not guarantee a qubit in one use.

**Lower bounds.** Adjoin the identity to the $e^2$ products of basis errors. This operator system has dimension $\le e^2+1$. For a trace-preserving channel the identity is already the sum of the diagonal products, so its dimension is $\le R^2$. In either model [[rank-two-quantum-turan]] applies whenever the corresponding bound is strictly less than $n$. Exact reversibility is Knill–Laflamme. In the channel case tensor powers of the one-use qubit code guarantee rate at least one. The existence of any line gives the trivial lower bounds in the first row.

**Upper examples.** For arbitrary errors [Zhang, Theorem 1.1 and §3](../papers/zhang-tough-error-models-v2.md) constructs size-$e$ error spaces with largest code dimension $\lceil n/(e^2+1)\rceil$. For channels, put $t=\min(n,R^2)$. Choose $t$ of the $R^2$ unit environment vectors from [[dimension-zero-error-quantum-capacity]], whose rank-one projectors are linearly independent (a subset of a basis). Split the $n$-dimensional input into $t$ nonempty coordinate blocks of sizes as equal as possible, flag each block by its corresponding unit environment vector in a Stinespring isometry, then discard that environment. The Kraus-product coefficient matrix has row rank $t$, so these products span the entire block algebra; the number of Kraus operators is at most $R$ even when $t<R$. The block of maximal size $h=\lceil n/t\rceil$ is a code; conversely one nonzero compressed block projection must have rank equal to the code dimension and at most $h$. In tensor power $m$ the maximal block size is $h^m$. This supplies the upper examples at every block length, with no assumption on additivity of a general channel. [Computational controls for the channel construction](../checks/zero_error_block_channels.py).

This solves the first transition rather than every rounding ambiguity of $c(e,n)$. In particular it does not assert $c(e,n)=2$ is impossible for $n>2(e^2+1)$. It is not a classical factoring algorithm.
