# Blanc, Docter, Strassle and Tan: Proof of the Aaronson–Ambainis Conjecture: An Exposition

Guy Blanc, Jordan Docter, Carmen Strassle and Li-Yang Tan, [arXiv:2611.11626v1](https://arxiv.org/abs/2611.11626v1), Nov. 8, 2026 · [PDF](aaronson-ambainis-exposition.pdf). Companion to [Turturean's primary paper](turturean.md).

Theorem 1 gives an influential variable for a bounded low-degree polynomial on the uniform Boolean cube. §1, under “The simulation conjecture”, spells out the consequence: approximate the acceptance probability of a $t$-query quantum decision algorithm with polynomially many classical queries on all but a small fraction of uniformly drawn input strings. Query cost is not total runtime; the choice of variables to query is part of that distinction.

Claim 1.1 concerns the **random-oracle** setting: after the influence theorem, $\mathrm{BQP}\not\subseteq\mathrm{HeurP}$ relative to a random oracle would imply the *unrelativized* separation $\mathrm{PromiseBPP}\ne\mathrm{PromiseBQP}$. No such antecedent is established there. Neither assertion settles $\mathrm P$ versus $\mathrm{BQP}$. In factoring, the oracle strings encoding modular exponentiation obey a strong arithmetic promise; a guarantee for most unstructured strings need not cover them.
