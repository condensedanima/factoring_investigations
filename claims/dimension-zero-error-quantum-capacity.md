---
id: dimension-zero-error-quantum-capacity
title: An unassisted zero-error rate from the dimension of the channel's error space
kind: theorem
status: audited
quantifier: "all finite-dimensional memoryless quantum channels; the lower bound is attained whenever the input dimension is a multiple of the error-system dimension"
assumes: []
depends_on: [all-ranks-quantum-turan]
superseded_by: null
tags: [quantum-information, operator-systems, capacity, error-correction]
---

Let a quantum channel $\mathcal N$ have input $\mathbb C^n$ and Kraus operators $E_i$. Put $S=\operatorname{span}_{\mathbb C}\{E_i^*E_j\}$ and $d=\dim_{\mathbb C} S$. Then its **unassisted zero-error quantum capacity**, in qubits per use, satisfies
\[
                     Q_0(\mathcal N)\ge\max\{0,\log_2(n/d)\}.
\]
For every pair $n=dh$, with $d,h\ge1$ integers, the minimum capacity among channels with these parameters is **exactly** $\log_2 h$. In particular, if the channel has at most $R$ Kraus operators and $n=hR^2$, the minimum over such channels is precisely $\log_2 h$, attained even with minimal Kraus rank $R$. This concerns perfect correction at every block length, not a vanishing error probability or entanglement assistance. Neither random coding nor a computational conjecture enters the result.

**Proof of the rate.** Let $\alpha_q(S)$ be the maximum rank of a projection $P$ with $PSP=\mathbb CP$. By the Knill–Laflamme conditions this is the maximum dimension of a perfectly reversible subspace. The error system of $m$ independent uses is exactly $S^{\otimes m}$ by multiplication of the Kraus tensor products; its complex dimension is $d^m$. These definitions and the channel interpretation are [Duan–Severini–Winter, eq. (2), §§II–III](../papers/duan-severini-winter-zero-error.md). By taking tensor products of codes, $\log\alpha_q(S^{\otimes m})$ is superadditive; its normalized limit is the unassisted capacity. From [[all-ranks-quantum-turan]], an operator system of dimension $D$ on $\mathbb C^M$ has a code of rank at least $1+\lfloor (M-1)/(3D)\rfloor$: when the floor is positive apply the arbitrary-rank bound with this floor as $k$, and otherwise use any line. In particular this is at least $M/(3D)$ (divide the integer $M-1$ by $3D$). Substitution gives
\[
          \alpha_q(S^{\otimes m})\ \ge\ \tfrac13(n/d)^m.
\]
Take the binary logarithm and divide by $m$. The factor three disappears, and any channel can transmit a one-dimensional space. This proof uses codes on the full tensor power: it does not assume additivity of the quantum independence number.

**Matching noise.** For $n=dh$, dephase between $d$ orthogonal coordinate blocks of common dimension $h$, leaving each block intact. The Kraus operators are the block projections $P_b$ and $S$ is their span. On any code, the compression of some $P_b$ must be a nonzero scalar because their sum is $I$. Its rank cannot exceed $h$. One entire block is a code, so $\alpha_q(S)=h$. In $m$ copies the $d^m$ blocks all have dimension $h^m$ and the same proof gives equality at every block length. We make no assertion that the logarithmic lower bound is the exact minimum for each *nonintegral* ratio $n/d$.

**Matching the Kraus-rank bound.** Any Kraus family of size at most $R$ gives $d\le R^2$. To attain the rate with only $R$ Kraus operators and $n=hR^2$, take $R^2$ unit environment vectors $u_b$ in $\mathbb C^R$: the coordinate vectors $e_i$ and the vectors $(e_i+e_j)/\sqrt2,(e_i+i e_j)/\sqrt2$ for $i<j$. Their projectors span the real vector space of Hermitian matrices: subtract the diagonal terms to recover both off-diagonal Hermitian matrix units. They therefore form a basis after complexification. Index $R^2$ input blocks of dimension $h$ by $b$ and apply the isometry $|b,a\rangle\mapsto|b,a\rangle\otimes u_b$, discarding the environment. Its $R$ Kraus operators are diagonal on blocks, and independent because the $e_i$ occur among the $u_b$. Their products have scalar block entries $\overline{u_{b,i}}u_{b,j}$. The full rank of the projector coordinate matrix implies that these products span **all** block projections. Thus its error system equals that of the preceding dephasing example although these channels need not coincide. The same block-rank bound applies to every tensor power. This supplies sharp examples with a minimal environment of dimension $R$, not $R^2$.

[Exact channel and two-use controls](../checks/zero_error_block_channels.py). A cold review checked the rate, the block and minimal-environment examples, and the Kraus-product criterion, taking [[all-ranks-quantum-turan]] as its declared input. Tensoring the earlier [Zhang Theorem 2.1](../papers/zhang-tough-error-models-v2.md) gives the same rate lower bound: this consequence is not evidence that the all-ranks scaling is new. No application to integer factoring is established.
