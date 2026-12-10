---
id: rank-two-quantum-turan
title: The sharp dimension threshold for a two-dimensional quantum anticlique
kind: theorem
status: audited
quantifier: "every complex operator system in M_n, n >= 2"
assumes: []
depends_on: []
superseded_by: null
tags: [quantum-information, operator-systems, algebraic-topology, compression]
---

**Theorem.** Let $\mathcal V\subset M_n(\mathbb C)$ be a complex linear subspace containing $I$ and closed under adjoints. If $d=\dim_{\mathbb C}\mathcal V<n$, there is a rank-two orthogonal projection $P$ with $P\mathcal V P=\mathbb C P$. The diagonal system of dimension $n$ has no such projection. In Weaver's notation, $T^\downarrow(n,1)=n$ for every $n\ge 2$.

**The ordered-line space.** Choose a Hermitian basis $I,A_1,\ldots,A_{d-1}$: the Hermitian part is a real form of $\mathcal V$. For $d=1$ any plane works. On $\mathbb P^{n-1}_{\mathbb C}\times\mathbb P^{n-1}_{\mathbb C}$ use homogeneous column vectors $v,w$. The ordered lines they encode are $[v]$ and $[\bar w]$, **not** $[v]$ and $[w]$. Put
\[
Y=\{w^t v=0\},\qquad \tau([v],[w])=([\bar w],[\bar v]).
\]
$Y$ is the smooth incidence variety of complex dimension $2n-3$ (a $\mathbb P^{n-2}$-bundle over $\mathbb P^{n-1}$). The two encoded lines are orthogonal, so the swap $\tau$ acts freely. Write $a_Y$ for the mod-two degree-one class of $Y\to Y/\tau$. For a fixed unit vector $e$, the unit sphere of $e^\perp$ gives an equivariant map
\[
 S^{2n-3}\longrightarrow Y,\qquad u\longmapsto ([e+u],[\overline{e-u}]).
\]
The two lines are orthogonal since $\|e\|=\|u\|=1$ and $u\perp e$; $-u$ swaps them. Thus $a_Y$ pulls back on the quotients to the generator of $H^1(\mathbb RP^{2n-3};\mathbb F_2)$. In particular $a_Y^j\ne0$ for $0\le j\le 2n-3$.

**Eliminating all off-diagonal entries.** In $Y$ take the common section
\[
 X=\{([v],[w])\in Y:w^t A_i v=0\quad(1\le i<d)\}.
\]
Each equation is a hyperplane in the Segre embedding, and its zero set is $\tau$-invariant because $A_i^*=A_i$. First take a generic Hermitian tuple. Each successive section is smooth of the expected dimension: by Bertini this holds on a nonempty complex Zariski-open set of tuples of matrices, since the full Segre hyperplanes have no base point. Hermitian matrices are a real form of the entire matrix space, hence tuples in that open set are Euclidean dense in Hermitian tuples. Put $m=\dim_{\mathbb C}X=2n-d-2$.

The weak Lefschetz hyperplane theorem gives $H^j(Y,X;\mathbb F_2)=0$ for $j\le m$. Explicitly, for each smooth hyperplane section of dimension $t$ the restriction is an isomorphism below $t$ and injective at $t$; compose the restrictions and use the exact sequence of the pair. For the coefficient issue see [Voisin, §1.2.2, Theorem 1.23 and (1.9)](../papers/voisin-lefschetz-excerpt.md): the affine complement of a hyperplane section in a smooth complex $b$-fold has a CW model of real dimension at most $b$, and compact supports and duality give the stated relative vanishing over $\mathbb F_2$.

The vanishing also holds for the quotient pair in that range. Indeed the relative Borel cohomology spectral sequence for $C_2=\langle\tau\rangle$ has second page $H^p(C_2;H^q(Y,X;\mathbb F_2))$ and abuts to $H^{p+q}(Y/\tau,X/\tau;\mathbb F_2)$, because both actions are free. Every entry of total degree at most $m$ is zero, regardless of the action on the higher coefficient groups. It follows that $H^j(Y/\tau)\to H^j(X/\tau)$ is injective through $m$. In particular the covering class $a_X=a_Y|_{X/\tau}$ has $a_X^{d-1}\ne0$, since $d<n$ gives $m\ge d-1$.

**Equating the diagonal entries.** For the line $L=[x]$ put $h_i(L)=x^*A_i x/(x^*x)\in\mathbb R$. The map
\[
 X\longrightarrow\mathbb R^{d-1},\qquad ([v],[w])\longmapsto (h_i([v])-h_i([\bar w]))_{1\le i<d}
\]
is odd under $\tau$. Were it nowhere zero, normalization would give an equivariant map to $S^{d-2}$. The double cover of $X/\tau$ would pull back from $S^{d-2}\to\mathbb RP^{d-2}$, forcing $a_X^{d-1}=0$. At a zero, the two orthonormal line representatives therefore have equal diagonal entries for every $A_i$, and both off-diagonal entries vanish by the equations of $X$ and Hermiticity. Their span is the required plane. This argument uses ordinary mod-two cohomology of a **free** quotient, not a Lefschetz assertion about real fixed points.

**All systems and sharpness.** Approximate an arbitrary Hermitian tuple by generic ones, keeping $I$ fixed. The resulting rank-two orthogonal projections have a convergent subsequence; rank stays two since $P=P^*=P^2$ and $\operatorname{tr}P=2$ are closed. The compression equalities pass to the limit in the form $PA_iP=\tfrac12\operatorname{tr}(PA_i)P$. Conversely, if the whole diagonal algebra compressed to scalars, each $P e_j e_j^* P$ would be a scalar multiple of a rank-two projection of rank at most one, hence zero. Summing gives $P=0$, a contradiction.

**Scope and comparison.** [Weaver, Theorems 2.10–2.11 and the conjecture following them](../papers/weaver-lower-quantum-turan.md), gives a square-root-order general lower bound for $T^\downarrow(n,1)$ and conjectures $T^\downarrow(n,k)=\lceil n/k\rceil$. [Allen–Kornell, Theorem 2.4](../papers/allen-kornell-quantum-ramsey.md), establish the equality for $3k<n\le4k$, including $T^\downarrow(4,1)=4$. The theorem here proves the full **$k=1$** slice (rank **two**, not rank one); it makes no claim to settle $k\ge2$. For a channel take $\mathcal V=\operatorname{span}\{E_i^*E_j\}$, with $E_i$ its Kraus operators: the scalar compressions are precisely the Knill–Laflamme conditions for storing one qubit without error. For algebraic inputs real quantifier elimination can find a projection; no efficient uniform construction, quantum simulation or integer-factoring algorithm is asserted. The point of departure was [[indefinite-compression-quadratic-hasse]], not a dependency of the proof.

[Exact checks of incidence, conjugation, compression, and the diagonal boundary](../checks/rank_two_quantum_turan.py). These finite checks do not test weak Lefschetz or prove the universal theorem.

Cold mathematical review (2026-12-06): the incidence equations, coefficient-field Lefschetz argument, quotient spectral sequence, endpoint $d=n-1$, compactness, diagonal counterexample and the cited Turán statements were checked with no unresolved finding. The proof of the standard Bertini and Borel theorems was not itself audited; the optional computational remark is not used for existence.
