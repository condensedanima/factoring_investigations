---
id: exact-symmetric-power-quantum-codes
title: One logical mode space whose symmetric powers exactly correct prescribed many-particle noise
kind: theorem
status: proved
quantifier: "every fixed maximum particle count s, all finite families of Hermitian errors on the symmetric tensor powers, unbounded numbers of modes and observables"
assumes: []
depends_on: [polynomial-exact-round-sections]
superseded_by: null
tags: [quantum-error-correction, bosons, symmetric-powers, exact-roundness]
---

Fix $s$. For each $1\le j\le s$ give a Hermitian family $\mathcal A_j$ on $\mathrm{Sym}^j(\mathbb C^n)$; put $t=\sum_j|\mathcal A_j|$. For $n\ge P_{2s}(k,t)$ from [[polynomial-exact-round-sections]], there is a single complex $k$-plane $C\subset\mathbb C^n$ such that **every** $A\in\mathcal A_j$ compresses to a scalar on **all** of $\mathrm{Sym}^j C$. In particular choose Hermitian bases of the spans of the Knill–Laflamme products of the specified error operators. For each particle count $j$ this then corrects those errors on the entire $\binom{k+j-1}{j}$-dimensional symmetric code, including entangled superpositions. The code is not an arbitrary subspace of the many-particle Hilbert space: it consists of *all* symmetric states in the same $k$ one-particle modes. There is no claim about coherences between different particle counts without separate cross-sector conditions.

The real proof of [[polynomial-exact-round-sections]] works over complex ambient and parameter spaces for **real polynomials in the real and imaginary coordinates**. In the linear base case require $\ell(x)=\ell(ix)=0$ for each real functional; this costs at most one complex codimension per functional. Take complex orthogonal complements and complex-linear isometries $J_i$, and replace $O(K)$ by $U(K)$ for the averaging. Its action is still transitive on the unit sphere and $Q=\sum |x_i|^2$ is invariant. In collecting coefficients expand the old block in its $2\dim_{\mathbb C}V$ real coordinates; the resulting number of coefficients is bounded by $T=t(D+1)\binom{2W+D}{D}$, so use **this enlarged $T$** throughout the recurrence in the real theorem for the complex bound. The quotient for each color also uses real coordinates: use $h=\binom{2K+D-1}{D}$, $L=th+1$. Thus $P_{2s}$ in this statement denotes that complex-dimension version, still polynomial in $(k,t)$ at fixed $s$. All coefficients of positive even degree below the current degree in the new block restrict to powers of its Hermitian norm. The colorful combination and the final similarity are complex-linear. Treating a real $2k$-plane in $\mathbb C^n$ as a complex $k$-plane would *not* prove the result.

Apply this complex version to $f_A(z)=\langle z^{\otimes j},A z^{\otimes j}\rangle$, of real degree $2j$. On $C$ it equals $c_A\|z\|^{2j}$. In an orthonormal mode basis the coordinates of $z^{\otimes j}$ in the normalized occupation basis are $\sqrt{j!/\alpha!}\,z^\alpha$, $|\alpha|=j$. The polynomials $\bar z^\alpha z^\beta$ are linearly independent over $\mathbb C$: $(z,\bar z)$ is an invertible complex-linear change of the formal real and imaginary variables. Comparing coefficients therefore gives $P_{\mathrm{Sym}^j C}A|_{\mathrm{Sym}^j C}=c_AI$. The polarization step would fail if the test were known only on the members of one basis. It also explains why using complex rather than real modes matters.

For rational input, real polynomial equations for a complex isometric frame and the displayed matrix compressions give exact real-algebraic representatives by semialgebraic sampling. No complexity claim polynomial in growing $k$ is made for that computation. No arithmetic period or factor-dependent probability has been obtained.
