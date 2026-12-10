---
id: constructive-cubic-to-diagonal-reduction
title: Constructive polar descent reduces many-variable cubic point search to rational diagonal cubics
kind: theorem
status: proved
quantifier: "each fixed t>=1; arbitrary rational cubics in n>=binom(k+1,2)+k(R_{2k}-1)+1 variables (k=t(t-1)), and smooth rational cubics in n>=5*2^{t-1}-4 variables"
assumes: []
depends_on: ["unconditional-five-variable-isotropy","indefinite-compression-quadratic-hasse"]
superseded_by: null
tags: ["cubic-hypersurfaces","diagonal-cubics","polar-quadrics","rational-points"]
---

Assume a polynomial-bit-time oracle finds a nonzero rational zero of every rational diagonal cubic in $t$ variables (for instance $t=7$, where solubility holds analytically by Baker and H. Li). Then there is an unconditional factor-free expected-polynomial-bit-time algorithm finding a nonzero rational zero of:
1. **Every** rational cubic (smooth or singular) in $n\ge\binom{k+1}{2}+k(R_{2k}-1)+1$ variables, where $k=t(t-1)$ and $R_j=8j^2+3j$ ($n=2{,}382{,}262$ at $t=7$, polynomial in $t$ rather than Brauer's iterated exponential);
2. **Every smooth** rational cubic in $n\ge k_t=5\cdot 2^{t-1}-4$ variables ($k_7=316$ at $t=7$).

Conversely, any uniform solver for smooth cubics in any fixed $n\ge 10$ solves diagonal cubics in that arity. No polynomial-bit solver for the diagonal step is constructed here; moreover, over $\mathbb Q(t_1,\ldots,t_m)$ with the ordered monomial valuation $v(t_i)=e_i\in\mathbb Z^m$, nonzero terms $t_i x_i^3$ have distinct valuations mod $3\mathbb Z^m$, ruling out any universal rational formula for diagonal cubics in any number of variables.

**Proof of (1).** First solve arbitrary $k$ homogeneous quadrics over $E=\mathbb Q(i)$ in $m>k(R_{2k}-1)$ variables without factoring: if some nonzero complex pencil member $A=\sum\lambda_j A_j$ has rank $h<R_{2k}$, let $d=\dim_E\langle\lambda_j\rangle_E$; killing $h$ spanning rows of $A$ on $E^m$ costs at most $hd\le(R_{2k}-1)d$ $E$-linear constraints and eliminates $d$ independent $E$-quadrics by coefficient expansion, preserving $m>k(R_{2k}-1)$. Otherwise minimum complex rank is $\ge R_{2k}$; a regular complex zero exists automatically, and realifying $x+iy$ yields $2k$ rational quadrics of minimum complex pencil rank $\ge R_{2k}$ (its complexified pencil splits into $\sum\alpha_j A_j$ and $\sum\beta_j\overline A_j$), solved in expected polynomial bit time by [[indefinite-compression-quadratic-hasse]]. Starting from rational $v_1$, iteratively adjoin $k=t(t-1)$ $E$-directions killing the $j(j+1)/2$ linear and $j$ quadratic polar forms of previous directions (stopping via conjugate chord if any $F(u)=0$). Group the $k$ new directions into $t-1$ blocks of $t$, kill each block's imaginary cubic coefficients with the $t$-variable rational diagonal oracle to obtain $t-1$ rational-valued diagonal directions, solve the resulting $t$-variable rational diagonal cubic with $v_1$, and descend the resulting $\mathbb Q(i)$-zero to $\mathbb Q$ by its conjugate chord.

**Proof of (2).** For a smooth rational cubic $P$ in $k\ge 2l+4$ variables, the gradient map is finite, so the Hessian corank-$\ge 2$ locus has projective codimension $\ge 2$. A generic real line from $v$ to $-v$ avoids it, giving a balanced nonsingular Hessian; pick nearby rational $v$ with $a=P(v)\ne 0$ and smooth hyperplane section $C=P|_H$. On $H$, the nonsingular balanced polar quadric $q|_H$ loses only the sign of $a$, so [[unconditional-five-variable-isotropy]] splits $l$ rational hyperbolic pairs to give an isotropic $l$-space $U$. The contact locus of $C$ and $Q=\{q|_H=0\}$ is finite ($\nabla C(x)=Ax$ has no points at infinity by smoothness of $C$), so Kleiman transversality under $\mathrm{SO}(q|_H)$ yields a rational orthogonal translate $U'$ where $P|_{U'}$ is smooth in $l$ variables, giving $a z^3+P_l(w)$. Iterating $k_1=1$, $k_j=2k_{j-1}+4$ produces a rational diagonal $t$-section at $k_t=5\cdot 2^{t-1}-4$.

[Full proofs and primary citations](../log/2026-12-09-nine-var-smooth-cubic-points.md#general-cubics-a-constructive-polar-reduction-not-a-first-point-theorem); [polar controls](../checks/nine_var_smooth_cubic_points.py).
