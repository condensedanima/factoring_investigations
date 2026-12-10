# Proper-gcd readouts of carries and coherent multiplication

Let $N=pq$ with $p<q$ distinct odd primes. Write $B=\{u:1<\gcd(u,N)<N\}$ and $b=|B|/N=1/p+1/q-2/N$. An outcome in $B$ gives a divisor immediately. An arbitrary algorithm that receives several non-divisor outputs and subsequently computes a factor is a different readout.

For a sum of closed Gaussian branches of total absolute weight $L$, the **unnormalized** Born mass of $B$ on one full-rank output is at most $bL^2$. This includes coherent interference between *every* pair of labels. For pure odd-modulus circuits a different argument applies after any fixed number $t$ of coherent multiplications, with arbitrarily many Gaussian gates between them. Either a bounded-format algebraic test on the public gate data separates the primes, or the proper-gcd mass is $O_t(p^{-1/2}+q^{-1/2})$. The proof uses the fact that a probability over *every field extension* has a Frobenius trace formula with integral multiplicities. Neither bound rules out general classical postprocessing. In particular I find no general $\Omega(\log N)$ multiplication-count lower bound for factoring.

For quadratic graph experiments and one explicit two-multiply Kloosterman circuit, the conclusion extends to **arbitrary efficient decoders of the whole tagged Fourier word**. Outside an event of probability $O(1/p+1/q)$, their records have a public parametrization by an orientation and one challenge-independent scalar. The scalar's unknown law is dominated by 36 times uniform. Verified factors survive replacing it by a uniform candidate; QR decisions survive after calibrating candidates by random square masks.

## 1. Closed Gaussian branches

Use the [corrected constant-carry expansion](2026-12-09-constant-carry-gaussian.md), over $M=2N$. A branch $h$ is a normalized Gaussian state $v_h$; its complex coefficient is $c_h$ (a product for several carry gates). For any orthogonal event projector $E$ and **any subset** $C$ of labels,

$$\left\|E\sum_{h\in C}c_hv_h\right\|^2\le\left(\sum_{h\in C}|c_h|\sqrt{\Pr_h(E)}\right)^2.\tag{1}$$

This is the triangle inequality in the event subspace. In particular one need not estimate fourth moments of an incomplete Kloosterman sum to bound total mass there.

A full odd-unit Hessian in the final Fourier path sum gives constant absolute amplitude on the odd output space, by completion of the square. Here the final Fourier transforms are on all measured variables and the path sum has no residual affine support constraint. The parity component tensors off by CRT; it need not be flat. Thus $\Pr_h(B)=b$, and (1) gives $bL_C^2$, $L_C=\sum_{h\in C}|c_h|$. For $k$ carry gates, $L_C\le (C_0\log(2N))^k$. For the union of the coordinate tests on $m$ outputs replace $b$ by $\min(1,mb)$.

There is an intrinsic version for partial Fourier transforms, singular branches, or a projected affine output. Strip off the parity register by CRT, absorb the initial Gaussian into the circuit, and start at $|0\rangle$. Conjugate the final coordinate character $Z_i(s)$ back through the branch. It becomes $e_N(sd)W(sa,sc)$, where $W$ is the symmetric Weyl operator with translation part $sa$. Its $|0\rangle$ matrix element vanishes unless $sa=0$; if $sa=0$ the Weyl half-pairing vanishes too. By Fourier inversion the coordinate is uniform on $d+g\mathbb Z/N$, $g=\gcd(N,a_1,\ldots,a_m)$. All these quantities come from affine symplectic updates modulo the public $N$. If $1<g<N$ we already have a factor. If $g=N$, inspect $\gcd(d,N)$: the coordinate is deterministic, and either reveals a factor from the label or gives no mass to $B$. Every other case has $g=1$ and mass $b$. This specifies the support-gcd check needed for general branch programs; a public translation by an already known divisor is not a hidden success. A globally singular branch with nonexposing support need not be discarded.

Let $W$ be the absolute weight of labels giving a proper gcd in these checks, or in the gate/branch evaluator. Then the physical proper-gcd probability on the union is at most $(L\sqrt{mb}+W)^2$. If it exceeds $\eta$ when $L\sqrt{mb}\ll\sqrt\eta$, a single suitable envelope draw detects a factor with probability $\Omega(\sqrt\eta/Z_{\rm env})$, where the envelope normalization is $O((C_0\log(2N))^k)$ for $k$ usual carries. This is a dichotomy, not an upper bound on $W$ for arbitrary chosen chirps. Classification must use a **proper** gcd with $N$; the parity factor and label $h=N$ are not factors of interest.

A coherent sum over selected labels is not in general a unit vector. Dividing (1) by its squared norm gives the *conditional* bound if a normalized closed state is meant. When the total discarded weight is $W' <1$, its norm is at least $1-W'$. Without a norm or success-probability condition arbitrary renormalization is not an operational lower bound. The next circuit admits a uniform norm lower bound.

### One carry, arbitrary input chirp, exact mass

Start from $|+,+\rangle$ and apply the diagonal chirp $e_M(ax^2+b'y^2+dxy+\ell x+j y)$, the quotient-parity carry on $xy$, and the full Fourier transform. Diagonal chirps on both sides of the carry combine. Take

$$C=\{h\ \text{odd}:\gcd(h,N)=\gcd(4ab'-(d+h)^2,N)=1\},\qquad c_h=\frac{2}{N(1-e_M(-h))}.$$

Here and below the Fourier sign in the measurement is positive. For $r=p,q$, use $\psi_r(w)=e_r((M/r)^{-1}w)$. Define $A_r(h,l)=1$ if $h=l\bmod r$ and $1/r$ otherwise. Put $T_h(y)=(d+h)y+\ell$ and

$$Z_r(h,l)=\begin{cases}
r^{-2}\sum_y\psi_r((T_l(y)^2-T_h(y)^2)/(4a)), &a\ne0\bmod r,\\
r^{-1}\#\{y:T_h(y)=T_l(y)=0\}, &a=0\bmod r.
\end{cases}$$

The exact closed mass of a proper gcd of the **first** frequency is

$$\boxed{\sum_{h,l\in C}c_h\overline{c_l}\,[Z_p A_q+A_p Z_q-2Z_p Z_q](h,l).}\tag{2}$$

The denominator for a normalized closed state is the same sum with kernel $A_pA_q$. Indeed $A_r$ is the unconstrained inner product of the two branches, computed before the Fourier transform by summing $\psi_r((h-l)xy)$. Restricting the first frequency to zero and using Parseval on the second gives $r^{-3}\sum_y (\sum_x\psi_r(ax^2+T_h x))\overline{(\sum_x\psi_r(ax^2+T_l x))}$. Evaluating the one-variable sums gives $Z_r$. In particular $Z_r(h,h)=1/r$ for each closed $h$, including $a=0$ since $d+h$ is then invertible. Every odd $h$ has the same parity component, so its pairwise Gram entry is 1. Exactly one local zero is the indicator $1_p+1_q-2\,1_p1_q$. These facts prove (2) and the $bL_C^2$ bound for every chirp in the formula.

For $p,q>9$, at least one of $1,3,5,7,9$ is closed: all are units and the monic determinant condition excludes at most two values at either prime. In the pre-Fourier norm, restrict $x$ to units modulo $M$. For each such $x$, uniform $y$ makes the harmonics of $xy$ orthogonal. Hence

$$\left\|\sum_C c_h v_h\right\|^2\ge \frac{\varphi(M)}{M}\sum_C |c_h|^2\ge \frac{\varphi(M)}{M}\left(\frac{2}{9\pi}\right)^2.$$

The last inequality uses $\sin t\le t$. Thus the **normalized** one-carry closed mass is also $O(b\log^2 N)$, uniformly in the chirp. With a bounded small prime the asymptotic upper bound is vacuous. A genuine small-root exceptional harmonic, for example $d+h=0\bmod p$ with $a=0$, is not a counterexample to this closed-branch statement.

### Diffusion and the QR qualification

For a register, or a block of registers, of total size $D$, the sign $2\mathbf1_0-1$ has Fourier coefficient $2/D-1$ at zero and $2/D$ elsewhere. Its norm is **$3-4/D$** for $D\ge2$. The two Fourier conjugations give reflection about the uniform state. Each such diffusion costs a factor below 3 in $L$, even for a joint reflection; the off-DC labels can be drawn uniformly. Equation (1) therefore applies unchanged, with $3^s$ for $s$ diffusions. In the different oracle model that directly marks $B$, $j$ optimal Grover iterations from uniform have mass $\sin^2((2j+1)\arcsin\sqrt b)\le(2j+1)^2b$. For balanced semiprimes the query scale for this density is $N^{1/4}$, **not** $\sqrt N$. This oracle formula is not a query lower bound for arbitrary carry circuits. On balanced semiprimes the Gaussian weight bound alone forces $k\log\log N+s=\Omega(\log N)$ for constant nonexposing proper-gcd mass on polynomially many outputs, not a square-root count of diffusion gates.

On Jacobi-positive challenges, any QR distinction made by this *rare gcd flag* is bounded by the sum of its masses on the two instances. There is no analogous information-theoretic bound for all classical readouts based merely on the presence of public Jacobi symbols in an amplitude. A Gaussian circuit can just output its public input $\mu$; the output ensembles for uniform squares and uniform double nonsquares then have disjoint supports. For efficient tests, the appropriate conclusion is the previous additive BPP simulate-or-factor theorem. For clarity, on two sampled pure Gaussian branches with amplitudes $v,w$, their diagonal-test matrix element is estimated by sampling $u$ from $(|v|^2+|w|^2)/2$ and scoring $2T(u)v(u)\overline{w(u)}/(|v(u)|^2+|w(u)|^2)$; the score is bounded by 1 for $|T|\le1$. Gaussian affine-support sampling and the two Gauss evaluations either succeed or expose a factor. Envelope sampling of the two labels costs $O(L_{\rm env}^2)$ in score magnitude. Thus an efficient constant-carry QR decision with inverse-polynomial gap can be transferred to a classical randomized decision, returning a factor if found. An unconditional ban on an arbitrary efficient decision would, among other things, have to exclude a BPP QR algorithm in the allowed classical pre/postprocessing.

## 2. Pure $\mathbb Z/N$: interleaved multiplication and a zero-one theorem

Fix $t$. Allow any polynomial-size Gaussian circuit on any number of odd $N$-registers with a Gaussian input, interleaved with at most $t$ reversible multiply-adds or square-adds. There are no qubit Hadamards, supplied fiber states, threshold functions, or postselected measurements. For a chosen final coordinate there is a finite list of tests of public arithmetic data, depending in format only on $t$, with the following conclusion:

* A test finds a proper gcd with $N$, or
* the probability that the chosen coordinate has a proper gcd is $O_t(p^{-1/2}+q^{-1/2})$.

The list below is an existence result from algebraic stratification, not a printed practical list of small-degree tests. All its sizes and the exceptional-characteristic cutoff are constants for each fixed $t$. A union bound permits polynomially many coordinates. A classical candidate divisor computed from a fixed number of additional ring operations can instead be computed reversibly before testing that coordinate. The theorem does not apply to an arbitrary bit algorithm on the entire measurement record.

### 2.1 Compression before taking Frobenius traces

Under CRT every pure gate tensors into the corresponding gates on the two prime fields, with the respective scaled additive characters $e_r((N/r)^{-1}\cdot)$. It suffices to analyze $P_{r,\psi}=\Pr[u_i=0]$ for one prime and any nontrivial additive character. Extend the *same circuit* to $K=\mathbb F_{r^m}$, $R=r^m$, using $\psi_m=\psi\circ\mathrm{Tr}_{K/\mathbb F_r}$; this is nontrivial even when $r\mid m$. All Fourier gates are unitary over the additive group of $K$.

Fourier conjugation on the accumulator turns a multiply-add into the diagonal $\psi_m(\pm kxy)$, and a square-add into $\psi_m(\pm kx^2)$. Move the Gaussian unitaries through these gates, absorbing the input Gaussian and transporting the final coordinate projector. A transported diagonal gate is a function of $a_j\le3$ commuting field-valued quadratures. Its spectral expansion is

$$\sum_{\lambda\in K^{a_j}}\psi_m(P_j(\lambda))\prod_{i=1}^{a_j}\left[R^{-1}\sum_{h\in K}\psi_m(-h\lambda_i)\,U_{ji}(h)\right].\tag{3}$$

Here $U_{ji}(h)$ is the transported character of that coordinate: a Weyl displacement $W(hw_{ji})$ times a phase linear in $h$. Defining $W(a,b)|x\rangle=\psi_m(b\cdot(x+a/2))|x+a\rangle$, products of displacements give the sum of their vectors and a phase equal to half their signed symplectic pairing. Gaussian conjugation uses only public symplectic and affine updates, independently of the choice of $\psi$. For the adjoint gates in the Born probability use conjugate signs. Between the two copies put the analogous single $R^{-1}\sum_h U_0(h)$ for $u_i=0$. The remaining $|0\rangle$ matrix element is the indicator that the total displacement's translation part vanishes.

Consequently the probability is exactly

$$ P_{r,\psi_m}=R^{-D}\sum_{v\in X(\mathbb F_R)}\psi_m(\Phi(v)),\qquad D=2\sum_j a_j+1.\tag{4}$$

For cubic gates $X$ imposes linear equations on the displacement variables, $\Phi$ has degree at most three, and there are at most $4\sum_j a_j+1\le12t+1$ variables. Ambient register count affects only the number of rows in the translation constraint. Eliminate redundant rows mod $N$ by unit pivots, checking nonzero entries for a proper gcd when necessary. Otherwise the same elimination works at both primes and over every extension, leaving at most $2\sum a_j+1$ independent rows. Pairings and remaining coefficients are public ring elements. Collect them in a bounded-length parameter $\theta$. There are only finitely many possible formats of (4) for fixed $t$.

**The scalar denominator in (4) is a power of $R$ and nothing else.** The $1/2$ in the Weyl pairing is an element of $K$ *inside the additive character*. The transformed quadratures have the Fourier projectors (3), with no stabilizer orbit-size averaging or division by Weyl-group orders. The Gaussian unitaries cancel by conjugation; no choice of a square-root Gauss phase remains. Introducing a scalar factor $1/2$ in (4) would invalidate the next argument.

A field inversion with $0\mapsto0$ also has bounded format: expand its permutation as $\sum_\lambda X_{\nu-\lambda}\Pi_\lambda$ with $(\lambda,\nu)$ restricted to $\lambda\nu=1$ or $(0,0)$. After transport, the new Weyl vector is linear in these added variables. This adds a bounded number of variables and a constructible condition, without any constant denominator. On the composite modulus this first covers the coordinatewise CRT extension. It is even publicly computable: an input that fails the ordinary inverse but is nonzero reveals the factor by gcd. For the alternative convention that fixes *every* nonunit, compare circuits up to each inversion. The two permutations differ only on inputs of proper gcd. If every CRT-ideal prefix has input proper-gcd probability at most $\eta$, telescoping the statevectors costs at most $2t\sqrt\eta$ in norm. With an ideal final bad mass at most $\eta$, the actual bad mass is at most $(2t+1)^2\eta$; otherwise a prefix already has the gcd witness or exception in the theorem. An unspecified rule on nonunits is not, by itself, a unitary specification.

### 2.2 Integral power sums bounded between zero and one

Suppose $f_m=\sum_\lambda n_\lambda\lambda^m\in[0,1]$ for all $m\ge1$, with finitely many distinct nonzero $\lambda$ and $n_\lambda\in\mathbb Z$ after grouping. No $|\lambda|>1$ survives: normalize by the largest modulus and take Cesàro mean squares, using orthogonality of distinct unit-circle exponentials. A nonempty top layer would have positive mean square yet tend to zero. Take $G$ to be the compact subgroup generated by the tuple of the remaining unit phases. Every point of $G$ is approached by arbitrarily large powers. Thus $g(z)=\sum_{|\lambda|=1}n_\lambda z_\lambda$ is real and in $[0,1]$ throughout $G$. Its Haar integral is the integer $n_1$ (zero if absent). Continuity forces $g$ to be identically zero or one. Orthogonality removes all nonconstant terms. Equivalently, $\sum n_\lambda^2=\int g^2\le\int g=n_1$. With half-integers, $(1+(-1)^m)/2$ disproves the result.

Apply the Grothendieck trace formula to the rank-one Artin–Schreier sheaf pulled back by $\Phi$ on $X$. The trace at each extension gives (4), with **integer signed multiplicities** from compactly supported cohomology. By [Deligne, *La conjecture de Weil II*](https://www.numdam.org/item/PMIHES_1980__52__137_0/), the eigenvalues have integral weights; after dividing by $r^D$, every eigenvalue strictly inside the unit circle has modulus at most $r^{-1/2}$. Unitarity on *all* extensions supplies the interval hypothesis. Hence

$$ P_{r,\psi}=b_{r,\psi}+O(B_t/\sqrt r),\qquad b_{r,\psi}\in\{0,1\},\tag{5}$$

where $b_{r,\psi}$ is the multiplicity of the normalized eigenvalue 1. A bounded estimate with no control of the top-weight trace would not suffice here.

Here is why $B_t$ is uniform in $r$ and $\theta$; pointwise finiteness of a Betti number would be insufficient. Work at a fixed auxiliary $\ell$ (e.g. 2), over the finite-type parameter scheme with $\ell$ inverted. Push the constant sheaf from $X$ down by $\Phi$ to the parameterized affine line. Its finitely many $R^i\Phi_!\mathbb Q_\ell$ are constructible, with !-fiber base change. Stratify the parameter space by Noetherian induction so these sheaves are lisse on a relative open $U$ with at most a bounded number of missing points per geometric line: first take a common lisse open over the generic parameter, spread out and shrink there, then repeat on its complement. Stalk ranks are bounded. The $H_c^j$ of each restriction to $U$ on each geometric line also have bounded dimensions by constructibility for $R\pi_!$ of the relative curve. The Grothendieck–Ogg–Shafarevich formula now bounds the total Swan conductor on that curve: rank, number of punctures and compact Euler characteristic are bounded. Tensoring with the linear Artin–Schreier character on the target line is unramified at finite points and has slope one at infinity; it adds at most the rank to the total Swan bound. The same formula bounds the new Euler characteristic, and $H_c^0,H_c^2$ have dimension at most the rank on the open smooth connected curve. Add the finitely many point stalks and use the compact-support Leray spectral sequence and projection formula. This bounds the total multiplicity in (4) by a constant per format, including for non-proper $X$ and varying coefficients. Here we used standard !-constructibility/base change, the trace formula, and the curve conductor formula; smoothness of the cubic's leading form is not required.

### 2.3 Why the local bits agree unless public equations split

Two local zero-one results alone do **not** bound the proper-gcd mass: opposite bits would give mass close to one. An additional step removes this possibility outside a detectable algebraic stratum change.

At the base prime $r$, all nontrivial additive characters are Galois conjugate. Their entire sequences (4) using the trace-character extensions are conjugate termwise, so the multiplicity of the rational normalized eigenvalue 1 is the same. For each extension separately average the experiment over *all* $R-1$ nontrivial characters of $K$. Multiplying this average by $1-1/R$ gives exactly

$$ H_m=\frac{\#X_0(\mathbb F_R)}{R^D}-\frac{\#X(\mathbb F_R)}{R^{D+1}},\qquad X_0=\{v\in X:\Phi(v)=0\}.\tag{6}$$

Indeed $\sum_{s\ne0}\psi_m(su)=R\mathbf1_{u=0}-1$. In particular **no $1/(R-1)$ remains** in the ordinary point-count expression. This sequence too lies in $[0,1]$, so its surviving unit-weight trace is an integer bit $b^{\rm ord}_r$. By (5), $H_1=b_{r,\psi}+O_t(r^{-1/2})$; only at $m=1$ do we invoke conjugacy of *all* the nonzero characters. The ordinary trace formula also gives $H_1=b^{\rm ord}_r+O_t(r^{-1/2})$. The bits agree for sufficiently large $r$. Small characteristic is real: for $\Phi(x,y)=(x^3-x)-(y^3-y)$ in characteristic three, the trace character of $x^3-x$ is identically one even over extensions, whereas the average over all extension characters is $2/(R-1)$ for the squared normalized sum. A uniform-in-degree statement ignoring bad characteristics would be false.

For completeness the ordinary bit is **constant on each of finitely many algebraically specified parameter strata** in sufficiently large characteristic. For $X_0,X$ over the characteristic-zero parameter space, stratify that space so their point counts on all reductions are integer linear combinations of counts of smooth proper families. Here is a construction. At the function field of an irreducible parameter stratum, decompose into locally closed varieties. Replace a dense smooth open in each by a smooth proper compactification (characteristic-zero resolution); subtract the boundary, and handle the other lower-dimensional pieces by induction. Spread the finite collection of varieties, opens, subtractions and smooth proper maps over an open of that parameter stratum. Repeat on its proper closed complement. After inverting finitely many integer primes the constructible decompositions cover every specialization of this format and respect point counts over all field extensions. Split into connected strata as necessary. For each smooth proper family, $H^i$ is pure of weight $i$ in each finite fiber and has constant rank by proper smooth base change. The **signed total rank** at normalized weight zero in (6) is therefore constant on the stratum: use degree $2D$ for $X_0$ and $2D+2$ for $X$, with their signs. Contributions of larger weight already cancel in the power sum by boundedness. Cancellations at equal weight do not change signed total rank. Since the only surviving unit eigenvalue is 1, this rank is exactly $b^{\rm ord}_r$ at every circuit parameter there. No general claim of constant Frobenius *traces* in a smooth family is used.

Take defining equations and inequations over $\mathbb Q$ for this finite constructible partition, clearing denominators. An inequation can be handled by the same zero test as an equation. If the reductions of the same public $\theta\bmod N$ are on different strata, one of the resulting polynomials vanishes at exactly one prime, giving that prime by gcd. Finite exceptional primes can be hardwired and tested first. If no split occurs, (5) has the same bit at $p,q$. For $s_r=\Pr_r[u_i=0]$ the proper-gcd mass is exactly $s_p(1-s_q)+(1-s_p)s_q$ by CRT; whether the common bit is zero or one, this is $O_t(p^{-1/2}+q^{-1/2})$. This finishes the fixed-$t$ theorem. The proof gives neither a useful dependence on growing $t$ nor an explicit threshold at which small numerical examples should look asymptotic.

A binary coherent control changes this proof: a Hadamard test can put $1/2$ outside the field trace. The extension sequence for a quadratic square test on a base nonresidue is exactly $(1+(-1)^m)/2$. This explains the normalization hypothesis, not a claim that an extra qubit alone solves QR. The [one-qubit subgroup experiment](../claims/one-qubit-frobenius-subgroup-interference.md) also requires a nontrivial pure subgroup preparation.

## 3. Circuits and fibers with explicit laws

For a two-multiply example, start with $|+,+,0\rangle$, add $xy$ to the last register, Fourier transform that register into $k$, add $yk$ to the first register, and Fourier transform all three. Immediately before the last Fourier transform the amplitude is $N^{-3/2}e_N(kxy-(ky)^2)$. Summing out $x$ gives

$$ A_2(u,v,w)=N^{-2} e_N(-u^2)\sum_{ky=-u}e_N(vy+wk).\tag{7}$$

An unmeasured intermediate register matters: at a prime $r$, $u\ne0$ gives a genuine Kloosterman sum $\sum_{y\ne0}\psi(vy-wu/y)$, bounded by $2\sqrt r$ for both parameters nonzero. The exceptional row $u=0$ instead gives $r\mathbf1_{v=0}+r\mathbf1_{w=0}-1$. One need not bound any Kloosterman sum to find the first marginal: Parseval in $(v,w)$ gives $\Pr_r(u)=\#\{ky=-u\}/r^2$, so $s_r=(2r-1)/r^2$. The one-multiplication graph followed by three Fourier transforms has the same first zero mass (trace out $y,z$ before their transforms; count pairs $(x,y),(x',y)$ with $y(x-x')=0$).

For a three-gate interference test, apply a third shear $v\gets v+uw$ to (7) and another full Fourier transform. Its first marginal is **exactly uniform for every odd $N$**. To see this, sum the squared first-frequency amplitude at $s$ over the untransformed $v,w$ (Parseval). The two copies of (7) have $u=-ky$, $u'=-k'y'$. Summing $v$ forces $y=y'$; summing $w$ forces $(1+y^2)(k-k')=0$. The remaining expression is $N^{-3}\sum_{y,k,k'} e_N(-sy(k-k')-y^2(k^2-k'^2))$ with that latter constraint. Put $h=k-k'$ and sum in $k'$: this also requires $2y^2h=0$. As $2$ is a unit, subtracting $y^2h=0$ from $(1+y^2)h=0$ gives $h=0$, even where $1+y^2$ itself is a zero divisor. The $N^2$ diagonal terms give $1/N$.

An instructive alternative is to Fourier-transform **only $x$** after the second shear. Now $u=-yk$ coherently, so $u\gets u+c yk$ makes $u=(c-1)yk$. At $c=1$ the result is always zero at both primes. At $c=1+p$ it is always zero only at $p$, and has proper-gcd mass $(1-1/q)^2$. The public coefficient itself gives $\gcd(c-1,N)=p$. This is why a no-go theorem without a coefficient exception would be false.

For the **unsigned four-root state** of a prescribed unit square, each local state is a uniform sign pair. Its Fourier zero probability is $2/r$. Thus the exact proper-gcd probability is $2/p+2/q-8/N$, including the subtraction for zero at both primes. It is not zero. The [older wildcard note's correction](2026-12-04-quantum-wildcards.md) also distinguishes a fixed signed circuit from varying a parameter of an amplitude. For a unit output of $(x^2y,xy^2)$ the fiber, if nonempty, has $\gcd(3,p-1)\gcd(3,q-1)$ points (over a field solve for $x$ uniquely from $y$ using $xy^2$, and then a cubic for $y$). The first-frequency marginal is exactly flat by Parseval in the other coordinate. Axes over nonunits are separate large fibers, not covered by this unit assertion. These joint tags may cost more than three scalar multiply-adds to compute cleanly; low algebraic degree is not their exact gate count. Similarly, two out-of-place squarings leave an $x^2$ tag: uncomputing it takes a third gate if the desired clean graph retains only $x^4$.

### Conics: an exactly blind radial statistic

At a prime $r$, let $F(x,y)=x^2-\mu y^2$, $s=\chi_r(\mu)$ with $\mu$ a unit, $F^*(u,v)=u^2-v^2/\mu$. A fiber of $c$ has $m_c=r-s$ points if $c\ne0$ and $m_0=r+(r-1)s$, by the split product or the norm map of the quadratic field. The work tag has probability $m_c/r^2$. In the normalized fiber Fourier state,

$$\Pr[u=0\mid c]=\frac{2m_c-\#\{y:c+\mu y^2=0\}}{r m_c}\le 2/r.$$

Indeed a fixed-$y$ slice has size $n_y=0,1,2$, with $n_y^2=2n_y-\mathbf1_{c+\mu y^2=0}$. Parseval in the second frequency gives $\sum_y n_y^2/(r m_c)$. This even covers the inert singleton at zero in these coordinates.

For a stronger statement, Fourier-measure the two inputs on a **nonzero** tag and report $z=cF^*(u,v)$. Its *entire law*, not just a moment, is independent of the square class of $\mu$ and of $c$. For $z\ne0$ it is

$$\Pr[z\mid c]=r^{-2}\left|\sum_{a\ne0}\psi\left(a+\frac{z}{4a}\right)\right|^2.\tag{8}$$

Insert $r^{-1}\sum_{t}\psi(t(F-c))$ in the unnormalized Fourier sum of the fiber. Away from $(u,v)=0$ the $t=0$ term is absent; the two Gauss sums at $t\ne0$ give $s\sum_{t\ne0}\psi(-ct-F^*/(4t))$. Put $a=-ct$. Each nonzero $z$ has exactly $r-s=m_c$ possible dual pairs because the dual form has the same split type. This cancels the fiber normalization in $|\cdot|^2/(r^2 m_c)$. The probability at $z=0$ is the common remainder. Thus even an unbounded test on the composite radial word cannot tell split/split from inert/inert conditioned on a unit tag. Including the tag does not help there: it is uniform on units conditioned on being a unit. Unconditionally the joint tagged radial laws differ in TV by at most $O(1/p+1/q)$ since nonunit tags have that mass. The statement does not replace the complete oriented pair of frequencies by its radius for an arbitrary decoder.

In dimension $d$ the slice identity persists: for any fiber $S$, $\Pr[u_1=0\mid S]=\sum_{x'}|S_{x'}|^2/(r|S|)$. In particular a unit coefficient on $x_1^2$ gives at most $2/r$ in every fiber, regardless of rank in the other directions. For invertible symmetric $A$ the complete sum away from zero frequency is $\tau_{r,\psi}^d\chi(\det A)r^{-1}\sum_{t\ne0}\chi(t)^d\psi(-ct-u^TA^{-1}u/(4t))$. At $c\ne0$ the inner Kloosterman/Salié sum has absolute value at most $2\sqrt r$ (when the reciprocal parameter vanishes use the ordinary linear/Gauss sum). The zero frequency is exceptional with mass $|S|/r^d$. At $c=0$ isotropic directions can concentrate after reorienting the axes: for $xy=0$ one sees whole coordinate lines. Postselecting such a fiber for free is not covered by the circuit theorem. Measuring its tag from uniform inputs has probability $(2r-1)/r^2$ for this split example.

### Full tagged orientations: transfer of factoring and QR decisions

In the unconditioned graph experiment let $A$ be invertible and symmetric of rank $d$ at both primes, $F(x)=x^TAx$, $c=F(x)$, and let $U$ denote the **entire** Fourier vector. This includes $A=\operatorname{diag}(1,-\mu)$ with a Jacobi-positive QR challenge $\mu$. Write $t(U)=U^TA^{-1}U$. Computing this form uses the inverse modulo $N$, not the factors. The following transfer is for the full word $(c,U)$; the decoder may also depend arbitrarily and efficiently on its public input $\mu$.

First, even without the tag, the **full oriented** marginal is exactly independent of $A$. At a prime it is $(1-1/r)\operatorname{Unif}(\mathbb F_r^d)+(1/r)\delta_0$. For a nonzero translation $v$, the constraint $F(x)=F(x-v)$ is one nontrivial affine linear equation and is satisfied by exactly $r^{d-1}$ values of $x$. Fourier inversion of these translation correlations proves the mixture formula. The local zero set of the nonzero degree-two polynomial $t(U)$ has at most $2r^{d-1}$ points (also in rank one). Consequently the exceptional orientation event $G^c=\{\gcd(t(U),N)>1\}$ has probability at most $\alpha=3(1/p+1/q)$ under the true graph experiment. The bound is asymptotic; this event can be common at small primes.

For $U$ with $t(U)\ne0$ at $r$, put $h=c\,t(U)/4$ and $\eta=\chi_r^d$. The local **joint** probability, with its full normalization, is

$$\Pr(c,U)=r^{-d-2}|K_{\eta,\psi}(h)|^2,\qquad K_{\eta,\psi}(h)=\sum_{a\ne0}\eta(a)\psi(a+h/a).$$

Use the Fourier computation above and substitute $a=-t(U)/(4s)$ in the nonzero multiplier $s$ sum. Its extra quadratic-character and Gauss factors are constant in absolute value. This substitution works even for $c=0$. Parseval in $h$ gives $\sum_h|K_{\eta,\psi}(h)|^2=r(r-1)$, because $a\mapsto1/a$ is injective. Thus every good $U$ has the same marginal mass $(r-1)/r^{d+1}$; given it, the law of $h$ does not depend on $U$ or $A$.

Tensoring the two field laws yields this exact description conditional on $G$:

1. Draw a uniform $U$ subject to $\gcd(t(U),N)=1$. Rejection from uniform vectors has constant expected cost, by the local degree bound and CRT.
2. Independently take $h$ from the universal distribution
   $$D_N(h)=\frac{\left|\sum_{a\in(\mathbb Z/N)^\times}J(a)^d e_N(a+h/a)\right|^2}{N\varphi(N)},\quad J=(\cdot/N).$$
3. Return $U$ and $c=4h/t(U)\bmod N$.

The only inaccessible ingredient is step 2, and it is independent of the challenge, even for a challenge-dependent $A$ of fixed rank and parity. The prime Kloosterman bound for even $d$ and Salié bound for odd $d$ give $|K_{\eta,\psi}(h)|\le2\sqrt r$ for $h\ne0$; at zero the sum has magnitude $1$ or $\sqrt r$. Consequently $ND_N(h)\le[4p/(p-1)][4q/(q-1)]\le36$ for **every** $h$. This is an upper density bound, not a method for evaluating $D_N$.

For a decoder returning a verifiable divisor with probability $\delta$, replace step 2 by a uniform $h$. Its resulting success is at least $(\delta-\alpha)/36$. Small primes for which $\alpha$ matters can be found by trial division up to $O(1/\delta)$. For a QR decision the uniform replacement alone need not preserve the sign. For an efficient test in $[0,1]$, let $F_h(\mu)$ be its conditional expectation using steps 1 and 3 with the public candidate $h$. Write $H=\{w:J(w)=1\}$ in the unit group. Define

$$\gamma(h)=\mathbb E_z F_h(z^2)-\mathbb E_{w\in H}F_h(w),\qquad z\text{ uniform in }(\mathbb Z/N)^\times.$$

Both means can be estimated without knowing any factor or double nonsquare. Suppose the true test has a gap $\delta$ on uniform squares versus uniform double nonsquares. Replacing each true experiment by its good conditional law changes each mean by at most $\alpha$. Hence $|\mathbb E_{D_N}\gamma|\ge\delta/2-\alpha$, at least $\delta/4$ after the same small-prime preprocessing. Since $|\gamma|\le1$, an $\Omega(\delta/36)$ fraction of **uniform** candidate $h$ have $|\gamma(h)|\ge\delta/8$. Find one by sampling and estimating the two public means, using independent estimates, a slack in the threshold and a union bound on the sampling errors. For any specified $\mu\in H$,

$$\mathbb E_z F_h(\mu z^2)-\mathbb E_{w\in H}F_h(w)=\begin{cases}\gamma(h)&\mu\text{ square},\\-\gamma(h)&\mu\text{ double nonsquare}.\end{cases}$$

The calibrated sign decides QR in BPP for inverse-polynomial $\delta$. A factor encountered in any unit test is also sufficient. This is a decision/search transfer, **not** a claim that every test mean can be estimated: a test depending only on $h$ can still ask for a Kloosterman-weighted average. The same proof works for a fixed number $m$ of independent records, with domination constant $36^m$ and exceptional cost $m\alpha$.

For the two-multiplication circuit (7), on $u,v$ both units substitute $a=vy$ in its sum. The probability is $N^{-4}|K_N(1,-uvw)|^2$, where $K_N$ is the untwisted sum in step 2. Given this bulk event, $u,v$ are independent uniform units, $h=-uvw$ has the same $D_N$ as in even dimension, and $w=-h/(uv)$ is public. Its local exceptional probability is at most $3/r$: $u=0$ has mass $(2r-1)/r^2$, and for each nonzero $u$ the $v$ marginal conditional on $u$ is uniform by Parseval in $w$. The same factoring and QR transfers apply to a decoder of this **complete** record, including a decoder that takes $\mu$ as additional input. This formula does not cover arbitrary input-dependent gates inserted into (7).

There is a refinement for a **prescribed unit tag** in the binary conic, even though ordinary conditioning on this tag would be expensive. At a prime, (8) shows that the probability $h=0$ conditional on a specified $c\ne0$ is $1/r+1/r^2$: for $h\ne0$ its law is $(1-1/r)D_r(h)$ and $D_r(0)=1/[r(r-1)]$. Thus conditional on $h$ being a unit at both primes its law is $D_N$ restricted to units. It remains dominated by a constant times uniform since $D_N((\mathbb Z/N)^\times)\ge(1-1/6)^2$. Given any unit candidate $h$, the orientations are exactly uniform on $u^2-v^2/\mu=4h/c$. The [unconditional Adleman–Estes–McCurley binary conic algorithm](../papers/pollard-schnorr-modular-conic.md) gives one solution since $2,\mu,c,h$ are units. Multiply it by $z/\bar z$ for a uniform unit $z$ in $(\mathbb Z/N)[\sqrt{1/\mu}]$. Locally in the split algebra the ratio is uniform on $\{(t,1/t)\}$; in the field case the map is onto the norm-one group with equal fibers, since $z/\bar z=z^{1-r}$. Unit rejection has constant expected cost. This makes the supplied solution uniform on the required norm fiber. Consequently the same calibration transfers a QR gap on the full Fourier output even at an externally prescribed unit $c$ (or a publicly chosen unit $c(\mu)$). It does not supply a sampler of the actual Kloosterman weights.

## 4. Mixed clocks: a public-period reduction and the cost of casts

Let $Q$ be any clock size with an efficient binary representation. In the graph experiment compute $f(x\bmod N)$ on $0\le x<Q$, retain the computational tag $y$, and Fourier-measure $x$ on $\mathbb Z/Q$. A fixed $N$-periodic input phase of unit modulus is allowed too. For a polynomial bound $K$ on the maximum fiber size of $f$ on $\mathbb Z/N$, **every bounded efficient test of the full pair $(y,k)$ has a randomized additive polynomial-time mean estimator for every $Q$**. This is not an efficient sampler of all the fine words. The [audited native graph theorem](../claims/sparse-fiber-tested-fourier-simulation.md) gives the base case (even mean collision multiplicity suffices there). The following step handles arbitrarily long clocks without paying $Q/N$ in that multiplicity.

Let $v_j=N^{-1}\sum_{a<N}e_N(ja)|f(a)\rangle$ (include the input phase if present); $\sum_j\|v_j\|^2=1$. Let $D_{kj}=Q^{-1}\sum_{x<Q}\exp(2\pi i x(k/Q-j/N))$. The true amplitude vector at $k$ is $\sum_jD_{kj}v_j$ by expansion in the *public* period $N$. An auxiliary distribution first makes the ordinary native joint measurement $(y,j)$, then draws $k$ with probability $|D_{kj}|^2$. For $Q\ge N$ their total variation distance is at most

$$ O\left(\frac{N(1+\log Q)(1+\log N)}Q\right).\tag{9}$$

In fact $|D_{kj}|\le\min(1,1/(2|k-Qj/N|_Q))$ with centered circular distance. Its $\ell^1$ norm in $k$ is $O(1+\log Q)$ for any offset. For $j\ne l$, at least one distance from $k$ to the two centers is at least half their separation $Q|j-l|_N/N$. Hence the overlap $\sum_k|D_{kj}D_{kl}|$ is $O((1+\log Q)N/(Q|j-l|_N))$. Expand the squared amplitudes and sum absolute differences over $k,y$. Use $\sum_y|v_j(y)v_l(y)|\le\|v_j\|\|v_l\|$ and bound the symmetric off-diagonal matrix by its maximum row sum. This proves (9), including for entangled vector-valued tags. If $N\mid Q$ the columns are disjoint and there is no error.

If $Q/N$ is larger than a sufficiently large multiple of $(1+\log Q)(1+\log N)/\epsilon$, use (9). In the native estimator the public test at $j,y$ is the sinc-squared average of $T(y,k)$; keeping the $O(1/\epsilon)$ nearest $k$ costs $O(\epsilon)$ uniformly because the squared tail is summable. Finite-precision elementary trigonometry with $O(\log(NQ/\epsilon))$ guard bits is sufficient to the desired additive precision. For smaller $Q/N$, use the native theorem directly on $\mathbb Z/Q$: the fiber size of the resulting graph is at most $K\lceil Q/N\rceil$. Both costs are polynomial. If only the native **mean** collision bound is available and $Q\ll N$, a concentrated initial prefix might not inherit it, which is why the all-clock statement here assumes a maximum bound.

The large-clock reduction also transfers the full oriented quadratic-graph decision result to long mixed clocks on all of its input coordinates. For a product grid, the absolute overlaps of the Dirichlet-kernel columns factor; the off-diagonal row sum is at most $\prod_i(1+e_i)-1$ where $e_i=O(N(1+\log Q_i)(1+\log N)/Q_i)$ is the one-dimensional bound (zero when $N\mid Q_i$). Given a native orientation from a candidate $h$, apply the corresponding independent sinc-squared relabellings before evaluating the decoder. Their tails can be truncated to inverse-polynomial TV error. For fixed rank and sufficiently long clocks the decision calibration therefore uses the actual fine mixed word, without rounding it to native bins. The small-clock bounded-fiber fallback need not work for multivariate conics.

A nonconstant univariate polynomial of degree $d<\min(p,q)$ at both primes has at most $d^2$ preimages per tag. The same holds for a reduced nonconstant rational map of bounded degree on its projective line, treating poles explicitly; mapping a bounded number of poles to one value still gives a bounded fiber. Constant reduction at just one prime can be checked on coefficients (for a rational map, coefficient minors for proportional numerator/denominator), giving a gcd witness. The degree bound is per local formal reduction, not a sparse-term bound. In a field straight-line program each multiplication can at most double a common degree bound (for rational inversions maintain a common denominator and double the bound when changing it). A nonzero additive shift in $\mathbb F_r$ generates the whole additive group, so an actual local shift period forces the local function to be constant. At degree $<r$, formal and functional constancy agree for polynomials. Hiding such constancy by polynomial wraparound rather than coefficient gcd needs degree at least $r$, hence at least $\lceil\log_2 r\rceil$ multiplications starting in degree one. A general graph reading $x\bmod N$ is always $N$-periodic. Shor's $a^x$ instead has its own global period $\operatorname{ord}_N(a)$, in general not a period dividing the public $N$. These statements explain why the bounded-degree public-period graph is simulable, not why every factoring algorithm must reproduce Shor's graph.

Bidirectional mixed casts fundamentally change the gate count. Suppose reversible copies of the *canonical integer representative* from $\mathbb Z/Q$ to $\mathbb Z/N$ and back, with addition into a clean or dirty target and their inverses, are free. Take $Q=2^m>N$. For bits $b,c$ represented in $\mathbb Z/Q$, form $s=N-2+b+c<Q$ when $Q>N$ (the maximum is $N$). Then

$$bc=(s-[s]_N)N^{-1}\pmod Q.$$

Thus the two casts and Gaussian shears compute AND into a clean ancilla, add it to a target, and uncompute. For reversible Boolean XOR on bits one can use $b+c-2bc$, compute into a fresh bit and uncompute as usual; equivalently put target bits in $\{0,Q/2\}$ and the controlled toggle is addition of $(Q/2)bc$. There is also a direct coherent bit extraction from the full Shor clock: put $w=[2^{m-1-i}x]_Q$ using a shear into fresh workspace. Then

$$x_i=([w]_N+Q/2-[[w+Q/2]_Q]_N)Q^{-1}\pmod N.$$

The wrap subtracts $Q$ exactly when the high bit of $w$ is set. The bit can be lifted back canonically to $\mathbb Z/Q$. NOT, fan-out, reversible Boolean computation into fresh bits and its reversal now suffice for ordinary binary modular exponentiation in polynomially many *casts*. Start with the uniform clock, compute the residue tag from those bits, uncompute all scratch, and Fourier-measure the clock. This implements Shor's arithmetic with **zero billed $M_N$ gates** if all those casts are free. Neither a free qubit Hadamard nor a prepared QR subgroup state is needed for this particular counterexample.

A credible mixed-gate budget must charge each nonlinear cast/carry, or limit the interface to a specified graph. A *fixed-dual* remainder phase has harmonic $\ell^1$ norm $O(\log N)$; this alone is not a joint Gaussian expansion of an arbitrary coherent bidirectional cast with an unmeasured dual register. The pure odd-qudit trace proof does not apply to interleaved, charged mixed clocks: wrap tests have no finite-field-extension interpretation. I do not have a no-go theorem or an inverse-polynomial QR or factoring advantage for arbitrary constant many such gates and an unrestricted bit decoder.

## 5. Reproducible finite checks

[Standalone script](../checks/coherent_multicarry_boundary.py). These are dense statevectors or exact fiber/projector identities evaluated in floating point, not evidence for asymptotic Weil constants. The closed-carry search uses the 14 parameter tuples in the script, not an optimizer over every chirp. The $k=1,2,3$ structured search uses five fixed chirps and a joint reflection after every Fourier transform. Mixed graph DFTs keep the *whole* tag and fine clock word. The field check uses $\mathbb F_{r^2}$ in a nonsquare quadratic basis, not $\mathbb Z/r^2$. The run below also checks the integer cast identities and the three-variable slice formula.

Command: `OPENBLAS_NUM_THREADS=1 python3 -u checks/coherent_multicarry_boundary.py`. Observed stdout:

```text
Python 3.14.8, NumPy 2.5.4; deterministic dense DFT tolerance 5e-10
closed carry: N  trials  max-abs-mass  max-conditional  max-Gram-error
143     14    0.15449334       0.15726615        5.55e-16
 77     14    0.21879689       0.22342710        2.22e-16
 55     14    0.24181444       0.27076610        2.22e-16
 35     14    0.26791413       0.30497472        3.33e-16
 21     14    0.33689666       0.41666667        4.44e-16
 15     14    0.42398697       0.48343109        5.55e-16
structured carries: N  max-full-axis(k=1,2,3; one global diffusion per carry)
143 0.16459779 0.16817401 0.19788134
 77 0.22724316 0.24741649 0.25831695
 55 0.28483847 0.31126308 0.39798718
 35 0.31818076 0.30412395 0.46864965
 21 0.43796566 0.47754954 0.48030514
 15 0.47941910 0.51975816 0.47556532
interleaved: N  gcd-axis(t=1,2,3)  revealing-coefficient  max-CRT-error
 77 0.34677011 0.34677011 0.20779221 0.82644628     3.47e-17
 55 0.40859504 0.40859504 0.25454545 0.82644628     1.39e-17
 35 0.43428571 0.43428571 0.28571429 0.73469388     6.94e-17
 21 0.52607710 0.52607710 0.38095238 0.73469388     1.11e-16
 15 0.51555556 0.51555556 0.40000000 0.64000000     4.44e-16
 13 0.00000000 0.00000000 0.00000000 0.00000000     0.00e+00
field bridge for x^3-x: r m   P(psi_1)   all-character average   point-count error
 11 1   0.0231971               0.0909091            1.39e-17
 11 2   0.0251606               0.0081267            1.73e-18
  7 1   0.1220047               0.1428571            4.16e-17
  7 2   0.0268008               0.0195578            1.04e-17
  5 1   0.5236068               0.3000000            5.55e-17
  5 2   0.0152786               0.0366667            6.94e-18
  3 1   1.0000000               1.0000000            0.00e+00
  3 2   1.0000000               0.2500000            0.00e+00
square fibers: N  unsigned axis mass  (closed form 2/p+2/q-8/N)
143 0.27972028
 77 0.36363636
 55 0.43636364
 35 0.45714286
 21 0.57142857
 15 0.53333333
conics: r  largest split/inert nonzero-tag radial TV  worst slice error
 31                       3.91e-16           2.78e-17
 29                       3.27e-16           4.16e-17
 13                       1.74e-16           8.33e-17
 11                       2.57e-16           8.33e-17
  7                       3.19e-16           1.39e-16
  5                       1.99e-16           5.55e-17
  3                       1.60e-16           4.44e-16
oriented conic: N   max N*D(h)  worst bad orientation  max joint-law error
143    10.7971491             0.4090706              4.66e-21
 77    11.0011023             0.5268688              2.03e-20
 55     8.5566640             0.6153268              6.78e-20
 35     8.8121581             0.6775743              8.13e-20
 21     6.7318898             0.8134111              4.34e-19
 15     5.2360680             0.8482963              5.42e-19
oriented calibration: N=35 largest |c(h)| = 0.02191840; all masks exact
monomial pair (x²y,xy²): N  unit (1,1) fiber size  first-coordinate gcd
143                   3           0.15384615
 77                   3           0.20779221
 55                   1           0.25454545
 35                   3           0.28571429
 21                   3           0.38095238
 15                   1           0.40000000
mixed: N Q  TV(x²,x³,x⁴,x²+x+1 to public-mode mixtures)  rounded-gcd(x²)
 77    64 0.2332509 0.2358865 0.2332509 0.2358923          0.2724674
 77  8192 0.0039741 0.0058608 0.0039741 0.0039026          0.3463644
 55    32 0.2011235 0.4181818 0.1778840 0.2016457          0.3333953
 55  4096 0.0050996 0.0100994 0.0040686 0.0051872          0.4079386
 35    32 0.2276442 0.1984895 0.1908047 0.2391235          0.4088149
 35  2048 0.0063747 0.0100765 0.0052379 0.0063747          0.4333521
 21    16 0.2117514 0.2349324 0.2117514 0.2351943          0.4511734
 21   512 0.0152575 0.0216625 0.0152575 0.0139987          0.5230599
 15     8 0.1790440 0.4666667 0.1744638 0.1790440          0.3383883
 15   256 0.0349366 0.0088688 0.0269100 0.0285004          0.5154318
 13     8 0.2195041 0.2652126 0.1986590 0.2348875          0.0000000
 13   256 0.0175281 0.0188035 0.0104234 0.0188134          0.0000000
bidirectional casts: AND and all exponent bits exact at 7 moduli
PASS
```
