# A conductor reflection can name the odd sheet without giving its mask

There is a public involution that pairs **every** principal ideal with an odd winding on an explicit family of Blum inputs. In the order $S=\mathbb Z[5\sqrt N]$ it is $J\mapsto (5,\sqrt N)\bar J$, where $(5,\sqrt N)$ denotes a fractional $S$-ideal. If both hidden primes are nonsquares modulo 5, every generator of the partner, compared with the conjugate of the original generator, gives a factor. In the other cases the partner of a principal ideal is nonprincipal. The proof below determines exactly what the true product returns without that second generator: it returns the mask assigned to $(5,\sqrt N)$, independently of the sampled ideal. Extension to $\mathbb Z[\sqrt N]$ erases even the distinction between this fractional ideal and the identity. This limits a specified family of couplings, not classical factoring algorithms in general.

## The unit at 4

Write $N=pq$, with distinct $p,q\equiv3\pmod4$, $\theta=\sqrt N$, $O=\mathbb Z[\theta]$, and $\rho(a+b\theta)=a\bmod N$. Let $\epsilon=x+y\theta>1$ be the fundamental positive unit of $O$, and $R=\log\epsilon$. Norm $-1$ is impossible modulo $p$. The [mixed-unit result](2026-12-08-blum-period-unit-residue.md) also follows here from a Pell calculation that identifies a useful dyadic mark. The equation $x^2-Ny^2=1$ forces $y$ even modulo 4 and then $4\mid y$ modulo 8. The coprime integers $(x+1)/2,(x-1)/2$ have product $N(y/2)^2$. If the first is a square and the second is $N$ times a square, $\epsilon$ is the square of a smaller positive unit in $O$. In the opposite allocation there would be a solution of norm $-1$. Thus for $d=p$ or $q$ and positive $r,s$,
\[
  (x+1)/2=d r^2,\qquad (x-1)/2=(N/d)s^2,\qquad
  \epsilon=d(r+s\theta/d)^2.                                      \tag{1}
\]
The factors on the left are consecutive, so $r,s$ have opposite parity. Since $p,q$ are both $3\bmod4$, $x=d r^2+(N/d)s^2\equiv3\bmod4$. In particular
\[
 \epsilon\equiv-1\pmod{4O},\qquad \rho(\epsilon)=-1\pmod d,\qquad
 \rho(\epsilon)=1\pmod{N/d}.
\]
The last two signs need not be oriented by the algorithm. For a totally positive **unit**, its residue modulo $4O$ therefore detects its winding parity. The sign convention matters: multiplying a generator by $-1$ changes the dyadic mark but never yields a mixed projective mask.

This gives an all-input marked version of the reflection. Orient an integral generator $z\notin2O$ by $z_+>0$. Keep its signed norm, put $\sigma=\operatorname{sgn}(\operatorname{Nm}z)$, and mark $(z)$ by $t=z\bmod4O$. The involution takes $((z),t)$ to $((\bar z),-\sigma\bar t)$. The factor $\sigma$ makes the first embedding of $\sigma\bar z$ positive. The positively oriented generators with the target mark are exactly $\sigma\bar z\epsilon^{2j+1}$: indeed $t\ne-t$ since $z\notin2O$. This includes negative norms and even norms. Thus the mark specifies the odd lift at every primitive principal source, without an estimate of $R$. It does **not** compute the partner's ramified mask. Already at the fixed ideal $(3)$, if $3\nmid N$, a totally positive generator congruent to $1\bmod4O$, divided by 3, would factor $N$. The displayed small generator 3 does not meet that mark, and $-3$ is negative.

The input mark itself is accessible on the [binary principal path](2026-12-07-compact_infrastructure_binary.md). Its generator $z=\alpha^{2k}/\xi$ is a product and quotient of polynomial-bit quadratic elements with a binary multiplication circuit. It is primitive since $(z)$ contains a vector with radical coefficient 1. To evaluate modulo 4 even when intermediate denominators are even, work first in the maximal order $U=\mathbb Z[\omega]$, $\omega=(1+\theta)/2$. The polynomial of $\omega$ is $X^2-X+(1-N)/4$. At 2 it is irreducible or has two simple roots. In the inert case separate each small integral factor into its 2-valuation and odd unit part modulo $8U$, using its two coefficients in $1,\omega$. In the split case do this separately at both roots lifted by Hensel. The valuation of either component of a small nonzero integral factor is at most $\log_2|\operatorname{Nm}(\text{factor})|$, so polynomially many precision bits suffice to obtain its unit part modulo 8. Multiply and divide by adding signed valuations and multiplying unit parts (inverting only units). Repeated squarings double the valuations, whose **bit lengths** stay polynomial in the circuit size and input length. Since the final $z$ is integral, recover its residue modulo $8U$ from its nonnegative valuations; the two distinct split roots give invertible interpolation modulo 8. This determines $z\bmod4O$ because $8U\subset4O$. Exact signs of the small factors likewise give the orientation without expansion. Thus even providing the correct dyadic mark of the first sample does not hide another principal-distance computation.

The dyadic test alone fails even on positive norm-one fractions obtained by conjugation. Take a power of two $a>2\sqrt N+2$, $m=a^2-N$. The fraction $(a+\theta)/(a-\theta)=(a^2+N+2a\theta)/m$ is totally positive, equals $-1\bmod4O$ after inverting $m$, and has ramified residue $+1$. Here $m$ is an odd unit modulo $N$, greater than $2a$, so the fraction is not integral. This produces the false odd mark on **every** Blum input.

## What restrictions of scalars can force

For $f\ge2$ prime to $N$, put $S_f=\mathbb Z+fO$. From $u\in O$ invertible modulo $fO$ form the rank-two lattice
\[
 B_u=\mathbb Zu+fO,\qquad G_f=(O/fO)^\times/(\mathbb Z/f)^\times.
\]
These are invertible fractional $S_f$-ideals, not ordinary integral ideals of norm $f$. They have relative norm 1 since $[O:B_u]=[O:S_f]=f$. They satisfy
\[
 B_uO=O,\quad B_uB_v=B_{uv},\quad B_{\bar u}=B_u^{-1},\quad
 B_u=B_v\ \Longleftrightarrow\ [u]=[v]\text{ in }G_f.
\]
Indeed $uO+fO=O$, so the product contains $fuO+f^2O=fO$; modulo $fO$ it spans the line $uv$. The scalar $u\bar u$ is a unit modulo $f$. This proves the formulas without a class-number or regulator calculation. With polynomial-bit $f,u$ and an input ideal basis, the product and conjugation require only quadratic arithmetic and two-dimensional integer lattice operations.

Put $e_f=\operatorname{ord}_{G_f}[\epsilon]$. A generator of $B_u$ over $S_f$ must generate $O$ after extension, hence is $\pm\epsilon^j$. Conversely $\epsilon^j S_f=B_u$ exactly when $[\epsilon]^j=[u]$. This classifies the conductor reflection
\[
 T_u(J)=B_u\bar J,\qquad T_u^2(J)=J.
\]
If $J=zS_f$ is principal, $T_u(J)$ is principal precisely when $[u]\in\langle[\epsilon]\rangle$. If $[u]=[\epsilon]^a$, its generators are $\pm\bar z\epsilon^{a+e_f k}$. For even $e_f$, the conductor forces a mixed winding at every $J$ if $a$ is odd, and at none if $a$ is even. For odd $e_f$ both parities generate the same partner. In the even, odd-$a$ case, the action on log positions upstairs is $t\mapsto aR-t\bmod e_f R$, projecting to ordinary conjugation modulo $R$. It is possible to specify this reflection algebraically without knowing the offset as a real number.

There is an exact threshold for the ordinary dyadic conductors, distinct from the sign mark at 4. Set $\nu=v_2(y)$ for the fundamental unit, and, for $k\ge1$, take $f=2^{k+1}$ and $u_k=1+2^k\theta$. The ideal $B_{u_k}$ is nonprincipal for $k<\nu$, has **only odd** generators for $k=\nu$, and has **only even** generators for $k>\nu$ (parities refer to powers of $\epsilon$). Indeed for $\epsilon^j=x_j+y_j\theta$ with $j\ne0$, $v_2(y_j)=\nu+v_2(j)$. For odd positive $j$ the binomial expansion divided by $y$ has odd first term and even remaining terms. Squaring replaces $y_j$ by $2x_jy_j$ with $x_j$ odd; inversion negates $y_j$. The desired line modulo $2^{k+1}$ requires $y_j/x_j\equiv 2^k$, exactly $v_2(y_j)=k$. Thus a list through $k=K$ supplies the unique odd reflector if $\nu\le K$, at $O(K)$ ideals of $O(K+\log N)$ bits. If both primes are $3\bmod8$ then $(N/d)s^2=(x-1)/2\equiv3\bmod8$: $r$ is even by $x\equiv3\bmod4$, so $s$ is odd. Hence $dr^2\equiv4\bmod8$, $\nu=v_2(2rs)=2$, and conductor 8 works outright. No uniform polynomial bound on $\nu$ is needed or proved.

## A concrete half turn, and a true ideal square on both branches

For any prime $\ell\equiv5\pmod8$, $\ell\nmid N$, take $A=B_\theta=\mathbb Z\ell+\mathbb Z\theta$ and $S=S_\ell$. Then $A=\bar A$, and $A^2=S$ even as **lattices**: the product is generated by $\ell^2,\ell\theta,N$, with $\gcd(\ell^2,N)=1$.

The exact criterion is
\[
 A\text{ principal over }S\quad\Longleftrightarrow\quad
 (p/\ell)=(q/\ell)=-1.                                           \tag{2}
\]
Whenever principal, *every* generator is an odd power of $\epsilon$ up to global sign. If $N$ is nonsquare mod $\ell$, the norm of every unit on the $\theta$-line is $-N$ times a square mod $\ell$, a nonsquare. It cannot represent a norm-one field unit. Otherwise evaluate at the two roots of $N\bmod\ell$. A norm-one unit has coordinates $(v,v^{-1})$, and the quotient $G_\ell\simeq\mathbb F_\ell^\times$ takes their ratio $v^2$. The $\theta$-line has ratio $-1$. By (1), $(v/\ell)=(d/\ell)=(p/\ell)=(q/\ell)$ for the fundamental unit. Since $\ell-1$ is divisible by 4 but not 8, the order of $v^2$ is odd when $v$ is a square and twice an odd number when it is a nonsquare. Only in the second case does a power of $v^2$ equal $-1$, and every such exponent is odd. This proves (2).

In particular $\ell=5$ works directly on pairs of primes in the two classes $3,7\bmod20$. These constitute asymptotically one quarter of the Blum pairs in a dyadic prime shell by the prime number theorem at fixed modulus 20. For such inputs $e_5=2$ and $A=\epsilon S$; the algorithm does not know $\epsilon$. The pairing has no thin window on the **ideal** side. Moreover, even a true square root of $A$ does not certify the useful branch. Whenever $N$ splits mod $\ell$, take $i^2=-1\bmod\ell$ and choose $v$ with split coordinates $(i,1)$. Then $B_v^2=A$ as actual fractional ideals in *both* split cases. This square root needs only arithmetic at the known prime, not a factor of $N$.

Under quadratic Dirichlet GRH one can supply a polynomial list of these ordinary reflectors on **every** Blum input. Enumerate primes $\ell\equiv5\bmod8$ up to $(1+\operatorname{bitlength}N)^4$ for sufficiently large $N$. The conditions $\ell\equiv5\bmod8$, $(\ell/p)=(\ell/q)=-1$ specify a coset of index 16 in $(\mathbb Z/8N)^\times$ by CRT; its four defining characters are quadratic. The [fixed-index coset prime bound used for the twist list](../claims/short-twists-force-mixed-pell.md) gives a prime of size $O((\log N)^2)$ there. Reciprocity at $\ell\equiv1\bmod4$ gives (2). Computing the list does not tell which listed $A$ is principal or give its mask.

## What the paired masks actually return

At a principal source $J=zS_f$, take signed norm $h=\operatorname{Nm}z$ and ramified mask $w=\rho(z)$, assumed a unit. The product identity is
\[
     J T_u(J)=h B_u.
\]
If $w'$ comes from an **independent generator** of the partner, then $w'/w$ is the ramified residue of a generator of $B_u$, since $\rho(\bar z)=w$. Under (2) its projective value (modulo global sign) is always $[\rho(\epsilon)]$. A single gcd splits. Conversely, if one factor is already known, CRT supplies this unique mixed projective root and therefore the required projective mask of the partner at every $z$. This concerns masks, not reconstruction of the large generator.

Instead assign $B_u$ a norm-one mask $b$ and form the partner by the [true product law](2026-12-07-compact_infrastructure.md). Its transported mask is $bw$. The paired readout is
\[
       \frac{w(bw)}h=b\pmod N.                                    \tag{3}
\]
This is pointwise, even for a sample-dependent choice of $u$. Conjugation retains the same ramified residue; known reducing scalars multiply masks by their own residues and undo on transport back, including rational contents. The statement concerns the recovered mask of this exact product, not additional gcds or other norm relations encountered during reduction. Also $B_uO=O$ and the two orders agree after inverting $f$, so extending the ideals cannot supply a second ramified mask. In particular assigning $b=1$ and computing more exact ideal products cannot recover the odd sign in (2). Locally $b^2=1$ is satisfied by either projective choice. Composing translations $J\mapsto B_vJ$ and conjugations still reduces to a single $B_u$ and an optional conjugation by the displayed product laws. Thus using many conductor fibers in the same order does not alter (3).

The distinction from the [Shanks-style baby/giant search](2026-12-08-paired-winding-windows.md) is the second lift. An independently evaluated point can have its own ramified mask. For generators with log positions $\tau(z)=\tfrac12\log|z/\bar z|$, an actual odd paired lift $z'=\pm\bar z\epsilon^j$ obeys $\tau(z')+\tau(z)=jR$ with odd $j$. If both queries track specified centers to within $H$, their centers must add to within $2H$ of such a multiple. The [binary evaluator](2026-12-07-compact_infrastructure_binary.md) has $H=O(\log N)$ for its principal outputs. In contrast $T_u$ produces the ideal at the reflected point without a distance search, but (3) explains why this does not simulate independent mask evaluation. [Hallgren, Algorithm 2.1](../papers/hallgren-pell.pdf#page=7) evaluates a specified position classically; his Theorems 2 and 3 recover a regulator or principal distance quantumly. None is used in (1)–(3). No bound here excludes other adaptive algebraic selectors or any fixed polynomial exponent.

[Standalone exact check](../checks/wide_winding_coupling.py): `python3 checks/wide_winding_coupling.py`, CPython 3.14.8. Across six Blum inputs at $\ell=5,13,29,37$ it verified 24 cases, eight with odd principal reflections. At conductor 5, $N=21$ has unit image of order 2 and hits the $\theta$-line at exponent 1; $77$ is inert and never hits; $209$ splits, has the explicit square root ideal, and never hits. The generic generator comparisons use expanded units only as finite controls. The criterion and mask invariant are proved above, not inferred from the count.
