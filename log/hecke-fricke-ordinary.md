# The Fricke square class of the fixed scalar

Write \(K=\mathbb Q(\sqrt{-7})\), \(u=-3375\), \(v=16581375\), \(m=3^k\), \(D=4\cdot3^{k-1}\) and \(C_k=\Phi_m(u,v)\), with \(k\ge1\). Put \(M=2m\) and \(F_k=H_{-4M}(u)\). Then
\[
C_k/F_k\in\mathbb Q^{\times2}.
\]
For an odd known prime \(s\nmid 42\) split in \(K\), this gives a deterministic \(\widetilde O(3^{\lceil\lfloor k/2\rfloor/2\rceil}\operatorname{poly}(k,\log s))\)-bit algorithm for \((C_k/s)\). It also gives exact integer reconstruction of \(C_k\) using \((1/2+o(1))\log_{13}|C_k|\) digits of the supplied 13-adic evaluator. Neither conclusion gives the exact ordinary residue in subexponential time in \(k\).

## Diagonal special value

The two horizontal 2-isogenies of the maximal order of discriminant \(-7\) are endomorphisms; the third neighbor has discriminant \(-28\). Thus \(\Phi_2(u,Y)=(Y-u)^2(Y-v)\). Composition for coprime cyclic kernels gives
\[
\Phi_{2m}(u,u)=\Phi_m(u,u)^2 C_k. \tag{1}
\]
The factor \(\Phi_m(u,u)\) does not vanish: an endomorphism of norm \(3^k\) in \(K\) either does not exist (odd \(k\)) or is divisible by 3 (even \(k\)).

In fact the monic diagonal polynomial has the following factorization over \(\mathbb Z\):
\[
\Phi_M(X,X)=H_{-4M}(X) A_M(X)^2. \tag{2}
\]
Over \(\mathbb C\), a root represents a cyclic self-isogeny \(\beta\) of norm \(M\). Neither exceptional point occurs. At \(j=0\) the 2-adic exponent of a norm must be even. At \(j=1728\), 3 is inert and a norm of positive even 3-adic exponent cannot have cyclic kernel. At all other points \(j\) is a local coordinate. A fixed branch has derivative \(\bar\beta/\beta\) or its inverse in the period coordinate, so it meets the diagonal transversely: \(\beta\) is not real since \(M\) is nonsquare. Kernels correspond to endomorphisms modulo \(\{\pm1\}\). Duality pairs the two kernels of \(\beta,\bar\beta\) unless \(\beta^2=-M\). Write \(h=\lfloor k/2\rfloor\). The field of this element is \(L=\mathbb Q(\sqrt{-2})\) for even \(k\) and \(L=\mathbb Q(\sqrt{-6})\) for odd \(k\); its order has conductor \(3^h\). A proper overorder contains \(\beta/3\), making the kernel noncyclic; in its own order \(\beta\) is primitive. Primitivity is equivalent to cyclicity, since a noncyclic kernel contains \(E[\ell]\) for some prime \(\ell\). Thus each root of \(H_{-4M}\) has one unpaired kernel and all remaining kernel multiplicities are even.

For the leading sign use the cyclic upper-triangular matrices \((a,b;0,d)\), \(ad=M\), \(0\le b<d\), \((a,b,d)=1\). In the cusp product for \(\Phi_M(j,j)\) there is no tie \(a=d\). With \(a>d\), the leading multiplier of the factor is \(-e^{-2\pi i b/d}\); with \(a<d\) it is 1. The pair \(b,-b\) contributes 1, the possible fixed \(b=d/2\) contributes 1, and each allowed \(b=0\) contributes \(-1\). There are two coprime factor pairs \(a>d\), since \(M\) has two distinct prime divisors. The sign is therefore +1. Monicity, Galois invariance and Gauss's lemma give \(A_M\in\mathbb Z[X]\). Equations (1) and (2) prove the square-class assertion without a coprime-discriminant or distinct-CM-field hypothesis. They also prove that \(C_kF_k\) is a nonzero integer square. Divisibility \(F_k\mid C_k\) is not needed or asserted.

## Computing the ordinary quadratic character

The maximal order packet \(S\) of \(L\) has polynomial \(Y-8000\) (even \(k\)) or \(Y^2-4834944Y+14670139392\) (odd \(k\)). Put \(G_j=H_{\mathrm{disc}(L)9^j}(u)\) and \(Q_j=\prod_{x\in S}\Phi_{3^j}(x,u)\), with \(Q_0=G_0\). At \(s\) split in \(K\), every \(Q_j,G_j\) is a unit: reductions with CM by \(L\) are supersingular, or are ordinary with a different geometric endomorphism algebra from the ordinary \(u\). The same argument applies to \(F_k=G_h\).

For \(j\ge1\), in the split-at-3 case (\(L=\mathbb Q(\sqrt{-2})\)),
\[
Q_j=G_j\prod_{i<j}G_i^2.
\]
For ramified 3 (\(L=\mathbb Q(\sqrt{-6})\)), \(Q_j=G_jG_{j-1}\). For inert 3 one has \(Q_j=G_j\). To see these identities, follow a cyclic path from the maximal-order packet. After its first downward edge it must continue downward; conversely each conductor-\(3^i\) endpoint has a unique ascending chain. On a split surface there are two directions for any positive number of leading horizontal steps. On a ramified surface a path can make just one horizontal step. In both cases the horizontal operation permutes the whole surface packet. All the orders here have only \(\pm1\) as units.

To compute \(Q_j\bmod s\) use the midpoint scalar resultant from `claims/half-path-scalar-hecke-evaluation.md`, starting with the entire bounded packet \(S\) at the left and \(u\) at the right. In more detail, the left polynomials \(P_i^S(Z)=\prod_{x\in S}\Phi_{3^i}(x,Z)\) satisfy the same monic-division update by multiplicativity of the resultant (\(P_0^S=H_{\mathrm{disc}(L)}\)). The midpoint is \(Q_j\prod_{t\ge1}Q_{j-2t}^{e_t}\) with the same exponents as for a single start. Use the known units to divide, then peel off the horizontal contributions above. The largest degree is \(O(3^{\lceil h/2\rceil})\). Euler's criterion applied to \(F_k\bmod s\) gives the asserted actual bit of \(C_k\). Over \(\mathbb Z/N\) the same divisions and fast-resultant pivots give the folded scalar or a factor on mixed inputs.

The value of \(F_k\bmod s\) itself is usually not \(C_k\bmod s\). At \(s=11,k=1\), the two residues are 3 and 4. Ordinary CM reciprocity alone is particularly unhelpful at this fixed prime. The Frobenius generator \(\pi=2+\sqrt{-7}\) has norm 11, projective order four mod 3, and \(\pi^4=-103-24\sqrt{-7}\), with its nonscalar coefficient of 3-adic valuation exactly one. Cubing raises that valuation by exactly one thereafter. Consequently the order of \(\pi\) in \((\mathcal O_K/3^k)^\times/(\mathbb Z/3^k)^\times\) is \(4\cdot3^{k-1}\). This group acts simply transitively on the cyclic kernels (and the ordinary targets are distinct). Thus \(H_{-7\cdot9^k}\) is irreducible mod 11 for every \(k\). One Frobenius orbit need not provide even one root in a short explicit extension. For general split \(s\), the orbit length itself is computable in \(\mathrm{poly}(k,\log s)\): a Schoof trace determines \(\pi_s\) of norm \(s\) up to signs/conjugation via \(4s=t^2+7y^2\), then test divisors of \(4\cdot3^{k-1}\) by modular powering. This does not determine the scalar.

## A bound on lost 13-adic digits

Set \(p=13\). We have
\[
v_p(C_k)=O\!\left(\frac{kD}{\log(k+2)}\right)=o(\log|C_k|). \tag{3}
\]
Here is an elementary endomorphism argument for the saving. Work over the strictly unramified \(p\)-adic ring with algebraically closed residue field. The curves of \(j=u,v\) have good reduction. Fix the dual 2-isogeny \(\psi:E_v\longrightarrow E_u\) and the CM endomorphism \(\alpha=(1+\sqrt{-7})/2\) of degree 2. If a quotient \(E'=E_u/H\), \(H\) cyclic of order \(m\), has \(j(E')\equiv v\pmod {p^d}\), then \(E'\cong E_v\bmod p^d\): the common residual \(j=5\) is different from \(0,1728\), so the only twist ambiguity is killed over the strictly henselian base. Compose the quotient, this isomorphism and \(\psi\) to get \(\beta\in\operatorname{End}(E_u\bmod p^d)\). Its reduction has norm \(M\) and cyclic kernel, whose 3-part uniquely determines the reduced \(H\). Prime-to-\(p\) specialization preserves the distinct kernels. A bound on the number of possible \(\beta\) is therefore an upper bound on the number of such hits.

Let \(\pi\) be 13-Frobenius on the reduction of a rational model of \(E_u\). It has trace zero, \(\pi^2=-13\), and conjugates \(K\) by its nontrivial involution. Write \(\beta=a+b\pi\). The order \(\mathcal O_K+\mathcal O_K\pi\) has reduced discriminant \(7\cdot13\) by its trace pairing, so its index in the maximal geometric endomorphism order is 7. Thus \(7a,7b\in\mathcal O_K\). If \(b=0\), cyclicity is impossible at the inert prime 3, by the argument after (1) (the extra factor 2 in \(M\) does not change it).

The commutator \(J=\beta\alpha-\alpha\beta\) lifts mod \(p^d\) and acts by zero on invariant differentials there, because the endomorphisms act by commuting scalars on a line. In the formal parameter at the identity this gives \(J'(T)=0\bmod p^d\): the coefficient of the invariant differential in that parameter is a unit power series. If \(e\) is the first exponent with a unit coefficient in \(J(T)\bmod p\), then \(p^d\mid e\). This \(e\) is the inseparable degree of the nonzero elliptic isogeny \(J\bmod p\), and divides its degree. We conclude
\[
p^d\mid\deg J=7p\,N_{K/\mathbb Q}(b),\qquad \deg J\le4\deg\alpha\deg\beta=16m. \tag{4}
\]
The inequality is the triangle inequality in the positive quaternion norm. Thus \(d=O(k)\), and \(B=7b\) is divisible in \(\mathcal O_K\) by \(p^{\lceil(d-1)/2\rceil}\), because \(p\) is inert in \(K\).

The quaternion norm gives \(N(7a)+pN(B)=49M\). In the two-dimensional norm disk there are \(O(1+M p^{-(d-1)})\) possible nonzero \(B\) with the indicated divisibility. For each remaining positive norm \(n=N(7a)\) there are at most \(2\tau(n)\) choices of \(7a\), by counting ideals in \(K\); allow one choice when \(n=0\). Since \(n\le49M\), the elementary maximal-order divisor bound is \(\tau(n)\le\exp(O(k/\log(k+2)))\). Count hits trivially by \(D\) up to \(d_0=\lceil A k/\log(k+2)\rceil\), for a sufficiently large absolute constant \(A\). Beyond \(d_0\), the geometric series from \(M p^{-(d-1)}\) times the divisor bound contributes \(O(D)\), and the constant term contributes \(O(k\exp(O(k/\log(k+2))))\) by (4). Summing hit counts in \(d\) proves (3), using \(\log|C_k|=\Theta(kD)\) from the supplied height argument. This is an upper bound, not an exact valuation formula.

## Reconstructing the exact scalar

An explicit bound \(B\ge\log_{13}|C_k|\) of order \(kD\) suffices. If tight constants matter, compute \(B=\log_{13}|C_k|+O(1)\) with \(D\operatorname{poly}(k)\) bit work: list the cyclic triangular matrices of determinant \(m\), reduce their periods, and sum \(\log|j(\tau)-v|\) to error \(O(1/D)\) per summand. Write each log as \(2\pi\Im\tau+\log|qj(\tau)-vq|\) at the cusp; no large \(j\) need be written. In a fixed neighborhood of \(i\sqrt7\), the imaginary-part gap is \(\gg3^{-k}\) because \(3^k-2a\) is odd for every integer reduced-form denominator \(a\). The inverse is simple there. On the rest of the compact region there is a positive gap. Thus \(O(k)\) working bits with a sufficiently large constant suffice, using interval arithmetic and the uniformly convergent reduced-domain expansion. Outside a compact set the cusp correction can be discarded once its certified bound is below the tolerance.

Compute \(F=F_k\) as an actual signed integer. Its height is at most \(B_F=O(k^2 3^{k/2})\) base-13 digits. For a reduced \([a,b,c]\) the contribution to \(\log^+|u-j|\) is \(O(1+\sqrt{|\Delta|}/a)\), \(\Delta=-8\cdot3^k\). For \(a=2^e3^t b_0\), \((b_0,6)=1\), the number of possible middle coefficients is \(O(2^{e/2}3^{t/2}\tau(b_0))\), by counting quadratic-congruence roots prime by prime (the exponent at 2 in \(\Delta\) is fixed). Summing with weight \(1/a\) gives \(O(\log^2 |\Delta|)\); the packet size is \(O(3^{k/2})\). For a deterministic reconstruction of \(F\) at this cost, build the *full* monic sphere polynomials from the bounded packet \(S\) modulo a sufficiently large power of 11, evaluate at \(u\), and peel as above. All scalar divisors are 11-adic units and the polynomial divisions are monic. The degree is \(O(3^{k/2})\), precision \(O(k^2 3^{k/2})\), hence \(\widetilde O(3^k\operatorname{poly}(k))\) bit work. A coarse explicit upper bound on \(B_F\) can equivalently be obtained by summing the positive-log bounds over reduced forms, in this same budget.

Put \(e=v_{13}(C_k)\), \(w=v_{13}(F)\). Find \(e-D\) by doubling precision on the supplied normalized evaluator \(P_k(0)=13^{-D}C_k\) until the residue is nonzero. Equation (3) bounds this initial search. The integer
\[
W_0=13^{-(e+w)/2}\sqrt{C_kF}
\]
is a positive 13-adic unit. Request the normalized residue to precision \(T=e-D+t\), where \(t=\lceil (B+\log_{13}|F|-e-w)/2\rceil+2\). Its unit part times \(13^{-w}F\) gives \(W_0^2\bmod13^t\). Hensel-lift a square root, and take the smaller of its two nonnegative sign representatives. Since \(2 W_0<13^t\), this returns the integer \(W_0\). Recover \(C_k=(13^{(e+w)/2}W_0)^2/F\) by exact division. In particular
\[
T=\tfrac12 B+\tfrac12\log_{13}|F|+\tfrac12(e-w)-D+O(1)=(\tfrac12+o(1))B.
\]
Direct centered reconstruction of the normalized integer takes \(B-D+O(1)\) digits. The comparison includes the digits needed before taking the unit square root. With the direct finite-jet implementation (constant number of states, \(O(T)\) coefficients per jet, schoolbook composition and fast base arithmetic), a conservative total is \(\widetilde O(k T^4+3^k\operatorname{poly}(k))\) bit operations, plus output reduction at the requested modulus. The earlier midpoint algorithm remains much faster for an ordinary residue alone.

Controls with PARI `polclass`, for \(k=1,2,3,4\): the rational square classes agreed. Using the actual integer heights and the smallest \(t\) with \(13^t>2W_0\), the normalized direct digit counts were \(26,107,409,1507\); the square-root digit counts were \(17,61,222,781\), and all four lifted reconstructions returned the original \(C_k\).

## Mixed primes and the scope of the bit

At \(k=8n\), \(F_k\) separates exactly the mixed inputs for which \((-2/r)=-1\), where \(r\) is the inert prime of \(K\). In fact if this symbol is +1, \(F_k\) has ordinary reduction at \(r\) on its CM side, whereas \(u\) is supersingular. If it is −1, both endpoints are supersingular. For a packet of maximal-order CM with \(t=0,1,2\) horizontal 3-edges, the exact-conductor endpoint counts are obtained on the supersingular graph by polynomials \(B_h(A)\) applied to the surface packet. Here \(B_1=X-t\), \(B_2=XB_1-(4-t)\), \(B_{h+1}=XB_h-3B_{h-1}\) for \(h\ge2\). This follows by counting the first descending edges and deleting the unique ascent thereafter. For \(|\lambda|\le2\sqrt3\), let \(V_j=3^{j/2}U_j(\lambda/(2\sqrt3))\); \(B_h=V_h-tV_{h-1}+(t-1)V_{h-2}\) for \(h\ge2\). Thus \(|B_h(\lambda)|/B_h(4)\le4(h+1)3^{-h/2}\), using \(B_h(4)=(4-t)3^{h-1}\). For \(h=4n\) this is below \(2^{-n}\) on the mixed inputs. The mass/evaluation bound of the input theorem gives a hit at \(u\); applying the bound to each surface vertex is valid even if the algebraic recursion came from a *sum* of surface vertices, since that sum is nonnegative and each row has positive evaluation at the target under this spectral estimate.

For a moving family that covers every mixed prime one may evaluate \(H_{-4b\,9^{4n}}(u)\) for \(b=2,5,70\), first checking \(\gcd(N,70)\). These are the conductor-\(3^{4n}\) orders in three fixed fields of fundamental discriminants \(-8,-20,-280\). Since \((-2)(-5)(-70)=-7\cdot10^2\), at least one of these fields is inert at \(r\). All differ from \(K\), so none gives a zero at the split \(s\). The same spectral proof and midpoint/peeling algorithm give a proper gcd in \(\widetilde O(3^{2n}\operatorname{poly}(n))\). The exponent here is relative to the original \(k=8n\); the original construction itself can shorten its path using the sharper nonbacktracking mixing estimate. This family is not a competitive factoring complexity bound. At \(N=59\cdot11\), both \(-2\) and \(-6\) are squares at 59, so *neither parity* of the single Fricke family can split this input at any level. For the three-field family PARI gave gcds \((1,59,1)\) already at conductors \(3,9,27,81\).

The Gross–Zagier prime-product formula for relatively prime fundamental discriminants does not apply to \((-7\cdot9^k,-28)\): both share the fundamental part \(-7\), and their product is a square. No unit of \(\mathbb F_s^\times\) is recovered from the statement that its local valuation is zero. The local primary text `papers/bruin-coefficients.pdf`, §2.2–2.3, works with the additive Hecke operators on the holomorphic spaces \(M_w\), including Eisenstein series. Here \(j-v\) has a pole at the cusp. Replacing it by \(E_4^3-v\Delta\) and taking its Hecke *norm* produces weight \(12D\), rather than the additive action on weight 12. Equations (1) and (2) are direct special-value identities for the case in question and do not assume either extension of those theorems.

One additional consequence of (4) is a subexponential approximation to the *full* 13-valuation, including the excess above \(D\). For any fixed \(c>0\), take \(t=\lceil A_c k/\log(k+2)\rceil\). The bound on \(B\) and the divisor bound give
\[
0\le v_{13}(C_k)-\sum_{\alpha}\min\{t,v_{13}(\alpha-v)\}
\le D\exp(-c k/\log(k+2))
\]
for sufficiently large \(A_c,k\). Indeed the geometric tail is \(O(D\,13^{-t}\exp(O(k/\log(k+2))))\), and the other \(O(k\exp(O(k/\log(k+2))))\) term is smaller. To compute the truncated sum exactly, tabulate the four supplied Hensel branches on the residue classes of \(j\equiv v\bmod13\) in \(W/13^t\) with \(W=\mathbb Z_{13}[\sqrt2]\); keep the forbidden dual label when propagating counts. The final residue determines the truncated valuation. At most \(4\cdot13^{2(t-1)}\) states, \(k\) steps and counts of \(O(k)\) bits give \(\exp(O_c(k/\log(k+2)))\) bit time. The absolute error bound is also a relative error bound after dividing by \(D\), because \(v_{13}(C_k)\ge D\). This computation is at the auxiliary supersingular place; it does not approximate the unit residue at an ordinary prime.

[Exact integer-square, 13-adic reconstruction, and ordinary-prime controls](../checks/hecke_fricke_ordinary.py). The finite reconstruction test truncates the actual PARI value; it does not test production of the digits by the jet evaluator.