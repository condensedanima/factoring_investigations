# Compressing the CM Hecke norm on a supersingular residue disk

Put $u=-3375$, $v=16581375$, $H_k=H_{-7\cdot9^k}$ and $D=4\cdot3^{k-1}$ for $k\ge1$. The following algorithm compresses the **whole polynomial**, with its multiplicities, at a fixed auxiliary prime. It does not factor an RSA modulus.

1. The monic polynomial $P_k(Z)=13^{-D}H_k(v+13Z)$ belongs to $\mathbb Z[Z]$. Given $k,m$, one can construct a division-free arithmetic circuit for $P_k$ **as a formal polynomial over $\mathbb Z/13^m$** in $\operatorname{poly}(k,m)$ bit operations, or evaluate it there at a specified $Z$ in the same time. The circuit does not list the coefficients. This holds for growing $m$, not just a fixed finite field.
2. Put $13\nmid N$ and $B_{k,N}=\operatorname{Res}(P_k(Z),Z^3-2N^3)$. This is an integer unit at 13, and
   $$13^{3D}B_{k,N}\equiv H_k(v)^3\pmod N.$$
   In particular $B_{8n,N}$ splits exactly the designated factor on the mixed inputs of the [fixed Hecke path theorem](../claims/fixed-hecke-path-nullstellensatz-factoring.md), $n=\operatorname{bitlength}(N)$. There is a deterministic **$\operatorname{poly}(\log(2k),m,\log(2N))$** algorithm for $B_{k,N}\bmod13^m$. It computes a generally nonzero residue, not the forced zero of the unnormalized norm. It does **not** give $B_{k,N}\bmod N$.

[Runnable implementation and independent checks](../checks/algorithmic_crack.py). In particular, `python3 checks/algorithmic_crack.py --unit 1000000000000000000 1 187` returned `12`. The algorithm does not construct $3^k$ in this binary-length mode.

## A. Four inverse branches instead of an exponentially large correspondence

The path theorem identifies the cyclic $3^k$ targets of the discriminant $-7$ curve, counted over its nonbacktracking kernel paths, with the roots of $H_k$. From here on we evaluate that norm rather than replace it by a linear statistic. On $X_0(3)$ use the two $j$ maps

$$ s(t)=(t+27)(t+243)^3/t^3,\qquad h(t)=(t+27)(t+3)^3/t. $$

The dual swaps the maps by $t\mapsto729/t$. These are the classical $X_0(3)$ parametrizations (equivalently, eliminate $t$ to recover the monic $\Phi_3$). Let $W=\mathbb Z_{13}[\sqrt2]$, with residue field $F=\mathbb F_{169}$. Both endpoints are 5 mod 13. The equation $s(t)=5$ has four distinct nonzero roots in $F$, and $h(t)=5$ at each. One can check all 169 pairs; no global point-count or class-number assumption is needed for these finite facts. In characteristic zero the four distinct kernels must still be counted separately when target coordinates coincide after reduction. Trying to Hensel-lift four *simple roots of the coarse target polynomial* would fail here: $\Phi_3(5,Y)=(Y-5)^4\bmod13$. Lift in the **source coordinate $t$**, where the derivative is a unit.

By the integral implicit function theorem each of the four labels $a$ gives a power series for $t$ at $j=v$, with coefficients in $W$, satisfying $s(t)=j$. Write $g_a(j)=h(t_a(j))$. All four take $v+13W$ into the same disk. The reverse branch has label $a^*=729/a$ in $F$, independent of the higher digits. In particular every root $\alpha$ of $H_k$ lies in $v+13W$ in this 13-adic realization, for every $k$. The elementary symmetric functions of $(\alpha-v)/13$ have denominators at worst powers of 13 over $\mathbb Q$, and belong to $W$, proving the integrality of $P_k$.

Use the normalized coordinate $x=(j-v)/13$ and maps $G_a(x)=(g_a(v+13x)-v)/13$. Their coefficients of degree $i\ge1$ are divisible by $13^{i-1}$; the constant coefficient is integral. Thus the first $m$ digits of a map on *all* $W$ require at most degree $m$, not $13^{2m}$ residue classes. To compute them, Hensel-lift the four roots of

$$(t+27)(t+243)^3-(v+13x)t^3=0$$

in $(W/13^{m+1})[x]/x^{m+1}$, substitute into $h$, subtract $v$ and divide its integral coefficients by 13. The extra precision digit pays for this division. The implementation uses a fixed inverse of the derivative mod 13: each correction improves all coefficients by one digit, since $t$ mod 13 is constant. Root reciprocals and all implicit differentiation involve units.

Now fix the 169 representatives $c\in F$ with two coordinates in $[0,12]$. In the disk $x=c+z$ the next center is $c'=G_a(c)\bmod13$. The substitution

$$z' = G_a(c+z)-c'$$

sends $(13,z')$ into $(13,z)$. It therefore gives a homomorphism of the **finite jet rings** $J_m=W[[z]]/(13,z)^m$. This last filtration matters: dropping only high powers of a global variable before translating by a unit need not preserve a single digit. Here a dropped term $13^i(z')^j$, $i+j\ge m$, stays negligible. A jet uses at most $m$ coefficients in $W/13^m$; one may silently keep extra digits in low-order computations. All substitutions, their centers, and the dual labels are independent of $k$.

Use a state $(c,b)$ for the current disk and the label of the *forbidden next edge*. Initially there is no forbidden edge. Define $F_{0,c,b}(z,Z)=Z-c-z$ and

$$ F_{j+1,c,b}(z,Z)=\prod_{a\ne b}F_{j,c',a^*}(G_a(c+z)-c',Z), \qquad c'=G_a(c)\bmod13. $$

Compute in $J_m[Z]$, sharing each state's jet coefficients at the preceding layer. The outermost product includes all four edges. Evaluate at $x=(u-v)/13$. Induction on the path length proves that the output is $P_k(Z)\bmod13^m$, coefficientwise. There are at most $4\cdot169$ reusable inner states per layer. Each jet multiplication and each substitution costs polynomially many additions and multiplications of coefficient entries. **Those entries themselves are gates in the indeterminate $Z$**, not arrays of length $D$. Pairs of base-ring gates implement arithmetic in $W$; the output is fixed by conjugation and its first component is the required circuit. Precomputed divisions are only of known constants, never expressions involving $Z$. At fixed precision the size and depth are $O(k)$; bounded-fanin multiplication depth is at least $\lceil\log_2 D\rceil$ because the output is formally monic of degree $D$, also after reduction mod 13. No $\operatorname{poly}(\log k)$ whole-polynomial circuit of this type exists at fixed $m$.

### Binary $k$ for a factor-sensitive unit resultant

The cubic test was chosen to keep binary powering honest. The element 2 has order 12 in $\mathbb F_{13}^\times$ and is not a cube in $F^\times$ of order 168: $2^{56}\ne1$. Thus $f(x)=x^3-2N^3$ is a unit on every normalized disk. By the root-product formula its cyclic norm from $u$ is $B_{k,N}$. Modulo $N$ the second resultant entry becomes $Z^3$, so the displayed congruence follows from $P_k(0)=13^{-D}H_k(v)$ and even $D$. Equivalently the unnormalized integral resultant of $H_k(Y)$ with $(Y-v)^3-2(13N)^3$ has 13-valuation **exactly $3D$**. The product can be a unit in the coefficient ring being used for the compression and still vanish at a prime of $N$.

On the abelian group $\prod_{c\in F}J_m^\times$ the one-step operation $T$ (product of four substituted neighbors) is a group endomorphism. Write the group additively temporarily. Removing reversals gives

$$D_0(T)=1,\quad D_1(T)=T,\quad D_2(T)=T^2-4,\qquad D_{j+1}(T)=T D_j(T)-3D_{j-1}(T)\quad(j\ge2).$$

These are operators on *multiplicative* jets. Cancellation of an immediate reversal uses $g_{a^*}\circ g_a=\mathrm{id}$ on the appropriate disk; equivalently lift kernel paths to the 3-adic lattice tree. This accounts for dual kernels even when distinct edges end at the same reduced vertex.

Here are details for binary powering, to avoid assuming a hard discrete logarithm or taking a formal logarithm with uncontrolled denominators. In one $J_m^\times$, use a Teichmüller lift of one generator of the fixed $F^\times$ and the generators

$$ 1+b13^a z^j,\qquad b\in\{1,\sqrt2\},\quad 1\le a+j<m. $$

They generate: divide by the residual Teichmüller power (a table of 168 logs), and cancel successive homogeneous terms in $(13,z)^i/(13,z)^{i+1}$ by powers with digits $0,\ldots,12$. The quotient is spanned by the displayed leading monomials over $\mathbb F_{13}$. We do not require unique group coordinates before collection. The exponent divides $E=168\cdot13^m$: raising $1+(13,z)^i$ to the 13th power moves it into $1+(13,z)^{i+1}$. A residue generator lifted arbitrarily and raised to $169^m$ gives the needed Teichmüller lift. Evaluate $T$ on each generator at each disk and collect, obtaining an integer matrix $M$ of dimension $O(169m^2)$ modulo $E$. The decoder from exponent vectors to units intertwines $M$ and $T$. Relations among the generators do not affect this equality.

Power the two-block recurrence for $D_k(M)$ by repeated squaring modulo $E$. The implementation instead reduces the degree-$k$ Chebyshev-type polynomial modulo the monic characteristic polynomial of $M$, using binary doubling, then applies it by sparse matrix-vector products. Both methods have bit cost $\operatorname{poly}(m,\log(2k),\log(2N))$. Evaluating the resulting input disk jet at $u$ returns $B_{k,N}\bmod13^m$. This linearization only applies to units. It is not the characteristic-zero Hecke trace of a bounded-degree polynomial.

### Valuation and archimedean size

The guaranteed normalization $D$ need **not** equal $v_{13}(C_k)$, $C_k=H_k(v)$. The exact identity is

$$v_{13}(C_k)=D+\sum_{\alpha}v_{13}((\alpha-v)/13).$$

Already the number of cyclic endpoints in the disk $x=0\bmod13$ lower-bounds the extra sum. At $k=64$ the exact integer transfer on the 169 reduced disks counted $27090207655167962313445186994$ such hits. Higher congruences can add still more. No polynomial-time exact full valuation is asserted. The bit complexity of writing $D$ itself is $O(k)$ up to logarithmic factors.

In fact $\log|C_k|=\Theta(kD)$. Here is an argument independent of numerical height estimates. For the $D$ reduced quadratic periods $\tau$ let $h_j=D^{-1}\sum_\tau\log^+|j(\tau)|$. On the reduced domain both $-\log|\Delta(\tau)|$ and $\log^+|j(\tau)|$ equal $2\pi\Im\tau+O(1)$ uniformly, by the cusp expansions and compactness off the cusp. The period formula in the [height log](2026-12-09-arakelov-heights-attack.md) gives $h_j=12h_F+6\operatorname{avg}\log\Im\tau+O(1)$. The conductor increment there at the inert prime 3 gives $h_F=(k/2)\log3+O(1)$ by summing a convergent geometric correction. As $\sqrt3/2\le\Im\tau\le \sqrt7\,3^k/2$, this bounds $h_j$ below by $6k\log3-O(1)$ and above by $O(k)$. Translation by the fixed $v$ changes the mean of $\log^+$ by $O(1)$.

For negative logs the reduced inverse image of $v$ is $i\sqrt7$, strictly inside the domain, where $j'$ is nonzero. On its neighborhood $|j(\tau)-v|\gg|\tau-i\sqrt7|$. There $\Im\tau=\sqrt7\,3^k/(2a)$ for an integer $a\asymp3^k$; $3^k-2a$ is odd, so the distance is $\gg3^{-k}$. Outside that neighborhood there is a uniform positive lower bound. Subtracting at most $k\log3+O(1)$ of negative log per root proves the claimed order of magnitude. Recovering $C_k$ as a centered integer from a single 13-adic residue by the usual height bound needs exponentially many digits. This is not a lower bound for other ways of computing $C_k\bmod N$.

### Which graphs compress?

The special feature is a finite forward-invariant **residue** set, with good integral branches; the digits above the residue point are handled by jets, not enumerated. At 13 there is a single original $j$ disk and 169 disks after the once-divided normalization. At a known good prime $\ell\ne3$ **where the source is supersingular**, the supersingular set has $O(\ell)$ geometric vertices over $\mathbb F_{\ell^2}$. For an unnormalized polynomial one can use local coordinates on those disks. If a coarse $j$ chart ramifies, one can instead rigidify by fixed auxiliary prime-to-$3\ell$ full level $\ge3$: the moduli are fine and the maps forgetting a 3-kernel are étale. There are boundedly many level structures per vertex, over residue extensions of bounded degree since Frobenius permutes boundedly many labels. Lifting their kernels uses only units. Extra residue digits for a once-divided local coordinate cost a further $\ell^{O(1)}$ states. This gives the same polynomial-in-*numerical*-$\ell,k,m$ transfer principle; the explicit implemented charts and the common $13^D$ normalization here are specific to 13. A fixed **ordinary split** prime does not satisfy this supersingular graph bound. The conductor-$3^k$ CM targets in the split fiber are geometrically distinct. The [compact Tu correspondence](../claims/compact-shimura-curve-odd-walk-factoring.md) would likewise require good étale charts, not naive simple-root lifting in both coarse cubic maps at their branch values.

Over the requested composite modulus neither the hidden local characteristic nor a small stable set is supplied. Even if the inert $r$ were given, its full supersingular graph has $\Theta(r)$ vertices. In the other fiber the CM 3-volcano expands without coalescing. The public [mixed Eichler order](../claims/cerednik-drinfeld-mixed-order-and-cm-resultants.md) does give small presentations for neighbors as quaternion ideals, but tells us the edge-level order, not its index-$s$ maximal overorder or a compressed realization of this graph. Conjugating by a unit of the order at both bad places leaves both local orders fixed. A conjugation that actually moves its Iwahori edge while preserving the unique local maximal order would expose $s$ by an intersection index; ordinary small norm units do not produce it. The jet homomorphism uses the nonunit ideal $(13,z)$ in its own coefficient ring. Substituting a CRT modulus in those same truncations is invalid when 13 is a unit. No scalar here is a computed nonzero path-ideal constant **modulo the input $N$**.

## B. The recurrence pivot and the known-base Witt proposal

For $D(T)=(1-AT)^4-T^4=\sum d_i T^i$, write $b_j=[T^j]D(T)^{-1/2}$. The requested coefficient is $B_N(A)=b_{N-1}$, not a coefficient of a rational function with a negative power of $T$. The identity $2DF'+D'F=0$ gives

$$2j b_j=-\sum_{i=1}^4 (2j-i)d_i b_{j-i},\qquad b_0=1,$$

where negative subscripts give zero. It is an order-four transfer with scalar pivot $2j$; the transition numerators need not be invertible matrices. Clearing denominators through $L$ yields the scalar $2^L L!$. At $L=N-1$ both factors divide it. Knowing the two cleared entries mod $N$ does not recover their quotient. Merely reducing numerator and denominator together is not cancellation over the integers.

A polynomial-matrix baby-step/giant-step product through $L$ costs $\widetilde O(\sqrt L)$ ring operations at fixed order and degree (or an early factor if a required interpolation gap is a nonunit). One can use monic multipoint evaluation for scalar factorial blocks without inversions of factorials. For the pivot alone, cut off at $L=\lfloor\sqrt N\rfloor$; the smaller prime divides $L!$, the larger does not. Thus the pivot test is already Strassen-style deterministic $\widetilde O(N^{1/4})$ bit factoring with polylogarithmic overhead, independent of $A$ and the CM period. A full index-$N$ matrix product has the $\widetilde O(\sqrt N)$ scale before the division problem. Harvey-type $1/5$ factoring uses additional search geometry, not a black-box $L^{1/5}$ matrix-factorial evaluator. Neither these costs nor recovering the factors first improves the deterministic benchmark in the assignment. The random bounded-rank evaluation in the [Cartier claim](../claims/lemniscatic-cartier-coefficient-factoring.md) still needs the coefficient itself.

For the [two fixed Witt series](../claims/sparse-big-witt-coordinate-factoring.md), even local continuity of $N\mapsto a_N\bmod25$ in the known 5-adic index would be a false shortcut. On $N=pq\equiv3\bmod4$, $p\equiv1\bmod4$, $q\equiv3\bmod4$, away from 5, put $g(n)=1+2^n-3^n$. Then

$$N a_N\equiv g(N)-q(g(q)/q)^p\pmod{25}$$

because $5\mid g(p)$ and $q\ge3$. This formula gives 15 at $N=13\cdot7=91$, but 20 at $37\cdot43=1591\equiv91\bmod100$. More strongly, for each $b\ge2$ take primes $q_b\equiv91/37\pmod {4\cdot5^b}$ (Dirichlet, avoiding 37). They are 43 mod 100. Euler's theorem and the displayed formula give 20 throughout $37q_b\to91$ 5-adically, even with the mod-4 class held fixed. Thus an ordinary continuous Mahler interpolation in the sole 5-adic argument $N$ cannot read even that second digit. This statement does not exclude integer algorithms using all the bits of $N$ or analytic functions in richer variables. Ghost powering is polynomial but retains no mechanism for choosing the proper divisors.

## C. What the compression does and does not transfer

The shifted cubic unit resultant is the constructive cross-track output: it preserves the factor-support congruence of the Hecke norm, and the finite abelian jet group turns its *multiplicative* transfer into a matrix with a binary exponent. Unnormalized archimedean eta and CM height traces do not supply this finite invariant residue set. The [eta identity](../claims/level-one-eta-horocycle-trace-factoring.md) still needs constant error on the *sum*, not on its mean. The [real-order volume](../claims/real-order-arakelov-volume-factoring.md) already has a uniform $L_N[1/2,O(1)]$ computation; evaluating the residue-disk norm does not compute that volume. In the [conic and root zeta ratios](../claims/constant-gap-conic-and-root-zeta-ratios.md), analytic cancellation away from $N$ leaves precisely the unknown Euler factors, rather than a finite public characteristic to lift in. The paired-shear and piecewise-quadratic samplers compute the distributions on their stated outputs, not the missing correlated seven-shot short-log record. Likewise the [strict PZK simulator](../claims/strict-sequential-factorization-pzk.md) samples verifier views, not the prime factors.

The two next discriminating tests are specific. First, a proposed mixed-order quotient for the residue transfer should give a computable state identifier invariant under changing the $s$-edge but retaining the underlying supersingular $r$-vertex; equality of full Eichler edge classes does not pass this test. Second, a proposed CRT descent from auxiliary digits should recover $H_k(v)\bmod N$ on inputs with $D$ beyond the available precision, without constructing a height-sized residue or using the factors in the descent. The present algorithm passes neither test. Its improvement is an exponential compression in the path length at specified auxiliary precision, not improved classical factoring time.

## Executed controls

`python3 checks/algorithmic_crack.py` printed `all controls passed`. The reference uses PARI `polclass` independently of the four local branches. For $k=1,2,3$ the exact scaled polynomials had integral coefficients; evaluations at $0,1,2,-3,31$ matched at 1, 2 and 4 digits. At four digits $P_k(2)$ was respectively 917, 14019 and 5239 mod 28561. The three small exact $v_{13}(C_k)$ were 4, 12 and 36, illustrating why these fixtures alone would suggest a wrong general equality. At $N=187,k=64$, the degree was $4578245093723349979543798785708$. Direct nonbacktracking disk counts and binary unit-group transfer agreed on $B_{k,187}=6\bmod13$; a separate two-digit check at $k=2$ used the exact integer polynomial resultant. The checks also exercise all four digits of jet-unit collection and the two Witt residues above. The disk computations never ask PARI for a high-conductor class polynomial or an input factorization.
