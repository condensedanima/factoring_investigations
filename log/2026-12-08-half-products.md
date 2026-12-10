# Half Gauss factorials and descent of signed cyclotomic products

I did not find a faster evaluator modulo the unfactored integer. There is an exact restriction on the small-conductor approach: on a Blum semiprime, even arbitrary products of marked half-orbits, at arbitrarily many auxiliary conductors, give only powers of the original period if the result is a unit of the real quadratic field. At bounded conductors there is also a height bound *before* descent to that field. Neither is a circuit lower bound.

## The signed factorial

Let $N=pq$ for distinct odd primes, $H=\{1\le a<N/2:(a,N)=1\}$, $F=\prod_{a\in H}a$, and $\chi=(\cdot/N)$. The half Gauss factorial has substantial precedent in [Cosgrave and Dilcher, *Extensions of the Gauss–Wilson Theorem*](https://math.colgate.edu/~integers/i39/i39.pdf). Its residue at $p$ is $(-1)^{(q-1)/2}(q/p)$, with the analogous formula at $q$.

Suppose $\chi$ is even. Put $F_\delta=\prod_{a\in H,\chi(a)=\delta}a$ and $h=\varphi(N)/4$. Both $F_\delta^2=1\pmod N$. In fact the full sign-$\delta$ product at $p$ is $(-1)^{(q-1)/2}$ by counting lifts of each nonzero residue. Pairing $a,-a$ gives the same product as $(-1)^h F_\delta^2$. The exponents have the same parity since $p,q$ are in the same class modulo 4. The argument at $q$ is identical. Consequently the relative product $\prod_{a\in H}a^{\chi(a)}$ really equals $F\bmod N$. For any public unit $b$ with $\chi(b)=-1$, multiplication by $b$ followed by reflection bijects the two half sets. If $\nu$ representatives had to be reflected, this gives $F=(-1)^\nu b^h\pmod N$. On Blum inputs $b^h$ has the two opposite signs $(b/p),(b/q)$. Removing the sign has left the unknown exponent $h$, not a binary powering algorithm with a known exponent.

Even an approximate 2-adic valuation of the *unsigned* factorial would do more than evaluate a digit. With $m_r=(r-1)/2$ and $s_2$ the binary digit sum, removing the multiples of $p,q$ from $m_N!$ gives

$$v_2(F)=\varphi(N)/2-s_2(m_N)+s_2(m_p)+s_2(m_q).$$

An additive polylogarithmic approximation therefore recovers $p+q$ by trying polynomially many integers and checking the quadratic discriminant. Applying the ordinary factorial valuation formula to $m_N!$ alone omits a correction of order $p+q$.

## A height gap for simultaneous auxiliary conductors

For the remainder of the period calculation let $p,q\equiv3\pmod4$, $K=\mathbb Q(\sqrt N)$ and $\zeta_j=e^{2\pi i/j}$. For $d$ coprime to $N$ and $u\in G_d=(\mathbb Z/d)^\times$ put

$$V_\delta(d,u)=\prod_{\chi(a)=\delta}(1-\zeta_d^u\zeta_N^a),\qquad U_\delta=V_\delta(1,0).$$

These are units: every root inside a factor has order $dN$, which is not a prime power. We use $G_1=\{0\}$. A half-orbit factor uses just one $a$ from each pair $\{a,-a\}$ of the given sign, with no restriction on which representative is selected. Let $W$ be any Laurent monomial in full and half-orbit factors with $d\le Y$, multiplied by any $b\in A^\times$, where $A=\mathbb Q(\zeta_M)$ and $M$ is the lcm of the conductors used. Exponents, conductors and choices of representatives may depend on $N$. There is no bound on the number of factors or the size of the exponents. Let $D_0=1$ for full orbits alone and $D_0=2$ when halves are admitted.

* If $W\in\mathcal O_K^\times$, then $W=\pm U_+^k$ for some $k\in\mathbb Z$. This holds without a size restriction on the individual conductors.
* If $W\in AK\setminus A$, its absolute logarithmic Weil height satisfies

$$h(W)\ \ge\ \frac{\sqrt N}{4D_0Y}\min_{\substack{f\le Y,\ (f,N)=1\\\psi\ {\rm primitive,\ even}\bmod f}} |L(1,\chi\psi)|. \tag{1}$$

In particular for each fixed $B,\epsilon>0$, $Y\le(\log N)^B$ gives $h(W)\gg_{B,\epsilon}N^{1/2-\epsilon}$ unconditionally, with an ineffective constant. The denominator in (1) is the *largest individual conductor bound*, not $M$, which can be exponential in $Y$. A half-orbit word need not lie in $AK$; (1) still holds if its quadratic Fourier projection defined below is nonzero. No bound on other components is asserted when that projection vanishes.

### Proof

Index embeddings in $\mathbb Q(\zeta_{MN})$ by $(s,v)\in G_N\times G_M$ and take the projection

$$P(v)=\frac{2}{\varphi(N)}\sum_{s\in G_N}\chi(s)\log|\sigma_{s,v}W|.$$

The scalar $b$ cancels. Set $D_{d,u}(v)=\log|V_+(d,uv)/V_-(d,uv)|$. Changing variables $s\mapsto as$ in a single root factor gives $P=\sum_{d,u}n_{d,u}D_{d,u}$: a full sign orbit contributes coefficient $\delta$, and any half-orbit contributes $\delta/2$. Thus $D_0n_{d,u}\in\mathbb Z$. Evenness gives $D_{d,u}=D_{d,-u}$. The average of $|P|$ is at most $4h(W)$, since the averages of the positive and negative parts of the archimedean logs of $W$ are each at most $h(W)=h(W^{-1})$.

For primitive even $\psi\bmod d$, the Fourier coefficient against $\bar\psi(v)$ (uniform average on $G_M$) is

$$\widehat D_{d,u}(\psi)=-\frac{\sqrt N}{\varphi(d)}\,\tau(\bar\psi)\psi(u)L(1,\chi\psi). \tag{2}$$

Expand $\log|1-z|$ radially from the open unit disk. Summing over $a$ with weight $\chi(a)$ gives $\sqrt N\chi(j)$ in term $j$; averaging the cosine over $v$ gives $\tau(\bar\psi)\psi(uj)/\varphi(d)$, also when $(j,d)>1$. The Abel limit yields (2). A summand at another conductor contributes zero unless its conductor is a multiple of the primitive conductor of $\psi$. The $d=1$ formula is $D_{1,0}=2\log U_+=-\sqrt N L(1,\chi)$.

Process the remaining conductors in decreasing numerical order. At the current $d$, all coefficients have denominators dividing $H_d=D_0\,2^{\lfloor\log_2(Y/d)\rfloor}$. Initially they do. If $\sum_u n_{d,u}\psi(u)\ne0$ for a primitive even character, some Galois conjugate of this sum has magnitude at least $1/H_d$: multiplying by $H_d$ gives a nonzero algebraic integer. The conjugated character is still primitive and even. Smaller conductors do not contribute at it. Using $|\tau(\bar\psi)|=\sqrt d$ and $H_d\varphi(d)\le D_0Y$, (2) proves (1) at once.

Otherwise replace $n(u)$ at $d$ by $(n(u)+n(-u))/2$. This leaves $P$ unchanged, costs at most one factor 2 in the denominator, and makes *every* primitive Fourier coefficient zero, odd ones included. For $d>1$ the resulting function is a sum of pullbacks from $G_{d/r}$, $r$ prime dividing $d$, **without any further denominators**. To see this, Fourier inversion over $\mathbb C$ puts it in the sum of the pullback spaces, since each imprimitive character factors through some $d/r$. In each prime-power coordinate of $G_d$ choose a section of reduction to the preceding power. Replacing that coordinate by the selected representative defines an integral projection $Q_r$ onto the corresponding pullback space. These projections commute. The product $\prod_r(1-Q_r)$ kills the sum of those spaces; expand $1-\prod_r(1-Q_r)$ as $\sum_r Q_r\prod_{s<r}(1-Q_s)$. This gives the claimed decomposition over the original coefficient lattice.

The distribution identity taking such a pullback to $e=d/r$ is

$$\sum_{w\in G_d,\ w\equiv u\bmod e}D_{d,w}=\chi(r)D_{e,u}-\boldsymbol 1_{r\nmid e}D_{e,r^{-1}u}, \tag{3}$$

where the last term is used only when the inverse exists. Multiply $1-z\zeta_N^a$ over the $r$ roots of $z^r=\zeta_e^u$. This gives $1-\zeta_e^u\zeta_N^{ra}$; when $r\nmid e$, precisely one of the roots has order $e$ rather than $d$. This proves (3), including $e=1$. Because $e\le d/2$, the new denominators divide $H_e$. They stay powers of two times $D_0$ when contributions from incomparable conductors meet. This proves the denominator bound throughout the descent. At $d=1$ a nonzero coefficient is itself a witness; with no witness $P=0$.

For $W\in AK$, $P(v)=\log|\sigma_v(W/\tau W)|$, where $\tau$ fixes $A$ and conjugates $K$. If $P=0$, the unit $W/\tau W$ has absolute value one in every embedding and hence is a root of unity. The extension $AK/A$ is ramified at both $p$ and $q$ (these are unramified in $A$, and $N$ has valuation one). At either place $\tau$ acts trivially on the residue of the unit $W/b$, so $W/\tau W$ reduces to one. A root of unity reducing to one in residue characteristic $p$ has $p$-power order; imposing the same at $q$ forces it to be one. Thus $W\in A$, proving (1) for the stated alternative.

For the asymptotic form, the primitive conductor of $\chi\psi$ is $Nf$. For real characters use Siegel's theorem $L(1,\theta)\gg_\eta (Nf)^{-\eta}$ for every $\eta>0$. For a nonreal character of conductor $Q$, the Euler product gives $\zeta(\sigma)^3|L(\sigma,\theta)|^4|L(\sigma,\theta^2)|\ge1$ for $\sigma>1$, by $3+4\cos t+\cos2t\ge0$. Periodicity bounds $|L(\sigma,\theta^2)|\ll\log(2Q)$ and $|L'(\sigma,\theta)|\ll\log^2(2Q)$ near one, since both characters are nonprincipal. Taking $\sigma-1=(\log(2Q))^{-12}$ gives $|L(1,\theta)|\gg(\log(2Q))^{-10}$.

Finally, for a unit $W\in K$ the projection is the constant $2\log|W|$. No primitive frequency at $d>1$ can survive (2), by Dirichlet nonvanishing. Descent gives $\log|W|=c\log U_+$ for a dyadic rational $c$. If $c=k/2^j$ in lowest terms with $j>0$, $W^{2^j}=U_+^k$. The [ramified residue calculation](2026-12-08-blum-period-unit-residue.md) gives $U_+=-1$ at one of the two primes. There $U_+^k=-1$ is nonsquare, a contradiction. Therefore $c\in\mathbb Z$. Conversely $U_+$ itself occurs at $d=1$.

Nor does low height in the base field mean that the values are public. For each prime $r\nmid N$ the unmarked product $V_+(r,1)V_-(r,1)=\Phi_N(\zeta_r)$ has height at most $4\log2$, by the four-term quotient for $\Phi_N$. From that value in the ordinary cyclotomic power basis one recovers the unordered pair $p,q\bmod r$ in polynomial time in $r+\log N$. Indeed

$$\frac{(1-\zeta_r)(1-\zeta_r^N)}{\Phi_N(\zeta_r)}=(1-\zeta_r^p)(1-\zeta_r^q).$$

There is a unique rational coefficient vector on $1,\zeta_r,\ldots,\zeta_r^{r-1}$ for the right side with coefficient sum zero: the only relation on the basis with this extra entry is the all-ones vector. The negative entries give $p,q\bmod r$ with multiplicity; neither can coincide with $0$ or $p+q\bmod r$. The small primes through $C\log N$ for a sufficiently large absolute $C$ thus recover $p+q$ by CRT (a prime dividing $N$ finishes earlier). This also explains why enumerating possible small-conductor values, without selecting the attained value, does not give a factoring algorithm.

The descent hypothesis matters. The height-zero relative product formed from the whole integer half set is

$$\frac{\prod_{a\in H}(1-\zeta_N^a)}{\overline{\prod_{a\in H}(1-\zeta_N^a)}}=\zeta_N^S,\qquad 8S=(N-1)\varphi(N).$$

Indeed $|H|$ is even, each quotient is $-\zeta_N^a$, and subtracting the two triangular sums for the excluded multiples gives $S=\sum_{a\in H}a$. In the monomial representation its exponent recovers $\varphi(N)=-8S\bmod N$; in the fixed complex embedding, phase error below $\pi/N$ also suffices by rounding. This example has zero quadratic log projection. Height alone cannot exclude a fast evaluator for such phases outside $AK$.

## Local marks and 2-adic digits

At the fourth root one can identify the mark itself. Write $e=(1-\chi(2))/2$. Pairing $a,-a$ shows that $V_\delta(4,1)$ is purely imaginary ($h=\varphi(N)/4$ is odd). Multiplying by its complex conjugate gives $\prod_{\chi(a)=\delta}(1+\zeta_N^{2a})=U_\delta/U_{\delta\chi(2)}$. Thus

$$V_\delta(4,1)=s\,i\,U_\delta^{e},\qquad s=(-1)^{(p-3)/4}(q/p)^{e}.$$

The sign follows by reduction at $p$: $(1-i^q)/(1-i)=i$, and $U_\delta$ reduces to $(q/p)$. When $\chi(2)=-1$, the normalized mark has opposite local signs at the primes in the two different classes $3,7\bmod8$, but its absolute value is the original period. When $\chi(2)=1$ it is a common fourth root of unity. The sign $s$ shown here is not a public evaluator.

At any prime above $p$, a full mark $V_\delta(d,u)$ at $z=\zeta_d^u\ne1$ reduces to $[(1-z^q)/(1-z)]^{(p-1)/2}$, independently of $\delta$, by counting lifts. For $d=2^j>1$ and $p,q\equiv-1\pmod{2d}$ this equals $-z$ at **both** primes: the quotient is $-z^{-1}$ and the exponent is $-1\bmod d$. For every fixed $B>0$ there are balanced Blum inputs on which this happens simultaneously for *all* $1<2^j\le(\log N)^B$. Take two primes in $[X,5X/4]$ in the class $-1$ modulo the first power of two exceeding $2(\log((5X/4)^2))^B$; Siegel–Walfisz supplies them for large $X$. On these inputs the reduced marks are precisely the same public roots one could have substituted without the period evaluation. This statement does not include $d=1$, derivatives of the marks, or arbitrary operations on the input $N$.

An inward 2-adic expansion gives an exact first missing digit. For any distinct odd $p<q$ and nonzero even integer $x$, write $v=v_2(x)$. Then

$$v_2(\Phi_N(x)-(1-x))=pv.$$

Indeed $(1-X^{pq})(1-X)/[(1-X^p)(1-X^q)]$ first differs from $1-X$ in degree $p$, with coefficient $+1$. At $8\mid x$ the roots of $\Phi_N(x)$ and $1-x$ chosen to be $1\bmod4$ first differ at valuation $pv-1$, by dividing the difference of squares by their sum. For Blum $N$ the 2-adic factorization in $\mathcal O_K\otimes\mathbb Z_2$ is

$$\prod_{\chi(a)=\delta}(1-x\zeta_N^a)=\sqrt{\Phi_N(x)}\ \exp\!\left(-\frac{\delta\sqrt N}{2}\sum_{j\ge1}\frac{\chi(j)x^j}{j}\right).$$

This follows by the same quadratic Gauss sum in the convergent logarithms, and all exponential arguments lie in $4(\mathcal O_K\otimes\mathbb Z_2)$. The signed exponential to $B$ bits costs polynomial time in $B+\log N$ using Jacobi symbols, truncating at $O(B+1)$ and accounting for the exact power of two in each denominator. In this expansion the scalar correction to $\sqrt{1-x}$ encodes the smaller prime *exactly*, but at bit $pv-1$, not at a guessed finite cutoff. This is not a lower bound on algorithms using the signed Jacobi data or compressed valuations.

There is also a family on which canonical finite-field gamma readouts lose the distinction exactly. Take $p,q\equiv3\pmod8$. At both primes $2$ is a nonresidue and the local order of $2$ is twice an odd number. Hence for $f=\operatorname{ord}_N(2)$, $2^{f/2}=-1\pmod N$. Put $Q=2^{f/2}$. For $0<u<N$, $(2^f-1)u/N=(Q-1)t$ with $1\le t=(Q+1)u/N\le Q$. The two $f/2$-bit blocks are $t-1$ and $Q-t$, complements. All digit sums are $f/2$.

Even the unit part of the canonical Gauss sum is constant here (the semiprimitive case). In $E=\mathbb F_{Q^2}$, each nontrivial multiplicative character $\lambda$ of order dividing $N$ is trivial on $k^\times=\mathbb F_Q^\times$. On a line $yk^\times$ the sum of the canonical additive character is $Q-1$ if $\operatorname{Tr}_{E/k}(y)=0$, and $-1$ otherwise. The unique trace-zero line is $k$ in characteristic two. Since $\lambda$ sums to zero on $E^\times/k^\times$, its Gauss sum is exactly $Q$. The Jacobi sums with $\lambda,\mu,\lambda\mu$ all nontrivial are also $Q$. Thus even having these normalized values for every character order dividing $N$ does not distinguish the two sign classes on this family. Computing the extension degree $f$ itself was not assumed efficient.

More generally, a field in characteristic two containing a primitive $N$th root has degree at least $\operatorname{ord}_N(2)$. On a $1-O(1/\log^2 X)$ fraction of the distinct Blum prime pairs in $[X,5X/4]$ this degree exceeds a constant times $X/\log^6 X$. The primes of local order at most $T=\sqrt X/\log X$ divide $\prod_{i\le T}(2^i-1)$, so there are $O(T^2/\log X)$ of them. The number of pairs with $\gcd(p-1,q-1)>S$ is at most $\sum_{S<d\le 2X}(2X/d)^2\ll X^2/S$. Take $S=(\log X)^4$ and use the prime number theorem modulo four; the lcm of the two remaining local orders is at least $T^2/S$. This rules out a polynomial-bit explicit field basis or a visit to every digit on these inputs. A large minimal period alone rules out neither random access to its digits nor a succinct recurrence for a different aggregate.

[Controls](../checks/half_products.py): `python3 checks/half_products.py` (Python 3.14.8, SymPy 1.14.0, mpmath 1.4.1). The signed half factorials were checked on five semiprimes and the fourth-root formula and height-zero phase on four. Eleven base-field evaluations recovered both factor residues, including coincidences. Literal products in $\mathbb F_{55441}$ for $N=77$ verified 744 conductor-distribution identities. Nine 2-adic comparisons gave the exact digit thresholds. Two independent Fourier evaluations used primitive even characters of conductors 8 and 15, the latter complex; the right side used the finite digamma formula for $L(1,\chi\psi)$. These controls do not establish (1) or test unrestricted factoring time.
