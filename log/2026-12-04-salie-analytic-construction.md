# A binary theta coefficient at a factored index: what it computes

4 December 2026. There is a polynomial-bit test on the input $N$ itself that sometimes gives an exact Salié intensity at every unit scale. It uses the principal binary theta series of discriminant $-N$ and reduced ideals above 2. For $N=pq\equiv7\pmod8$ it succeeds exactly when that ideal class has even order with smooth odd part, for a specified smoothness bound. A uniform fast evaluator of the relevant *compressed* theta coefficient would go further: at one fully factored prime power it would compute the exact order of an ideal class. Sampling ordinary prime-square coefficients instead has an elementary $O(\log X/\sqrt N)$ hit bound for auxiliary primes in $[X,2X]$.

[Runnable construction and finite controls](../checks/salie_analytic_construction.py). Factoring by finding an ambiguous form is classical, not a new worst-case bound: see [Lenstra–Pomerance, pp. 483–484 and §2](../papers/lenstra-pomerance.pdf), including their account of Schnorr–Lenstra's random class groups method. The individual ideal multiplications used here do not require the factorization of $N$. Computing the entire 2-class group by [Bosma–Stevenhagen, §1 and Algorithm 3.4](../papers/bosma-stevenhagen.pdf) takes the discriminant factorization as input.

## An exact coefficient and its index cost

Take distinct odd primes $p,q$, $N=pq\equiv3\pmod4$. In this section $D=-N$ is fundamental. Let $w=(1+\sqrt{-N})/2$, $\mathcal O=\mathbb Z[w]$, and write $r_N(M)=[z^M]\sum_{\alpha\in\mathcal O}z^{\operatorname{Nm}\alpha}$. Equivalently $r_N(M)$ counts integer pairs $x,y$ of the same parity with $x^2+Ny^2=4M$. We have $N\ge15$, so the only units of $\mathcal O$ are $\pm1$.

Suppose a public prime $\ell\nmid N$ splits, $\ell\mathcal O=\mathfrak l\bar{\mathfrak l}$. Set $A=[\mathfrak l]$ in the ordinary ideal class group. An ideal of norm $\ell^k$ is uniquely $\mathfrak l^j\bar{\mathfrak l}^{k-j}$ for $0\le j\le k$. It is principal exactly when $A^{2j-k}=1$. Each principal ideal contributes its two generators. Thus

$$r_N(\ell^k)=2\#\{0\le j\le k:A^{2j-k}=1\}.\tag{1}$$

An inert prime instead gives 0 at odd powers and 2 at even powers. For a product of split prime powers $M=\prod_i\ell_i^{k_i}$, unique factorization **of ideals** gives twice the number of tuples $0\le j_i\le k_i$ with $\prod_i A_i^{2j_i-k_i}=1$. One cannot simply multiply the principal coefficients. At $N=39$ the form $s^2+st+10t^2$ has coefficients 0 at both 2 and 5, and 4 at 10.

These are computable formulas. At odd split $\ell$, take an odd $b$ with $b^2=-N\bmod\ell$ by modular square rooting at this *known prime*. Reduce $[\ell,b,(b^2+N)/(4\ell)]$ to get $A$ or its inverse; either choice works. At $\ell=2$, $N\equiv7\pmod8$ gives the form $[2,1,(N+1)/8]$ directly. Products, inverses and equality use canonical reduced positive definite forms ([Bosma–Stevenhagen, §2, pp. 286–287](../papers/bosma-stevenhagen.pdf)). After the initial prime square root and reduction, (1) costs $O(k+1)$ class operations by walking from $A^{-k}$ in steps of $A^2$. For an index $\ell^k$ in ordinary binary notation, this is polynomial in input length. No class number, class character table or factorization of $N$ enters.

The distinction is the compressed input $(\ell,m)$ in binary describing $\ell^{2m}$. Let $d=\operatorname{ord}(A)$ and $e=\operatorname{ord}(A^2)=d/\gcd(d,2)$. Counting multiples of $e$ in $[-m,m]$ gives

$$r_N(\ell^{2m})=2+4\lfloor m/e\rfloor.\tag{2}$$

One exact coefficient recovers $d$. Use $m=2N^2$ and $Q=(r_N(\ell^{2m})-2)/4$. We have $d\le h(-N)\le N$: each reduced form $[a,b,c]$ satisfies $a\le L=\lfloor\sqrt{N/3}\rfloor$ and $|b|\le a$, giving at most $L^2+2L\le N$ possibilities. Hence $Q\ge2N$ and $m=eQ+s$ with $0\le s<e\le N$. Read $e=\lfloor m/Q\rfloor$ and test $A^e=1$ to distinguish $d=e$ from $d=2e$. Conversely $d$ gives the coefficient by (2). This is an equivalence to **ideal-class order finding**, not an assumption that factoring supplies class orders. Both the compressed query and its answer take polynomially many bits; the expanded index takes $\Theta(N^2\log\ell)$ bits. Even here the first difference $r_N(\ell^{2m})-r_N(\ell^{2m-2})=4\mathbf1_{A^{2m}=1}$ for $m\ge1$ is cheap by repeated squaring. Computing one such divisibility test and computing the summatory count (2) are different operations.

## Splitting from $N$ with no coefficient oracle

Set $n=\lceil\log_2N\rceil$, choose $B=n^2$ (or supply any positive polynomial bound), and use the split class $A$ at 2. Power it by the odd exponent

$$E=\prod_{3\le r\le B,\ r\text{ prime}}r^{\lfloor\log_r N\rfloor}.$$

Starting at $A^E$, square at most $n$ times. Inspect each reduced form. Write $d=2^v u$ with $u$ odd. A nonprincipal involution occurs exactly when $v\ge1$ and $u\mid E$, equivalently all prime divisors of $u$ are at most $B$. Indeed $E$ is odd, contains the full required odd prime powers since $d\le N$, and successive squaring cannot remove any surviving odd part. The algorithm computes neither $d$ nor $u$.

A nonprincipal involution yields a factor directly. Normalize $-a<b\le a\le c$ and $b\ge0$ if $a=c$. The inverse of $[a,b,c]$ is $[a,-b,c]$; uniqueness of reduced forms implies a self-inverse class has $b=0$, $b=a$, or $a=c$. The odd discriminant excludes $b=0$, and $a=1$ is principal. In the other cases

$$b=a:\quad N=a(4c-a);\qquad a=c:\quad N=(2a-b)(2a+b).$$

Both factors exceed one. On $p\equiv3$, $q\equiv5\pmod8$ (in either order), the class at 2 necessarily has even order. If $\mathfrak l^d=(\alpha)$ then $x^2+Ny^2=4\cdot2^d$ for the coordinates of $\alpha$. Reducing modulo a prime divisor with $(2/p)=-1$ forbids odd $d$. There is **no** corresponding general guarantee for the smoothness of the odd part. At $N=119=7\cdot17$, evenness itself fails: $(3+\sqrt{-119})/2=1+w$ has norm $2^5$ and is not divisible by 2, so its ideal is a pure fifth power. No element has norm 2. The split prime class at 2 therefore has order 5.

The powers of the sieved primes cost at most $2n\pi(B)$ reduced products plus $n+1$ squarings; they can be applied one at a time. A conservative schoolbook bound is $O(n^3)$ bit operations per product. Multiply the two integral ideal bases $(a,(b+\sqrt{-N})/2)$ in the basis $(1,w)$, take a two-dimensional Hermite basis with a fixed number of extended gcds, divide out the common integer content, then Gauss-reduce. Before reduction the primitive leading coefficient is at most the product of the two reduced leading coefficients, hence at most $N/3$. Normalizing $b$ and swapping $a,c$ takes $O(n)$ iterations: if a swap with $c<a$ does not halve $a$, then $|b|\le a\le2c$ and normalization after the swap either leaves the new trailing coefficient $a$ or changes it to $a+c-|b|\ge c$. All intermediate integers have $O(n)$ bits. This gives $O(Bn^4)$ bit operations, including the small-prime sieve for $B=n^2$, without writing an integer of size $2^E$.

Once a factor $p$ is found, put $q=N/p$ and $u=2q(q^{-1}\bmod p)-1\bmod N$. The [Salié identity](../claims/salie-soft-log-primary-frequencies.md) now gives the exact symbolic intensity for every unit $t$:

$$I_N(t)=\sum_{v,w\in\{2t,-2t,2tu,-2tu\}}e_N(v-w).$$

The script returns the exponents and their integer multiplicities. The cost per additional scale is polynomial in $n$ and the requested output precision. This evaluates the original observable on the stated inputs by first finding the signs, rather than calling the observable to learn them.

## Why sampling ordinary prime-square coefficients misses the class

From (1), $r_N(\ell)=0$, $r_N(\ell^2)=6$ singles out a nonprincipal involution above $\ell$. Consider trying public primes with these two *ordinary*, efficiently evaluated coefficients. Put $p<q$ and $C=(p+q)/4$. The only nonprincipal reduced ambiguous class is that of $F=[p,p,C]$. Indeed the two factorizations above force $a=p$ when $b=a$, or $a=C$, $b=(q-p)/2$ when $a=c$. The former can be reduced only for $q\ge3p$. In the other range swapping and translating $F$ gives exactly $[C,(q-p)/2,C]$. This proves uniqueness without a class-number estimate.

A hitting prime $\ell\nmid N$ is represented by $F$: its ideal form with leading coefficient $\ell$ is equivalent to $F$, so the first column of the change of basis represents $\ell$. Conversely a representation of a prime is primitive and can be extended to a unimodular basis, giving a prime ideal in that class. In particular

$$4\ell=4F(x,y)=p(2x+y)^2+qy^2.$$

Both coordinates on the right are nonzero because $\ell\nmid N$. Hence $\ell\ge(p+q)/4$. In $[X,2X]$ there are at most $\lfloor\sqrt{8X/p}\rfloor\lfloor\sqrt{8X/q}\rfloor\le8X/\sqrt N$ hits: the two absolute coordinates determine $\ell$. Since there are $\gg X/\log X$ primes in the interval, a fresh uniform prime hits with probability $O(\log X/\sqrt N)$. This bound is uniform in the aspect ratio and needs no uniform Chebotarev estimate. It applies to polynomially many blind draws at any dyadic bit sizes $\log X=\operatorname{poly}(\log N)$ by a union bound; divisors of $N$ drawn by accident contribute at most two additional primes and are best handled by gcd. The hit bound concerns unramified theta hits, not the success rate of trial division. It does not cover biased generation of represented primes or a smooth-order search using many powers of one class.

## Direct fixed-field coefficient substitution

For comparison, a single **exact** Salié intensity on a unit $t$ cannot itself be a coefficient in a fixed number field as $N$ varies. In the [CRT product](../claims/salie-soft-log-primary-frequencies.md) the factor for $P=p^v\parallel N$ has the form $z_P=2+\zeta_P^j+\zeta_P^{-j}$ with $j$ a unit. It is positive and generates $K_P=\mathbb Q(\zeta_P+\zeta_P^{-1})$. Coprimality gives $K_P\cap\prod_{Q\ne P}K_Q=\mathbb Q$, where the product denotes a compositum. An automorphism fixing $\prod_P z_P$ has $\sigma(z_P)/z_P$ in this intersection for each $P$. The ratio is positive rational; iterating $\sigma$ shows it is 1. Thus $I_N(t)$ generates the compositum of all $K_P$ and has degree $\varphi(N)/2^{\omega(N)}$. For $N=pq$ its degree alone gives $\varphi(N)/4$; its field trace is $(p-2)(q-2)$, since the local trace of $2+\zeta_p^j+\zeta_p^{-j}$ is $p-2$. A list of fixed modular eigenforms with coefficients in a fixed field ([Bach–Charles, §2](../papers/bach-charles.pdf)) cannot reproduce this number by field arithmetic. This says nothing against numerical approximations, succinct high-degree expressions, or forms with growing coefficient fields. The theta construction above uses integer coefficients to find an ideal class; it does not identify a coefficient with the cyclotomic intensity.

## Finite controls

`python3 checks/salie_analytic_construction.py` ran under Python 3.14.8 with no external packages or randomness. For $(p,q)=(3,5),(3,13),(5,7),(7,17),(11,29),(13,23)$ it compared (1), including the inert cases, to direct lattice enumeration at unramified primes $\ell\le41$ and powers $k=0,\ldots,4$. It independently tested prime representation by $F$. The compressed inverse checks used modest indices permitting literal lattice counting; the general $m=2N^2$ statement is proved above. For the four larger fixed moduli the input-to-split function received only $N$ and $B$, not their factors. The generator in the script records the exact prime progressions used to make the inputs.

```
direct_shells=330 ambiguous_tests=66 hits=6 direct_inverse_checks=11 theta39_(2,5,10)=(0,0,4)
N=15 B=3 factor=3
N=39 B=3 factor=3
N=119 B=31 factor=None
N=422214033736927 B=2401 factor=None
N=422282484953647 B=2401 factor=16777259
N=422351070388439 B=2401 factor=None
N=422419790041303 B=2401 factor=None
```

`python3 checks/salie_analytic_construction.py 39 3 7` returned the factor 3 and the exact exponent/multiplicity map `{0: 4, 2: 1, 11: 1, 13: 2, 15: 2, 24: 2, 26: 2, 28: 1, 37: 1}`. The examples are not an estimate of smooth-order frequency. For arbitrary inputs the unresolved construction is to reach a nonprincipal ambiguous class without requiring a smooth order or an exact compressed coefficient. Blind sampling of the prime-square test cannot do this at inverse-polynomial rate on balanced semiprimes.
