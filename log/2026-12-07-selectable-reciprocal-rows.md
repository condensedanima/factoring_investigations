# A reciprocal row with freely selectable local signs

The auxiliaries in the [bounded recursive pivot](2026-12-07-half-length-recursive-budget.md) need not be factored to obtain many sign choices. Here is an unconditional replacement for that part of the algorithm. It works on every sufficiently large odd positive nonsquare composite $N$ and may return a proper divisor early. Write $n=\operatorname{bitlength}(N)$.

In deterministic polynomial bit time we can construct **one row** with a CRT divisor $r\asymp N^{1/16}$ and $t=\lfloor\sqrt n\rfloor$ identified primes of exponent one on which the signs can all be chosen independently. After setup, each chosen word costs polynomial time and **no** auxiliary factorization. One exact two-dimensional reduction gives a nonhorizontal vector and a signed nonzero integer $e$ of size at most $(2/\sqrt3)\sqrt{\mu N}=N^{1/2+o(1)}$ with an explicit root of $e\bmod N$, or a proper factor of $N$. The $2^t$ distinct slopes need not give distinct $e$, independent roots at the input primes, or a factor. For every fixed $C$ there are at least $n^C$ distinct slopes eventually. They are individually accessible; enumerating all $2^t$ is not polynomial.

## Plant the two norm identities

Let $S$ be the product of the first $t$ primes $\ell\ge5$. Test each prime and $3$ against $N$ first. These primes can be enumerated by trial division up to $O(t\log(2t))$ by the prime number theorem; $\log S=O(\sqrt n\log n)=o(n)$. Take the least positive odd $\mu$ with $\mu N\equiv1\pmod{3S}$, so $\mu<6S$. If $(\mu,N)>1$, return that divisor ($\mu<N$ for sufficiently large $n$). Otherwise $D=\mu N$ is nonsquare, and $1\bmod\ell$ is a simple root of $D$ at **every** selected prime and at $3$. No search for split primes in an input-dependent field is needed.

Let $r$ be the largest power of $3$ with $r^{16}\le N$, so $N^{1/16}/3<r\le N^{1/16}$. Choose a multiple $k$ of $S$ in $[r/4,r/3]$ prime to $3$; this is possible eventually since $S=N^{o(1)}$. Hensel-lift $1\bmod3$ to $u^2=D\bmod r^2$. Impose the following coprime congruences on $m$:

* $m$ is even and $m\equiv u-r/k\pmod{r^2}$ (division here is modular);
* for each $\ell\mid S$, let $m+2$ be the lift of $1\bmod\ell$ satisfying $(m+2)^2\equiv D+\ell\pmod{\ell^2}$.

The combined modulus is $Q=2r^2 S^2$. Take the first representative $m_0>\sqrt D+Q$. Try $m=m_0+jQ$ for $j=0,1,2,\ldots$ until a proper divisor or a row with coprime $b,c$ is found. The upper bound on the number of shifts is a fixed polynomial; the algorithm does not need its exponent. Put

$$a=m^2-D,\qquad A=a/r,\qquad h=m+kA,\qquad b=(h^2-D)/a,\qquad c=(m+2)^2-D.$$

Expansion modulo $r^2$ gives $A\equiv-2u/k\pmod r$. Thus $(r,A)=1$, $h=m\bmod A$ and $h=-m\bmod r$. In particular $b$ is integral and

$$r^2 b=(km+r)^2-k^2D,\qquad b=1+2mk/r+k^2a/r^2.$$

Each $\ell\mid S$ divides $c$ exactly once and does not divide $b$ (reduce the first identity modulo $\ell$). We know the roots $h$ of $D\bmod b$ and $m+2$ of $D\bmod c$. Test $m,m+2,h,a,b,c$ individually for a common divisor with $N$. All are positive and less than $N$ for large inputs: over polynomially many shifts, $m-\sqrt D\le N^{1/8+o(1)}$, hence $a,b,c,h\le N^{5/8+o(1)}$. The root of $M=bc\bmod N$ is $z=h(m+2)/m\bmod N$, since $ab=h^2-D$ and $a=m^2-D$.

## Why coprime $b,c$ can be required

Reject a shift if $(b,c)>1$. This test requires just Euclid. Let $w=r-2k>0$. A common prime must divide the fixed nonzero integer

$$R=w(w^2-4k^2D).$$

Indeed $r^2 b-k^2 c=w(2k(m+2)+w)$, and at a common zero $(m+2)^2=D$. Nonsquareness of $D$ ensures $R\ne0$. A common prime cannot divide $Q$: $c$ is odd; $m\equiv1\pmod3$ gives $c\equiv-1\pmod3$; the primes in $S$ do not divide $b$.

For each $p\mid R$, $p\nmid Q$, it suffices to avoid the at most two roots of $c$ as a polynomial in $j\bmod p$ (call their number $\nu_p$). This stronger restriction is for the proof only. Write $s=\omega(|R|)=O(n/\log n)$ since $1\le |R|\le N^{O(1)}$ and a product of $s$ distinct primes is at least $s!$.

**Deterministic scan.** Put $Z=n^2$ and $L=\lceil Z^{2u}\rceil$ for a sufficiently large absolute constant $u$. Sieve $0\le j<L$ at the primes $p\le Z$ in this restriction. For squarefree $d$ supported on them the count in the forbidden classes is $L\nu(d)/d+O(\nu(d))$, with $\nu(d)=\prod_{p\mid d}\nu_p\le2^{\omega(d)}$. The sieve has dimension at most two with absolute constants: $p\ge5$ and $\nu_p\le2$, so Mertens' prime estimates bound the dimension sum by $2\log(\log z/\log w)+O(1)$ for $2\le w\le z$ and give $\prod_{p\le Z}(1-\nu_p/p)\gg1/\log^2 Z$ (extend $\nu_p$ by zero off the restriction). Equivalently the Euler-product ratio is $O((\log z/\log w)^2)$, with an absolute constant. The lower bound of [Ford, *Sieve Methods*, Theorem 3.6(b), §3.2](https://ford126.web.illinois.edu/sieve2023.pdf#page=38), at level $Z^u$, leaves $\gg L/\log^2 Z$ shifts: take $u$ fixed big enough for its relative main-term error to be below $1/2$. Its summed remainder is $O(\sum_{d\le Z^u}\tau(d))=O(Z^u\log(Z^u))$. In Ford's sum formulation of the dimension condition, $\sum_{w<p\le z}(\nu_p/p)\log p\le 2\log(z/w)+O(1)$ uniformly, also by Mertens' estimate. These constants do not depend on the residue classes or on $N$.

Each remaining prime $p\mid R$, $p>Z$, rules out at most $2(L/Z+1)$ shifts. Their total $O(s(L/Z+1))$ is $o(L/\log^2 Z)$. A successful shift therefore occurs before $L=n^{O(1)}$ on every sufficiently large input. Neither the sieve weights nor the primes of $R$ are computed. The sequential search only tests gcds; interleaving one odd trial divisor of $N$ per shift covers finite exceptions on the composite promise.

**Elementary randomized alternative.** Without a sieve theorem take $H=\lceil N^{1/32}\rceil$ and choose a uniform $j<H$. Inclusion-exclusion with CRT gives at least

$$H\prod_{p\mid R,\ p\nmid Q}(1-\nu_p/p)-3^{\omega(R)}$$

admissible shifts. Each progression in the expansion costs less than one shift of rounding. Here $3^{\omega(|R|)}=N^{o(1)}=o(H/n^2)$. Ordering the primes $p\ge5$ gives $p_i\ge i+4$, and $\prod_{i=1}^s(1-2/(i+4))=12/((s+3)(s+4))$. The fraction of good shifts is $\gg n^{-2}$. Retries give expected polynomial time by this elementary count alone, with the weaker $a,b,c,h\le N^{21/32+o(1)}$.

## What the signs actually do

The blocks $b,c/S$ and each $\ell\mid S$ are pairwise coprime. On the first two blocks use $h,m+2$ respectively; on each $\ell$ independently use $\pm(m+2)$. CRT gives $v^2=D\bmod M$. All $2^t$ residues are different since the selected primes are odd and $m+2\equiv1$ there. In the lattice $x\equiv vy\pmod M$, use binary Gauss reduction for $x^2+D y^2$. Its scaled determinant is $M\sqrt D$, hence a shortest nonzero vector satisfies

$$x^2+Dy^2\le(2/\sqrt3)M\sqrt D,\qquad e=(x^2-Dy^2)/M\in\mathbb Z,\qquad (x/z)^2=e\pmod N.$$

Since $m>\sqrt D+Q$, $a>2Q\sqrt D$, $c>a$, and $b\ge a/16$. Therefore $M>(2/\sqrt3)\sqrt D$ for all sufficiently large inputs. A horizontal nonzero vector has squared length at least $M^2$, so **every** minimum is nonhorizontal. Also $e\ne0$ by nonsquareness and $|e|<N$ eventually, so any common divisor of $e$ with $N$ is proper. Otherwise $(e,x/z\bmod N)$ is the output. Two outputs with the same signed label can be compared by gcd; the same holds if their quotient is a known rational square. No lower bound on a useful coincidence or mixed root is asserted. The classical problem still concerns a factor of the original $N$, not a divisor of the multiplier $\mu$.

### A whole sign family collapses, and how to avoid its planted lines

Holding $+h$ on $b$ as above **never adds a useful relation** once $N$ is sufficiently large. This holds simultaneously for all $2^t$ words. Set

$$X=k(a+2m)+r(m+2),\qquad Y=r-2k.$$

Then $X-hY=2rb$, $X-(m+2)Y=kc$, $X^2-DY^2=Mr^2$ and $X=rz\bmod N$. The norm identity follows by multiplying $r+k(m-\sqrt D)$ by $m+2+\sqrt D$; the first factor has norm $r^2b$. For any set of flipped primes of product $P\mid S$, $(PX,PY)$ belongs to the requested lattice. Its squared length is $P^2(Mr^2+2DY^2)=O(MP^2r^2)<M\sqrt D$, since $M\gg D$, $0<Y<r$, and $Sr=N^{1/16+o(1)}$. Independent lattice directions span area at least $M\sqrt D$ in these scaled coordinates. Hence **every** shortest vector is on that same rational line. It divides $(PX,PY)$ by an integer $d$ up to global sign, since it generates the lattice on the line. The integral quotient $e=(Pr/d)^2$ forces $d\mid Pr$. Both $P$ and $r$ are units at $N$, so the output root is exactly $\pm Pr/d\bmod N$. This proves the failure without using a finite sample, even if one enumerates all slope words.

**Cross the sign on the whole block $b$.** Use $-h\bmod b$ and keep the original choices on $c$. This is one extra CRT choice, with no factoring. On every resulting slope, neither of the two elementary norm-$Mr^2$ lines can be a shortest direction for large $N$:

* On the line $(X,Y)$ let $G=(X,Y)$ denote the positive gcd. An integral vector there is $t(X/G,Y/G)$. The crossed congruence forces $b\mid 2thY$ by $X-hY=2rb$. Since $(b,h)\mid D$ and $(b,N)=1$, we have $(b,h)\le\mu$. Thus $|t|\ge b/(2\mu r)\gg r\sqrt D/\mu\gg D^{1/4}$. Also $G\le Y<r$. The squared length is at least $Mr^2(t/G)^2>(2/\sqrt3)M\sqrt D$ eventually.
* The direct crossed product $(r+k(m+\sqrt D))(m+2+\sqrt D)$ has coordinates $X_1=r(m+2)+k(m^2+2m+D)$ and $Y_1=r+2k(m+1)$, again of norm $Mr^2$. Indeed $X_1+hY_1=2r(m+1)b$ and $X_1-(m+2)Y_1=-kc$. For any rational rescaling $s(X_1,Y_1)$ in a slope lattice, integrality of $e=(sr)^2$ implies $|s|\ge1/r$ for a nonzero vector. Its squared length is at least $(X_1/r)^2\gg D^2$, since $k/r\ge1/4$. But $M\sqrt D\le N^{7/4+o(1)}=o(D^2)$. Thus even on the entirely unflipped $c$ side this second planted direction is too long.

The executable uses the crossed choice by default. Excluding the two lines proves that reduction must do something else; the new $e$ could still be an ordinary square with a global root, or give no square dependency at all. The signs chosen here are at known divisors of $M$, not at the unknown primes dividing $N$.

The length test itself is independent of this generator: see [[planted-line-crt-pivot-certificate]]. On the aligned side there is a power-of-$N$ gap to the first independent direction, so allowing any fixed polylogarithmic approximation factor in the shortest-vector step does not resolve the collapse.

## Extracting a factor from a chosen batch

Include the three initial rooted values $(m,a),(h/m,b),(m+2,c)$ and any polynomial number of queried $(x/z,e)$. Use the gcd-free basis of [[unfiltered-square-probe-kernel]] on the **absolute** values and add one parity column for the negative signs. This computes the entire space of positive square products without factoring any $e$. For each basis relation $I$, form $Y_I=\sqrt{\prod_{i\in I} e_i}$ exactly and compare to $W_I=\prod_{i\in I}w_i\bmod N$ by gcd. For odd $N$, the map $I\mapsto W_I/Y_I$ to unit square roots of $1$ modulo global sign is a homomorphism: the common entries in a symmetric difference contribute $\prod e_i/|e_i|\in\{\pm1\}$. A nontrivial image therefore occurs on some basis vector, and its gcd splits $N$. This tests all products of the queried labels, not just pairs. It says nothing about unqueried signs or nonsquare integer products.

[Standalone exact control](../checks/selectable_reciprocal_rows.py). At finite sizes the code can truncate the prime prefix to $36S\le r$ to leave room for $k$; eventually this has no effect. Neither the shift bound nor a factoring probability is inferred from the controls.

Under CPython 3.14.8 the fixed controls queried 5 crossed words on a 234-bit input and 17 on a 1128-bit input. With the three initial values included the respective square-kernel dimensions were 0 and 2. Neither batch split its input; on both, every queried aligned word returned the ordinary square root up to a global sign. The crossed cases verify the changed arithmetic, not the absence of a useful polynomial selection of words.
