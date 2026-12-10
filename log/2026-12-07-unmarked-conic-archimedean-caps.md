# Real caps on the reciprocal conic

A factored-side slope leaves a ternary lattice of covolume $\sqrt N$ in real cone coordinates. For a flat cap with transverse width $T$, an optimal local tangent jet of conductor $K$ leaves at most
\[
T/K\ll N^{1/6}E^{1/3}
\]
at normalized volume budget $E$. At heights $H\ge\sqrt N$, a uniformly placed cap and independently uniform jet have expected primitive point count $O(T/(K\sqrt N))$. Thus even a polynomial enumeration budget per cap falls short by $N^{1/3-o(1)}$ in width. The bound counts the existence of exact zeros, regardless of how the enumeration chooses among candidates. It also applies with no jet, $K=1$.

There is a short-height exception to a volume argument. For the small-$r$ rows of the [four-edge construction](2026-12-07-four-edge-reciprocal-pivot.md#an-independent-bounded-denominator-solve), an arithmetic count below handles it. On that family the mixed-root success probability, averaged over balanced inputs and the indicated random caps and jets, is $X^{-1/9+o(1)}$ or less for polynomially many probes, where $X<p<q\le 2X$. This does not assume random lattice points. It is not an impossibility result for input-dependent selection of exceptional deep jets.

## Count the rays, then measure the cap

Let $N=pq$ be odd squarefree, $(M,N)=1$, and $x^2-Ny^2=M s^2$. A primitive solution has $(s,N)=1$: if $p\mid s$ then $p\mid x$, and the equation modulo $p^2$ gives $p\mid y$. For grading, a mixed root gives the verified divisor $\gcd(x-z_0s,N)$. No generation step below uses $z_0$.

Square factors of $M$ do not require a primitivity assumption at an auxiliary prime. For a primitive triple put $g=(x,y)$, so $(g,s)=1$ and $g^2\mid M$. Write $x'=x/g$, $y'=y/g$, $d=M/g^2$. Then $(y',d)=1$. On one of the factored-side slopes $x'=du+r y'$, $r^2\equiv N\pmod{|d|}$, the integral form is
\[
 F=du^2+2r u y'+((r^2-N)/d)y'^2-s^2,\qquad \det F=N.
\]
Grant all the divisors $g$ and slopes; they are computed on the factored side or discarded if insoluble there. The coordinates $(x'/\sqrt{|d|},\sqrt{N/|d|}\,y',s)$ turn its real zero set into the circular light cone, permuting the coordinates if $d<0$. The covolume is $\sqrt N$. Use future rays with time coordinate $h>0$. On a zero, $h=\max(|x|/\sqrt{|M|},\sqrt{N/|M|}\,|y|,|s|)$; in particular this height has not changed with $g$.

For two primitive rays of the same root $x/s\bmod N$ in one slope lattice, the integral polar pairing $B_F$ is divisible by $N$: reduce $(x'_1x'_2-Ny'_1y'_2-ds_1s_2)/d$ at each private prime. For distinct rays its absolute value is $h_1h_2(1-\cos(\theta_1-\theta_2))>0$. Consequently rays of heights $\le 2H$ with the same root have angular separation $\gg\sqrt N/H$. There are only four roots. Hence there are $O(1+H/\sqrt N)$ eligible primitive rays in a dyadic shell per slope. The additive one cannot just be dropped. A cap of width $\delta\le1$ centered at an independent uniform angle captures each ray with probability $O(\delta)$.

Put $T=H\delta$. In radial, tangential and normal directions the flat cap has half-widths of orders $H,T,T^2/H$. Its volume is of order $T^3$: the determinant of the three null vectors at the two endpoints and the midpoint of the arc, at height $H$, already has magnitude $\asymp T^3$. Any origin-centered convex body covering them pays this volume. The true curved tube $|F|<K^2$ in the same dyadic shell and angular interval has volume $\asymp TK^2$ for $K\ll H$; a linear lattice reduction does not enumerate that curved tube at its volume when $T\gg K$. If one instead uses an affine cap of relative radial thickness $\lambda\le1$ at a uniformly random radius in the shell, the convex hull has volume $\gg\lambda T^3$ (take the triangle on the circle at one end and a point at the other). The extra radial hit probability is $O(\lambda)$, so the volume-budget bound on success only decreases, by $\lambda^{2/3}$.

## Factored-side jets

At an odd auxiliary prime $\ell$, the slope form has unit determinant. A depth-$j$ smooth projective jet specifies one of $(\ell+1)\ell^{j-1}$ possible local conic directions. In local coordinates $AB=C^2$, a jet at $[A:B:C]=[1:0:0]$ takes $\ell^j\mid C$, $\ell^{2j}\mid B$, index $\ell^{3j}$. These are exactly the primitive conic directions whose parameter reduces to that center modulo $\ell^j$. Change the center by the binary linear action on $[u^2:v^2:uv]$. With $K=\prod\ell^j$, the tangent lattice has index $K^3$ and its form values are divisible by $K^2$. The probability for each fixed primitive ray to survive independently uniform centers is at most $1/K$.

This description costs at most a factor two in index at $2$. Over $\mathbb Z_\ell$ choose a primitive zero, pair it to $1$ by unimodularity, and split off this unimodular plane. In the resulting basis $F=2ab+c b^2+d_0w^2$, $d_0$ a unit. Take $A=-(2a+c b)/d_0$, $B=b$, $C=w$, a change of unit index at odd primes and index two at $2$. At $2$ a primitive point maps to a primitive triple or twice one. Even in the latter case $2^{2j}\mid 2v^2$ still requires $2^j\mid v$ in the local projective parameter. Thus the hit bound also holds there. The local changes here justify a count; they need not be computed by the search.

More generally, if a full sublattice of index $I$, prime to $N$, has $F$ identically divisible by $D$ on it, its restricted polar matrix has entries divisible by $D/(2,D)$. Its determinant is $NI^2$. When $D$ is supported on the factored side, $I\gg D^{3/2}$. Thus higher linear jets cannot increase guaranteed divisibility for free. Even arbitrary local sublattice shapes obey the width bound up to $N^{o(1)}$ **under uniform local frames**: for a lattice of index $\ell^e$, three primitive Veronese vectors in it have determinant equal up to sign to the product of the three binary brackets. Their parameters cannot occupy three distinct classes modulo $\ell^{\lceil e/3\rceil}$, since all three bracket valuations would be less than $e/3$. In the index-two chart one may lose a bounded power of two by making the three vectors primitive. Thus a uniform local parameter hits the allowed classes with probability $O(\ell^{-e/3})$, with at most a factor two per odd prime. The primes in question divide $2M$, so these factors cost $N^{o(1)}$ for $|M|=N^{O(1)}$. Equivalently substitute $K=I^{1/3}$ in the averaged bound, with this loss. No equidistribution assertion for an arithmetically selected frame follows.

For the tangent jets the normalized cap volume is $\asymp T^3/(K^3\sqrt N)$. For a symmetric convex cap this also lower-bounds, up to a constant, the raw number of lattice vectors: some translate of the half-cap contains at least its volume divided by the covolume, and differences from one point lie in the full cap. For an affine search the stated budget is a **volume** budget, not a lattice-count lower bound in every translate. In fixed dimension a Dirichlet or first-LLL-vector guarantee uses only constant normalized volume in its chosen norm. With $E$ the allowed normalized volume, the ray count and the two independent choices give
\[
 \mathbb E\,\#\{\text{eligible rays hit}\}
 \ll (1+H/\sqrt N)\frac{T}{KH}
 \ll (E\sqrt N)^{1/3}\left(\frac1H+\frac1{\sqrt N}\right).
\]
At the smaller $T\le cK$ that forces $F=0$ by integrality throughout the cap, the normalized volume is only $O(N^{-1/2})$. To allow order-one mean at $H\ge\sqrt N$ in one cap needs $T/K\gg\sqrt N$, or volume $\gg N$. Sampling many volume-one caps instead still needs $\Omega(N^{1/3})$ probes there for constant success probability. These bounds already give the factorizations of $|b|,c$ (and $a$ if needed for the initial CRT choice) for free. In the row family these integers are $O(X(\log X)^{O(1)})$.

Fixed local centers have a different bound. For same-root rays satisfying one fixed tangent jet the polar pairing is divisible by $NK^2/(2,K^2)$, giving $O(1+H/(K\sqrt N))$ rays per shell. The additive one now survives multiplication by $T/H$, rather than $T/(KH)$. Centering an arbitrarily deep jet on a known rational point illustrates the error in treating the determinant alone as a hit probability. No rule from the local factors was found that selects such an unusually short *mixed* direction.

## The small-height exception for the planted rows

Here $m=\sqrt{pq}+O((\log X)^C)$, $a=m^2-pq$, $1\le r\le (\log X)^C$, $|k|<r$, $h=m+ka/r$, and $b=(h^2-N)/a$, $c=(m+2)^2-N$. Use $r$ now for the divisor in this construction, not the lattice slope. The planted point from the four-edge note has coordinates $X_0=k(a+2m)+r(m+2)$, $Y_0=2k-r$ and denominator $r$. Its root is only used to identify mixed solutions in the proof.

For $1\le B\le X^{1/2-\epsilon}$, the number of ordered balanced inputs with a mixed primitive solution at $1\le s\le B$, $0\le y\le B$ is
\[
 \ll X^{1+o(1)}B^2+X^{3/2+o(1)}.
\]
This is a count, not another bounded search. To see the saving at power-sized $B$, write $rx+sX_0=jp$, $rx-sX_0=lq$, swapping the private primes if needed. Then $jl=(ry)^2-s^2(2k-r)^2\ne0$ and for fixed $r,k,s,y$ there are $X^{o(1)}$ divisor pairs. At $k\ne0$ put $L=2skp-l$. The identity $jp-lq=2sX_0$ gives
\[
 [s(2km+2k+r)]^2-(ry)^2=L(2ksq+j).
\]
Since $|l|\le |jl|\ll B^2(\log X)^{O(1)}=o(X)$, $|L|\asymp |sk|X$. As $m$ ranges over its entire shell the bracket ranges injectively in an interval of length $O(|L|)$. For $y>0$ the number of permitted brackets for each $p$ is $X^{o(1)}\gcd(ry,L)$: prime-power square-root counting gives at most $2^{\omega(|L|)+1}\gcd(ry,L)$ residues. Summing the gcd over all integers $p$ in the shell costs at most
\[
 \sum_{d\mid ry} d\big(1+X\gcd(2sk,d)/d\big)\ll X^{1+o(1)}
\]
because $(s,y)=1$ gives $\gcd(2sk,ry)\le 2|k|r$. Each bracket fixes $m$, hence $q$. At $k=0$ put $t=\sqrt{q/p}$. Then $|lt^2+2srt-j|\ll sr(\log X)^{O(1)}/p$. The two real roots are separated by $2ry/|l|$ when $y>0$, so $t$ is within $O(s(\log X)^{O(1)}/(py))$ of one of them. There are $O(1+s(\log X)^{O(1)}/y)$ choices of $q$ per $p$ and divisor pair. Summing over $s,y$ costs $B^2 X^{o(1)}$ in both cases. At $y=0$ primitivity forces $s=1$; the polylogarithmic-box bound in the four-edge note handles that subcase.

Take $H\le X^{4/9}$ first. Since $|M|\ll X^2(\log X)^{O(1)}$, both $s,|y|\le X^{4/9+o(1)}$. The exception count divided by the $\asymp X^2/(\log X)^2$ balanced pairs is $X^{-1/9+o(1)}$. For larger $H$, the cap bound for $E=(\log X)^{O(1)}$ is $O(X^{1/3+o(1)}/H+X^{-2/3+o(1)})=O(X^{-1/9+o(1)})$. A polynomial number of probes, or dyadic height shells up to polynomial bit length, does not change the exponent. The small-shell input count uses the small-$r$ row hypothesis; the per-cap estimate at large height does not. We do not infer that an arbitrary slope lattice lacks short exceptional points.

## Minimizing at the marked side

Even granting use of $z_0$ before grading, $x=NU+z_0s$ gives $G=NU^2+2z_0Us+((z_0^2-M)/N)s^2-y^2$ of determinant $M$. At a private prime $p$ this is a smooth projective conic. If $s$ is a unit there, the pulled-back root is $+z_0$. If $p\mid s$, then $p\mid y$ and a primitive minimized point has unit $U$. There is just one such reduction, $[U:s:y]=[1:0:0]$. Writing $s=p s_1$ gives $2z_0s_1\equiv-(N/p)U\pmod p$ from $G=0$ modulo $p^2$. Hence $s_1$ is a unit and after primitive normalization $(x/p)/(s/p)=-z_0\bmod p$. For independent uniform projective reductions the mixed probability is $(p+q)/((p+1)(q+1))$, not $1/2$. In every mixed case $\gcd(s,N)$ in the minimized coordinates already splits $N$.

Thus neither random real caps with these factored-side jets nor uniform sampling on the marked minimization supplies a polynomial $N$-to-divisor step. The failed width threshold for the first procedure is $N^{1/6}$ versus $N^{1/2}$ at bulk height; for the second the exceptional local mass is $1/(p+1)$.
