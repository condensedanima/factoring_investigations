# Product height for an auxiliary square with two CRT slopes

Let $e>0$ carry one fixed unit slope and let $s=\prod_{i=1}^k\ell_i^{a_i}$ be coprime to $2eN$. At $m_i=\ell_i^{2a_i}$ allow the two residues $\pm\sqrt N$. We seek coprime $|x|\le A$, $0<y\le B$, with $y$ a unit at these moduli. The fixed slope can use $|e|$ if the label is signed. Write $T=AB$. The index for a specified sign word is $e s^2$; there are $2^k$ words. The usual determinant certificate for homogeneous rational CRT-list interpolation reaches at most $T\le e s$ when it has to recognize every word. The density scale proposed for a first point is $T_* =e s^2/2^k$.

In fact, allowing **different interpolation multiplicities at the two roots** does not remove the sign-enumeration cost near $T_*$. A single multiplicity profile can certify at most $2^{o(k)}$ of the $2^k$ words there as $k\to\infty$. This is a statement about what the interpolation determinant guarantees, not a lower bound for every way of finding one exceptional short fraction.

## The coefficient lattice

Use a degree-$d\ge1$ homogeneous polynomial $P(X,Y)=\sum_{j=0}^d c_j X^jY^{d-j}$. Multiplicity $u$ at a residue $r\bmod m$ means membership in $(m,X-rY)^u$: then $m^u\mid P(x,y)$ for every fraction on this slope. At one fixed slope, in the local basis $(X-rY)^jY^{d-j}$ the coefficient index is $m^{E_1}$, $E_1=\sum_{j=0}^d(u-j)_+$, where $v_+=\max(v,0)$. Thus $u-E_1/(d+1)\le d/2$. This applies to all of $e$ by CRT, even with different multiplicities at its prime powers.

For the two roots at $m_i$, use $U=X-r_+Y$, $V=X-r_-Y$; the coordinate change has unit determinant locally. At multiplicities $u,v$ the coefficients of $U^j V^{d-j}$ must be divisible by $m_i^{\max(0,u-j,v-d+j)}$. Hence the local index is exactly $m_i^{E_i}$ with
\[
 E_i=\sum_{j=0}^d\max(0,u-j,v-d+j).
\]
These indices multiply over coprime moduli. Scaling the integer coefficient coordinates by $A^j B^{d-j}$ multiplies their covolume by $T^{d(d+1)/2}$. For a sign word $\sigma$ let $D_\sigma$ be the product of the guaranteed divisors, $m_i^{u_{i,\sigma_i}}$ at each list and the fixed-side contribution at $e$. The determinant root test asks for the scaled covolume to the power $1/(d+1)$ to be smaller than $D_\sigma$, so a short nonzero $P$ has $|P(x,y)|<D_\sigma$ and vanishes over the integers. Disregard the extra norm and LLL factors, which only make this test harder. Its height condition has the local exponent $2(u_{i,\sigma_i}-E_i/(d+1))/d$ at each modulus.

A specified sign has exponent at most $1$ by the single-slope bound. If two words differ here, their **average** exponent is at most $1/2$, regardless of their multiplicities. Indeed the maximum in $E_i$ is at least the maximum of its last two arguments, so
\[
 \frac{u+v}{2}-\frac{E_i}{d+1}
 \le \frac d2-\frac{1}{d+1}\sum_{j=0}^d\left|j-\frac{u-v+d}{2}\right|
 \le \frac{\lfloor d^2/4\rfloor}{d+1}.
\]
The last sum is minimized at the median $d/2$. The corresponding exponent $2\lfloor d^2/4\rfloor/[d(d+1)]$ tends to $1/2$ from below, attained in this calculation by equal, sufficiently high multiplicities. No increase in degree reaches exponent $1$ at a two-element list. For a single polynomial covering every word, average the conditions for any two opposite words: $T\le e\prod_i m_i^{1/2}=e s$.

## What a biased profile can cover

If one determinant certificate works at $T$ for both words $\sigma,\tau$, average their log height conditions. They use the single-sign bound where they agree and the two-sign average where they differ. Thus
\[
 T\le \frac{e s^2}{\prod_{i:\sigma_i\ne\tau_i}\ell_i^{a_i}}.
\]
For $T\ge c T_*$ with a fixed $c>0$, the differing prime powers have product $\le 2^k/c$. Any $r$ distinct primes have product at least $(r+1)!$, so $r=O(k/\log k)$. Relative to any one covered word there are at most $\sum_{j\le O(k/\log k)}\binom{k}{j}=2^{o(k)}$ possible covered words. Full list coverage needs $2^{k-o(k)}$ profiles. The same bound holds within a factor polynomial in $\log N$ of $T_*$ when $k\gg\log\log N$. At $k=O(\log\log N)$ the signs can instead be enumerated directly in polynomial bit time. Neither observation guarantees a fraction at this height on a given input, a useful quotient, or a factor of $N$.

For clarity on the term “expected”: for a uniform primitive projective residue modulo $e s^2$, the allowed directions have mass $2^k/[e s^2\prod_{\ell\mid e s}(1+1/\ell)]$. Alternatively, with independent uniform unit fixed slopes and uniformly chosen unit-square targets at the odd lists, each fixed eligible fraction is accepted with probability $2^k/(\varphi(e)\varphi(s^2))$. Thus at $T=e s$ even the rectangular first moment in the latter model is $\ll (2^k/s)(e s^2/\varphi(e s^2))$ up to an absolute constant. A dyadic partition for $|x|y\le T$ adds a logarithm. These averages are not a claim that the actual $N$-dependent slopes are random. A positive fraction would give an integral $(x^2-Ny^2)/(e s^2)$ to test; the determinant calculation produces no new verified divisor and uses no recursive factorization beyond the already specified side factors. The separate [real-cap bound](2026-12-07-unmarked-conic-archimedean-caps.md) does not require a random-input assumption for its count of directions.

At odd primes also dividing $e$, the fixed unit slope already determines the unique Hensel lift to the exponent in $e s^2$. Put the entire overlapping prime power into the fixed side before applying the bound. A power of $2$ can likewise be put there by explicitly trying its at most four roots. A prime of the known side sharing $N$ is gcd-tested first. Finally, a unimodular shear can make the literal product $|x|y$ much larger than the area budget of a tilted box. For a dyadic denominator band $Y\le y\le 2Y$ near the real slope $\sqrt N$, the strip $|x^2-Ny^2|\le L e s^2$ has area $O(L e s^2/\sqrt N)$ on that branch (use $|x-\sqrt N y|\le L e s^2/(\sqrt N y)$ for $x\ge0$). At the target quotient $L\asymp\sqrt N/2^k$ this is again the scale $T_*$. A shear does not change that area or the local list indices.
