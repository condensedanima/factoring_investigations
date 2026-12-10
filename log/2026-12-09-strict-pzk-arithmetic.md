# A root-permutation pairing and its computation barrier

There is a perfect pairing that sees the even-exponent primes. Its value is the sign of a permutation of an explicitly defined set of roots. Evaluating that sign, even just on the scalar ring, is equivalent to evaluating the Jacobi symbol with the *radical* of the modulus as denominator. The ordinary polynomial-algebra determinant gives the wrong sign. Sampling the padded root set to implement the permutation would factor the modulus.

## The pairing

Let $R=\mathbb Z/N$ for odd $N$, let $E/R$ be finite étale, and let $\mathcal P$ index its residue-field factors at all $p\mid N$. Write $d_P=1$ if $D\in E^\times$ is nonsquare in the residue field at $P$, and $0$ otherwise. Put
\[
 X_D=\{z\in E:z(z^2-D)=0\},\qquad K=\{g\in E^\times:g^2=1\}.
\]
At each local factor, a nonunit solution must be zero since $z^2-D$ is then a unit. The other solutions are the two square roots of $D$ if $d_P=0$, and there are none if $d_P=1$. The two simple roots lift uniquely. Thus $X_D$ is a product of sets of size three or one, even over repeated prime powers.

Multiplication by $g\in K$ permutes $X_D$. Where $g_P=-1$ it exchanges the two nonzero roots if they exist. The sign of each local permutation enters the global sign to the power given by the product of all the other set sizes, which is odd. Consequently
\[
 \operatorname{sgn}(g\mid X_1)\operatorname{sgn}(g\mid X_D)
   =(-1)^{\sum_{P:g_P=-1}d_P}.                                      \tag{1}
\]
CRT and lifting identify $K$ with all local sign vectors and $E^\times/E^{\times2}$ with all local squareclass vectors. Hence (1) is a perfect pairing of these groups. The zero root in each factor is essential: on an ordinary square-root fibre with $k=|\mathcal P|\ge2$, every nonidentity translation is a product of $2^{k-1}$ transpositions and has sign $+1$.

## Exactly which bit must be evaluated

Write $J_N^*(u)=(u/\operatorname{rad}N)$ for the ordinary Jacobi symbol against the squarefree radical. Taking $E=R$ and $g=-1$ in (1) returns $J_N^*(D)$. Conversely, put $h=(1-g)/2$ and $w=1-h+hD$. Then (1) equals
\[
             J_N^*(\operatorname{Norm}_{E/R} w).
\]
Indeed, $w$ selects $D$ exactly at the flipped places, and the quadratic character of a finite-field norm is the quadratic character in the source field. This is a two-way reduction using a single scalar symbol evaluation, with no need to know $|\mathcal P|$.

With an evaluator for $J_N^*$, replace the sign of $a+r$ in the [conic tag](2026-12-09-general-pzk-isolation.md) by $J_N^*(\operatorname{Norm}_{E/R}(a+r))$. Changing $r$ to $gr$ multiplies this sign by (1): at a flipped place the quotient is $D$ times a square. A flip at a single nonsquare place is therefore a measure-preserving bit switch; for square $D$ no opening changes the sign. Together with the ordinary square-coset tag this gives complementary rails on every accepted seed, without a basis guess or a prechallenge.

Even allowing a nonlinear Boolean label of the squareclass of $a+r$ does not yield a different universal bit in this construction. Assume the residue-field sizes exceed three, as after trial division in the protocol, so each local conic has a point with $u$ a unit. Fix a label $L$ independent of $D$. Choose $D$ nonsquare only at $P$. For fixed $c,a$, the possible classes are $v$ and $v+e_P$ with equal mass, by the local root flip. Every $v$ occurs: with any admissible conic point $t,u$, the unit $r$ ranges freely and $a+r=r(t+1)$ with $t+1$ a unit. Hiding requires $L(v+e_P)=1-L(v)$ for every $P,v$. This determines the parity of the local signs up to a constant. The argument concerns a single universal squareclass label, not arbitrary seed-dependent erasures.

## Why the explicit implementations fail

The degree-three algebra $E[T]/(T^3-DT)$ has a cheap determinant for $T\mapsto gT$: in the power basis it is $1\cdot g\cdot g^2=g$, independent of $D$. It counts the action on geometric roots, including a conjugate pair that contributes no nonzero residue-field point. For $N=5^2\cdot7$, $D=2$, and $g=-1$, the two polynomial-algebra determinants agree, whereas (1) is $-1$. Producing instead an explicit element of $R$ giving the correct local permutation signs would split this modulus: the signs on $X_D$ are $+1$ at 5 and $-1$ at 7, so their CRT lift $s$ gives $\gcd(s-1,N)=25$. The same argument works whenever the local signs differ.

Passing to the full symmetric group of $X_1$ gives a known sign quotient of order two, but not usable uniform permutation masks. For $E=R$ and $k=\omega(N)\ge2$, a uniform point of $X_1$ is independently $0,1,-1$ at each prime power. Its gcd with $N$ is a proper divisor with probability
\[
              1-(1/3)^k-(2/3)^k\ \ge\ 4/9.
\]
A uniform even permutation already produces such a point by acting on zero, since the alternating group is transitive. Listing the points also exposes a divisor. Supplying their exact count $3^k$ supplies the unknown prime count itself. These observations do not show that computing the *single global sign* requires factoring.

There is a separate obstruction to varying the explicit Jacobi denominator. On $N=p^2q$ with distinct odd primes, **any** positive integer $M$ having odd $v_p(M)$ gives a deterministic polynomial-time split, whether or not $M$ divides a power of $N$. Compute
\[
 B_j=\gcd(M,N^{j+1})/\gcd(M,N^j),\qquad 0\le j<\operatorname{bitlength}(M).
\]
At $j=(v_p(M)-1)/2$ the $p$-valuation of $B_j$ is one, and its $q$-valuation is zero or one. Thus $B_j=p$ or $pq$; checking all $j$ needs no valuation oracle. In particular, any sampler that repairs the missing $p$ coefficient by producing an explicit denominator with odd $p$-valuation with inverse-polynomial probability is already a randomized splitting algorithm on this family. This covers lists of denominators as well as a single replacement. It does not apply to a reciprocity algorithm that evaluates a symbol without exposing such a denominator.

Thus padding the local root permutations resolves the algebraic degeneracy, but neither its fixed-rank determinant nor its permutation sampler computes the required rail. No public polynomial-time evaluator for $J_N^*$ is obtained here. The [unrestricted expected-time proof](../claims/general-factorization-bit-perfect-zk.md) is unchanged.
