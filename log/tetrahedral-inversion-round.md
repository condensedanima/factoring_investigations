# Leading bits of unlabeled conic preimages suffice

Let $N=pq$ for distinct primes $p,q>29$, $n=\lceil\log_2 N\rceil$, and draw the regular totally split scalar $t$ from [the fixed-conic sampler](../claims/fixed-conic-image-inversion-factors.md). Suppose an algorithm given **only $(N,t)$** returns $b$ bits. It succeeds if its answer is the first $b$ bits of the canonical $n$-bit representative of *any* root of

$$Q_t(Y)=(Y^2-t)^2-8Y+4t+12\pmod N.$$

Write $\eta_N$ for its success probability at this modulus. It can choose the root adversarially, choose different roots on different calls, and return arbitrary wrong prefixes. It receives no multiplier, frequency, proposed interval or sampler tape. A root is the first coordinate of a preimage of $c$, since $2z=t+2-y^2$.

* If $\eta_N$ is bounded below by a positive constant, **$b=O(n/\log n)$ suffices** for randomized polynomial-time factoring. The fraction of bits requested tends to zero.
* If $\eta_N\ge 1/\operatorname{poly}(n)$, **$b=\lceil\delta n\rceil$ suffices for every fixed $0<\delta<1$**, still allowing silent errors. If failures are explicit abstentions rather than wrong prefixes, $O(n/\log n)$ suffices even at inverse-polynomial success.

These are reductions, not constructions of the bit predictor. The decoder uses the same hidden CRT idempotent across independent parameters. It does not try to continue a root through a rerandomization or require a preimage of any prescribed slope.

## One approximate equation per favorable row

Sample a projective point $[A:B:C]$ on $A^2+B^2+C^2=0$ with the fixed-conic sampler. As there, reject nonunit coordinates and nonregular $t$. Put $u=A/B$, $v=B/C$, $w=C/A$ and $t=u^2+v^2+w^2$. The four private roots are

$$Y_1=u+v+w,\quad Y_2=u-v-w,\quad Y_3=-u+v-w,\quad Y_4=-u-v+w.$$

They are pairwise distinct at each prime. Let $E=1\pmod p$, $E=0\pmod q$, an unknown fixed residue. The root having private indices $(1,2)$ at $(p,q)$ equals

$$Y_2+aE\pmod N,\qquad a=Y_1-Y_2=\frac{2(AB+C^2)}{AC}.$$

The decoder knows $Y_2$ and $a$, and $a$ is a unit. For the proof only, if an answer is correct for more than one root, designate the least canonical compatible root. This rule depends on $(N,t)$ and the output, never the private tape. Conditional on those data, the designated root has independent uniform private indices at $p$ and $q$: each regular local $t$ has twelve cover points, and each particular local root occurs three times at each index. Thus the event that a correct answer corresponds to this fixed ordered pair has probability **$\eta_N/16$**. Neither the implementation nor the oracle needs to recognize the event.

On this event let $z$ be the left endpoint of the reported prefix interval and put $B_0=2^{n-b}$. There is a lift of $aE$ within $B_0$ of the known integer $z-Y_2$. For $k$ independent planted rows and fresh runs of the algorithm, all $k$ equations hold with probability at least $(\eta_N/16)^k$. This calculation also works if the choice of a compatible root has any public tie-breaking rule. We do not assume that the slopes are uniform conditional on oracle success.

## Separation for the actual slope distribution

Write $\|x\|_N=\min_{j\in\mathbb Z}|x-jN|$. For every $s\ne0\pmod N$ and $0<H<N/2$,

$$\Pr[\|as\|_N\le H]\le 128H/N. \tag{1}$$

In a residue field $\mathbb F_r$, fixing $a=h$ cuts the conic by $2(AB+C^2)-hAC=0$. This quadric is not a multiple of $A^2+B^2+C^2$, as its $AB$ coefficient is nonzero. Bézout gives at most four points. There are at least $r+1-14=r-13$ accepted points by [the conic exclusions](../claims/cubic-square-class-quartic-compression.md), so each slope atom has mass at most $4/(r-13)\le 8/r$. CRT independence bounds each composite atom by $64/N$.

For unit $s$, at most $2\lfloor H\rfloor$ **nonzero** residues meet the interval. For nonunit $s$, put $m=N/\gcd(s,N)\in\{p,q\}$. Then $as$ lies on the order-$m$ grid, avoids zero, and every grid point has mass at most $8/m$; at most $2\lfloor Hm/N\rfloor$ of them qualify. This proves (1) also when $H$ is smaller than the grid spacing. Losing the zero exclusion here would introduce a false size restriction on the smaller prime. By independence and a union bound, the probability of any nonzero $s$ with all $\|a_i s\|_N\le H$ is at most $(N-1)(128H/N)^k$.

## Decoding and success

Use the full-rank integer lattice

$$\Lambda=\{(a_1s,\ldots,a_ks)+N\mathbf m:s\in\mathbb Z,\ \mathbf m\in\mathbb Z^k\}.$$

A basis is $(1,a_2/a_1,\ldots,a_k/a_1)$ (choose integer representatives modulo $N$), followed by $N\mathbf e_2,\ldots,N\mathbf e_k$. Reduce it by standard $3/4$-LLL, then apply Babai nearest plane to $(z_i-Y_{2,i})_{i=1}^k$. If the returned lattice vector is $V$, try $\gcd(N,a_1^{-1}V_1\bmod N)$ and return only a proper divisor. Both lattice steps have polynomial bit cost in $n,k$ on this basis.

Set $H=2^{(k+1)/2}\sqrt{k}\,B_0$ and suppose $H<N/2$. Outside the union-bound event above, $\lambda_1(\Lambda)>H$: a vector of length at most $H$ either yields a forbidden residue $s$ or belongs to $N\mathbb Z^k$, whose nonzero vectors have length at least $N$. The Gram–Schmidt vectors $d_j^*$ in the reduced basis satisfy $\|d_{j+1}^*\|^2\ge\|d_j^*\|^2/2$ by size reduction and the Lovász condition. Hence

$$\min_j\|d_j^*\|\ge 2^{-(k-1)/2}\lambda_1(\Lambda)>2\sqrt{k}\,B_0.$$

When all rows are favorable the target is within Euclidean distance $\sqrt{k}B_0$ of the planted lattice vector. At each inverse Gram–Schmidt step the rounding error in its coefficient is strictly less than $1/2$, so nearest plane returns that vector. Its residue gives $E$ and the gcd is $q$. Subtracting the *unconditional* bad-lattice probability gives the per-trial bound

$$\Pr[\text{proper divisor}]\ \ge\ (\eta_N/16)^k-(N-1)(128H/N)^k. \tag{2}$$

For example, choose $b\ge\lceil2n/k\rceil+k+\lceil\log_2(2k)\rceil+10$, when this is at most $n$. Since $B_0<2N/2^b$, the subtracted term is at most $2^{-n}$ and $H<N/2$. Take $k=\lceil\log_2 n\rceil$ for constant-success prefixes; then $(\eta_N/16)^k$ is inverse polynomial. For a fixed fraction $\delta$, take any constant integer $k>2/\delta$. These choices apply for all sufficiently large $n$; any bounded remainder can be split by trial division. Independent repetition until a proper gcd gives the stated expected bit complexity. The result does not rely on the oracle abstaining on misleading answers.

For the separate abstention guarantee, reject explicit failures until $k$ replies have been collected, at expected query cost $k/\eta_N$. The accepted rows have the independent product law conditioned on success in each row. Their favorable-index probability is $16^{-k}$; the bad-lattice probability is at most $2^{-n}/\eta_N^k$ by conditioning. For $k=\lceil\log_2 n\rceil$ and inverse-polynomial $\eta_N$, the latter is $2^{-n+O((\log n)^2)}$. This argument would not justify discarding silent errors.

## Small arithmetic control

[`checks/tetrahedral_inversion_round.py`](../checks/tetrahedral_inversion_round.py) enumerates only the indicated conics, independently checks their quartic fibers, and uses the least canonical root as an oracle independent of the planting. At $N=3901$ it enumerates all private labelings. The box and lattice replays use one favorable tape per distinct scalar; this is a conditional check, not an estimate of trial success. The last line uses exact nearest-plane rounding and a certified LLL basis for three rows. The coarser four-bit version returns a wrong candidate which the gcd rejects. Run with `python3 checks/tetrahedral_inversion_round.py`; observed with CPython 3.14.8:

```text
r=31: parameters=2, tapes=24, difference values=18, max fiber=2
r=47: parameters=4, tapes=48, difference values=34, max fiber=3
r=83: parameters=7, tapes=84, difference values=50, max fiber=4
r=193: parameters=15, tapes=180, difference values=116, max fiber=4
N=3901: all 16 local index pairs occur 252 times each
2-bit prefix box sizes: [1024, 278, 73, 21, 11, 2, 1]
decoded idempotent=1411, gcd=83
nearest plane, 4/5-bit prefixes (candidate,gcd): [(3266, 1), (1411, 83)]
```

## First gap

There is no known prefix predictor here. A random one-bit answer already matches some root with probability at least $1/2$ on every input, so a one-bit version needs a different accuracy criterion. Even for an informative fixed bit, (1) supplies random slopes, not samples at prescribed slopes. Indeed the slope map has degree four: its four geometric poles on $AC=0$ are simple and its numerator is nonzero there. It has no rational right inverse. Nor does a fresh conic pencil generically supply two slopes separated by a prescribed shift $h$. Over the algebraic closure with $h$ transcendental, the two degree-four maps $a$ and $a+h$ have disjoint branch sets (both unramified at infinity). Their Galois closures are disjoint, since a common subcover would be unramified over the projective line. The fiber product thus has degree sixteen, and Riemann–Hurwitz gives $2g-2=-32+4\cdot6+4\cdot6=16$, i.e. genus nine. This only rules out a rational parametrization of that generic correspondence; it does not rule out an arithmetic decoding algorithm or a different coupling.
