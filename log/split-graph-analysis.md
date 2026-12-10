# The split three-term graph on a thin family of balanced semiprimes

Let $r$ be the split prime, $q$ the other prime, $m=r-1$, and $\chi$ the quadratic character of $\mathbb F_r$, extended by zero. Put
$$
\lambda_r(q)=\min_{h\ge1}\max\big(h,\operatorname{dist}(hq,m\mathbb Z)\big).
$$
For $r\ge5$, the split sign of $\operatorname{Norm}(1+u+u^N/\sigma u)$ has mean $O(\min(1,\lambda_r(q)/\sqrt r))$ on **each** coset of $T^2$, also after conditioning on a nonzero norm. The constants are absolute. In particular the same bound holds for the unit-conditioned Jacobi TV between the two mixed CRT laws, regardless of the inert bias. This concerns the graph itself, rather than a function of its powered point alone as in [the powered-point bound](../claims/powered-cubic-torus-jacobi-readouts.md).

For each fixed $0<\delta<1/2$, there is a fraction $X^{-2\delta+o(1)}$ of balanced prime pairs in $(X,2X]$ with both short-relation lengths at most $3X^{1/2-\delta}$ and with $|r-q|\gg X^{1/2+\delta}$. On these inputs the conditional TV is $O(X^{-\delta})$ in either mixed orientation. The count below is unconditional. It does not identify hard factoring instances or require a public test for membership. On a density-one set of balanced pairs even nonscalar monomial changes of variables cannot give the norm polynomial Newton area $O(r^{1-\epsilon})$ for any fixed $\epsilon>0$, under the image-size hypothesis below. That is an obstruction to a degree argument, not a lower bound on the sign bias.

## Zeros and conditioning

Write $x_1=a,x_2=b,x_3=(ab)^{-1}$, with cyclic indices. In split coordinates $N\equiv q\pmod m$, so the sign $J$ is the character of the product of $F_i=1+x_i+x_i^q/x_{i+1}$. The event $F_1=0$ gives exactly one $b=-a^q/(1+a)$ for each $a\ne0,-1$. In the coset $(\chi(a),\chi(b))=(s,t)$ its point count is
$$
\frac{r-2-\chi(-1)(s+t+st)}{4}.
$$
Indeed the conditions on $a$ are $\chi(a)=s$, $\chi(1+a)=\chi(-1)st$ since $q$ is odd. Expand their indicators on $a\ne0,-1$ and use $\sum_a\chi(a(a+1))=-1$ (substitute $a/(a+1)$). Cyclic permutation gives the same count for each factor. The union bound makes the split zero probability at most $3(r+1)/m^2$ on each coset. We do not assume disjointness. In the full torus each zero event has probability $(r-2)/m^2$.

For an exact separation, write $I=|J|$ and take full split expectations $s_0=\mathbb E J$, $t_0=\mathbb E I$, $s_1=\mathbb E[\chi(a)J]$, $t_1=\mathbb E[\chi(a)I]$. Cyclic symmetry and $4\mathbf1_{T^2}=1+\chi(a)+\chi(b)+\chi((ab)^{-1})$ give the square-subgroup unit mean minus the full unit mean as
$$
\frac{3(t_0s_1-s_0t_1)}{t_0(t_0+3t_1)}.
$$
The inert norm-one group has odd order, so its law agrees in both experiments. Conditioning the global norm to be a unit conditions each local norm separately, preserving CRT independence. The binary Jacobi TV is one half the absolute displayed difference times the absolute inert unit mean, whenever the conditional laws exist. For the unconditioned three-valued sign an additional $O(1/r)$ upper bound suffices for the difference of zero masses; this does **not** bound the common probability of a gcd at the inert prime.

## A short relation gives an odd divisor of controlled degree

Choose $h\ge1$ and $j\equiv hq\pmod m$ with $D=\max(h,|j|)=\lambda_r(q)$. Pigeonholing the first $\lceil\sqrt m\rceil+1$ multiples of $q$ gives $D\le\lceil\sqrt m\rceil$. Each square coset is a union of cosets of $[2h]T$. To sample one of the latter, set $u_i=c_i x_i^{2h}$ at a fixed point $c$ of that coset and use uniform $x\in T$. On this sample the three factors are
$$
Q_i=1+c_i x_i^{2h}+d_i x_i^{2j}/x_{i+1}^{2h},\qquad d_i=c_i^q/c_{i+1}.
$$
Each $Q_i$ is geometrically irreducible in the Laurent ring. In coordinates $(X,Y)=(x_i,x_{i+1})$, the equation for $(1/Y)^{2h}$ has right side $-(1+c_iX^{2h})/(d_i X^{2j})$, with valuation one at any root of $1+c_iX^{2h}$. The root is nonzero and simple since $r\nmid2h$. Eisenstein over the local DVR gives irreducibility over $\overline{\mathbb F}_r(X)$; clearing the monomial denominator gives a primitive Laurent polynomial. The product of three such factors has an odd divisor inside the torus even if some are associates.

Here are the specialization details for the resulting Weil bound. Clear monomials from each factor in $(x_1,x_2)=(x,y)$; both coordinate degrees are $O(D)$. Each factor has a two-dimensional Newton triangle since the exponent vectors for $x_i,x_{i+1}$ form a lattice basis. An odd factor thus has positive $y$-degree. Its derivative in $y$ is nonzero for large $r$, since its $y$-degree is $O(\sqrt r)<r$. Remove the zeros in $x$ of its leading and constant $y$-coefficients, its resultant with its derivative, and its resultants with the nonassociate factors. These are nonzero polynomials of total degree $O(D^2)$. Every other fiber has a nonzero root of odd multiplicity. The one-variable quadratic-character Weil bound, including any monomial twist from clearing denominators, is $O(D\sqrt r)$ there. Bound the exceptional fibers trivially. The mean on the coset is $O(D/\sqrt r+D^2/r)=O(D/\sqrt r)$. Averaging cosets costs no index factor. The zero bound gives the same order upon conditioning. The finitely many small $r\ge5$ are absorbed in the constant (at $r=5$ the edge count also gives positive unit probability on every coset).

For comparison, the product of an odd number $k$ of *first-coordinate* signs with any exponents $q_1,\ldots,q_k$ has mean $O(k/\sqrt r)$ on any square coset, without a short relation. At $a\ne-1$ its numerator in $b$ has $k$ nonzero roots counted with multiplicity, so at least one is odd. The square-class condition on $b$ costs only a monomial character twist. This marginal argument does not multiply around the cycle: the other two factors involve $b^q$.

## Counting the balanced family

For fixed $r$ and a cutoff $D$, at most $2D^2+D\tau(m)$ residue classes of $q$ have $\lambda_r(q)\le D$. For each $h\le D$, put $g=(h,m)$. At most $2D/g+1$ admissible $j$ are divisible by $g$, each giving $g$ solutions for $q\bmod m$. Also $\sum_{h\le D}(h,m)\le D\sum_{d\mid m}\varphi(d)/d\le D\tau(m)$. Counting even composite partners in $(X,2X]$ costs at most two integers per residue. Thus at $D=3X^{1/2-\delta}$ the fraction of ordered prime pairs is at most $X^{-2\delta+o(1)}$, even imposing the bound in only one orientation.

For the lower bound put $H=X^{1/2-\delta}$. Form all integer products $hq$ with $h$ prime in $[H,2H]$ and $q$ prime in $(X,2X]$. These are distinct for large $X$. The prime number theorem gives $M\gg XH/(\log X\log H)$ products in $O(X)$ bins of width $H$. The sum of the binomial counts of pairs in the bins is $\gg M^2/X$ by Cauchy-Schwarz, since $M/X\to\infty$. For a collision $hq,\ell r$, both large primes and both small primes differ. A fixed oriented $(r,q)$ occurs at most once: two collisions would give $|h\ell'-h'\ell|<4H^2/r<1$, and the reduced fractions $\ell/h$, $\ell'/h'$ would agree. Together with the upper count this gives the claimed density exponent.

The collision gives $|hq-\ell(r-1)|<3H$ and $|\ell r-h(q-1)|<3H$. Neither short-relation length is less than $H$: if $0<h'<H$ and $|h'q-b(r-1)|<H$, then $|hb-h'\ell|(r-1)<5H^2$. Thus $hb=h'\ell$, contrary to $h\mid h'$ and $h'<h$. The reversed argument is identical. Also $|q-r|\ge(r-H)/(2H)$ since $\ell\ne h$. The saving here is not limited to close primes or to bounded rational slopes.

## A Newton-area obstruction beyond scalar powers

Take $r>27$. Let a two-parameter monomial map from $(\mathbb F_r^\times)^2$ into $T$ have image size greater than $m$. This includes all torus automorphisms and the square map for $r>5$. Use the map without translating its image. If a Laurent polynomial represents the split norm **values** on all parameter points, its Newton polygon has area $V\ge\lambda_r(q)^2/16$ (a unit lattice square has area one). This applies even when exponents of the expanded product have been reduced separately.

Indeed, as a function on the parameter torus the norm expands into 27 monomials with coefficient one. Their multiplicities modulo the exponent lattice $m\mathbb Z^2$ are at most 27, so no occupied class disappears in characteristic $r$. The characters of the torus are linearly independent over $\mathbb F_r$. Hence the support of any representative contains exponents representing the constant class, each $u_i$, and each $u_i^q/u_{i+1}$. Subtract a single representative of the constant class from the others. Call the resulting vectors $H_i,L_i$ for the latter two kinds of terms, respectively. Every determinant between two of these vectors has absolute value at most $2V$, by the triangle with common base vertex. Put $J_i=L_i+H_{i+1}\equiv qH_i\pmod m$.

If $4V<m$, then $\det(H_i,J_i)$ is a multiple of $m$ of absolute value at most $4V$, hence zero. The vectors $H_1,H_2$ are linearly independent over $\mathbb Q$: otherwise both monomial coordinates would be powers of one monomial, giving at most $m$ image points. For $i=1,2$ write $H_i=h_i w_i$, $J_i=j_i w_i$ with $h_i>0$ and $w_i$ integral primitive. Bézout gives $j_i\equiv qh_i\pmod m$, so $\max(h_i,|j_i|)\ge\lambda_r(q)$. At least one determinant from $\{H_1,J_1\}\times\{H_2,J_2\}$ has magnitude at least $\lambda_r(q)^2|\det(w_1,w_2)|\ge\lambda_r(q)^2$. Each has magnitude at most $8V$ by expansion. If instead $4V\ge m$, use $\lambda_r(q)\le2\sqrt m$. This proves the area bound. It says nothing about other functions with the same quadratic character, cancellation between cosets, or the actual size of the Weil trace on a high-degree graph.

[Exact split fixture](../checks/split_graph_analysis.py), CPython 3.14.8: at $(r,q)=(227,317)$, the product-bin witness is $5\cdot317=1585$, $7\cdot227=1589$. The two split unit means (full, squares) are $103/50401$ and $74/6299$. In reverse they are $298/49457$ and $136/12365$. The script also checks all four sign-coset edge counts and exhibits the undefined square unit mean at $r=3$. These are finite diagnostics, not estimates for the remaining balanced inputs.
