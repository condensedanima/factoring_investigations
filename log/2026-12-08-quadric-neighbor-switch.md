# Moving a radical point with the same denominator at both primes

A rational isometry with least denominator **exactly** $N=pq$ can move a known radical point to a point smooth at $q$ and still radical at $p$. There is no need to put a factor in the denominator. For the unipotents below, the best one-step probability with a fresh uniform tag is $2/(q+1)$, attained even starting at a public coordinate point. This bound holds for an arbitrary radical point returned by the quinary solver, after taking primitive coordinates. A separate matrix test accounts for arbitrary depths and changes of input lattice; it does not assume a distribution for the solver's answers. I did not obtain polynomial-time factoring.

## A public move and its factor test

Let $N$ be a product of two distinct odd primes. Draw a unit $k$, $1\le k<N$, with Jacobi symbol $(-k/N)=-1$; gcd and Jacobi tests suffice. Label the nonsplit prime $p$ and the split prime $q$ for the proof, not for the algorithm. Put $b(x)=x_1^2+kx_2^2$, $\langle x,a\rangle=x_1a_1+kx_2a_2$, and take
\[
 F(x,z,U,V)=b(x)+N(z^2+UV).
\]
The last two coordinates are the difference and sum of two squares' variables in the [direct-factoring model](2026-12-06-quadric-direct-factoring.md), an invertible change at odd primes. Write a rational point in primitive integral coordinates. Both entries of $x$ vanish at $p$. At $q$ the point is smooth on the reduced quadric exactly when $x\not\equiv0$. Thus the public test is $\gcd(N,x_1,x_2)$, equal to $p$ on a switch and $N$ otherwise. Test the *initial* primitive point too: divisibility in a pullback sublattice need not survive division by its coordinate gcd.

For $a=(a_1,a_2)$ and $c$ integral use
\[
 n_{a,c}:(x,z,U,V)\longmapsto
 \left(x+Va,\ z+Vc,\ U-\frac{2\langle x,a\rangle+2Nzc+V(b(a)+Nc^2)}{N},\ V\right).
\]
Substitution preserves $F$, and the inverse is $n_{-a,-c}$. Draw $a$ uniformly modulo $N$ subject to $\gcd(N,a_1,a_2)=1$. The coefficients $2a_1/N,2ka_2/N$ in the third block guarantee that the least matrix denominator is $N$, at **both** primes and nowhere else. The choice of $c$ will not affect the one-step count. For the public point $e_V=(0,0,0,0,1)$ the cleared answer is
\[
             (Na_1,Na_2,Nc,-b(a)-Nc^2,N).
\]
Its content is exactly $\gcd(N,b(a))$. This is $q$ when $a$ is on either of the two nonzero null lines at $q$, and $1$ otherwise. There are $2(q-1)$ successful tags among $q^2-1$ allowed local tags. For example, $N=15,k=1,a=(1,2),c=0$ gives $(3,6,0,-1,3)$ after division by $5$. The least denominator of the *matrix* is still $15$; no prime was specified in constructing it. For this starting point, computing $\gcd(N,b(a))$ before the move would find exactly the same successes.

### A returned point instead of a coordinate point

Fix **any** primitive input $P=(x,z,U,V)$ radical at both primes, and condition on the entire computation that produced it. The following table gives the exact success probabilities. All rows refer to $q$, $a$ is fresh as above, and local divisions by $N$ are in $\mathbb Z_q$.

| Input at $q$ | Probability of smooth output after primitivization |
|---|---:|
| $V$ a unit | $2/(q+1)$ |
| $V=NB$ with $B$ a unit | $2/(q+1)$ |
| $V=NB$, $B\equiv0$, $A=x/N\not\equiv0$ | $q/(q^2-1)$ |
| $V=NB$, $B\equiv0$, $A\equiv0$ | $0$ |

If $V$ is a unit, $U'$ has a pole when $b(a)\ne0\bmod q$. Clearing this pole leaves only the $U$ coordinate nonzero. When $b(a)=0\bmod q$, $U'$ is integral, $V$ stays a unit, and $x'=x+Va$ is nonzero modulo $q$. This proves the first row.

Otherwise $z\equiv0\bmod q$ by $F/N=0$ after substituting $x=NA$; $U$ is a unit by primitivity. Write $z=NC$ and $V=NB$. The input equation and moved coordinates give
\[
 b(A)+NC^2+UB=0,\qquad x'=N(A+Ba),\qquad
 U'\equiv U-2\langle A,a\rangle-Bb(a)\pmod q.
\]
Both $V'$ and $z'$ are multiples of $q$. For $B$ a unit,
$b(A+Ba)\equiv-BU'\bmod q$. The affine map $a\mapsto A+Ba$ omits just $A$ on our tag set. Since $b(A)=-UB\ne0\bmod q$, it omits no nonzero null vector. Precisely those $2(q-1)$ vectors give a switch: all moved coordinates are then divisible by $q$, and $v_q(V')=1$ fixes the content at exactly one power. For $B\equiv0$, $A$ is already null modulo $q$. If $A\ne0$, the condition $U'=0\bmod q$ cuts out $q$ choices for $a$, none zero; $x'/N$ stays nonzero, so exactly one division by $q$ exposes it. If $A=0$, $U'$ stays a unit. These are local computations of the global primitive projective point; removing content away from $q$ multiplies its reduction by a unit.

An integral isometry with integral inverse at $p,q$ preserves the radical and its complement. One may conjugate a step by such isometries, swap $U,V$, or choose the integral changes from past answers before drawing the next tag. In $m$ such fresh steps the probability of a first switch is at most $1-(1-2/(q+1))^m\le 2m/(q+1)$. On balanced semiprimes this is negligible for any fixed polynomial in $\log N$. Targeting the third row does not give a shortcut: compare the depths of $V$ up to $N^2$ by gcd. If $q^2\mid V$ but $p^2\nmid V$, that comparison already factors $N$. If $N^2\mid V$, the input equation gives $b(x/N)=0\bmod N$; a nonzero $A$ at $q$ then already gives $p$ by gcd of its two entries with $N$.

The other rows also give checks for deliberately correlated tags. Test $\gcd(V,N)$ first. If $V$ is a unit at both primes, a successful tag gives $\gcd(b(a),N)=q$. Otherwise, barring a factor, $V=NB$ globally. Test $\gcd(B,N)$. For $B$ a unit at both primes put $D=A+Ba$; the second-row condition gives a factor from $\gcd(b(D),N)$, or, if that gcd is $N$, from $\gcd(N,D_1,D_2)$. For $N\mid B$ the preceding depth-two input test applies. These are gcds of known inputs to the move, without finding any binary norm representation.

In fact one can attain the first-row probability from **every** radical return. If $\gcd(V,N)=1$, use it as given; a proper gcd settles the input. If $N\mid V$, then $z^2=0\bmod N$ and $N\mid z$ since $N$ is squarefree. Primitivity at both primes forces $U$ to be a unit modulo $N$, so swap $U,V$ first. Reusing this oriented point with independent tags gives mean $(q+1)/2$ moves to a factor. Its successes are exactly those of the cheaper $\gcd(b(a),N)$ test; moving an arbitrarily good starting point in this chart does not improve them.

## More layers at both primes

There is an exact test with an arbitrarily deep common pole. Follow $n_{a,c}$ by $(U,V)\mapsto(U/s,sV)$, $s=N^h$, $h\ge0$. Its least matrix denominator is $Ns=N^{h+1}$ by the same two linear entries. From $e_V$ the cleared columns are
\[
          (Ns a_1,Ns a_2,Ns c,-b(a)-Nc^2,Ns^2).
\]
The active coordinates have minimum valuation $h+1$ at $q$. They survive primitivization exactly if $b(a)+Nc^2=0\bmod q^{h+1}$. For any fixed $c$ and a uniform primitive pair $a$ modulo $N^{h+1}$ (primitive at both primes), the probability is
\[
                         \frac{2}{(q+1)q^h}.
\]
Above each nonzero null pair modulo $q$ the gradient of $b$ is nonzero. Of its $q^{2h}$ lifts, exactly $q^h$ give the prescribed higher digits. In particular the extra digits do not give independent attempts to switch.

One can also keep track of an arbitrary deterministic sequence of divisions. For a nonzero cleared output $Y$, set $m_r=\min_i v_r(Y_i)$ and $t_r=\min_{i=1,2}v_r(Y_i)$, with $v_r(0)=\infty$. The switch test is $t_q=m_q$; necessarily $t_p>m_p$. If $m_p\ne m_q$, stripping whole $N$-powers from the content and taking one gcd already factors $N$. Equal depths do **not** rule out a switch: divide by the common power before testing the active pair. This is why a denominator check alone, or checking $N\mid Y_1,Y_2$ before primitivizing, cannot prove preservation.

There is a degree bound even for words with reused tags. Suppose the cleared output is an integer polynomial vector $Y(t)$ of total degree $d$ in independent uniform tags modulo $N^j$, with $F(Y)=0$ as a polynomial identity. Remove the integer content common to **all coefficients**. In $\mathbb F_p[t]$ both active polynomials vanish identically: factor $b$ over $\mathbb F_{p^2}$, use that its polynomial ring is a domain, and compare coefficients since neither null line is defined over $\mathbb F_p$. If an active coefficient is not a multiple of $N$, its gcd with $N$ gives $p$. Otherwise a switch after primitive normalization requires $Y(t)=0\bmod q$. At least one coordinate polynomial is nonzero modulo $q$ by the content normalization, so the unconditional probability is at most $d/q$. This includes any fixed word in linear-parameter transvections or reflections after clearing scalar denominators, with degree at most twice the word length for affine-linear arguments. Evaluations where the rational word is undefined do not count as successes; conditioning on extra tag tests costs their acceptance probability. The coefficient test is literal for expanded polynomials, not a claim that expanding a long word takes polynomial time. The bound does not cover arithmetic branching on the same tags or exponential-degree powering circuits.

## Randomly tagged input lattices

At the primes of $N$, the standard radical restriction followed by the ternary null line $e_U$ gives the explicit terminal map
\[
 T(a,z,u,v)=(Na,Nz,u,Nv),\qquad F(Tw)/N^2=G(w)=b(a)+uv+Nz^2.
\]
For primitive $w$, the content of $Tw$ is exactly $\gcd(N,u)$. At $q$ a switch requires $u=0$ and $a\ne0\bmod q$. Every primitive exact source zero has smooth reduction: if $a,u,v$ were divisible by $q$, a unit $z$ would give $v_q(G)=1$. For a **uniform smooth source residue** the exact switch fraction is $2q/(q+1)^2$. Indeed the split rank-four block $b(a)+uv$ can be written as a $2\times2$ determinant. There are $(q-1)(q+1)^2$ nonzero rank-one matrices (outer products modulo scalar); $2(q-1)q$ have $u=0,a\ne0$. The free $z$ cancels. Uniformity here is a comparison law, not a property asserted for a quinary solver.

There is also a test for any full-rank rational change of lattice, not necessarily a word in the preceding moves. Compose the tagged input basis, its normalization, and any fixed rational isometry back to the target. Clear the resulting matrix $T$ to **primitive integer entries collectively**, so $F(Tw)=\lambda G(w)$. Suppose $G$ is integral of rank at least three modulo each of $p,q$; the [quinary solver's terminal Gram](../claims/unconditional-five-variable-isotropy.md) has rank at least four. At each prime $r$, $\lambda$ is integral locally since $G$ has a unit coefficient. It cannot be a unit: the left reduction has rank at most two. Evaluating the identity on the coordinate vectors at $p$ thus forces both active rows of $T$ to vanish mod $p$ by anisotropy. **Test these ten entries with $N$.** Either an entry gives $p$ without a point query, or both rows are multiples of $N$. In the latter case some other row is nonzero at $q$ since $T$ has content one. A normalized image can switch only if
\[
                         \bar w\in\ker(T\bmod q),                         \tag{1}
\]
a proper linear subspace. The necessity of (1) holds for every returned point, however selected. It includes deep common denominators, since no bound on the powers in $T$ was used. A new full-rank restriction intended to force common content can be absorbed in $T$ and normalized again. No such lattice forces all rational answers to switch: it has the publicly available answer $T^{-1}e_V$, after primitive scaling.

Here is a quantitative, factor-free randomization of this test, even if the fixed solver answer $w$ is biased. First suppose $w$ has smooth reduction at $q$. Reflect it in a uniform $y\bmod N$ conditional on $G(y)$ a unit. This has bounded expected cost for two odd primes: the zero fraction at each is at most $2/r$. The reflection is integral and invertible at both. Take any nonzero row $L$ of $T\bmod q$ for analysis only. After clearing the unit denominator, (1) requires
\[
            L(w)G(y)-L(y)\,dG_w(y)=0\pmod q .                           \tag{2}
\]
This is a nonzero polynomial of degree at most two. If $L(w)=0$, both linear factors in its second term are nonzero by smoothness. Otherwise an identity would express a rank-at-least-three form as a product of linear forms. Independent CRT components and the polynomial zero bound give switch probability at most $\min(1,2/(q-2))$, **conditional on the original $T,w$** and no factor in the active rows. Independent tags modulo $N^j$ give exactly the same bound, since (2) uses only their reductions.

For the rank-at-least-four terminal form one can arrange the smooth-input hypothesis without the primes. If the determinant has different $p,q$ depths, strip powers of $N$ and a gcd gives a factor. When both depths are at least two, the common radical is a free line mod $N$, obtained by Smith reduction. Adjoin a lift of its generator divided by $N$ to the source lattice. Its pairings are integral locally and its norm is integral too: at either odd prime the lattice is a unimodular four-block plus a unary term divisible by $r^2$, and on any radical lift the four-block coordinates are multiples of $r$. Away from $N$ no denominator was introduced. This index-$N$ enlargement subtracts two from each determinant depth and leaves the four-block unimodular. Update the source coordinates of the rational point, take primitive coordinates, and recompute the primitive matrix $T$ to the target. Repeat until the determinant is a unit or has valuation one at both primes. In either case any primitive exact zero reduces smoothly, by the same unary-term argument as for the displayed $G$. The number of steps is bounded by the determinant bit length; bases and inclusions can be kept in Hermite form inside the original dual lattice (each integral enlargement contains the original lattice). This randomization makes no promise about a tag-dependent solver *without* the fresh reflection. In particular, the conditional tag distribution used in [principalization](2026-12-08-tagged-principalization.md) has no established analogue for such solver outputs.

## Which distribution would help?

Smooth target points themselves are plentiful. At the split prime $q$, sample uniformly from the primitive congruence solutions of $F=0\bmod q^j$, $j\ge2$. The smooth and radical counts are respectively
\[
      2(q-1)q^{4j-1},\qquad (q^2-1)q^{4j-3}.
\]
For the first count take a nonzero null pair, three free coordinates, then $q^4$ lifts per level. For the second put $x=q x'$. Modulo $q$ the triple $(z,U,V)$ must be a nonzero null vector of $z^2+UV$, with $q^2-1$ choices (separate $U=0$ from $U\ne0$). For each of $q^{2(j-1)}$ choices of $x'$, the divided equation determines one digit of the triple per level up to $q^{j-1}$ by its nonzero gradient, leaving $q^{2(j-2)}q^3$ choices. This counts actual congruence solutions, not the subset at level $j$ that lift with their last digits fixed. The smooth fraction $2q^2/(2q^2+q+1)$ contrasts with the $O(1/q)$ from the moves. A way to sample that target law at an unfactored $N$ would matter. [Effective weak approximation](../claims/effective-weak-approximation-quadrics.md) takes a specified nonsingular residue, not this sampling problem; at $p$ the target has no smooth residue at all. The calculation leaves open an arithmetic, nonuniform choice of neighbor or solver answer concentrating on (1). Equal poles and independent uniform tags do not by themselves supply it.

[Finite control](../checks/quadric_neighbor_switch.py), run with Python 3.14.8: full one-step tag sets at $N=15,35,65,77$ give the four table rows, including the singular tangent case and two Blum factors at $77$. For $N=15$ the exact common denominators $N,N^2,N^3$ give $8/24,40/600,200/15000$ successes among primitive local tags at $5$. At target modulus $25$ the independent lift count gives $625000$ smooth and $75000$ radical primitive congruence solutions. These are finite checks of the formulas, not samples from the quinary solver.

[Gluing control](../checks/quadric_neighbor_glue.py), run with SageMath 10.10: three further inputs use the actual rank-eight unimodular gluing and intersection to obtain the point to move. The public lattice has terminal unary coefficient $N^{2h+1}$; a random unit $t\bmod N$ moves its radical line to $(z,U,V)=(t,1,-t^2)$, and a seeded unimodular basis change gives its Gram presentation. The finite border uses a proved prime $P$ with $2P=1\bmod N^{2h+1}$, not a factor of $N$. All three primitive pullbacks were radical at both primes. Exhausting the public both-pole move tags gave $64/192$ switches each at $(N,h)=(15,0),(15,1)$, and $1152/8064$ at $(91,0)$. This checks the move on actual solver output without inferring an asymptotic distribution from three lattices.
