# Enlarging the marked quaternion order on a counted family

Let \(M=pq\) be an odd squarefree semiprime, \(R=\mathbb Z[\theta]\) the supplied Shanks order, and \(A=R/MR\). Assume the cubic splits with distinct roots at both primes. The [ramified-unit wave](2026-12-09-ramified-cubic-unit-wave.md) uses \(h=\operatorname{Nm}(z)/z\), where \(z\) lifts a uniform modular ratio \(v/\sigma v\). Then \(h\) is a unit at \(M\), its global norm is a square, and its three residues at either prime are uniform subject to product one. See [the unit-fiber construction](../claims/shanks-modular-unit-norms.md). The [global point construction](../claims/shanks-single-root-global-point.md) assumes a supplied modular root; the algorithm below does not. It also works for any integral \(h\) prime to \(M\), though then some primes may have no split sheet.

For every sufficiently large \(X\), on \(\gg X\log X/(\log\log X)^2\) distinct \(M\) with \(X<p<q\le9X/8\), one polynomial-bit-time trial enlarges \(\mathcal O=R[i]+R[i]j\), \(i^2=h, j^2=M, ji=-ij\), to a maximal order on every split sheet above \(M\) with probability at least \(1-6X^{-1/8}\). It leaves the other local orders unchanged. These are balanced Blum inputs with a large common part in their plus neighbors. The count is not a positive fraction of balanced inputs; those neighbors already permit classical factoring methods.

## The overorder

Put \(C=A[i]\), \(D=C[k]/(k^2-i)\); these are finite étale of ranks 6 and 12 over \(\mathbb Z/M\). Let \(\iota\) negate \(i\) on \(C\), and \(\tau\) negate \(k\) on \(D\). For \(n=\operatorname{bitlen}M\), use the public exponent
\[
E=(M-1)\operatorname{lcm}(1,\ldots,n^3).
\]
Draw a uniform unit \(v\in D\) by rejection and put \(w=v/\tau v\). To find the idempotent \(c\in C\) selecting the components where \(w^E=1\), write \(w^E=x+yk\) and \(a=x-1\). On any field component of \(C\), \(x=1\) forces \(y=0\) by \(x^2-i y^2=1\). Solve \(a^2u=a\) for \(u\in C\) by integer normal forms modulo \(M\); it is soluble componentwise. Then \(c=1-au\) has the required support, independently of the solution. This computation uses no list of components.

Set \(\epsilon=c(1-\iota c)\). Lift it arbitrarily to \(\tilde\epsilon\in R[i]\) and form
\[
\Gamma=\mathcal O+R[i]\tilde\epsilon j/M.
\]
Since \(\epsilon\,\iota\epsilon=0\), the new generator squares into \(R[i]\); multiplication on either side by \(j\) clears the denominator. Thus \(\Gamma\) is an order. At a division sheet \(C\) reduces to a field and \(\epsilon=0\). At a split sheet a nonzero \(\epsilon\) is one primitive idempotent of the two-factor residue algebra. There the additive index is the residue characteristic \(r\); the original order has reduced discriminant of valuation one (\(2h\) is a unit), so the enlarged order is maximal. Away from \(M\) the denominator is a unit. Equivalently, compute
\[
e=\epsilon+\iota\epsilon\in A,\qquad \lambda=i(\epsilon-\iota\epsilon)\in A,\qquad \lambda^2=h e.
\]
These give the selected sheets and a square root on each. A failed trial can miss a split sheet; it never calls a division sheet split. The ranks of all integer linear systems are bounded. Unit rejection has bounded expected cost for two odd input primes in fixed dimension. The power uses \(O(n^3\log n)\) ring operations by the elementary lcm length bound, and the lattice has a polynomial-bit basis.

## Success and input count

For \(r\equiv3\pmod4\), the two values \(b,-b\) of \(i\) at a split sheet have opposite quadratic characters. Over the nonsquare value the norm-one group used for \(w\) is cyclic of order \(r+1\); over the square value it has order \(r-1\). The local ratio map is onto with equal fibers and the two samples are independent. Write \(a_\pm=\gcd(E,r\pm1)/(r\pm1)\). The probability of selecting one side is exactly \(a_+(1-a_-)+a_-(1-a_+)\). In particular, if \(r+1\mid E\) and \(r-1\) has a prime divisor \(\ell>X^{1/8}\) not dividing \(E\), the algorithm picks the nonsquare value of \(i\) with probability at least \(1-1/\ell\). This uses the norm-one group of [Williams's \(p+1\) method](https://doi.org/10.1090/S0025-5718-1982-0658227-7) at the two roots in the quaternion's quadratic subalgebra. The [signed-local-orders note](../claims/signed-local-orders-on-blum-pairs.md) treats a supplied multiple for rational tori.

Reflect the bucket count of [balanced rough four-neighbor factoring](../claims/balanced-rough-four-neighbor-factoring.md) from \(p-1\) to \(p+1\). Let \(U=\lceil(\log X)^3\rceil\), with natural logarithms. For primes \(u\in[U,2U]\) and distinct primes \(X^{1/8}<s,t\le X^{1/5}\), count \(r\in(X,9X/8]\) satisfying
\[
r\equiv -1\pmod{4ut},\qquad r\equiv 1\pmod s.
\]
Each specifies one reduced class; each modulus occurs at most twice. The moduli are \(\le X^{2/5+o(1)}\). [Bombieri–Vinogradov](https://kskedlaya.org/ant/chap-bombieri.html#T-bv) at the two endpoints gives total prime log weight \(\gg X/\log U\): the reciprocal totients of the \(u\)'s sum to \(\asymp1/\log U\), and each of the two large-prime sums tends to the positive constant \(\log(8/5)\). The diagonal has negligible weight. One can equivalently use the von Mangoldt formulation: the prime-power error, even charged once per modulus, is \(O(X^{9/10+o(1)})\). Each \(r\) allows boundedly many pairs of large marks. There are therefore \(\gg X/(\log X\log U)\) incidences \((r,u)\).

Bucket by \(d=(r+1)/u\), so \(4\mid d\). There are \(O(X/U)\) buckets. Cauchy–Schwarz, subtracting the diagonal, gives \(\gg XU/((\log X)^2(\log U)^2)\) pairs. Distinct incidences in a bucket give distinct \(p=du-1,q=dv-1\) with distinct prime cofactors, so \(d=\gcd(p+1,q+1)\) prevents multiple counts. Now \(d\mid M-1\), \(u,v\le n^3\) for large \(X\), and both plus neighbors divide \(E\). A shared divisor of \(p-1,q-1\) divides \(2(v-u)\); hence neither large minus-neighbor mark divides \(M-1\) or the lcm. The per-sheet estimate and a union bound over at most six split sheets prove the assertion.

For the wave's uniform norm-one marker the true support rank at each prime is one with probability \(3/4\), three otherwise, independently. Thus \(\gcd(M,\operatorname{Tr}(e)-1)\) splits \(M\) with probability at least \(3/8-6X^{-1/8}\). If the rank is one at both primes and all selected sheets were recovered, \(\operatorname{Tr}(\theta e)\) is a public Shanks root. Neither computation uses the planting seed. On a general modulus the formula for \(a_\pm\) supplies no appreciable separation if both captured subgroups are small.

## A split tensor and the limits of its pair enlargements

Let \(a_i=\sigma^i h\), \(\prod_i a_i=s^2\). Over the cubic field put \(S=K[u_0,u_1,u_2]/(u_i^2-a_i)\), with \(\tau_i\) changing the sign of \(u_i\). Write \(d_\pm=(1\pm u_0u_1u_2/s)/2\). On \(S\), let each \(i_i\) act by multiplication by \(u_i\) and \(j_i=(d_++M d_-)\tau_i\). These are three commuting quaternion actions, hence give the full split tensor in \(\operatorname{End}_K(S)\) by simplicity and dimension. Cyclically permuting the radicals supplies descent to the rational corestriction. In this model \(j_i j_j/M=\tau_i\tau_j\) really enlarges each two-factor order.

No maximal ambient order containing all these pair enlargements enlarges any single marked factor above \(M\). Locally write the ambient maximal order as the endomorphisms of a lattice. Make an unramified extension splitting the three unit radicands. The integral algebra of the \(u_i\)'s becomes diagonal with all eight coordinate idempotents, so the lattice is the sum of eight coordinate lattices. The invertible even sign flips force their exponents to be constant on each of the two parities. In the two directions between them the weights of \(j_i\) are integral and add to valuation one, as \(j_i^2=M\). One direction therefore has unit weight. Its target parity contains both signs of \(u_i\); integrality of \(b j_i\) forces both coordinates of \(b\in K[u_i]\) integral. Conjugation by \(u_i\), followed by division by the unit 2, separates the diagonal term from the \(j_i\) term. Descending gives precisely the original marked order. This concerns the pair-saturated tensor, not every possible choice of a lattice for the unsaturated order.

## Exact controls

[Standalone composite-ring check](../checks/shanks_quaternion_sheets.py) constructs the idempotent by integer congruences without the factors, uses an integral marker of square global norm, and computes the overorder index by integer HNF. At \(M=59\cdot83\) it uses the small cofactor bound 7, not the asymptotic cutoff. The known primes independently check all six support bits and the signs of all roots. Killing both local groups on split sheets gives index one, as the probability formula predicts.

```
4897, sheet ranks (1, 1): overorder index 4897, Shanks root 4137
4897, sheet ranks (3, 1): overorder index 17046457, trace gcd 83
both split-sheet groups killed: overorder index 1
```
