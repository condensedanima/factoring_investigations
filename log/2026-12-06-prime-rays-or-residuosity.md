# RayArithmeticNew — research return

**I get a prime-only prescribed-ray sampler or a quadratic-residuosity decision, but not an unconditional factorer.** The QR algorithm uses primality tests on public integers. It applies precisely to the kind of hidden-character bias that can obstruct the prime-only sampler.

Let \(N=pq\), with \(p\equiv1\) and \(q\equiv3\bmod4\), and \(K=\mathbb Q(\sqrt{-N})\). For every ray modulus \(m=N^a\), including \(m=1\), the following dichotomy holds:

* A single public primality experiment at \(N\) decides QR with bounded error in polynomial time, or
* for **every** \(a\), every explicitly represented ray class, and every admissible coordinate prescription modulo \(N^a\), the single-prime branch alone samples exactly uniformly in expected polynomial time at a sufficiently large fixed polynomial norm scale.

The second alternative gives an unconditional density-one improvement. Among mixed semiprimes with \(p,q\in[Y,2Y]\), all exceptions to its guarantee share at most one exceptional prime, by Landau–Page. Their proportion is \(O(\log Y/Y)\). No existence of exceptional primes is asserted.

### The public QR experiment

Fix a sufficiently large effective integer \(C\), set \(X_0=N^C\), and let \(H\) be the Jacobi-positive units. For \(t\in H\), draw a uniform unit \(z\), lift \(tz^2\bmod N\) uniformly to \([X_0,2X_0)\), and test primality. Write \(R_t\) for its success probability and \(R_H\) for the same experiment starting from a uniform member of \(H\). There is an exact identity
\[
R_t-R_H=(t/p)(R_1-R_H).
\]
It follows just by partitioning \(H\) into its two square cosets. Thus a gap \(\lvert R_1-R_H\rvert\ge 1/(10\log X_0)\) gives QR using \(O((\log X_0)^2\log(1/\varepsilon))\) primality tests at error \(\varepsilon\). The calibration, its sign, and the target experiment all use only \(N\).

This also gives the **individual** labels on any requested graph in the biased case. For a Jacobi-negative vertex \(v\), query \(-v\): since \((-1/p)=1\), this gives \((v/p)\). The public Jacobi symbol then gives \((v/q)\).

### Why failure of single-prime sampling forces that gap

There is a stronger version that allows auxiliary congruences. Give a polynomial list of odd moduli \(m_i\) whose common gcd has no prime divisor outside \(N\). Put \(M=\operatorname{lcm}_i m_i\), and use a common dyadic norm band \([X,2X)\) with \(X\asymp(4NM^2)^C\). **Unless the QR experiment works, at least one \(m_i\) has inverse-polynomial single-prime acceptance in every ray class.** The original dichotomy is the one-modulus case.

Here is the decisive inference. By [Thorner–Zaman, Theorem 1.4](papers/thorner-zaman-chebotarev.pdf#page=3), the degree-one prime count in ray class \(A\) of class number \(g_i\) is, to arbitrarily small fixed relative error,
\[
\frac1{g_i}\int_X^{2X}\frac{1-\psi(A)t^{\beta-1}}{\log t}\,dt,
\]
with the exceptional term omitted if absent. One can count directly over \(\mathbb Q\): a conjugacy orbit of size \(s\) inside the ray group contributes \(2/s\) orientations per counted rational prime. The slot count in `QuadraticDescent` and \(g_i\ll m_i^2\sqrt N\log N\) give acceptance \(\gg1/(\log N\log X)\) unless the integral is severely depleted. A *trivial* exceptional character still gives polynomial single-prime acceptance: its zero belongs to \(L(s,\chi_{-N})\), and \(h(-N)/\sqrt N\ll(1-\beta)\log^2 N\) cancels the depletion.

A troublesome modulus must therefore have a **nontrivial** exceptional quadratic ray character, with \(X^{\beta-1}>1/2\). Uniqueness makes that character conjugation-invariant. Its quadratic extension \(V/K\) is consequently Galois over \(\mathbb Q\), and \(V/\mathbb Q\) is biquadratic: complex conjugation is an involution acting nontrivially on \(K\), impossible for the unique involution of a cyclic quartic group. Its Hecke \(L\)-function is the product of the Dirichlet \(L\)-functions of the two quadratic subfields other than \(K\). One has the zero \(\beta\). Its primitive conductor divides \(\operatorname{rad}(Nm_i)\); there is no ramification at 2.

If **every** panel were troublesome, the exceptional primitive Dirichlet character would be the same for all panels. Indeed all their conductors divide \(NM\), and \((1-\beta)\log X<\log 2\) puts their zeros in the uniqueness region for characters modulo \(NM\). Its conductor therefore divides \(N\). It cannot be the character of \(K\), since it came from one of the other two subfields. The only possibilities are \(\chi_p\) and \(\chi_{-q}\).

Finally apply the same prime theorem to \(\mathbb Q(\sqrt p,\sqrt{-q})/\mathbb Q\) at \(X_0\). On the two Jacobi-positive cosets the exceptional terms have opposite signs. Their magnitude relative to the ordinary prime density is the \(dt/\log t\) average of \(t^{\beta-1}\), bounded below by an absolute constant since \(X_0\le X\). Taking \(C\) large makes the errors smaller than the contrast, giving \(\lvert R_1-R_H\rvert>1/(10\log X_0)\) as claimed.

There is no need to recognize a zero or risk unbounded rejection after a noisy regime decision. For a requested prime sample and QR query, cap the single-prime proposals in each panel; if none succeeds, run the QR experiment. Outside the biased regime the cap failure is arbitrarily unlikely. Inside it the QR answer is reliable. Conditional on returning a prime from a panel, the equal slot masses preserve exact uniformity; choose between successful panels by index, not elapsed time.

### What the correlated graph gives

For fixed odd auxiliary primes \(r_1,\ldots,r_k\nmid N\), an arbitrary array of edge signs \((P_j/r_i)\) can be prescribed for new prime vertices \(P_j\), **losing at most one auxiliary column**, unless the QR experiment already works. Use panels
\[
m_i=N^a\prod_{h\ne i}r_h .
\]
At an unramified \(r_h\), the nondegenerate binary form is a scaled split or inert norm, and represents every nonzero residue. A random coordinate pair has either prescribed nonzero Legendre sign with constant probability. Combine the chosen coordinates by CRT. The good panel works simultaneously for all the requested rows.

This does not assign an unknown hidden sign to an anchor. For \(F=[a,b,c]\), \(p\nmid 2a\), a returned prime satisfies
\[
4aP=(2ax+by)^2+Ny^2,\qquad (P/p)=(a/p).
\]
It transports the anchor label with an explicit square witness. The prescribed external edges need not distinguish opposite labels: in a finite control at \(N=55\), both discriminant-\(-55\) forms \([1,1,14]\) and \([2,1,7]\) realized **all eight** edge patterns at \(13,17,29\). For example, their primes \(199\) and \(107\) both gave \((+,-,+)\), with opposite hidden labels at 5.

Even where the bias supplies \((v/p)\) on arbitrary inputs, its additive Fourier coefficients on \(\mathbb Z/N\) have magnitude \(1/\sqrt p\) at the \(p-1\) nonzero multiples of \(q\), and vanish elsewhere. It is not a heavy cyclic bit on balanced inputs. By reciprocity, one such bit at an auxiliary prime \(\ell\) also leaves \((\ell-1)/2\) candidate residues for \(p\); the label for \(q\) adds no independent restriction once \(N\bmod\ell\) is known. This misses the existing [CRT list-decoding threshold](claims/anonymous-large-prime-frobenius-factors-semiprimes.md). The gain over the near-prime union is the prime-only alternative, its simultaneous coordinate control, and a concrete QR algorithm in the obstructing regime. No general classical recovery of \(p\) follows.
