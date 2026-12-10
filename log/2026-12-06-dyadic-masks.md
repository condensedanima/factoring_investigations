# SmoothDerandomize — research return

**No deterministic factoring bound below \(2/3+\varepsilon\) follows here from Dirichlet GRH alone.** I did find an unconditional deterministic way to remove lattice skew from every smooth-relation row, a counterexample showing why short small-bias masks cannot do that, and a way to remove the random choices *inside* a Cogentic descent tree.

**Deterministic rational masks.** For every odd \(m\) and unit \(a\), put \(J=\lceil(\log_2m)/2\rceil\). Among the \(2J+1\) lattices
\[
\Lambda_j=\{(x,y):x\equiv 2^j a y\pmod m\},\qquad -J\le j\le J,
\]
at least one has shortest-vector length \(>\sqrt m/2\). Gauss reduction finds it in polynomial time.

Indeed, otherwise choose a nonzero vector \((x_j,y_j)\) of length at most \(R=\sqrt m/2\) for each \(j\). Neither coordinate vanishes. The integer \(x_{j+1}y_j-2x_jy_{j+1}\) is divisible by \(m\) and has absolute value at most \(3R^2<m\). Thus the rational slopes double *exactly* at each step. Their absolute values all lie in \([1/R,R]\), impossible because \(2^{2J}\ge m>R^2\).

The selected lattice has determinant \(m\) and both reduced basis lengths \(\asymp\sqrt m\). Its positive square of side \(\sqrt m K\) contains \(\asymp K^2\) lattice points for growing \(K\), enumerable in \(O(K^2\operatorname{polylog}m)\). Take \(a=b^Q\) from the ten-mask schedule and \(K=e^{13S/20}\). A smooth pair gives the certified row \(b^Q=x/(2^jy)\); its signed valuation length is at most \(\log_2(mK^2)+J<Q\). **The first unresolved arithmetic step is simultaneous friability of the two coordinates, not finding a well-rounded lattice or enumerating its points.** The exceptional-fraction theorem does not establish it.

**The mask-height obstruction is real, even for the tested row \(b=2\).** There are arbitrarily large admissible rough composites for which *every* smooth rational mask of height \(m^{1/2-\epsilon}\) fails to produce a smooth rational lift with both coordinates \(\le\sqrt m\,e^{O(S)}\), for any fixed \(\epsilon>0\).

Here is a construction. Take \(X=2^k\), \(z=\lceil e^{(\log X)^{3/4}}\rceil\), and distinct primes \(P,r\in(z,4z)\). Set \(m=X-Pt\), prescribing \(t\bmod r^2\) so \(m\equiv r\bmod r^2\). One can choose \(t=X^{o(1)}\) so \(m\) has no prime divisor \(\le z\): in that progression each such prime forbids one residue. Explicitly, truncate lower Bonferroni at odd \(d\sim100\log\log z\) over \(z^{2d+4}\) consecutive progression indices. The omitted main-term tail is at most \(\sum_{i>d}(\sum_{p\le z}1/p)^i/i!=o(1/\log z)\); the total rounding error is \(O((2z)^{d+1})\), smaller than the surviving main term. Since \(v_r(m)=1\) and \(m>r\), this is a composite non-perfect-power.

For the ten-mask \(Q\), \(0\le Q-2k=O(S)\), hence
\[
2^Q\equiv A=2^{Q-2k}(Pt)^2=m^{o(1)}\pmod m,\qquad P\mid A,\quad P>Y.
\]
For a short smooth mask \(u/v\), any proposed lift would satisfy \(vx\equiv Auy\pmod m\). The height bounds force equality over the integers, contradicting \(P\nmid vx\). This rules out bounded products of small-prime masks for the balanced rational window despite their character bias under GRH. It does **not** rule out the original \(mH\) positive lifts or prove these inputs hard to factor.

**Cogentic row search.** With the forms, base pair and root prime \(q_0\) fixed, the interior tree coins are dispensable. Enumerate the non-skewed reduced-basis coefficient box from Lemma 3.6(2), trying each candidate and recursively solving its required children independently. Candidates are alternatives; children of one candidate must all succeed, but their choices need not be cross-multiplied. There are \(\exp(O(\Lambda_{1/3}))\) candidates per node, \(O(\log N)\) children per candidate, and depth \(O(\log\log N)\). Thus only \(\exp(O(\Lambda_{1/3}\log\log N))\) candidate visits are needed. Keep the exact congruence and smoothness checks; the probabilistic ancestor filters can be dropped. Trial division through \(Y_2= L_N[2/3,3/16+o(1)]\) factors every required smooth cofactor or rejects it. The unused opposite-side root evaluation need not be factored. This gives **standalone deterministic \(L_N[2/3,3/16]\) time per supplied root prime and setup**, recovering a valid tree whenever an original successful tree exists. It does not select the setup or produce blind root rows.

Bounded independence alone does not repair the latter step. For independent uniform units \(z_1,\dots,z_k\), append \(z_{k+1}=\prod_{i\le k}z_i\). The list is \(k\)-wise independent. Yet the blind choice of all indices and \(Y=\prod_{i\le k}z_i^2\) satisfies the square check and gives \(Y=\prod_{i\le k+1}z_i\) identically: split probability zero. Any use of bounded independence must therefore prove something about the **actual dependency selector**, not merely concentration of the row count.
