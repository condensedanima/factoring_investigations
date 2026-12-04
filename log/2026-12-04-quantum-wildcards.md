# Quantum wildcards: noncommuting Hecke/metaplectic filters and self-dual arithmetic interferometers

**Disposition after checking (main agent).** This is the original brainstorm; “verified” below reports the author's scratch calculations, not independent verification. Use [[deterministic-salie-intensity-decoding]], [[jacobi-twisted-torus-trace]], and [[salie-torus-proper-conductor]] in place of its spectral, decoder, and torus conclusions. [Reproducible controls](../checks/salie_echo_readout.py).

* On units, the symmetric Salié sum is Nielsen's sum at $(1,t^2)$ times the public sign $J(t)$. For the intensity in §1.2 the local profiles are $\mathbf1_{v\ne0}(1+\cos(2\pi\,4\bar q v/p))$ and its $q$ analogue. The proper-gcd frequency in §1.3 is $4q\bar q$, **not** $8q\bar q$; its exact normalized coefficient is $(1/2-2/p)(1-2/q)$ by CRT. No balance restriction is needed. The fraction of positive signs is not the prediction accuracy of the public cosine in Nielsen's $3/4$ baseline. A raw complex Gauss phase must also be removed before discussing a sign.
* Section 1.6's deterministic limitation is false. On chosen scales, absolute error $1/100$ in the **intensity**, without a signed-amplitude oracle, suffices deterministically. The dyadic reference/anchor proof covers prime powers as well. This does not promote the conjectured intensity evaluator.
* (O2) confuses restricting the ambient quadratic character with the intrinsic quadratic character of the norm-one torus. (O3) misstates the trace fibers: the unweighted split/inert counts are $1\pm\chi(s^2-4)$; the **weighted** counts are $\chi(s+2)\pm\chi(s-2)$. Both types yield public algebraic sums; equalities of their unknown numerical values are a different issue. In fact two squared magnitudes isolate just the split prime's additive conductor. (O1) holds when the affine flatness hypothesis of [[short-log-quadratic-test-obstruction]] holds; arbitrary flat-modulus inputs with arbitrary phases need not preserve it. No theorem here classifies all efficiently computable characters.
* Do not identify a variable phase in a sum with the measurement index of a fixed quantum state as in §1.5. In the stated fixed-$t$ circuit a Fourier outcome of proper gcd can have positive mass (the check includes $N=35,t=1,s=10$). The probability of its zero output is indeed $4E_N(t)/\varphi(N)$. Also, the Kloosterman estimate quoted for overlaps cannot hold uniformly for $t=t'$.
* In §2 the sign is $L(0,\chi_D)=+2h(D)/w(D)$ for negative fundamental discriminants; the displayed *negative* first-moment formula for $w(D)=2$ is consistent with this corrected sign. Equal class numbers at different moduli do not show that an oracle, *together with its input $N$*, cannot aid factoring. The unaudited class-number and circuit-dichotomy discussion supplies no such obstruction. The kernel-only numerical summaries and unchecked bibliography below are not dependencies of any claim.

### Original return

Scope: read-only ideation for the 2026-12-04 wave. Inputs: [coherent transforms](2026-12-03-coherent-transforms-and-alternatives.md), [smooth return constructions](2026-12-04-general-smooth-return-constructions.md), and the later [[two-element-torus-gap-logarithm]]. Every identity below marked *verified* was checked by direct summation in CPython (standard library, complex doubles, 2026-12-04); the scripts were not saved to `checks/` because this is a log note, so none of the finite checks supports a promoted claim. No new factoring bound is claimed.

## 0. The wall

Every quantum observable in the earlier waves that carries factor information is one of four kinds, and each kind fails classically in the same way:

1. **Complete additive sums** (Gauss sums, chirps, translations, QFTs) have closed forms with public cocycles. Nothing to factor with.
2. **Multiplicative-orbit sums** (Ekerå–Håstad, Regev, the torus gap logarithm) carry the information only in a *phase* of an exponentially long incomplete sum. Flat and metaplectic tests are obstructed ([[short-log-quadratic-test-obstruction]]).
3. **Delocalized intensities**: the normalized observable has $O(1)$ variance but the factor-dependent deviation is $N^{-\Omega(1)}$ (proper-gcd Fourier mass, fourth moments of Kloosterman sums, moments of $\mathbf 1_{\gcd=1}$). Reading it costs $\sqrt N$ or more even quantumly.
4. **Exact long public sums** (class numbers, divisor counts). Brute force is $O(N)$; no polylog evaluation is known.

So a new route must produce an $O(1)$-sized, factor-dependent quantity that is *not* an orbit phase. Section 1 gives one. Section 2 kills a natural self-dual candidate and explains why.

## 1. Best mechanism: the symmetric Salié echo (Hecke's identity under CRT)

This is the genuinely noncommuting pair: the additive chirp $x\mapsto e_N(tx)$ and the multiplicative inversion $x\mapsto x^{-1}$ on $U(N)$. Neither normalizes the other, and their composition is no longer a complete Gauss sum but a Salié sum, whose evaluation is the classical *Hecke* identity. It uses **no orbit and no order condition**, so it does not reduce to order-multiple sufficiency.

### 1.1 Identity (verified)

Let $N=pq$ with distinct odd primes, $e_N(t)=e^{2\pi i t/N}$, $J=(\cdot/N)$ (zero off units), $\bar q=q^{-1}\bmod p$, $\bar p=p^{-1}\bmod q$, and $u\equiv1\pmod p$, $u\equiv-1\pmod q$. For every $t\bmod N$:

$$\Sigma_N(t):=\sum_{x\in U(N)}J(x)\,e_N\!\big(t(x+x^{-1})\big)
 =\tau_N\,J(t)\big[e_N(2t)+e_N(-2t)+e_N(2tu)+e_N(-2tu)\big]
 =4\tau_NJ(t)\cos\frac{4\pi t\bar q}{p}\cos\frac{4\pi t\bar p}{q},$$

with $\tau_N=\sum_{k\bmod N}J(k)e_N(k)=\varepsilon_N\sqrt N$, $\varepsilon_N=1$ if $N\equiv1\bmod4$ and $i$ if $N\equiv3\bmod4$ (Gauss's sign; public).

*Prime level.* $\sum_x\chi_r(x)e_r(ax+bx^{-1})=\chi_r(a)\tau_r[e_r(2\sqrt{ab})+e_r(-2\sqrt{ab})]$ when $ab$ is a square (either root) and $0$ otherwise. Checked at $r=5,7,11,13,17,19,23,29,37,41$: every square matches to $10^{-13}$, every nonsquare is exactly $0$. In the symmetric case $a=b$ the condition is automatic, so the formula holds for all $t\neq0$.
*Composite.* $e_N(t(x+x^{-1}))=e_p(\bar qt(x_p+x_p^{-1}))\,e_q(\bar pt(x_q+x_q^{-1}))$. Multiplying the two local evaluations gives prefactor $\tau_p\tau_q\chi_p(\bar q)\chi_q(\bar p)=\tau_N$, which is exactly the Gauss sum over $\mathbb Z/N$. Checked at $N=65,77,91,209,221,299$ for all $t$: maximum error $2.5\cdot10^{-11}$.
*Nielsen's variant.* $\sum_xJ(x)e_N(b^2x+x^{-1})=\tau_N[e_N(2b)+e_N(-2b)+e_N(2bu)+e_N(-2bu)]=2\tau_N[\cos(4\pi b/N)+\cos(4\pi bu/N)]$ is the same identity at $(a,b)=(b^2,1)$; see [Nielsen's notes](../papers/nielsen-interference-and-prefixes.md). The symmetric form is cleaner: no square root, no half-interval of parameters.

### 1.2 Normalization, symmetries, balanced case

Define the **echo intensity** $E_N(t)=|\Sigma_N(t)|^2/(4N)$. Then

$$E_N(t)=\mathbf 1_{(t,N)=1}\cdot4\cos^2\frac{4\pi t\bar q}{p}\cos^2\frac{4\pi t\bar p}{q},\qquad 0\le E_N\le4.$$

* $E_N(-t)=E_N(t)$, $E_N(tu)=E_N(t)$, $E_N(t+N)=E_N(t)$; $E_N$ is independent of $\tau_N$ and of the residue classes of $p,q$ (verified on $1,1$, $3,3$ and mixed pairs).
* On all of $\mathbb Z/N$ (ignoring the unit indicator) $E_N=1+\cos\frac{8\pi t\bar q}{p}+\cos\frac{8\pi t\bar p}{q}+\tfrac12\cos\big(\tfrac{8\pi t\bar q}{p}+\tfrac{8\pi t\bar p}{q}\big)+\tfrac12\cos\big(\tfrac{8\pi t\bar q}{p}-\tfrac{8\pi t\bar p}{q}\big)$, a trigonometric polynomial with nine frequencies and $\mathbb E E_N^2=9/4$ exactly when they are distinct.
* **Balanced inputs are not degenerate.** For $p\asymp q$ the two hidden phases $t\bar q/p$ and $t\bar p/q$ are unrelated generic rotations, the public baseline for $\mathrm{sgn}\,\Sigma_N(t)$ is exactly $\tfrac12$ (verified fraction of positive signs $0.500$ at $N=65,221,91,299$), and the mean of $E_N$ over units tends to a constant ($0.69,0.75,0.76,0.86,0.86,0.88$ at $N=65,77,91,209,221,299$). The $3/4$ baseline quoted in the workspace note for the $(1,c^2/4)$ parametrization did not reproduce in this parametrization; this is a normalization question for that note, not a contradiction of its reduction.

### 1.3 Spectrum (verified numerically; lower bound proved)

Write $\lambda_q\equiv8q\bar q$, $\lambda_p\equiv8p\bar p\pmod N$. Then $\gcd(\lambda_q,N)=q$ and $\gcd(\lambda_p,N)=p$.

**Lemma.** Write $p<q$. If $p\ge31$ and $q\le2p$, or if $p\ge11$ and $q\ge4p$, then $s=\lambda_q$ (first case) or $s=\lambda_p$ (second case) satisfies $|\widehat{E_N}(s)|\ge\tfrac1{100}\|E_N\|_2$ in uniform normalization $\widehat f(s)=\frac1N\sum_tf(t)e_N(-st)$, $\|f\|_2^2=\frac1N\sum_t|f(t)|^2$. The numerical thresholds come from the displayed estimate; they are sufficient, not sharp.

*Proof.* $\widehat{E_N}(s)$ is a sum of Ramanujan sums $c_N(m)=\sum_{t\in U}e_N(mt)=\mu(N')\varphi(N)/\varphi(N')$, $N'=N/\gcd(m,N)$. At $s=\lambda_q$ the main term is $\frac{1}{2N}[\varphi(N)+c_N(2\lambda_q)]=\frac{\varphi(N)}{2N}(1-\frac1{p-1})$; every other term has $|c_N|\le p+q$, and there are six of them with total weight at most $\tfrac{4(p+q)}{N}$. Also $\|E_N\|_2\le4\sqrt{\varphi(N)/N}$. Hence $|\widehat{E_N}(\lambda_q)|/\|E_N\|_2\ge\big[\tfrac{\varphi}2(1-\tfrac1{p-1})-4(p+q)\big]\big/\big[4\sqrt{\varphi N}\big]$, which is at least $0.017$ at $p=q=31$ and grows with $p$ on $q\le2p$. For unbalanced inputs use $s=\lambda_p$, where the main term is $\frac{\varphi(N)}{2N}(1-\frac1{q-1})$ and the same ratio is at least $(p-9)/(8\sqrt{p-1})\ge0.079$ at $p=11$ when $q\ge4p$. Intermediate aspect ratios are left to the same two formulas. $\square$

Numerically the top proper-gcd coefficients of $E_N$ (normalized) were $0.37,0.37$ at $N=65$ (frequencies $13,52$, gcd $13$), $0.26$ at $N=221$, $0.23$ at $N=77$, $0.24$ at $N=91$, $0.27$ at $N=209$, $0.28$ at $N=299$; in every case the top six non-DC coefficients all have $\gcd(s,N)>1$. This is the opposite of [[shifted-jacobi-axis-mass]]: one complete Jacobi-weighted sum has constant-size factor-revealing Fourier mass, because the information sits in the intensity of a **closed-form** sum, not in a bounded table of shifts.

### 1.4 Quantum implementation (explicit, known gates)

1. Uniform superposition over $x\in[1,N]$; reversible Bézout/gcd test; reject nonunits coherently (the workspace's cubic-derivative protocol already does this).
2. Compute $x^{-1}\bmod N$ reversibly and the Jacobi symbol $J(x)$ reversibly: polynomial-size quantum circuits exist (Li et al. 2012; Kahanamoku-Meyer et al. 2025; [Mukhopadhyay–Rall–Marty–Krovi](https://arxiv.org/abs/2612.06046), 3 Dec. 2026, and [Draper](https://arxiv.org/abs/2110.09483)).
3. Apply the phase $e_N(t(x+x^{-1}))$ through a phase-gradient register and uncompute $x^{-1}$, $J$.
4. Apply $\mathrm{QFT}_N$ (semiclassical, [Kitaev](https://arxiv.org/abs/quant-ph/9511026); $N$ not a power of two causes only the usual approximation error).

### 1.5 The naive variant is dead

*Measuring the QFT'd signed state gives nothing.* Its outcome probabilities are $|\Sigma_N(b)|^2/(N\varphi(N))$ under Nielsen's parametrization: maximum $17/N$ over all tested $N$ (verified: $13.4/N$, $16.8/N$, $15.3/N$, $15.5/N$, $5.7/N$, $16.6/N$, $16.8/N$), and **exactly zero** proper-gcd mass (the outcomes are always units). This is the same "QFT of the signed amplitudes has zero proper-gcd mass" phenomenon recorded in [[quartic-conic-jacobi-transform]].
*The echo at $s=0$ is exponentially weak.* $\Pr[s=0]=|\Sigma_N(t)|^2/(N\varphi(N))=4E_N(t)/\varphi(N)$. Amplitude estimation to relative error $\epsilon$ costs $\sqrt{\varphi(N)}/\epsilon$: quantumly the intensity is **not** cheaply readable. This is the delocalization wall of §0, item 3.
*Two-copy interference (Hong–Ou–Mandel echo) is equally weak.* $\langle\phi_t|\phi_{t'}\rangle=\frac{1}{\varphi(N)}\mathrm{Kl}_N(t-t')$ where $\mathrm{Kl}_N$ is the unweighted Kloosterman sum over units, of size $O(\sqrt N)$; the normalized overlap is $O(1/\sqrt N)$.

So Section 1 is **not a new quantum algorithm** (Shor already wins) and not a readout of the two-element torus action. It is a *classical-simulation target with constant-size spectral mass*.

### 1.6 The falsifiable conjecture and what it yields

**Conjecture HSE.** There is a deterministic classical algorithm that, given odd $N$ and $t$, outputs $E_N(t)$ (equivalently $\Re\,\Sigma_N(t)/\sqrt N$) to additive error $1/100$ in $\mathrm{poly}(\log N)$ time.

*Noncircularity.* HSE is a statement about one explicitly defined complete exponential sum with public summands. It implies factoring, and factoring implies it trivially, but it is testable against brute force at small $N$ by anyone proposing a fast evaluator, and it is not phrased through factorization.
*Yield (randomized).* With HSE, the Akavia–Goldwasser–Safra learner ([AGS](../papers/akavia-goldwasser-safra.md)) applied to the bounded function $E_N$ lists every $\tau$-heavy Fourier character using random chosen-point queries at precision $\mathrm{poly}(n)$, and §1.3 gives a listed $s$ with $\gcd(s,N)\in\{p,q\}$. The gcd is then verified by powering, so the resulting classical factorer is Las Vegas (zero error) whenever HSE is exact; it is Monte Carlo for HSE at fixed precision. This is the same conclusion as [Nielsen's sign reduction](../papers/nielsen-interference-and-prefixes.md), obtained from the intensity instead of the sign, which avoids the $3/4$ baseline issue and the sign-ambiguity at zeros.
*Yield (deterministic).* AGS is inherently randomized. With **exact** values, $E_N(1),E_N(2),\ldots,E_N(8)$ determine the four tones by Prony's method, but recovering integer frequencies mod $N$ needs $N$-bit precision. With inverse-polynomial precision no deterministic heavy-coefficient finder is known; derandomizing HSE-based factoring is open and is the same problem as derandomizing sparse Fourier recovery. A cheaper deterministic sub-conjecture would be an evaluator for $\arccos$-type functionals of $E_N$ at a fixed public list of $t$'s that works for every pair of slopes; no candidate is proposed.

### 1.7 Obstruction for the orbit/torus readout (the two-element action)

Main's [[two-element-torus-gap-logarithm]] encodes the gap as a short logarithm of a pair of norm-one elements with local types split at one prime, inert at the other. For any metaplectic/Hecke-style readout of that orbit:

* **(O1) Metaplectic closure adds nothing.** The class of tests with Fourier transform of constant modulus on an affine subspace is invariant under chirps, translations, QFTs on the seed coordinates and unit dilations (chirps translate the spectrum, translations and dilations change only unit-modulus factors, a QFT turns flat-on-affine-subspace into a Gauss sum of constant modulus on a degenerate complement). The proof of [[short-log-quadratic-test-obstruction]] uses only those magnitudes, so its $A^{-1/2}$ bound covers the whole noncommuting metaplectic orbit of flat tests, not just quadratic phases.
* **(O2) Hecke twists carry nothing on the torus.** On $U(N)$ the only polynomial-time multiplicative characters are $1$ and $J$; the others are quadratic residuosity at one prime. Since $|J|=1$ on units, the bound of (O1) is unchanged. On a norm-one torus that is inert at $q$, every quadratic character of the algebra is trivial: for $z=w^q/w$ one has $\chi(z)=\chi(w)^{q-1}=1$. A "Hecke eigencharacter filter" on $G=(w_1,w_2)$ is therefore constant and cannot separate local types.
* **(O3) The torus analogue of the echo is not certifiable.** The complete trace sum $\sum_{w\in T(\mathbb F_r)}e_r(b\,\mathrm{Tr}\,w)$ is a two-spike closed form at a prime where the algebra is inert and a Kloosterman sum with no closed form where it is split. A public $\Delta$ with $J(\Delta)=+1$ is split at both primes or inert at both, and deciding which is not public. So the unit group, not a quadratic torus, is the only venue where the echo is a public arithmetic object.

## 2. Self-dual arithmetic interferometer: the reciprocity echo (killed as an oracle)

The self-dual structure here is quadratic reciprocity. For odd $k$ with $N\equiv3\bmod4$ one has $(-N/k)=(k/N)$: the Kronecker symbol with modulus in the numerator equals the Jacobi symbol with modulus in the denominator. The natural echo observable is the first moment of this self-dual sequence.

* **Naive variant killed.** The Jacobi state $|J_N\rangle=N^{-1/2}\sum_kJ(k)|k\rangle$ is an eigenvector of $\mathrm{QFT}_N$ with eigenvalue $\tau_N/\sqrt N=\varepsilon_N$, which is public (Gauss). So "interfere the Jacobi state with itself and read the eigenvalue" reveals nothing, by the same theorem that makes complete Gauss sums useless.
* **Non-naive observable (verified).** For every fundamental discriminant $D<-4$ with $w(D)=2$ tested ($D=-N$, $N\equiv3\bmod4$, ten semiprimes up to $391$; $D=-4N$ for six Blum integers up to $221$):
 $$W_D:=\sum_{k=1}^{|D|-1}k\,\Big(\frac Dk\Big)=-|D|\,h(D),$$
 the first Kronecker moment equals minus $|D|$ times the class number. This is Dirichlet's class number formula through $L(0,\chi_D)=\frac1{|D|}\sum k\chi_D(k)\cdot(-1)=-2h(D)/w(D)$; it is also the statement that the center of mass of the Kronecker sequence is a class number. The sum has $O(N)$ public terms, so brute force costs $O(N)$ and no polylog evaluation is known.
* **Why it is not a factoring oracle.** $h(-4N)=4$ for $N=21,33,39,57$ (verified by counting reduced forms): four different semiprimes share one class number. Class numbers do not separate semiprimes; the Dirichlet/Kaplan–Williams formulas for $h(-pq)$ contain additional sum-of-quotients terms that are not functions of $p,q$ alone. So an exact evaluator for $W_D$ would compute a nontrivial invariant of $(p,q)$, but not the factorization.
* **Quantum mechanism.** The only polynomial-time way to obtain $h(D)$ is the hidden-subgroup algorithm in the form class group (Gauss composition is public arithmetic), as in [Hallgren, STOC 2005](https://dl.acm.org/doi/10.1145/1060590.1060660) (statement locator not checked). This is periodicity in a different public arithmetic group, not an interference readout of a complete sum: the moments of §2 have no O(1)-sized quantum readout for the same reason as §1.5.

## 3. A structural dichotomy worth one test (untested)

Real fault-tolerant arithmetic is built from uniform superpositions over $[0,2^m)$, QFT$_{2^m}$, bilinear phases $e_{2^m}(xy)$ and *rounded modular reduction* $x\mapsto[x]_N$. The first three are Gaussian (classically simulable); the reduction is not. Candidate statement: a circuit made only of (uniform boxes, QFT$_{2^m}$, quadratic phases over $\mathbb Z/2^m$, multiplication by public constants mod $2^m$, xor) is classically simulable in polytime, and the quotient parity $(-1)^{\lfloor xy/N\rfloor}$ is a minimal non-Gaussian gate. Its return probability is a lattice count $\#\{(x,y):x,y<2^n,\ \lfloor xy/N\rfloor\text{ odd}\}$ under a hyperbola, i.e. a public sum of length $\sim N$ of kind (4) in §0. Falsifiable probe: compute the return probability of the two-register circuit with only the quotient-parity phase on a few $N$ and test whether any polylog evaluation exists; failure here would be the same wall again. No computation was run for this section.

## 4. Primary sources (archived this session; theorem locators not checked unless stated)

* T. Estermann, *On Kloosterman's sum*, Mathematika 8 (1961), [doi:10.1112/S0025579300002187](https://doi.org/10.1112/s0025579300002187) — classical evaluation of the quadratic-character Kloosterman (Salié) sum. Title and DOI from search only; the page was not read.
* H. Salié's original evaluation (1931) — not looked up; flagged as an unarchived reference.
* W. van Dam, S. Hallgren, L. Ip, *Efficient quantum algorithms for shifted quadratic character problems*, [arXiv:quant-ph/0011067](https://arxiv.org/abs/quant-ph/0011067) — the workspace note calls this Algorithm 2 / Theorem 2 of van Dam–Hallgren–Ip.
* P. Mukhopadhyay, P. Rall, E. B. Marty, H. Krovi, *Improved quantum algorithm for factoring integers with Jacobi symbol*, [arXiv:2612.06046](https://arxiv.org/abs/2612.06046), published 2026-12-03 — quantum Jacobi-symbol circuits (non-restoring division), half the Toffolis of Li et al. 2012 and Kahanamoku-Meyer et al. 2025; also an LLL-based classical post-processing.
* T. G. Draper, *Evaluating NISQ devices with quadratic nonresidues*, [arXiv:2110.09483](https://arxiv.org/abs/2110.09483), 2021-10-18 — quantum algorithm for a quadratic nonresidue, deterministic in the exact model.
* S. Hallgren, *Fast quantum algorithms for computing the unit group and class group of a number field*, STOC 2005, [doi:10.1145/1060590.1060660](https://dl.acm.org/doi/10.1145/1060590.1060660).
* Dirichlet's class number formula $L(0,\chi_D)=-2h(D)/w(D)$ and Gauss's sign theorem for $\tau(\chi)$: textbook; no edition consulted.

## 5. What was verified and what failed

* Verified by direct summation: §1.1 at ten primes and six composite moduli; the vanishing at nonsquare arguments; the spectra and outcome uniformity of §1.3 and §1.5; §2's identity on sixteen discriminants; $h(-4N)=4$ for $21,33,39,57$.
* Proved in this note (not audited): the Lemma of §1.3; obstructions (O1)–(O3).
* Failed or unverified: a first attempt to fit the symmetric sum as a product of two "pure" cosines in $t$ failed because the composite formula carries the unit scalings $\bar q,\bar p$; the "mixed-root cosines" picture is correct only for Nielsen's $(b^2,1)$ parametrization. My first Kronecker-symbol routine had sign errors on even arguments; the identity in §2 was re-derived and re-checked with a clean routine. The claim that $h(-N)$ alone determines $p+q$ is false (§2, four colliding class numbers). The $3/4$ baseline of the workspace note did not reproduce in the symmetric parametrization. No evaluator for $E_N$ was found, no deterministic learner was found, and the §3 dichotomy was not tested.
