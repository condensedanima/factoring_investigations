# Nonlocal clocks, explicit powers and native records

[Standalone control](../checks/constructive_quantum_arithmetic.py), CPython 3.14.8, NumPy 2.5.4, fixed seeds, 24 s; `quick` runs in 2 s. Expected last line `ALL PASS` (425 PASS, 0 FAIL).

**Verdict.** No construction. Nothing here factors an unstructured input in polynomial time, and nothing here is a polynomial-time classical simulation of an informative Shor or Ekerå–Håstad observable. Five things stand and are separated by kind throughout:

* **Exact, efficient** (proved below; each statement can be checked per instance in time polynomial in $\log N$ once the instance is given): the structure of digit clocks on Shor's work graph (§2), a two-state carry chain for the coherences of the one-qubit short-log circuit with a Walsh clock (§4), a ridge identity and candidate count for two-register lattice clocks (§5), the polynomial-power identity of the Fermat midpoint with a root-count barrier (§6).
* **Known-log or exhaustive controls:** the digit-clock period pattern in §3 is empirical. In §7 an exhaustive matched filter estimates the short logarithm from passive records; the recorded success rates at $4h$ and $8h$ are finite observations.

The new exact result with a simulation reading is narrow: the band index of a Hadamard-clock outcome follows a universal law at every clock length, with error $O(1/r')$ where $r'$ is the odd part of the order (§2). It is public and uninformative, like [[rounded-long-period-shor-sampler]].

## 1. The wall, stated once

Write the measured-work state of any clock experiment as $Q^{-1/2}\sum_j|j\rangle|g^j\rangle$, $r=\operatorname{ord}(g)$. Every informative Born statistic below is a signed sum over a hidden set, and each hidden set has density about $1/r$ (about $1/A$ for the short logarithm):

| readout | kernel | support |
|---|---|---|
| QFT clock, [[shor-affine-interval-estimator]] | $\sum_k\widehat f(k)W(k)$, $W(k)\ne0$ only if $a^k=1$ | multiples of $r$: $2Q/r-1$ labels at $Q=256$ |
| one-qubit coherences, [[short-log-one-qubit-coherences]] | $\sum_h w_A(h)e_A(jh)\mathbf 1_{g^h=x}$ | the single hidden point $u$ |
| Hadamard clock (this note, Theorem 3) | $Q^{-2}\sum_s W(s)(-1)^{t\cdot s}$, $W(s)=\#\{n<Q:\,n-(n\oplus s)\equiv0\ (r)\}$ | dense, but of total mass about $1/r$ |

At $Q=256$ the XOR kernel is nonzero on 248 of 256 labels for $r=3$ and on 202 for $r=7$, yet its off-diagonal mass is $0.329$ and $0.139$, against $1/r=0.333$ and $0.143$. An importance-sampling estimator of any of these sums needs a public proposal with non-negligible mass on the hidden set. The proposal of [[shor-affine-interval-estimator]] has none unless an order multiple is already found, and §3 shows the same for digit clocks: the dense kernel does not help. The quantum circuit is a sampler for the hidden set; replacing the clock moves information around but never makes the hidden set public.

## 2. Digit clock on Shor's work graph: exact part

Let $Q=2^m$, $j_0<r$, $L(j_0)=\lceil (Q-j_0)/r\rceil$, and replace the QFT by $H^{\otimes m}$. With $\chi_t(n)=(-1)^{t\cdot n}$ (bit inner product),

$$\Pr[t]=\frac1{Q^2}\sum_{j_0<r}|A_t(j_0)|^2,\qquad A_t(j_0)=\sum_{\ell<L(j_0)}\chi_t(j_0+\ell r).$$

Write $r=2^v r'$ with $r'$ odd. All of the following is proved here and checked on 19 clock/order pairs; the law itself is also computed from the measured record at the real moduli $15$ and $17\cdot31$.

**Theorem 1 (carry periodicity).** Let $t\ne0$, $I=\lfloor\log_2 t\rfloor$. Then $\chi_t$ depends only on the residue mod $2^{I+1}$. If $I<v$ then $A_t(j_0)=L(j_0)\chi_t(j_0)$. If $I\ge v$ then, with $P=2^{I+1-v}$,

$$A_t(j_0)=\sum_{\ell<L(j_0)\bmod P}\chi_t(j_0+\ell r),\qquad |A_t(j_0)|\le P ,$$

and $A_t(j_0)$ is determined by $j_0,r$ mod $2^{I+1}$ and $L(j_0)\bmod P$. *Proof.* The residues $j_0+\ell r\bmod 2^{I+1}$ have period $P$ in $\ell$; over one period the low $v$ bits are fixed and the top $I+1-v$ bits run through all values, so the sum is $\pm\prod_{v\le i\le I}(1+(-1)^{t_i})=0$ because $t_I=1$. Only the incomplete last period remains. $\square$

So band $I$ of the label sees the hidden order only through a $2$-adic residue. Bands with $2^{I+1}$ below $\log_2 r$ are blind to $r$ itself.

**Theorem 2 (band profile).** For every $I<m$,

$$\Pr[I(t)=I]\ \le\ \begin{cases}2^I\lceil Q/r\rceil/Q,&I<v,\\ 2^I/Q,&I\ge v,\end{cases}
\qquad \Pr[t<2^{I_0}]\le 2^{I_0}/Q+1/r'+2^v/Q .$$

If $I\ge v$ and $2^{I-v}\ge\lceil Q/r\rceil$ the band mass is **exactly** $2^I/Q$. If $r'\ge3$ the top band carries exactly $1/2$. If $r=2^v$ the whole law is uniform on $[0,2^v)$ and zero elsewhere. *Proof.* For a fiber, $\sum_{t'<2^I}|A_{2^I+t'}|^2=2^I\sum_{c<2^I}f(c)^2$ with $f(c)\in\{0,\pm1\}$, hence at most $2^IL$. Sum over $j_0$ using $\sum_{j_0}L(j_0)=Q$. Under the stated inequality all $L(j_0)$ partial residues are pairwise distinct mod $2^I$, so every $c$ has one lift and the mass is $2^I/Q$. For $r'\ge3$, $\lceil Q/r\rceil\le 2^{m-1-v}$. $\square$

**Corollary (a public coarse law at every clock length).** For $r'\ge3$ let $I_*$ be the least $I\ge v$ with $2^{I-v}\ge\lceil Q/r\rceil$. The law of the band index equals the universal law $(2^I/Q)_{I<m}$ on $\{I\ge I_*\}$. For every $r$ it is within total variation $5/(2r')+3\cdot2^v/Q$ of that law.

This is a sampler for an actual outcome statistic of Shor's work graph at the full clock $Q\asymp N^2$, with no order and no oracle. It is not a factoring step: above scale $Q/r'$ the band index does not depend on $r$, and the error $O(1/r')$ is inverse polynomial in $N$ only when the odd part of the order is large.

**Theorem 3 (collision kernel).** $\Pr[t]=Q^{-2}\sum_sW(s)(-1)^{t\cdot s}$ with $W(s)=\#\{n<Q:\ n-(n\oplus s)\equiv0\ (r)\}$, and $\sum_sW(s)=\sum_{j_0}L(j_0)^2$. *Proof.* Expand $|A_t|^2$ and pair $n,n'$ by their XOR. $\square$

**Reading (clock–lattice matching).** For the QFT the same expansion gives a kernel supported on integer differences, which for a period lattice is the comb on $r\mathbb Z$. The Hadamard clock reads XOR differences. Integer period lattices are XOR closed only for powers of two, which is exactly the case of Theorem 2 where the Hadamard law is an exact comb (uniform on a power-of-two initial segment). So the QFT is not one good clock among many: it is the clock whose character group is the ambient group of the hidden lattice.

## 3. What the digit clock measures (finite; known-log controls)

All laws in this section were computed from the order by exhaustive summation, cost $O(rQ)$. The check then samples them. These are controls, not algorithms.

For odd $r$ put $p_2=$ the least $p$ with $2^p\equiv\pm1\ (r)$: the period of the binary expansion of $1/r$. Let $\mathcal C_{p}$ be the code of $p$-periodic bit patterns and $d(t)$ the Hamming distance from $t$ to $\mathcal C_{p_2}$.

* **Census at $m=12$** (23 odd and 9 even orders). $t=0$ is always a maximizer and $\Pr[0]\cdot r=1.0000$ to $1.0001$. The most likely nonzero label is a codeword for all 13 odd orders with $2p_2\le m$: e.g. $4095$ for $r=3$, $1365$ for $5$, $1755$ for $7$, $1849$ for $11$, $715$ for $13$, $325$ for $21$, $1057$ for $33$, each carrying $22$ to $87$ times the uniform weight $1/Q$. Over those 13 orders the largest code distance of a label is at most $1$ above $30/Q$, at most $2$ above $12/Q$ and $20/Q$, at most $3$ above $8/Q$. For $r=13$ the mass at distance $0,1,2,3,4,\ge5$ from $\mathcal C_6$ is $0.195,0.317,0.315,0.142,0.029,0.002$: the outcome is a noisy repetition codeword.
* **Persistence at $m=16$.** The top label is still a codeword for $r=3,7,13,21$; the mean distance of a nonzero sample is $0.249,0.177,0.135,0.131$ of $m$. The fixed thresholds of the previous item drift ($r=7$ reaches distance $3$ above $30/Q$), so only the two stated properties are asserted.
* **Decoding from samples.** At $m=14$, 6000 samples, the smallest period $p\le m/2$ whose total code distance from the 12 most frequent nonzero labels is within 3 of the minimum equals $p_2$ for all of $r=3,5,7,9,11,13,15,17,21,31,33,63,65$.
* **Base 3.** With the digit clock over $\mathbb Z_3^{10}$ the top nonzero label is a codeword of period $\operatorname{ord}_r(3)$ for $r=5,11,13$, and labels above $30/Q$ lie within distance 2.

So, on finite evidence, a digit clock in base $q$ does not find the additive period. It finds the multiplicative order of $\pm q$ modulo that period, with Hadamard gates only and a polynomial number of samples. The mechanism is a heuristic: a $p$-periodic Walsh character factorizes over $p$-bit blocks, and $q^p\equiv\pm1\ (r)$ makes block sums compatible with reduction mod $r$. **Conjecture (unproved):** for odd $r$ and all $m\ge 2p_2$, the most likely nonzero Hadamard label is $p_2$-periodic. I know no use for $\operatorname{ord}_r(2)$ in factoring: it implies $r\mid 2^{p_2}\mp1$ with $p_2\ge\log_2 r$.

Classically nothing is gained. By Theorem 3 each $\Pr[t]$ is a count over the hidden set of density $1/r'$; the distance of the law from uniform grows with the clock (TV of the nonzero labels against $1/Q$: $0.47\to0.57$ for $r=3$ and $0.51\to0.70$ for $r=7$, $m=8\to14$), so the law is structured and hidden at once.

## 4. Walsh clock on the one-qubit short-log circuit

Take the circuit of [[short-log-one-qubit-coherences]] with $x=g^u$, $0\le u<A/2$, $A=2^h$, order at least $A+u$, and apply $H^{\otimes h}$ to the clock. The label stays uniform. The coherence is

$$K_w(t)=2A\,B_{01}(t)=\sum_{b<A-u}(-1)^{t\cdot b+t\cdot(b+u)} .$$

**Proposition 4 (two-state chain).** With $\sigma_i=(-1)^{t_i}$ and $2\times2$ integer matrices indexed by carry bits,

$$K_w(t)=(-1)^{t\cdot u}\bigl[M(u_{h-1})\cdots M(u_0)\bigr]_{00},\qquad M(0)=\begin{pmatrix}2&0\\ \sigma&\sigma\end{pmatrix},\ M(1)=\begin{pmatrix}1&1\\0&2\sigma\end{pmatrix}.$$

*Proof.* If $c_i$ is the carry into bit $i$ of $b+u$, then $t\cdot b+t\cdot(b+u)\equiv\sum_i t_i(u_i\oplus c_i)$, because $b+(b\oplus x)\equiv x$. The carries form a two-state chain, $c_{i+1}=\operatorname{maj}(b_i,u_i,c_i)$, and $b<A-u$ is exactly $c_h=0$. $\square$

This is $O(h)$ per label: a second exactly evaluable coherence family next to the QFT's pure tone. For single-bit labels, $K_w(2^{h-1})=A-3u$ for $0<u<A/2$, and in general $K_w(2^i)=(A-u)-2T_i$ with $T_i$ the number of $b<A-u$ whose bit $i$ toggles; over the full range $T_i=(A/2^{i})\min(u',2^{i+1}-u')$ with $u'=u\bmod 2^{i+1}$. So $u=(A-K_w(2^{h-1}))/3$: the Walsh clock stores the short logarithm in a **magnitude**, to be read to precision $1/A$, where the QFT stores it in the **phase** $e_A(ju)$ and reads it bit by bit at fixed margin.

The Walsh clock is also the weaker record. The mean squared coin bias, the energy a random label carries, is:

| $u$ | 1 | 10 | 50 | 100 | 127 |
|---|---|---|---|---|---|
| Walsh, $A^{-3}\sum_tK_w(t)^2$ | 0.333 | 0.125 | 0.057 | 0.050 | 0.083 |
| QFT, $(1-u/A)^2$ | 0.992 | 0.923 | 0.648 | 0.371 | 0.254 |

Classical access is unchanged: the chain needs $u$.

## 5. Two-register lattice clock

Prepare $A^{-1}\sum_{a,b<A}|a,b\rangle|g^ax^{-b}\rangle$, $x=g^u$, read the work register, apply $\mathrm{QFT}^{\otimes2}$, and measure. Here $f(a,b)=g^{a-ub}$ is public.

**Proposition 5.** Assume $r\ge A(u+1)$. Every fiber point satisfies $a\equiv ub+c\ (r)$ for its label $g^c$, and the fiber through $(c,0)$, $c<A$, contains the whole segment $(c+ub,b)$ while it stays in the box. The law is a function of $k_1u+k_2\bmod A$ alone, and the ridge filter $M(u')=\sum_k\Pr[k]\,e_A(k_1u'+k_2)$ equals $1-F/A^2$ at $u'=u$ and $0$ otherwise, $F$ the number of nonempty fibers. *Proof.* Direct expansion: $M(u')$ counts ordered fiber pairs differing by $(u',1)$. $\square$

Unlike the one-clock measured circuit this one is informative without a control qubit. It is not short. With $\kappa$ the mean fiber length, a fiber of length $B$ has its half-maximum strip of half-width about $0.38A/B$, and a sample is consistent with $2w+1$ candidates at width $w=\lceil0.38A/\kappa\rceil+1$. At $A=32$ (modulus $1019\cdot1031$, $u$ constructed from the known logarithm):

| $u$ | 2 | 3 | 8 | 16 | 31 |
|---|---|---|---|---|---|
| $\kappa$ | 13.3 | 9.5 | 3.8 | 2.0 | 1.06 |
| $M(u)$ | 0.908 | 0.878 | 0.727 | 0.484 | 0.030 |
| candidates per sample | 6.1 | 7.9 | 11.7 | 17.3 | 27.0 |

For $u=\Theta(A)$ one has $\kappa=\Theta(1)$ and each sample leaves $\Theta(A)$ candidates: 27.0 of 32 at $u=31$, where the ridge filter itself drops to $0.030$. Fibers must have length $\Theta(A)$ to be useful, which needs a clock of size $\Theta(uA)$. This is the fiber-length barrier that the one-qubit control of Ekerå–Håstad avoids. The sparse-fiber simulator of [[sparse-fiber-tested-fourier-simulation]] applies with $\kappa=\Theta(1)$; it turns each candidate $u'$ into a test $g^{u'}=x$ and leaves the search untouched.

## 6. Polynomial powers of the Fermat midpoint

$N=pq$, $E=(N-1)/2$, $d=(p+q-2)/2$, so $E-d=\varphi(N)/2$.

**Proposition 6.** (i) $g^{P(E)}\equiv g^{P(d)}$ for every $P\in\mathbb Z[X]$ and every unit $g$. (ii) A call costs about the bit length of $P(E)$, which is $\deg P\cdot\log_2E$ up to constants; for $N=1009\cdot1013$ the numbers $E,E^2,E^3,(E-1000)(E-2000)$ have $19,38,57,38$ bits while $d$ has 10. (iii) Let $r$ be squarefree, $w=\omega(r)$, $k=\deg P$, and suppose $P-c\not\equiv0$ modulo each prime of $r$. Then $\#\{x\bmod r:P(x)\equiv c\}\le k^w$. (iv) Consequently, if $S$ shifts against a table of $T$ entries are to certify all of $D$ candidates, the cost is at least $n(kS+T)\ge2n\sqrt{Dk^{w+1}}\ge2n\sqrt D$, with equality only at $k=1$.

*Proof.* (i) $E\equiv d$ modulo every order. (iii) At most $k$ roots modulo each prime. (iv) At most $k^wS T$ candidates are certified. $\square$

So "Fourier sampling from explicit modular powers" has no menu advantage: $g^{E^k}=g^{d^k}$ is public for every $k$, but each polynomial call tests fewer candidates per unit of work than a plain power. At $D=2^{20}$ and $w=1$ the bound is $2048,5793,11585$ for $k=1,2,4$. This is the certificate barrier of [the generator-aware round](generator-aware-power-window.md) for polynomial exponents; it does not model collision uses, which is where $\sqrt D$ comes from. Checked on 450 random $(g,P)$ at three moduli and 2285 nondegenerate root counts; 115 degenerate instances ($P\equiv c$ modulo a prime) were set aside and are the ones to avoid.

## 7. Native records of the one-qubit circuit (finite; exhaustive decoder)

[[short-log-one-qubit-coherences]] decodes from chosen dyadic labels. The two-quadrature numerical control below draws two signs at the same random label with conditional means

$$\mathbb E[\xi\mid j]=\rho\cos(2\pi ju/A),\qquad \mathbb E[\eta\mid j]=\rho\sin(2\pi ju/A),\qquad \rho=1-u/A .$$

The matched filter $S(u')=\sum_i[\xi_i\cos(2\pi j_iu'/A)+\eta_i\sin(2\pi j_iu'/A)]$ has mean $m\rho$ at $u'=u$. It was evaluated at **all** $u'<A/2$ (cost $mA$, an exhaustive control), 25 trials per cell:

| $A$ | records | $h/2$ | $h$ | $2h$ | $4h$ | $8h$ |
|---|---|---|---|---|---|---|
| $2^{10}$ | $X$ and $-Y$ | 0.08 | 0.36 | 0.56 | 0.84 | 1.00 |
| $2^{10}$ | $X$ only | 0.04 | 0.12 | 0.16 | 0.60 | 0.88 |
| $2^{12}$ | $X$ and $-Y$ | 0.00 | 0.24 | 0.72 | 0.92 | 1.00 |
| $2^{12}$ | $X$ only | 0.00 | 0.04 | 0.32 | 0.68 | 0.84 |

Success is a strict peak over all other candidates. With $X$ alone the filter is even in $u'$, so the search is restricted to the known range $u<A/2$. The Walsh-clock record of §4 reaches only $0.20$ at $A=2^{10}$ and $0.16$ at $A=2^{12}$ with $64h$ records.

**Passive records and cost.** The native one-qubit experiment measures *one* quadrature per shot; two incompatible measurements at the same assigned label are not a single native record. Choose the basis independently with equal probabilities and record $(j,I,b)$. Score a trial $u'$ by $2b\cos(2\pi ju'/A)$ in the $X$ basis and $2b\sin(2\pi ju'/A)$ in the other basis with the indicated sign convention. Averaging the basis and the uniform $j$ gives $\rho\,\mathbf 1_{u'=u\bmod A}$ by orthogonality. Each score is bounded by 2, so Hoeffding and a union bound give recovery by exhaustive maximization from $O(\rho^{-2}\log(A/\delta))$ independent passive shots with error at most $\delta$. This takes $O(mA)$ score evaluations. A polynomial-time sampler alone does **not** give a polynomial-time factorization by this argument; an efficient passive decoder is missing. The actual one-bit calibration in [[one-native-bit-short-log-calibration]] is for a different, multi-arm joint record.

## 8. Evidence, by kind

| statement | kind | control |
|---|---|---|
| Theorem 1 carry periodicity; $|A_t|\le2^{I+1-v}$; flat below $2^v$ | exact, proved | brute force vs residue formula, 19 pairs, all labels |
| Theorem 2 band bounds and exact band masses; $r=2^v$ uniform | exact, proved | 14 pairs for the bounds, 16 for the exact masses; real moduli $15$, $17\cdot31$ |
| Corollary: band index within $5/(2r')+3\cdot2^v/Q$ of universal | exact bound | 10 pairs |
| Theorem 3 XOR-collision kernel | exact identity | 6 pairs; kernel mass $=$ sum of squared fiber lengths |
| most likely label is a $p_2$-codeword; code-distance thresholds | finite, known order | 13 orders at $m=12$, 4 at $m=16$ |
| digit clock returns $p_2$ from samples | finite, known order | 13 orders, 6000 samples, $m=14$ |
| base-3 analogue with $\operatorname{ord}_r(3)$ | finite, known order | $r=5,11,13$ at $3^{10}$ |
| Proposition 4 carry chain; single-bit closed form | exact, proved | 105 random pairs, $13\times15$ grid, real modulus $1019\cdot1031$ with constructed $u$ |
| coin energy table; Walsh record weak | finite | exhaustive filter, $64h$ records |
| Proposition 5 ridge identity; segments in fibers | exact, proved | $u=2,3,8,16,31$, known $u$ |
| candidates per sample | finite, exhaustive count | table in §5 |
| Proposition 6 identity; root count | exact, proved | 450 instances; 2285 counts, factors known |
| native records determine $u$ | finite, exhaustive decoder over all $u'<A/2$ | table in §7 |

Proved here and not independently reviewed: Theorems 1–3, Propositions 4–6, the corollary. Finite only: everything in §3, the tables of §4, §5 and §7. Open: the conjecture in §3; an efficient decoder for native records; any polynomial-time classical estimator of one informative observable.

## 9. First probes

1. Decide whether the quadrant-leak hidden number problem of §7 has a polynomial-time decoder. A positive answer replaces the chosen-frequency hypothesis of [[short-log-one-qubit-coherences]] by the native record; a negative one is a cleaner statement of what a simulator would have to beat. Cheapest test: lattice reduction on $h\le24$ with the soft hints of that section.
2. Settle the conjecture of §3 on its smallest case, $r=3$, where the top label is Thue–Morse and $A_{Q-1}(0)$ is a Gelfond sum along $3\ell$. The finite trend to $m=16$ is in the check; a proof needs the incomplete-sum theory that [[quadratic-work-register-erasure]] already names as missing.
