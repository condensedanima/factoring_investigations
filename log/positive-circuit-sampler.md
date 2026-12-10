# Root-normalized Fourier rounding: one public law, a per-center bound with no logarithm

Input claims: [[full-center-native-fourier-rounding]] and [[signed-square-amplitude-flat-spectrum]].
Standalone check: [positive_circuit_sampler.py](../checks/positive_circuit_sampler.py) (CPython 3.14.8, standard library only, 129 PASS / 0 FAIL, 10.4 s).

## Result in one paragraph

Put $e_N(x)=e^{2\pi ix/N}$ and let $u\ne\pm1$ satisfy $u^2=1\pmod N$. At a center with root $w$ (so $ta\equiv w^2$) read the Fourier register in the coordinate
$\kappa=2wk\bmod N$. In that coordinate the Born law of **every** center, with arbitrary unit phases $z_x$, has four nonconstant real Fourier terms whose frequencies do not depend on the center:

$$NQ(\kappa)=1+\tfrac12\Re[z_0e_N(\kappa)]+\tfrac12\Re[z_1e_N(u\kappa)]+\tfrac12\Re[h_2e_N(\nu_2\kappa)]+\tfrac12\Re[h_3e_N(\nu_3\kappa)],\qquad \nu_2=\tfrac{1+u}{2},\ \nu_3=\tfrac{1-u}{2}. \tag{1}$$

The phase $z_0$ is available when the preparer can evaluate the phases of $w,-w$; it equals one without phases. The simulator's law is $S(\kappa)=(1+\tfrac12\Re[z_0e_N(\kappa)])/N$. For any partition into $M$ cyclic intervals put $r_N=(\sqrt{1+4N}-1)/2$. Then

$$d_{\rm TV}\le\frac{M}{2N}\Big(\frac{\mathrm{csc}_u}{2}+\mathrm{csc}_2+\mathrm{csc}_3\Big)\le M\left(\frac{1}{8\sqrt{N+1}}+\frac{1}{2r_N}\right). \tag{2}$$

This holds for each single center, so for any center law whatsoever, with no window, no balance assumption and no Burgess count. The classical algorithm is three lines: draw $\kappa$ uniformly, accept with probability $(2+\cos(2\pi\kappa/N))/3$ (1.5 proposals on average), report the cell.

**Circuit reading.** Multiplying the root register by $w^{-1}$ before the QFT turns the support into the four square roots of $1$; its native outcome is then $\kappa/2$. At full resolution $taK^2=(\kappa/2)^2$ gives the scalar in the [joint Born note](2026-12-06-joint-born-sampling.md). Rounding $\kappa$ first does not in general determine the square label. The preparer needs $w$ to realize this coordinate.

## Proof

Write $R=\{w,-w,uw,-uw\}$ and $P(k)=\frac1{4N}\big|\sum_{x\in R}z_xe_N(xk)\big|^2=\frac1{4N}\sum_{x,y\in R}z_x\bar z_ye_N((x-y)k)$. Since $2w$ is a unit, $Q(\kappa)=P((2w)^{-1}\kappa)$ is a relabeling, and $(x-y)k$ becomes $(x-y)\kappa/(2w)$. The twelve off-diagonal quotients are $\pm1$ (pairs $w,-w$), $\pm u$ (pairs $uw,-uw$), $\pm\nu_2$ (pairs $w,-uw$ and $uw,-w$), $\pm\nu_3$ (pairs $w,uw$ and $-w,-uw$). Grouping conjugates gives (1) with

$$z_0=z_w\bar z_{-w},\quad z_1=z_{uw}\bar z_{-uw},\quad h_2=z_w\bar z_{-uw}+z_{uw}\bar z_{-w},\quad h_3=z_w\bar z_{uw}+z_{-uw}\bar z_{-w},$$

so $|z_0|=|z_1|=1$ and $|h_2|,|h_3|\le2$. In the phase-free case $z_1=1$, $h_2=h_3=2$.

*The three hidden frequencies are the CRT splitting of $1$.* $1+u\equiv2\pmod p$ and $\equiv0\pmod q$, so $\nu_2\equiv q\,(q^{-1}\bmod p)$; likewise $\nu_3\equiv p\,(p^{-1}\bmod q)$. Hence $\nu_2+\nu_3\equiv1$, $\nu_2\nu_3\equiv0$, $\gcd(\nu_2,N)=q$, $\gcd(\nu_3,N)=p$, $u\equiv2\nu_2-1$. These are exact integer identities, checked in [A].

*Cancellation on intervals.* For a cyclic interval $J$ of length $|J|$ and $\nu\not\equiv0$,
$\big|\sum_{\kappa\in J}e_N(\nu\kappa)\big|=\big|\sin(\pi\nu|J|/N)/\sin(\pi\nu/N)\big|\le\min(|J|,\csc_\nu)$ with $\csc_\nu=1/|\sin(\pi\nu/N)|$. Writing $D=N(Q-S)$ and taking absolute values cell by cell, for **any** partition whose cells are unions of cyclic intervals ("fragments", the multiset $\mathfrak F$),

$$d_{\rm TV}\le\frac1{2N}\sum_{J\in\mathfrak F}\Big[\tfrac12\min(|J|,\mathrm{csc}_u)+\tfrac{|h_2|}{2}\min(|J|,\mathrm{csc}_2)+\tfrac{|h_3|}{2}\min(|J|,\mathrm{csc}_3)\Big]. \tag{3}$$

For any $M$ intervals, dropping the lengths inside the minima gives the first bound in (2), including for arbitrary phases. The bracket can be much smaller than its public upper bound.

*Public bound with no balance assumption.* Let $|b|_N$ be the absolute value of the centered representative. For the nontrivial involution, $u^2-1$ evaluated at that representative is a positive multiple of $N$, so $|u|_N\ge\sqrt{N+1}$. Each nontrivial idempotent $\nu$ has $\nu(\nu-1)$ a positive multiple of $N$, hence $|\nu|_N(|\nu|_N+1)\ge N$. Now $\mathrm{csc}_b\le N/(2|b|_N)$ gives (2). In particular no substitution of $\sqrt N$ for $\min(p,q)$ in a denominator is necessary; that substitution alone would go in the wrong direction.

For an arbitrary coordinate $\kappa=\lambda k$ the original frequencies are multiplied by $\lambda^{-1}$; $\lambda=2w$ removes the center from them. With additive uniform noise $U_B$ on $\{0,\dots,B-1\}$ instead of intervals, the multiplier of each tone is at most $\min(1,\mathrm{csc}_\nu/B)$, so $d_{\rm TV}(Q*U_B,S*U_B)\le\frac12\sum_\nu a_\nu\min(1,\mathrm{csc}_\nu/B)$ with amplitudes $a=(\tfrac12,1,1)$.

## What differs from the existing simulations

| simulator | coordinate | guarantee | what it needs |
|---|---|---|---|
| [[full-center-native-fourier-rounding]] | $vK+j$, slope $v$ fixed | $O\big(\frac HL[\frac{\log 2B}{B}+\frac{\sqrt q\log^2 2q}{H}]\big)$, **averaged over the centers of a window** | short labels, the Burgess count, a center sampler |
| random-slope control (same log) | $dK$, $d$ public random | same order, **in expectation over $d$** | nothing |
| [[prescribed-square-fourier-readouts]] | prescribed center, no root | mean of a test to additive $\epsilon$ by heavy-coefficient listing | cost polynomial in $1/\epsilon$ per test |
| [constructive Salié probe](constructive-salie-probe.md) | public square label $y$ of the Salié-state QFT | $\frac{19(9+4\log_2H)}{2\sqrt H}$ for cells of length $H$ | nothing; output is squared |
| **this note** | $\kappa=2wk$ from the preparer's root | $(2)$, **for every single center, worst case** | the preparer's root $w$ |

1. **No averaging over centers.** In the native coordinate the hidden frequencies are $w\nu_2,w\nu_3$; the audited bound averages $1/|\sin(\pi w\nu_2/N)|$ over a window, which is where its logarithm comes from, and a resonant center has error $\Theta(1)$ at any width. In the normalized coordinate there is one constant per modulus. [E] and [E2]: at cell length 64 over 16 random balanced moduli in $[2\cdot10^3,2\cdot10^4]$, the native sign-pair law has mean error $1.05/64$ over centers with worst centers up to $16.9/64$; the normalized law has median $0.50/64$, mean $0.82/64$, maximum $4.0/64$; the bound (2) has median $2.27/64$.
2. **No logarithm in the bound, for a fixed modulus.** The logarithm has not vanished; it has moved from an average over centers to a tail over moduli: $1/|\sin(\pi x)|$ has median $\sqrt2$ and a Cauchy tail, so a typical modulus has constant $O(1)$ while the mean over moduli grows like $\log N$ ([INFERENCE] from the tail shape; a Brun–Titchmarsh count for $\mathrm{csc}_2$ at fixed $p$ is standard, the $\csc_u$ part is not worked out). The finite checks cannot display this asymptotics.
3. **Squared and unsquared coordinates.** The coherent sign-pair law $1+\cos(2\pi\kappa/N)$ pushed through $\kappa\mapsto(\kappa/2)^2$ is the Salié proposal $Q_1$ ([H3]). The simulator $S$ above has a different coefficient, $1/2$. [H2] at $N=61\cdot67$ gives errors $0.0011,0.0132,0.0479$ for $\kappa$-cells against $0.0296,0.0674,0.1862$ for the probe's $y$-cells at $M=16,64,256$. The uniform guarantee for $\kappa$ is $O(M/\sqrt N)$, not $O(M/N)$ with an absolute constant.
4. **Scope.** Any center law and unbalanced inputs are covered. A supplied root or control of the preparer's root is needed to make the measurement. The comparison does not apply to a passive observer of $(a,K)$.

## Sharpness

*Recovery.* For laws $A,A'$ on $\mathbb Z/N$ let $\varepsilon_B(A')=d_{\rm TV}(A*U_B,A'*U_B)$. Since $(B+1)U_{B+1}-B\,U_B$ is a point mass,
$\mathrm{TV}(A,A')\le(2B+1)\max(\varepsilon_B,\varepsilon_{B+1})$.
So **no** law can be $o(1/B)$ at all widths without being exact: at least one of two consecutive widths has error at least $\mathrm{TV}(A,A')/(2B+1)$.

*Full-resolution gap of $S$.* With $A,B$ independent Haar, $\mathrm{TV}(Q,S)=\frac14\mathbb E\,|\cos 2B+2\cos(A+B)+2\cos(A-B)|\to\tau_0=0.44200$ (the sign-pair mixture of [[full-center-rooted-rejection-threshold]] has $4/\pi^2=0.40528$). The limit is the same grid-rounding argument as there; the finite values are $0.4420$–$0.4426$ for $N\ge55$ [F].

*Consequence for this simulator.* $\mathrm{TV}(Q,S)/(2B+1)\le\max(\varepsilon_B,\varepsilon_{B+1})$, whereas $\varepsilon_B\le(\csc_u/2+\csc_2+\csc_3)/(2B)$. The lower bound is on **one of each two consecutive widths**, not on each width separately (at $B=N$ the error is zero). The ratio of the two bounds depends on the modulus; measured upper/error ratios at $B=24$ run from $2.9$ to $13.0$ [F].

*Consequence for every sampler.* A sampler $S'$ for the normalized law gives a record sampler $(a,(2w)^{-1}\kappa)$. By [[full-center-rooted-rejection-threshold]], an efficient factor-free rejection sampler whose record is within $d_N-\eta$ of the Born target factors $N$, where $d_N\to4/\pi^2$ is that claim's constant. Conditional on that not being possible, every such sampler has $\max(\varepsilon_B,\varepsilon_{B+1})\ge(d_N-\eta)/(2B+1)$ at every $B$, while $S$ has $\varepsilon_B\le(\csc_u/2+\csc_2+\csc_3)/(2B)$ at every coarse $B$: the two differ by at most $(\pi^2/4)(\csc_u/2+\csc_2+\csc_3)(1+o(1))$, about $6.2$ for a modulus with all three sines near one. This sharpens the "boundary" paragraph of the input claim, which concerned the specified simulator only. It is conditional on the threshold theorem's hypothesis class (rejection with chosen-frequency access), as there.

## Limits, stated plainly

- **Not a factoring step.** The signal omitted from the public sampler has three frequencies. Exact identification of any one gives a factor ($\gcd(\nu_2,N)=q$ or $\gcd(u-1,N)=p$). Small TV error alone does not show that the readout carries no information.
- **Public and nonpublic constants.** The factor-free size bound is (2). Knowing the isolated $\csc_2$ exactly would determine the reduced denominator $p$ from the angle up to reflection; the three-term upper bound as a single number is not shown to determine either factor.
- **It needs the preparer's root.** The experimenter who only sees $(a,K)$ cannot form $\kappa$. No efficient factor-free preparation of the standalone roots-of-unity state is asserted.
- **The signed-amplitude obstruction is untouched.** Nothing here evaluates $L(y)$ at a prescribed $y$ or predicts its sign; [[signed-square-amplitude-flat-spectrum]] and [[one-pad-dilation-reveals-mixed-root]] stand as written. The product structure $L(y)^2=\psi_p(y\bmod p)\,\psi_q(y\bmod q)$ with $|\hat\psi_r(t)|\le(4\sqrt r+3)/r$ for $t\ne0$, checked in [H1], is elementary and only explains why the probe's folding by residues works.
- Finite checks exercise the formulas. They are not the asymptotic statements in items 2 and Sharpness.

## Check record

`python3 checks/positive_circuit_sampler.py` (CPython 3.14.8, standard library only, 10.4 s, 129 PASS, 0 FAIL; `quick` runs in about 1 s).

- [A] Twelve moduli from $3\cdot5$ to $61\cdot67$, hostile ones first ($3\cdot11$, $5\cdot11$ with $q\equiv1\pmod5$, $7\cdot11$, $17\cdot103$ with $q\equiv1\pmod{17}$, $41\cdot43$ near-square, $31\cdot37$ with $N\equiv1\pmod4$): exact CRT identities; DFT of $NQ$ at the nine predicted frequencies agrees to $7.7\times10^{-12}$ and vanishes at 200 random others; the roots-of-unity state with pushed-forward phases has the same law in its native coordinate $k'=\kappa/2$.
- [B] $M=4,16,64,256$ intervals: measured error checked against (3), its length-independent version, and the public bound (2).
- [C] Interleaved cells of up to 4087 singletons: (3) holds; the bound is governed by the fragment count, not the number of cells.
- [D] Random unit phases, 12 centers per modulus: (3) with $|h_2|,|h_3|$ holds.
- [E] Every unit-square center for $N\le37\cdot41$ (up to 360 centers), 400 sampled centers for $N=17\cdot103,41\cdot43,61\cdot67$: native per-center errors spread (e.g. $N=41\cdot43$, $M=32$: min/mean/max $0.0017/0.0166/0.0812$) while the normalized error is one number per modulus ($0.0316$, bound $0.0789$). At $M=32$ it is below the native mean for 5 of the 12 fixtures (by 16–56%, and to one sixth at $61\cdot67$) and above it for 7 (by under 4% at the tiny moduli $15,33,35$; by 35–90% at $5\cdot11,7\cdot13,17\cdot103,41\cdot43$). The gain at these sizes is a constant either way, not yet the logarithm.
- [E2] The 16-modulus table quoted above.
- [F] Recovery identity to $1.2\times10^{-16}$; the consecutive-width lower bound holds at $B=1,\dots,24$; $\tau_0=0.44200$.
- [G] The rejection sampler at $N=61\cdot67$, 32 cells: empirical law within $0.0010$ of the simulator's cell probabilities at $2\cdot10^5$ samples, 1.500 proposals per accept; simulator versus truth $0.0012$.
- [H] Product structure of $L^2$ and its spectrum: $\max|\widehat{L^2}(s)|\sqrt N\le4.25$ on units against the bound 25, conductor classes at $1.9$–$2.1$ against $3.8$–$4.2$; the probe sampler equals the coherent sign-pair law pushed through squaring (to $3\times10^{-17}$); squared versus unsquared readout at equal alphabet.
