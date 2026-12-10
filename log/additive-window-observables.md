# Reading an additive window with independently oriented square roots

The fixed sampler gives random tests of a proposed shift, but I found no efficient public statistic for its two windows. A change of mask gives an efficient **factor-aware** decoder of the entire residue at the split prime. The encoder publishes squares of independent random pads and one checksum. It labels the pads, not the message. The decoder with the factors only ever compares two candidate roots per pad. At the inert prime the unrevealed root signs make the checksum statistically independent of the message, up to an explicit error. The construction is affine-equivariant on actual transcripts.

Let $N=r\ell$ have distinct odd prime factors, $R=\mathbb Z/N$, and $D$ have Jacobi symbol $-1$. Use $r$ for the prime where $D$ is square, $\ell$ for the other prime, $E=R[s]/(s^2-D)$, and $\chi_p$ for the Legendre symbol. A scalar times a uniform square of $E^\times$ retains its scalar sign in each of the two split components at $r$. Its law at $\ell$ is uniform on the square subgroup of $\mathbb F_{\ell^2}^\times$, independently of the scalar unit: $\mathbb F_\ell^\times$ consists of squares there. This is the rank-two case of [the square-subgroup calculation](../claims/cyclic-frobenius-square-subgroup-probe.md).

## One shared selector orients all pads

Choose $m$ independent uniform $k_i\in R^\times$. Publish $K_i=k_i^2$ and $C=x+\sum_i k_i\pmod N$. Choose $L$ independent public uniform units $\gamma_j$. If $3\mid N$, condition each $\gamma_j\equiv-1\pmod 3$; this avoids an empty rejection set at 3. For each $(i,j)$ independently, choose a uniform unit $u$ subject to $u^2-\gamma_j$ being a unit, and a uniform $w\in E^\times$. Publish

$$a=k_i\frac{u^2+\gamma_j}{u^2-\gamma_j},\qquad W=(a+k_i)w^2\in E.$$

The message, pads, $u$ and $w$ are private. At a prime $p\ge5$ at most two of its $p-1$ possible units fail the condition on $u$; at 3 none fail. Acceptance is at least $1/4$ on the semiprime. The formulas give units $a\pm k_i$ and

$$ (a+k_i)(a-k_i)=\gamma_j\left(\frac{2k_i u}{u^2-\gamma_j}\right)^2. \tag{1}$$

If $\chi_r(\gamma_j)=-1$, the two sign predictions from the roots of $K_i\bmod r$ are opposite, for **every** $i$. Given the factors, compute a square root of $D$ modulo $r$ and reduce $W$ to either split component. Its sign is $\chi_r(a+k_i)$. Compute the two roots of $K_i\bmod r$ and select the one whose predicted sign agrees. Prime-field square-root algorithms run in randomized polynomial time; a good $\gamma_j$ is itself an available nonresidue. Subtract the recovered roots from $C\bmod r$ to get $x\bmod r$. The probability of having no good $j$ is $2^{-L}$, or zero when $r=3$. No input-dependent verification oracle is needed. For $2H\le r$, the residue distinguishes $[0,H)$ from $[H,2H)$.

For each unit $t$ and arbitrary $v$, the public transformation

$$ (\gamma_j,K_i,a,W,C)\longmapsto(\gamma_j,t^2K_i,ta,tW,tC+v) \tag{2}$$

has exactly the honest law for $tx+v$. On the private coins it sends $k_i$ to $tk_i$ and leaves $u,w$ unchanged, a bijection. Multiple transformations of one actual block do not supply independent blocks.

The same encoder can use a single base-ring value in place of $W$: publish $(a+k_i)D^e z^2$ for a fresh fair bit $e$ and fresh uniform $z\in R^\times$. At $r$ its sign is unchanged. At $\ell$ it is uniform on all units; the two possible $e$ give the two square classes. The split marginal is independent of $e$, so using the same bit in the two CRT components causes no cross-prime leak. This replacement also scales by $t$ in (2).

## How much the checksum leaks at the inert prime

Fix $K_i\bmod\ell$ and representatives $z_i$ of its root pairs $\{z_i,-z_i\}$. Condition even on the split-prime randomness, all shared selectors and all public data except $C$. The signs of $k_i\bmod\ell$ remain independent fair bits. For a change of sign of one pad, replace each of its private $u$ at $\ell$ by $\gamma_j/u$. This permutes the allowed units and negates $(u^2+\gamma_j)/(u^2-\gamma_j)$, so $a$ stays fixed. Given $a$ and the chosen sign, $W$ has the same inert square-subgroup law. These are local CRT changes; no sampler performs them. Thus the inert checksum is $x+\sum_i e_i z_i\pmod\ell$ with independent $e_i\in\{\pm1\}$.

Let $\nu_{\boldsymbol z}$ denote this signed-sum law at $x=0$. Its characteristic function at $j\ne0$ is $\prod_i\cos(2\pi j z_i/\ell)$. The original squares are independent uniform unit squares. Squaring a cosine removes the choice of representative, and averaging over a uniform nonzero root gives $(\ell-2)/(2(\ell-1))$. Parseval therefore gives the exact average

$$\mathbb E_{\boldsymbol z}\chi^2(\nu_{\boldsymbol z}\Vert U_\ell)
=(\ell-1)\left(\frac{\ell-2}{2(\ell-1)}\right)^m.$$

Averaging the conditional TV bound and using Cauchy–Schwarz gives

$$\eta=\tfrac12\sqrt{(\ell-1)((\ell-2)/(2(\ell-1)))^m}.$$

This bounds the distance of the **whole** transcript at each $x$ from the experiment that resamples just $C\bmod\ell$ uniformly and leaves $C\bmod r$ untouched. The latter is exactly $r$-periodic. It also equals the real experiment averaged over all lifts of $x\bmod r$. The bound averages over the public squares; it is not a worst-square-list assertion. Exact conditional uniformity is impossible with a fixed finite number of fair signs: $\ell$ does not divide $2^m$. Taking $m=\lceil\log_2 N\rceil+2\lambda$ gives $\eta\le 2^{-\lambda-1}$. With $L$ constant this takes $O(\log N+\lambda)$ tags. With $L=\lceil\log_2(1/\delta)\rceil$ the residue decoder fails with probability at most $\delta$ for every message.

## Using the prescribed quadratic-norm tags

One may instead attach independent, unchanged [quadratic additive tags](../claims/quadratic-additive-residue-labels.md) to each pad $k_i$: choose $b\in R^\times$, then $a$ conditional on $h_k=(a+k)^2-Db^2$ being a unit, and publish $(a,b,h_{k_i}w^2)$. At $r$, check the unit condition and predicted sign against each of the two candidate roots of $K_i$. The wrong root survives one fresh tag with probability $\rho=(r-3)^2/[2(r-1)(r-2)]<1/2$. Thus $\lceil\log_2(m/\delta)\rceil$ tags per pad make the chance of any ambiguity at most $\delta$. At $\ell$ even the shift rejection is independent of the pad; the same checksum bound applies. The affine map for this tag is $(K_i,a,b,Y,C)\mapsto(t^2K_i,ta,tb,Y,tC+v)$. Indeed $h_{tk_i}(ta,tb)=t^2h_{k_i}(a,b)$ and $w\mapsto w/t$ leaves $Y$ fixed. This version works at 3 and 5 without a special branch.

There is also an $O(mL)$ construction with the same norm-form tag and **correlated** $a,b$. For primes at least 7, draw shared $\Gamma_j\in E^\times$ uniformly. Draw private $U\in E^\times$ and form $Z=(U^2+\Gamma_j)/(U^2-\Gamma_j)=A+Bs$, rejecting a nonunit denominator or nonunit $B$. Set $a=k_i A$, $b=k_i B$. Now $h_{k_i}h_{-k_i}=k_i^4\operatorname{Nm}(\Gamma_j)\operatorname{Nm}(2U/(U^2-\Gamma_j))^2$. A shared selector has nonsquare norm at $r$ with probability $1/2$ because its two split coordinates are independent uniform units. One such selector orients every root. At $\ell$, $U\mapsto\Gamma_j/U$ negates $Z$ and keeps the allowed set, proving sign blindness. The same affine transformation leaves $Y$ fixed. For completeness, in each residue-field coordinate of size $q$ the denominator survives with probability at least $2/3$; conditional on this, $Z$ is uniform on at least $(q-3)/2$ points, since its value determines $U^2$. At the split prime this is at least two per coordinate, so the two independent coordinates differ with probability at least $1/2$. At the inert prime at most $\ell-2$ allowed values are scalars (neither $1$ nor $-1$ occurs), at most half the support. These are precisely the two tests for $B$ being a unit. Combined acceptance is at least $2/27$. When 3 or 5 divides $N$ the factors are public by trial division; one may draw ordinary norm tags until the two roots have different compatibility at $r$, with expected fewer than two proposals. Neither this correlated version nor the common-scalar version changes the distribution of the original fixed sampler by an argument about independence: they are different samplers.

## What the unmodified message tags reveal

Fix a square root $d$ of $D$ at $r$. Write $U=a+db$, $V=a-db$. A tag at message $x$ gives a uniform ordered pair of distinct vertices from $\mathbb F_r\setminus\{-x\}$, with edge sign $S=\chi_r(U+x)\chi_r(V+x)$. Given this triple the remaining mask coordinates carry no further dependence on $x$. Thus knowing the factors lets one test a *specified* candidate $x_0$; a wrong candidate survives $j$ edges with probability $\rho^j$. It does not give a procedure for finding $x_0$ among $H$ candidates. In particular, a random edge is not a programmable query to the function $t\mapsto\chi_r(t+x)$.

If the vertices are dropped, $\mathbb E S=-1/(r-2)$, independently of $x$: sampling two different elements without replacement from all the nonzero field elements gives total sign sum $-(r-1)$ over $(r-1)(r-2)$ ordered pairs. The full $Y$ marginal is likewise independent of $x$. If instead one drops $Y$, two distinct shifts have one-tag TV $2/(r-1)$, the cost of the two deleted-vertex conditions. For $j$ such tags the TV is at most $2j/(r-1)$, including after mixing over disjoint windows.

There is an information bound even with both vertices and the edge sign. Use as reference $Q$ uniform ordered distinct $(U,V)$ and an independent fair sign. The tag density at $x$ is $B=2r/(r-2)$ on its support and zero elsewhere. At different $x,y$ the overlap fraction, as seen under $x$, is exactly $\rho$. Indeed the ratio $(z+x)/(z+y)$ maps the common vertices bijectively to $\mathbb F_r\setminus\{0,1\}$. There are $(r-3)/2$ positive and $(r-1)/2$ negative ratios. Counting ordered distinct vertices of like sign gives $(r-3)^2/2$ compatible pairs. For $j$ independent tags from one common $x$, the diagonal inner product of the densities in $L^2(Q^j)$ is $B^j$ and every off-diagonal product is $(B\rho)^j$. For disjoint windows of size $H$, expanding the squared norm of the difference of the mixture densities gives $2(B^j-(B\rho)^j)/H$. Hence even an unbounded interval test has advantage at most

$$\min\{1,\sqrt{(B^j-(B\rho)^j)/(2H)}\}.$$

In particular $j\le(1-\kappa)\log_2 H$ is insufficient for constant advantage as $H\asymp r\to\infty$, for fixed $\kappa>0$. This bound says nothing against an efficient joint test on a sufficiently large logarithmic block.

A tempting scalar opening is $n=h\operatorname{Nm}(w)$, a root of $\operatorname{Nm}(Y)$. For $w=u+vs$ and $Y=Y_0+Y_1s$ one has $Y_0+n=2hu^2$ and $Y_0-n=2Dhv^2$. At $\ell$ at least one is nonzero; a factor-aware observer therefore learns $\chi_\ell(h)$, which varies with $x\bmod\ell$ at fixed $a,b$. This opening destroys the period. Multiplying $n$ by a fresh fair global sign fixes that leak, but conditional on $(a,b,Y,x)$ the opened value is then uniform on *all four* roots of $\operatorname{Nm}(Y)$. The two independent split-coordinate root signs of $w$ already randomize $n_r$; the extra sign randomizes the unique $n_\ell$ that a fixed $h_\ell,Y_\ell$ would otherwise determine. The randomized opening adds no information about $x$ given the transcript. It need not be publicly simulable from the transcript alone.

## A public test and a Fourier oracle are different resources

For either root-pad variant, let $F(t)$ be the acceptance probability of a proposed public window test on a **fresh encoding of known $t$**. Let $G(t)$ average $F$ across the $\ell$ lifts of $t\bmod r$. The inert estimate gives $\|F-G\|_\infty\le\eta$. If the observed window gap is $\epsilon>2\eta$ then $G$ has gap at least $\epsilon-2\eta$. At frequencies $jN/r$, $\widehat F=\widehat G$ exactly, since this averaging is the Fourier projection onto $r$-periodic functions. As in [the adjacent-window extraction proof](../claims/additive-window-fourier-factor-extraction.md), summing the geometric progression for an interval bounds the total absolute contrast weight by $(2r/H)(1+\log r)$, with no constant term. Some nonzero multiple of $N/r$ has coefficient at least $(\epsilon-2\eta)H/[2r(1+\log r)]$. The [cyclic heavy-coefficient learner](../papers/akavia-goldwasser-safra.md), using new encodings of its chosen inputs, lists this frequency; its gcd with $N$ gives a factor. At the dyadic scale $r/8\le H\le r/4$, the cost is polynomial in $\log N$ and $1/(\epsilon-2\eta)$. For the original fixed sampler take $\eta=0$.

Thus the root-pad window has both directions on the same semiprime: knowing the factors efficiently distinguishes it, and any efficient public test with an inverse-polynomial gap larger than the hiding error gives randomized factoring. There is no unconditional public window test here. This Fourier reduction learns the expectation of a supplied test; it does not extract the secret shift from Fourier measurements on the classical samples. The affine action on a single original message block does allow $(a,b,Y)\mapsto(ta-v,tb,Y)$ for the shift $tx+v$, but reusing that block preserves its randomness. In particular it is not coherent oracle access to arbitrary values of a fixed shifted Legendre function. The sign-prediction hypothesis in [the quartic conic result](../claims/quartic-conic-sign-prediction.md) supplies a predictor there; no such hypothesis follows from these records.

## Finite evidence

For $\ell=11$, exhaustive enumeration of the unordered root pairs and all sign choices in CPython 3.14.8 gave the following conditional-law averages. The final column compares the same public squares with $x$ and $x+1$ at that prime, illustrating why the finite checksum law is only approximately periodic.

| Pads | Mean $\chi^2$ to uniform | Mean TV to uniform | Mean TV to translate by one |
|---:|---:|---:|---:|
| 1 | $9/2$ | $9/11$ | $9/10$ |
| 2 | $81/40$ | $36/55$ | $73/100$ |
| 3 | $729/800$ | $112/275$ | $103/200$ |
| 4 | $6561/16000$ | $119/440$ | $3461/10000$ |

The [standalone finite control](../checks/additive_window_observables.py) reproduces the table and includes the edge intersections, both tag forms, and their affine seed maps at the two CRT places of $N=77,D=2$. Run `python3 checks/additive_window_observables.py`; the expected final line is `controls passed`. The table is a finite measurement, not the proof of the checksum estimate.
