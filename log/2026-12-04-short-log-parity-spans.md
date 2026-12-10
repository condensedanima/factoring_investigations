# Short-log parity spans: a full-rank odd orbit

For $N=311\cdot419$ and $h=3^2$, the two affine spaces in [(3)](2026-12-04-adaptive-shift-observable.md) are disjoint at **every unit anchor**, but neither contains a single untrained orbit point. This uses the specified quadratic features and training length without scaling. A second experiment uses an active bit and bucket of (4) at 79 bits, with fewer features. There the only held-out hits at one-third dimension were literal repeats of the measured bit vector, in both the arithmetic and shuffled runs.

## Exact coordinates, all anchors at one base

Here $n=17$, $m=306$, $D=46{,}971$, $L=15{,}657$. The order of $h=9$ is $R=32{,}395=5\cdot11\cdot19\cdot31$: the script checks $h^R=1$ and $h^{R/f}\ne1$ for every prime $f\mid R$. Thus $H=\langle h\rangle$ is the entire subgroup of squares. For each orbit we formed the binary matrix with columns $(1,\Phi_h(sh^t))$, $0\le t<R$. The $(j,k)$ bit is bit $n-1-k$ (least significant bit numbered zero) of $\lfloor 2^n[h^jy]_N/N\rfloor$. Each quadratic row is the bitwise AND of the two raw rows. Packed GF(2) elimination gave:

| Anchor $s$ | Columns | Rank |
|---:|---:|---:|
| 1 | 32,395 | 32,395 |
| 2 | 32,395 | 32,395 |

Changing the anchor within a coset permutes columns. Negating it complements every interval bit: on units the fractional parts are neither zero nor $1/2$. Complementing the raw bits acts invertibly on the homogeneous quadratic features since $(1+x_i)(1+x_j)=1+x_i+x_j+x_ix_j$. Both primes are $3\bmod4$, and $(2/N)=-1$ (Jacobi). Hence $H,-H,2H,-2H$ are the four unit cosets, all of full column rank.

Full rank excludes each column even from the linear span of **all** other homogeneous columns. Equivalently, for each point there exists a degree-at-most-two polynomial in the raw bits which singles it out on its orbit. In particular each parity training span has affine dimension $L-1$, the two spans are disjoint, and each untrained point escapes both. The complete held interval $[31{,}314,32{,}395)$ per unit anchor gives:

| Shift parity | Neither | Both | Correct only | Wrong only |
|---|---:|---:|---:|---:|
| Even | 541 | 0 | 0 | 0 |
| Odd | 540 | 0 | 0 | 0 |

These counts follow from the two ranks, not from a sample of anchors. An even endpoint $T=R-1$ drops just the last even miss. The 729 nonunit anchors do not offer fresh labels: their orbits have odd length at most 209, including length one at zero. Each parity training set covers its anchor's whole orbit, so (3) scores zero there.

This also determines the calibration for arbitrary $T$. On a unit anchor and one period, $J_h(s,h^ts)=(-1)^t$ for $t<2L$ and zero afterwards. Since $R$ is odd, the signed contributions from successive periods have opposite signs. With uniform $s\bmod N$,

$$|C_h(1;1/2)|\le \frac{129{,}580}{130{,}309}\frac{2L}{T}.$$

For $2L\le T\le R$ equality holds: every bit of the bias comes from training. This is a finite failure of persistence despite disjointness. The gap parameter in the ordinary-unit reduction is $d=(311+419-2)/2=364$, so its actual bucket cannot satisfy $U>2L$ at this modulus.

## Active bucket, scaled measurement

Take the safe primes $p=549755815199$, $q=1030792152539$, $n=79$. With $\eta=1/79$ and $i=1$, the prescribed scale is $S=2^{39}$, $B=2^{26}$, $U=2^{25}$, $T=2^{35}$. Full (3) has $m=6{,}320$, $D=19{,}974{,}360$, $L=6{,}658{,}120$; hence this bit is active. We kept only $j\in\{0,1,32,2^{78}\}$ and $k\in\{0,26,52,78\}$, giving 16 bits and 136 linear-plus-quadratic coordinates. We trained $L'=45$ points per parity and compared $L'=136,152$ on the same displacements.

For each of three seeded unit bases, $h=g^2$ has certified odd order $(p-1)(q-1)/4>4T$. We used anchor 1 and one draw from all residues per base; each drawn anchor was a unit. At each anchor we used the same 256 distinct even shifts from $[2L,T)$ and their odd successors, where $L$ is the **full** training length. No work label or shifted view $t+j$ used for training reappears in testing. The shuffle permutes the arithmetic labels on the union of queried positions modulo the order. The same position always receives the same permuted label, including when neighboring held shifts share a view.

Each tuple below is **(neither, both, correct only, wrong only)**. The signed numerator is correct only minus wrong only; its denominator is 3,072. These are counts, not independent trials over 3,072 bases.

| $L'$ | Labels | Even | Odd | Signed numerator |
|---:|---|---|---|---:|
| 45 | Arithmetic | (1534, 0, 1, 1) | (1533, 0, 2, 1) | 1 |
| 45 | Shuffle | (1535, 0, 0, 1) | (1533, 0, 1, 2) | −2 |
| 136 | Arithmetic | (693, 189, 286, 368) | (692, 172, 370, 302) | −14 |
| 136 | Shuffle | (671, 176, 335, 354) | (716, 183, 335, 302) | 14 |
| 152 | Both runs | (0, 1536, 0, 0) | (0, 1536, 0, 0) | 0 |

At $L'=45$ every training span had rank 44. All five arithmetic hits were copies of training **features** (three from the correct class, two from the wrong one), despite distinct underlying residues. The four shuffled hits were copies as well. The six arithmetic anchor numerators were $1,0,2,-1,-1,0$, each over 512. At $L'=152$ every affine rank was 136: the two classes both filled the ambient space. At the intermediate length neither effect was complete; individual signed numerators are in the raw output.

## Positive control: parity is available but the span misses

On the same 79-bit modulus, $h=2$ has even order and $(2/N)=-1$. At anchor 1 the publicly computed bit $c(y)=(1-(y/N))/2$ equals $t\bmod2$ on $y=2^t$. Using $c$ alone with one training point per class gave 256 correct-only hits of each parity, no errors or ties. Using the 16-bit quadratic features at $L'=45$ gave 512 misses. **Appending the exact parity bit and all its cross-products still gave 512 misses.**

Within a parity class, $c$ is constant, so $c$ and $cx_i$ are affine functions of the original features. The enlarged lift restricted to that class is their graph and projects back bijectively; correct-class membership cannot change. The opposite-class span cannot hit because its $c$ coordinate differs. At $L'=136$ the tagged lift gave 34 correct-only hits on even shifts, 64 on odd shifts, and missed the rest. At $L'=152$ the raw spans hit both on all 512; the tagged spans hit only the correct class on all 512. The code checks the membership equivalence point by point. This separates having one valid parity equation from satisfying *all* affine equations fitted to the correct training set. The Jacobi bit itself does not alternate for the odd-order squares.

Neither experiment refutes (4): the unscaled calculation concerns one base at a small, inactive bucket; the active-bucket run changes the feature map and training length. Both use ordinary units. The [two-torus order theorem](../claims/two-element-torus-gap-logarithm.md) certifies a long period for a different action; it gives no rank transfer in either direction.

[Runnable check](../checks/short_log_parity_spans.py) · [Exact output, bases, anchor and permutation seeds, ranks and counts](../checks/short_log_parity_spans.json). Run `python3 checks/short_log_parity_spans.py`; `--case toy` and `--case scale` select the cases. CPython 3.14.8, NumPy 2.5.4, SageMath 10.10, M4RI 20260122; the scaled case uses only Python and the adjacent Jacobi routine. The factors certify periods and the bucket for this check only.
