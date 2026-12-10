# A signed third bit on the even torus; what the quartic norm splits

For the **even** short logarithm in [the prefix theorem](../claims/native-prefix-lattice-completion.md), a fixed first discriminant $D_1=-2$ gives the signed logarithm modulo eight when $(2/N)=-1$. There is a public eighth-power witness on both coordinates of a suitable native tuple. This does not lengthen the prefix available for lattice completion up to sign: the two signs already cover the two residues $2,6\pmod8$ here. On $(2/N)=+1$ the first sign-independent choice beyond mod four remains unresolved. The quartic trace calculation below did produce divisors on unfiltered inputs, with a success bound that depends on the ordinary odd parts of $p\pm1,q\pm1$.

## The marked digit

Write $N=pq$, $p<q$, $s_r=(-1/r)$, $t=s_ps_q$, $E=(N-t)/2$, $u=(q-tp)/2$, and $h_r=v_2(r-s_r)\ge2$. Choose unit discriminants of Jacobi symbol $-t$. On a good pair their local signs are opposite at both primes. Set $\epsilon=(D_1/p)$ and $d=\epsilon u$. The first torus has local orders $p-\epsilon,q+t\epsilon$, and

$$E-d=(p-\epsilon)(q+t\epsilon)/2.$$

Exactly one order is divisible by four: the one at the prime $r$ with $(-D_1/r)=+1$. Its valuation is $h_r$, the other order has valuation one, so $v_2(E-d)=h_r$. For the second chart $v_2(E+d)=h_{N/r}$. This gives $u\equiv E\pmod4$ for every input. When $(2/N)=-1$, $D_1=-2$ is admissible and selects the unique $r$ with $(2/r)=+1$. Since $r\equiv\pm1\pmod8$,

$$d\equiv E\pmod8.$$

One can verify the residue directly from $N$, without a promised tuple. For each of the eight odd $x\bmod16$ take $y=Nx^{-1}\bmod16$. Evaluate $(-2/x)(y-tx)/2\bmod8$, using the ordinary Jacobi symbol (value one at $x=1$). All eight give $E\bmod8$ because $(-2/x)$ depends only on $x\bmod8$ and one of $x,y$ is $\pm1\bmod8$. At precision sixteen the corresponding check modulo 32 admits both $E$ and $E+8$: choose the prime class selected by 2 to be $1$ or $9\bmod16$. For any fixed higher dyadic modulus these choices can still be realized by primes in the chosen odd classes by Dirichlet. This limits the congruence check, not other algorithms using $N$.

This is a mark for the even half-sum **or** half-gap, not the Gaussian mark for an odd signed gap. When $(2/N)=+1$, both local $(2/r)$ agree and $u,E$ are multiples of four. The same valuation gives $u\equiv E\pmod8$ if 2 is square at both primes, and $u\equiv E+4\pmod8$ if it is nonsquare at both. No test for that case was obtained.

Here is a checkable certificate for $b=E\bmod8$ on the marked family. In the $D_1$ algebra choose a uniform unit $z$ with $J(h)=+1$, $h=z\bar z$, and put $w_1=z/\bar z$, $D_2=D_1h$. The norms are uniform units before the Jacobi rejection. Half the accepted $h$ are simultaneous nonsquares, exactly the good pairs. In the second chart choose $v_2$ in the norm-one group and use $w_2=v_2^2$. Set $G=(w_1,w_2)$ and $X=(w_1^E,w_2^{-E})$. Compute

$$R=(w_1^{(E-b)/8},\ v_2^{-(E+b)/4}),\qquad X=G^b R^8.$$

Both divisions are integral. This equality and the norm-one checks need no factors. On a good pair the first coordinate **excludes every other residue**: at the selected prime its torus has order divisible by eight and the quadratic torus sign of $w_1$ is $(h/r)=-1$. In that cyclic group $w_1$ has odd generator exponent, hence $w_1^{E-b'}$ is an eighth power only for $b'\equiv E\pmod8$. The equality alone does not certify that a sampled pair is good. For the native long-clock promise append eight independent first-chart elements, and use eight independent squares in the second chart, retaining their roots. At $q$ the two sampled groups have orders $q-\epsilon'$ and $(q+\epsilon')/2$ for some sign $\epsilon'$. Their lcm is at least $(q^2-1)/4$. The [prefix theorem's eight-sample bound](../claims/native-prefix-lattice-completion.md) applies to those cyclic groups; the constant loss in order preserves the clock bound. The certificate formula applies entrywise.

There is a limit to this particular check even with perfect power-membership tests. If the selected prime is $7$ or $9\pmod{16}$, its $h_r$ is three; the other prime has $h=2$. On a good pair the entire joint torus then has two-primary exponent eight, so its eighth- and sixteenth-power subgroups coincide. The sixteenth-power tests on $XG^{-b'}$ give identical answers at $b'$ and $b'+8$. Plain halving of $X_i$ also has a precise ambiguity: $w_i^{\pm E/2}/w_i^{d/2}$ is $1$ at the low-order prime and equals $w_{i,r}^{|T_i(r)|/2}\in\{\pm1\}$ at the high-order prime. Indeed $(\pm E-d)/2$ is, up to sign, the product of the two local orders divided by four. The trace square test $\operatorname{Tr}(w_i^{\pm E/2})^2=\operatorname{Tr}(X_i)+2$ passes in either case.

## The quartic norm and its actual gcd readout

In $R[T_1,T_2]$ with $R=\mathbb Z/N$, $T_i^2=D_i$, let $\theta$ negate both $T_i$. A norm-one $Y$ for $\theta$ with $Y^2=-1$ must satisfy $\theta Y=-Y$, hence $Y=aT_1+bT_2$. Its two equations are

$$D_1a^2+D_2b^2=-1,\qquad ab=0.$$

On a good pair exactly one of $-D_1,-D_2$ is square at each prime, and the choices reverse between primes. A solution of both equations therefore gives a proper gcd. Keeping only the first equation leaves the quartic norm $(D_1a^2-D_2b^2)^2$, whose square root is already in hand. Put $A=-D_2/D_1$ and $z'=a+b\sqrt A$. Its norm is $-1/D_1$. The actual scalar returned by the retained root is

$$S=\operatorname{Tr}(z'/\bar z')=-2(D_1a^2-D_2b^2),\quad S-2=4D_2b^2,\quad S+2=-4D_1a^2.$$

At unit endpoints the two Jacobi signs are the fixed chart signs. A further norm of $Y^2+1=2abT_1T_2$ from $R[T_1T_2]$ is $-4D_1D_2(ab)^2$. None of these signs measures the next native digit.

The program samples the regular equation without a general norm solver. Set $D_1=x,D_2=-1-x$ for a uniform residue $x$, rejecting unless both Jacobi signs are $-t$. The pair $(1,1)$ is a point. Take $z'=(1+\sqrt A)w/\bar w$ with $w$ a uniform unit of $R[\sqrt A]$. The ratios $w/\bar w$ are uniform on the norm-one group by the split and field cases, so $z'$ is uniform on its norm fiber. For an odd $K$ power the trace via $C_0=2,C_1=S,C_{2j}=C_j^2-2,C_{2j+1}=C_jC_{j+1}-S$. Return a proper $\gcd(C_K\pm2,N)$ if present.

On a good chart let $m_r=(r+s_r)/2$, which is odd. Locally the norm-one group has order $r+s_r$ because $(A/r)=-s_r$. The ratio $z'/\bar z'$ is uniform on one coset of squares: it equals $(-D_1/r)$ times a uniform element of the order-$m_r$ subgroup. Indeed the usual local torus character is the quadratic character of the representative's norm. The two signs are opposite. Write $f_r=\gcd(K,m_r)/m_r$. A hit at either prime suffices, including a hit at both, and the exact success probability of the trace gcd conditional on a good chart is

$$1-(1-f_p)(1-f_q).$$

For a uniform raw $x$ the good-chart probability is $(p-2+s_p)(q-2+s_q)/(8N)\ge2/49$ for $p,q\ge5$. At $r$ the number of $x$ with $((x/r),(-1-x/r))=(\epsilon,-\epsilon)$ is $(r-2+s_r)/4$ for either sign: the two individual character sums on $x\ne0,-1$ agree and the product sum is $-s_r$. There are two compatible global sign assignments. The product sum follows from the $r-1$ solutions of $(2x+1-2y)(2x+1+2y)=1$.

The eligible bad charts give a different but still elementary test. There $(A/r)=s_r$ and the orders are $r-s_r$, both divisible by four. At the prime with $(-D_1/r)=-1$ the ratio has full two-primary order, so no odd $K$ hits $\pm1$. At the other prime it is uniform among squares; the fraction hitting $\pm1$ is $4\gcd(K,r-s_r)/(r-s_r)$, since $K$ is odd and $-1$ is a square in this torus. Incidental gcds during chart and unit selection can only improve success. With $K$ the odd part of $\operatorname{lcm}(1,\ldots,B)$ the cost per raw trial is $O(B)$ modular operations after sieving, in expectation including unit rejection. If $m_r\mid K$ at either prime, $J$ independent trials fail with probability at most $(1-2/49)^J$. If every $r-1,r+1$ has an odd prime divisor $\ell>B$ of size at least $L$, the success probability per raw trial is at most $2/L+O(1/p+1/q)$, including incidental gcds. The trace readout is a $p\pm1$ stage-one splitter, not a shorter computation of a general factor-producing order.

## Unfiltered inputs and reproduction

[Standalone checker](../checks/native_even_quartic_trace.py), CPython 3.14.8. The no-argument run checked the signed residues, uniqueness of the good-chart eighth-power certificate, local halving signs, quartic norm and exact trace-hit counts, including bad charts. The first `--panel` run selected eight pairs by independent uniform odd 23-bit draws and primality rejection, excluding only equality. The splitter received only the product, used $B=4096$ and 48 raw charts, and checked every output by division. All successes came from the powered trace. These are finite results; the probability bounds above do not use them.

| $N$ | Splitter seed | Proper divisor or miss |
|---:|---:|---:|
| 24488554180249 | 7672891444156519689 | 5678957 |
| 45564486159217 | 719979346872289503 | 5609129 |
| 63393938559361 | 16199680718252541585 | 8190407 |
| 29099076313471 | 8995318679922421466 | 6243187 |
| 38899059942601 | 9128691814154243567 | 6211033 |
| 23656480542053 | 9644694537926243874 | 4624441 |
| 48922883416769 | 6670242545064864043 | 7624433 |
| 32841922969099 | 9850427386307857384 | miss |

Replay a row with `python3 checks/native_even_quartic_trace.py --split N seed`. On the missed input, `--digit 32841922969099 0` computed $b=6$ and verified both eighth-power equations with $D_2=27586425927739$. No order, factor or supplied logarithm entered that call. It did not certify the orientation of that numerical chart or supply a fourth bit.
