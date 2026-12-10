# A short trace for two crossed rows, and the sign of its triple

I used two genuinely different ramified fields whose third biquadratic subfield is the fixed field $E=\mathbb Q(\sqrt{13})$. A Pell-weighted trace gives a third quadratic norm of $e_1e_2$ with both its cleared rational coordinate and its cleared square-root scale below $N$. The triple has positive square product $(e_1e_2)^2$. Its stored product root is $e_1e_2$ at **every** prime of $N$. A further rational change of the third element can match the sum of the first two real angles to any fixed polynomial precision, but gives the same root. The third element here is a constructed norm representation, not a third Gauss minimum.

## Two fields from the input

Take an odd nonsquare composite $N$, put $X=\sqrt N$, $n=\operatorname{bitlength}(N)$, and take $r$ as in the [selectable row](2026-12-07-selectable-reciprocal-rows.md). For the seed product $S$ use the first $\lfloor\sqrt n\rfloor$ primes $\ell\equiv1\pmod {13}$. The prime number theorem for this fixed progression puts the last one at $O(\sqrt n\log n)$, so trial division suffices and $S=X^{o(1)}$. Check $3,13$ and the seed primes against $N$ first. Quadratic reciprocity gives $(13/\ell)=1$. Find a root of $13z^2=1$ at each $\ell$ by trial, take $z=1\bmod3$, and CRT to an odd $0<z<6S$. Let $\mu$ be the least positive odd inverse of $N\bmod 3S$, and set

$$D=\mu N,\qquad D_1=D,\qquad D_2=13z^2D.$$

Check $z,\mu$ against $N$. Both radicands are $1\bmod 3S$. The second multiplier need not be the least inverse, but is still odd and $N^{o(1)}$. On the unit branch a prime of odd valuation in $N$ has odd valuation in both radicands and valuation zero in $13$. The first two fields are quadratic, distinct since $13$ is nonsquare, and their compositum is $E(\sqrt D)$.

Use one crossed reduction in each field, for example with no flipped seed prime in the first and all flipped in the second. In both deterministic shift scans start at the first allowed $m>\sqrt{D_i}+\lceil N^{5/32}\rceil$. Translating the starting class of the scan leaves the selectable-row sieve proof unchanged: each forbidden prime still removes at most two classes of the shift, with the same bound on their product's prime support. The scan adds at most $n^{O(1)}2r^2 S^2=X^{1/4+o(1)}$. Hence both offsets $\Delta_i=m-\sqrt{D_i}$ are $X^{5/16+o(1)}$, and the row integers tested against $N$ are still less than $N$ for large $N$. As in the selectable row one may interleave trial division for finite exceptions. Return only a verified proper gcd.

Write $d=rS=X^{1/8+o(1)}$. Absorb $z$ into the second radical coefficient in the [crossed rational lifts](2026-12-07-crossed-seeded-rows.md). On unit labels the output is

$$\xi_i=(A_i+B_i\sqrt{D'_i})/d,\quad (D'_1,D'_2)=(D,13D),\quad e_i=\operatorname{Nm}\xi_i,\quad w_i=A_i/d\pmod N.$$

In particular $0<|e_i|\le X^{1+o(1)}$. The embedding bounds there give $|A_i+B_i\sqrt{D'_i}|\ll d\Delta_i D_i^{-1/4}$ and $\max(|A_i|,|B_i|\sqrt{D'_i})\ll d D_i^{3/4}/\Delta_i$. With these synchronized offsets,

$$|A_i+B_i\sqrt{D'_i}|\le X^{-1/16+o(1)},\qquad |A_i|\le X^{21/16+o(1)},\qquad |B_i|\le X^{5/16+o(1)}.\tag{1}$$

Both $B_i$ are nonzero: otherwise the first bound would give $|e_i|<1$. Both $A_i$ are nonzero as well, by (1).

## The public quadratic trace

Write $j=\sqrt{13}$. Multiplying the first lift by the conjugate of the second and taking half the relative trace to $E$ gives, after clearing $d^2$,

$$Z=A_1A_2-DjB_1B_2.$$

In the embedding $j>0$, (1) gives $|Z|\le X^{5/4+o(1)}$: expand it as $A_2(A_1+B_1\sqrt D)-B_1\sqrt D(A_2+B_2\sqrt{13D})$. The other embedding can be much larger. To take the trace to $\mathbb Q$, choose $y+xj=(18+5j)^k$ of norm $s=-\operatorname{sgn}(e_1)$, with $k$ the first positive exponent of the required parity for which $x\ge X^{11/16}$. The base has norm $-1$, so $x\asymp X^{11/16}$ and $|xj-y|=1/(y+xj)$. Set

$$C=\tfrac12\operatorname{Tr}_{E/\mathbb Q}((x+yj/13)Z)=xA_1A_2-yD B_1B_2,\qquad H=xd^2.$$

Now $C=xZ+(xj-y)D B_1B_2$. Both terms are $O(X^{31/16+o(1)})$, since $|DB_1B_2|\le X^{42/16+o(1)}$. We also have $H\sqrt{|e_1e_2|}\le X^{31/16+o(1)}$. Thus their sum of absolute bounds is $o(N)$ **after** clearing denominators. Check $x$ against $N$; $x<N$ for large $N$.

The third twist comes from the identity

$$T=C^2-H^2e_1e_2=D\big[(xB_1A_2-yA_1B_2)^2-s B_2^2 d^2 e_1\big].$$

The choice of $s$ makes the bracket positive. Consequently $T=N\nu$ with $0<\nu\le N^{15/16+o(1)}<N$. Test $\gcd(\nu,N)$. On the unit branch $T$ is nonsquare since $N$ is nonsquare. Take $\xi_3=(C+\sqrt T)/H$, of signed norm $e_3=e_1e_2$. No label equality, square test or factorization of an auxiliary is used. The two row scans cost $n^{O(1)}$ bit operations; evaluating successive Pell powers takes $O(n)$ multiplications on $O(n)$-bit integers, and the trace and norm identity use a bounded number of such operations.

The signs agree at the second trace:

$$w_3=C/H=\frac{x A_1A_2-y\mu N B_1B_2}{x d^2}=w_1w_2\pmod N.$$ 

The archimedean cancellation comes from the term that vanishes at all the input primes. In fact any rational trace weight $a+bj$ with denominators and $a$ invertible at $N$ gives this same residue after division by $ad^2$. The square product's stored root is $w_1w_2w_3=e_1e_2\bmod N$, whose sign relative to $|e_1e_2|$ is global.

## A nonlinear change of the third angle

For $\theta(\xi)=\tfrac12\log|\xi_+/\xi_-|$, let $L=|\xi_{1,+}\xi_{2,+}/\xi_{3,+}|$. Since $e_3=e_1e_2$, shifting the third angle by $\log L$ would balance it exactly. The product $\xi_{1,+}\xi_{2,+}$ has degree four: all four basis coefficients in $1,j,\sqrt D,j\sqrt D$ are nonzero, so no nonidentity involution fixes it. A quadratic element of the same norm cannot attain that exact absolute embedding. This observation concerns element angles, not the chosen centers of reduction metrics.

One can attain any fixed polynomial precision by a separate rational conic parametrization. For an integer $m\ge0$ take the first power of two $a>8N^m\sqrt T(L+2+L^{-1})$, round $b$ to the nearest integer to $a(L-1)/(\sqrt T(L+1))$, and multiply $\xi_3$ by

$$u=(a+b\sqrt T)/(a-b\sqrt T).$$

Indeed $b\sqrt T/a$ misses $(L-1)/(L+1)$ by at most $\sqrt T/(2a)$, at most $O(N^{-m})$ times the distance to either endpoint $\pm1$. This gives $u_+>0$ and $|\log(u_+/L)|=O(N^{-m})$. The quantities $L,L^{-1}$ are $N^{O(1)}$ by the displayed coordinate bounds and the nonzero integral norms. The power-of-two selection and rounding require only comparisons of fixed-degree real algebraic numbers of $O_m(n)$-bit height. The bit cost remains polynomial for each fixed $m$. This extra rescaling need not preserve the sub-$N$ cleared height of the original trace.

The rational residue of $u$ is $(a^2+Tb^2)/(a^2-Tb^2)=1\bmod N$, because $N\mid T$ and $a$ is a unit. More generally, for any primitive pair $(a,b)$ the alternative $N\mid a$ gives residue $-1$: write $a=Nc$ and cancel $N$ to obtain $(Nc^2+\nu b^2)/(Nc^2-\nu b^2)$, with unit denominator. If $1<\gcd(a,N)<N$, that gcd already splits the input. Thus the conic reparametrization, even at the balanced real angle to the stated precision, contributes no mixed root after its input gcd checks. This is a failure of this trace construction; it says nothing about the norm of a third independently reduced ideal.