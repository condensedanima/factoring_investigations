# Estes–Adleman–Kompella–McCurley–Miller: exact norm equations over a quadratic coefficient ring

D. Estes, L. M. Adleman, K. Kompella, K. S. McCurley, G. L. Miller, [primary paper](https://www.cs.cmu.edu/~glmiller/Publications/EstesAKMM.pdf), [local PDF](estes-adleman-kompella-mccurley-miller-modular-conics.pdf). Problems I–IV, Theorems 1–3, PDF pp. 2–4.

Problem IV asks for $X,Y$ in $\mathbb Z[\sqrt d]/n$ solving $X^2-KY^2=M\bmod n$, assuming $\gcd(n,\operatorname{Nm}(KM))=1$. Theorems 1–3 on PDF p. 3 give successive polynomial-time reductions from IV to III to II to I. They remove the temporary rational multiplier in Problem III; the final target is exactly $M$. Page 4, remark 4, states existence for odd $n$ under the unit condition; even $n$ can fail. The preceding paragraphs connect the unconditional runtime of the base problem to the later [Adleman–Estes–McCurley paper](https://doi.org/10.1090/S0025-5718-1987-0866095-8).

One can therefore already solve a single norm over this quadratic coefficient ring. This is different from simultaneously prescribing $Xg(X)$ for a spanning set of distinct involutions of one common algebra. In [[spanning-relative-norm-parity]] the parity of dependencies controls whether the remaining kernel is a quadratic norm-one group or just the scalar square roots of one.
