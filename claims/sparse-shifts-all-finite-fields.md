---
id: sparse-shifts-all-finite-fields
title: Deterministic sparse polynomial shift equivalence over every explicit finite field
kind: theorem
status: proved
quantifier: "all finite fields in a supplied polynomial-basis presentation, all pairs of explicitly sparse multivariate polynomials with binary exponents"
assumes: []
depends_on: []
superseded_by: null
tags: [hidden-shift, finite-fields, sparse-polynomials, deterministic-algorithms]
---

Given $K=\mathbb F_p[z]/(P)$, with $p$ prime and $P$ monic irreducible of degree $e$, and two explicit sparse polynomials $f,g\in K[X_1,\ldots,X_n]$, one can compute the **entire set**
\[
\{a\in K^n:f(X+a)=g(X)\text{ as formal polynomials}\}
\]
as either empty or an offset and a basis of directions over $\mathbb F_p$. The algorithm is deterministic and its **bit** cost is polynomial in the input length, including $\log p$, $e$ and the binary lengths of the exponents. There is no restriction on $p$ relative to the degree. In particular $K$ need not be the prime field. Shifts outside the supplied field are not sought.

Bläser, Dutta, Dutta and Jindal [Theorems 1.2–1.3 and §5](https://arxiv.org/abs/2610.27168) give a sparse algorithm in characteristic zero or greater than the degree and ask about deterministic sparse shift equivalence for formal identities in small characteristic. This answers the **finite-field** version. Dvir, Oliveira and Shpilka [Theorem 1.6](https://arxiv.org/abs/1401.3714) treat randomized, degree-polynomial, extension-evaluable black boxes in characteristic zero or greater than the degree. Here the monomials are supplied. Neither a generic hidden-shift oracle nor point values on the base field suffice for this input model.

**Separate Frobenius digits without changing equality.** Combine duplicate terms and remove zero coefficients; handle a zero polynomial directly. Write $s,t$ for the two positive sparsities. For every exponent $\alpha_i$ write $\alpha_i=\sum_j b_{ij}p^j$ with $0\le b_{ij}<p$. Replace $X^\alpha$ by $\prod_{ij}Y_{ij}^{b_{ij}}$, obtaining $F,G$. At most $m=O(n\log(2+d))$ variables are needed for maximum total degree $d$. Positions absent on both sides may be omitted. Substitution $Y_{ij}\mapsto X_i^{p^j}$ is injective **on the span of digit monomials** (not on the whole polynomial algebra). Translating $Y_{ij}$ by a constant never increases its individual degree. Consequently
\[
 f(X+a)=g(X)\quad\Longleftrightarrow\quad F(Y+B(a))=G(Y),\qquad B(a)_{ij}=a_i^{p^j}.
\]
$B$ is $\mathbb F_p$-linear; its matrix in the supplied field basis can be computed by iterating Frobenius. We solve for $a$, not for unrelated shifts of the digit variables.

**A large digit forces its entire original coordinate to be stationary.** Suppose $F(Y+b)=G(Y)$ and $b_v\ne0$. Regard both sides as univariate in $Y_v=T$ over the rational function field in the remaining variables, after translating the other variables on the left. The exponents $E$ on the left are distinct integers in $[0,p)$, with $|E|\le s$; their coefficients remain nonzero. The right has at most $t$ exponents. For $u\in E$, apply $\prod_{j\in E\setminus\{u\}}((T+b_v)\partial_T-j)$. On the left it isolates a nonzero scalar multiple over the coefficient field of $(T+b_v)^u$, because the eigenvalues are distinct modulo $p$. Its $u+1$ coefficients are nonzero: $u<p$. On the right every original exponent $k$ can contribute only degrees $k,k-1,\ldots,k-(|E|-1)$. Hence $u+1\le st$. Reversing the shift proves the same bound for exponents in $G$. The Euler operator here is used only in the proof, not evaluated on the full input. This is the one-coordinate form of the sparse isolation argument, applied **after** digit separation.

If any digit of an exponent of $X_i$ on either side is $\ge st$, impose $a_i=0$: a nonzero field element has no zero Frobenius power. Group terms by their tuples of exponents on all such frozen original variables. Equality is independent between these coefficient blocks and the same $a$ must work in all of them. Treat missing blocks as zero. On active variables every remaining digit is $<st$. The total active degree in **each** block is at most $D=m(st-1)$, polynomial independently of $p$ and $d$. For absent original variables keep their unrestricted shift directions. The grouping does not require expanding any original exponent.

**Descending degree gives additive linear systems, even in characteristic two.** Treat the blocks $F,G$ as a polynomial vector. Write $T_h Q(Y)=Q(Y+B(h))$ on the active coordinates. Degree below means total degree in the active digit variables, componentwise. Put $H_k=\{h:\deg(T_hF-F)\le k\}$ in the unfrozen base-field shift domain and $C_k=\{a:\deg(T_aF-G)\le k\}$. Start with $H_D=C_D$ the whole domain. A nonempty $C_k$ is a coset $a_0+H_k$ by the translation law. For $h\in H_k$ put $L_k(h)=[T_hF-F]_k$, the homogeneous degree-$k$ part. Translation leaves the highest possible component of a degree-$\le k$ polynomial unchanged, so
\[
 L_k(h+h')=L_k(h)+L_k(h'),\qquad [T_{a_0+h}F-G]_k=[T_{a_0}F-G]_k+L_k(h).
\]
In particular $L_k$ is **prime-field** linear, not in general $K$-linear. Its kernel is $H_{k-1}$. Solve $L_k(h)=-[T_{a_0}F-G]_k$ over $\mathbb F_p$ in the current basis. An inconsistent system proves emptiness; otherwise update offset and kernel basis. After level $0$ the surviving coset is the answer. No basis for all monomials of degree $k$ is constructed.

**Exact, polynomial-size coefficient rows.** For one block and one level let $h_1,\ldots,h_r$ be the current basis, $r\le ne$. The residual, and the $r$ column polynomials, are sums of shifted input terms. Keep a list of $W=O((r+1)(s+t))$ product terms $c_\nu\prod_{j=1}^m (Y_j+b_{\nu j})^{u_{\nu j}}$, with a fixed linear output map that adds them with the signs for the residual and the columns. For each variable and $0\le v\le \max_\nu u_{\nu j}$ form the diagonal operator whose $\nu$th entry is $[Y_j^v](Y_j+b_{\nu j})^{u_{\nu j}}$; the exponents here are bounded by $st-1$. Compute the $K$-span of coefficient vectors for prefixes of variables and total degree $h\le k$. Initially the only vector is $(c_\nu)_\nu$ at degree zero. For the next variable take the span of the images of the previous degree-$h-v$ spaces under the degree-$v$ diagonal operators. This recurrence spans exactly the vectors of coefficients of individual prefix monomials, by linearity and induction. Store at most $W$ basis vectors per degree. At the last variable apply the output map to the degree-$k$ basis. These rows impose exactly the polynomial identity at level $k$: killing a spanning set is equivalent to killing every coefficient row. Expand each resulting $K$-valued linear equation in the fixed $\mathbb F_p$ basis and stack the blocks. The unknown combination of basis shifts has coefficients in $\mathbb F_p$ throughout. Work uses polynomially many ordinary field operations and row reductions on polynomial-size matrices. Standard arithmetic modulo $P$ has polynomial bit cost; building all digits, Frobenius shifts and (bounded) binomial coefficients has polynomial bit cost too. No PIT oracle, discrete logarithm, factorization or search of $K^n$ occurs.

**Relation to factoring.** This recovers a hidden additive symmetry from a representation on which formal translations act by bounded-degree differences after preprocessing. Shor's public label $x\mapsto u^x\bmod N$ is not given in this representation; its period uses ordinary integer addition, not vector addition over a known prime field. The algorithm does not factor an integer or simulate Shor on that input. Moreover $X^p-X$ and zero agree at every $x\in\mathbb F_p$ but are not even formally shift-equivalent. An extension of the algorithm to arbitrary opaque labels is not implicit.

[Standalone deterministic solver and finite controls](../checks/sparse_shift_finite_fields.py). The asymptotic result is the filtration and row-span argument, not the finite checks.
