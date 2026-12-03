# Keith Conrad: Gauss and Jacobi sums on finite fields and Z/mZ

[Author's notes](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf) · [PDF](conrad-gauss-jacobi.pdf).

Theorem 2.2 gives $|G(\chi)|=\sqrt r$ for a nontrivial multiplicative character of $\mathbb F_r$. Corollary 2.3 gives the square of the quadratic Gauss sum; Theorem 2.4 gives $G(\chi_1)G(\chi_2)=J(\chi_1,\chi_2)G(\chi_1\chi_2)$ when the product character is nontrivial. Corollary 2.5 gives the absolute value of the Jacobi sum when both characters and their product are nontrivial. Thus for a quartic character at a prime $r\equiv1\pmod4$, $J(\chi,\chi)$ is a Gaussian integer of norm $r$.

These are identities over the **prime field**. Using them to split the global intensity on an unfactored semiprime is an analysis, not a fast modular-sum evaluator. [[two-twist-gauss-split]] ([two-twist extraction](../claims/two-twist-gauss-split.md)) shows exactly what accuracy from a global evaluator would suffice.