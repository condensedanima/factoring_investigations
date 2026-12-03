# Van den Nest: Efficient classical simulations of quantum Fourier transforms and normalizer circuits over Abelian groups

Maarten Van den Nest, [arXiv:1201.4867](https://arxiv.org/abs/1201.4867), *Quantum Information & Computation* 13 (2013) · [PDF](van-den-nest.pdf).

Theorem 1: given $G=\prod_i\mathbb Z_{d_i}$, a polynomial-size normalizer circuit in standard encoding, and a standard encoding of a coset input state, one can sample its final standard-basis measurement efficiently classically. The input encoding includes **generators of the subgroup and its coset shift**, not merely an oracle that prepares the state. The gate set includes the group Fourier transform.

§5 compares this with hidden-subgroup algorithms. Having a fast Fourier transform on a known coset state does not supply a description of a hidden period. For a black-box formulation with a precisely identified group-decomposition oracle, see [Bermejo-Vega–Lin–Van den Nest](black-box-normalizers.md); for an alternative based on conditional measurement probabilities, see [Yoran–Short](yoran-short.md).
