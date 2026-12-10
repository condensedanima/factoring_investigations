---
id: squareclass-cover-dual-rails
title: A single guarded basis guess gives exact signed square tests in many rings
kind: lemma
status: proved
quantifier: "any polynomial list of units of finite etale algebras of polynomial total rank modulo an odd integer, with arbitrary prime valuations"
assumes: []
depends_on: []
superseded_by: null
tags: [squareclasses, perfect-zero-knowledge, disjunction, linear-algebra]
---

Given units $u_i\in E_i^\times$, put $G=\prod_i E_i^\times$ and embed each $u_i$ separately in its own coordinate, identity elsewhere. In $V=G/G^2$ write its class as $v_i$. Over an odd modulus $N$, each residue field contributes one dimension, irrespective of the multiplicity of its rational prime in $N$: the kernel of reduction on local units is an odd-order group. Thus $\dim V\le H=\lceil\log_2(2N)\rceil\sum_i\operatorname{rank}E_i$. No dimension is computed. Guess $k$ uniformly in $0,\ldots,H$ and select $k$ independent uniform group elements $b_1,\ldots,b_k$ (the word *independent* here refers to randomness, not linear independence). Elements of $G$ reduce uniformly in $V$.

Use the exact test $[v\notin\langle S\rangle]$ implemented by the two cosets $m^e\prod_{s\in S}s^{a_s}w^2$, where $m$ represents $v$ and the shares $a_s$ are uniform bits. A binding tag means true. The verifier's prechallenge $C$ is the OR of $[v_i\notin\langle B\rangle]$ over all $i$, with $B=(b_1,\ldots,b_k)$. An OR concatenates independent tags of the same bit, so it is one product-group coset. Include a response-side independence guard $I=\bigwedge_j[b_j\notin\langle B_{-j}\rangle]$. Empty AND is true. For the bit $[v_i\ne0]$, use the following two **positive** rails (a binding encoding denotes one):
\[
 R_{i,1}=[v_i\ne0],\qquad R_{i,0}=\bigwedge_{j=1}^k[b_j\notin\langle B_{-j},v_i\rangle].
\]
If $C$ hides and $I$ fires, $B$ is a basis of its span and contains all $v_i$ in that span. For each nonzero $v_i$, any nonzero coordinate $j$ makes the $j$th zero-rail conjunct false. For $v_i=0$ every such conjunct is true. Thus these are the two **exact complementary bits** for every admitted seed where they are needed. If $B$ is dependent, $I$ cannot fire; if some $v_i$ is outside its span, $C$ binds instead. This includes $k=0$, dependent and duplicate basis vectors, and elements nonsquare only at an even-exponent prime. Nothing takes a Jacobi sign over that prime's multiplicity.

On an honest setup, conditional on *any* prior list, $k=\dim V$ with probability $1/(H+1)$. Given this event, $B$ is a basis with probability $\prod_{j=1}^{k}(1-2^{-j})>1/4$, including $k=0$. There is only **one dimension guess**, not one per test, so the joint success is inverse polynomial. Squareclass spans, and representatives of all needed openings on hiding tags, can be found knowing the factors by solving binary linear systems of residue signs and taking square roots in the local étale algebras (finite-field algorithms followed by lifting). A specific hiding translation may be fixed per instance and used with carries to switch the uniform bit and unit opening spaces bijectively. Public parties use group multiplication, uniform unit masks, and public unit tests but do not compute squareclasses.

The two modes are used by [[mixed-square-prechallenge-pzk]]; neither rail pair is asserted to be complementary unconditionally on bad bases. [Finite basis, collision and repeated-prime checks](../checks/squareclass_cover.py).
