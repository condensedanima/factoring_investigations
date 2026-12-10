# Short CRT-polynomial list decoding

[checks/short_log_crt_list.py](../checks/short_log_crt_list.py) implements
`recover(bound, coordinates, degree)`. It receives no target integer and does
no integer factorization. `coordinates` is an iterable of `(p, residues)`
pairs, where `p` is a distinct prime and `residues` is any iterable of
residue integers, possibly empty. Residues are reduced modulo `p`; duplicate
classes (and duplicate primes) are merged. The return value is the sorted list
of every integer root of the constructed short polynomial in
`[-bound, bound]`, for `bound >= 0`. Negative `bound` is rejected.

`short_polynomial(bound, coordinates, degree)` returns the coefficients in
increasing degree together with the exact index, modulus, triangular basis,
scaled LLL rows and column scales. `congruence_lattice(coordinates, degree)`
returns the unscaled triangular basis, its exact index and the modulus without
running LLL. `sufficient(bound, coordinates, degree)` is the public exact
certificate. `integer_roots(coeffs, radius)` is the exact root lister; it
rejects the zero polynomial.

## Lattice and index

For a prime `p` with `s` distinct listed classes, impose

$$H(r)\equiv 0\pmod p\qquad\text{for every listed }r.$$

The evaluation functionals at distinct classes are independent until the
space of degree-`< (degree+1)` polynomials is exhausted. Each new independent
condition multiplies the lattice index by `p`; after `min(s, degree+1)`
conditions the lattice is `p Z[X]/(X^{degree+1})`. Hence the exact index of

$$L=\{H:\deg H\le d,\ H(r)\equiv0\pmod p\ \forall (p,r)\}$$

is

$$\prod_p p^{\min(s_p,d+1)}.$$

Empty lists impose nothing and contribute neither an index factor nor a
factor to the modulus `P`.

The code builds `L` directly in a lower-triangular basis. Rows are supported
on degrees at most their index. For a new class `r`, evaluation at `r` picks
the first row with nonzero value; that row is multiplied by `p` and every
higher row is adjusted by a centered multiple of the pivot row. This preserves
triangularity, multiplies the determinant by exactly `p`, and makes every row
vanish at every listed class. The determinant (product of the diagonal) is
checked against the index formula inside the constructor. No factoring of any
integer occurs.

## Scaling, LLL and the certificate

Coefficient `k` is scaled by `bound**k` (with `bound = 0` handled as scale
one at the origin). Let `n=d+1`, let `I` be the exact index, and put

$$D=I\cdot\max(\text{bound},1)^{n(n-1)/2}.$$

This is the determinant of the scaled lattice. fpylll's proved LLL is run
with `delta=0.99`, `eta=0.51` and enough MPFR precision. The [proved-mode guarantee](https://github.com/fplll/fplll#options-for-lll-reduction) is `delta'=0.98`, `eta'=0.52`. The squared Gram–Schmidt ratios are at least `0.98 - 0.52^2 = 0.7096`, greater than both `1/2` (used in the masked-sampler theorem) and `489/1000` (used in this looser exact certificate). The certificate consequently uses

$$\|v\|_2\le (1000/489)^{(n-1)/4}D^{1/n}.$$

For the unscaled first row `H`, Cauchy--Schwarz gives, at every
`|u| <= bound`,

$$|H(u)|\le\sum_k |c_k|\,|u|^k\le\sqrt n\,\|v\|_2.$$

If the hidden `u` lies in every nonempty list, then for each such prime
`H(u) = 0 (mod p)`, so `P | H(u)`. Therefore

$$P>\sqrt n\,(1000/489)^{(n-1)/4}D^{1/n}
\quad\Longrightarrow\quad H(u)=0.$$

`sufficient` tests the fourth power of this inequality with integers only:

$$489^{n(n-1)}P^{4n}>1000^{n(n-1)}n^{2n}D^4.$$

The condition uses only `bound`, `coordinates` and `degree`. It is sufficient,
not necessary; failure does not imply that a particular `u` is missed.

## Root listing

`integer_roots` evaluates the polynomial and all its derivatives exactly at
integer points and uses Budan--Fourier variation on `[0, bound]`; the negative
side is handled by the sign-reversed polynomial. It bisects only intervals
whose variation drops, checks the integer endpoint separately, and never
factors a coefficient. It returns all integer roots in the closed interval,
including repeated roots counted once and endpoint roots.

## Finite checks

Run `python3 checks/short_log_crt_list.py --check` (CPython 3.14.8, fpylll
0.6.4, SymPy in the check only). The final run printed:

```
root listing: 1500 dense polynomials and endpoint/repeated/negative cases
lattice: 180 small coordinate sets, 152 certified bound cases
recovery: exact CRT singleton: |u|~2^70, 3 primes; decoy list: 4 primes,
  16 naive CRT combinations, u recovered and sampled graph values reproduced;
  midpoint 32 bits recovered and N factored; negative |u|~2^75, recovered and
  sampled graph values reproduced
controls: missing and noisy targets absent; negative target recovered;
  empty-list controls passed
ALL PASS
```

The lattice check enumerates small primes, degrees, list sizes (including
sizes above the dimension), empty lists and several bounds. On each case it
verifies:

- every triangular row vanishes at every listed class modulo each prime;
- the diagonal determinant equals the formula and an independently computed
  modular evaluation rank (`p**rank` per prime);
- all rows of the proved-LLL output unscale to integers, remain in the
  congruence lattice, and have determinant `I * 3^{n(n-1)/2}` by exact
  Bareiss elimination;
- for every certified small bound and every consistent `u` in the interval,
  `u` occurs in `recover`.

The root-listing check compares 1500 random dense polynomials against brute
force and includes zero, repeated, endpoint, negative and noninteger roots.
The recovery checks use singleton exact-CRT data, then decoy lists (16 naive
CRT combinations for four primes), a negative short logarithm, and a genuine
midpoint `(p+q)/2` whose recovered value gives the factorization of `N`.
Controls remove the true class from one list (missing), replace it by a wrong
class (noisy), and use all-empty lists. Missing and noisy inputs are
inconsistent and the true value is absent from the returned roots in the
tested instances; empty lists certify nothing and return no candidates. The
negative target is recovered and reproduced random values of
`F(a,b)=g^a x^b mod N`.

The check uses generated ground truth only to verify a recovered value; the
recovery call itself receives only `bound`, `coordinates` and `degree`.
