#!/usr/bin/env python3
"""Finite arithmetic check for the public-divisor AKS identity stage.

Run: python3 checks/public_divisor_aks.py

The object checked is the finite evaluation described in
log/2026-12-09-general-pzk-isolation.md (``No public count when all exponents
are odd''): for a public N, a public divisor x | N and a public r, precompute

    (X + a)^(2^j) mod (N, X^r - 1)

by sequential squaring without using x.  For a candidate x, select the powers
whose indices are set in the binary expansion of x, multiply their coefficient
vectors at once by Kronecker packing into integers, unpack, fold modulo
X^r - 1, reduce modulo N and then modulo x, and compare with an independent
grade-school polynomial exponentiation modulo (x, X^r - 1).  Direct paths do
not use the packed circuit.

The congruence is step 5 of Algorithm 4, with the small-factor screening of
steps 1 and 3 and the order bound of Lemma 4.3 in Agrawal, Kayal and Saxena,
"PRIMES is in P", Ann. of Math. 160 (2004), 781-793.  Their order-modulus
search is deliberately not run here.

Fixture: N = 2^4 * 3^2 * 5 * 7 * 11 = 55440.  A deterministic public trial
division stage strips every prime up to PUBLIC_CUTOFF = 512; since
N <= 512^2, complete trial division classifies every divisor.  No search for an
AKS order modulus q is run, and the small r,a values are test parameters, not
AKS-selected ones.  Thus the congruences below are finite evaluations of an
expensive identity: passing or failing them on this fixture is not a primality
proof.  Primality statements for the fixture come only from the deterministic
small-factor stage.

Expected last line: ALL PASS
"""

from math import comb, gcd, isqrt
from platform import python_version
from time import perf_counter

FIXTURE_N = 2**4 * 3**2 * 5 * 7 * 11
PUBLIC_CUTOFF = 512
SMALL_RS = (2, 3, 4, 5, 6, 7, 8, 9, 10, 11)
SMALL_AS = (1, 2, 3, 4)


def byte_width(bound):
    """Bytes needed to hold a nonnegative integer below or equal to bound."""
    assert bound > 0
    return (bound.bit_length() + 7) // 8


def pack_coeffs(coeffs, width):
    """Kronecker substitution: byte-aligned digits as one integer."""
    return int.from_bytes(
        b"".join(c.to_bytes(width, "little") for c in coeffs), "little"
    )


def unpack_coeffs(packed, width, count):
    """Inverse of pack_coeffs, returning exactly count digits."""
    raw = memoryview(packed.to_bytes(count * width, "little"))
    return [
        int.from_bytes(raw[i : i + width], "little")
        for i in range(0, count * width, width)
    ]


def poly_mul_direct(f, g, modulus, r):
    """Grade-school product in (Z/modulus)[X]/(X^r - 1)."""
    out = [0] * r
    for i, fi in enumerate(f):
        if fi:
            for j, gj in enumerate(g):
                if gj:
                    out[(i + j) % r] = (out[(i + j) % r] + fi * gj) % modulus
    return out


def poly_pow_direct(base, exponent, modulus, r):
    """Binary exponentiation with plain coefficient arithmetic."""
    result = [0] * r
    result[0] = 1 % modulus
    power = ([c % modulus for c in base] + [0] * r)[:r]
    while exponent:
        if exponent & 1:
            result = poly_mul_direct(result, power, modulus, r)
        exponent >>= 1
        if exponent:
            power = poly_mul_direct(power, power, modulus, r)
    return result


def poly_mul_packed(f, g, modulus, r):
    """One polynomial product via carry-free Kronecker packing."""
    assert len(f) == r and len(g) == r
    # Every convolution coefficient is bounded by min(len f, len g) times the
    # largest product of coefficients, so this width prevents carries.
    width = byte_width(min(len(f), len(g)) * (modulus - 1) ** 2)
    conv_len = len(f) + len(g) - 1
    conv = unpack_coeffs(
        pack_coeffs(f, width) * pack_coeffs(g, width), width, conv_len
    )
    out = [0] * r
    for i, c in enumerate(conv):
        out[i % r] = (out[i % r] + c) % modulus
    return out


def precompute_powers(n, r, a, bits):
    """Return (X+a)^(2^j) mod (n, X^r-1), j=0..bits-1, without candidate x."""
    assert n >= 2 and r >= 2 and bits >= 1
    power = [a % n, 1 % n] + [0] * (r - 2)
    powers = [power]
    for _ in range(1, bits):
        powers.append(poly_mul_packed(powers[-1], powers[-1], n, r))
    return powers


def bit_selected_product(powers, x, n, r):
    """Multiply the powers selected by the bits of x, all at once.

    Returns the polynomial reduced modulo (n, X^r-1) and the raw folded
    coefficients before the final reduction modulo n.  The latter exposes the
    nontrivial and singular coefficient reductions modulo x.
    """
    assert 1 <= x < (1 << len(powers))
    selected = [p for j, p in enumerate(powers) if (x >> j) & 1]
    assert selected
    count = len(selected)
    # Coefficients of each factor lie below n.  A coefficient of the product
    # is a sum of at most r^count ordered products of count coefficients, so
    # this bound makes every convolution digit fit in one packed digit.
    width = byte_width((r * (n - 1)) ** count)
    packed = 1
    for factor in selected:
        packed *= pack_coeffs(factor, width)
    conv_len = count * (r - 1) + 1
    conv = unpack_coeffs(packed, width, conv_len)
    folded = [0] * r
    for i, c in enumerate(conv):
        folded[i % r] += c
    return [c % n for c in folded], folded


def rhs_polynomial(x, r, a):
    """X^(x mod r) + a in (Z/x)[X]/(X^r - 1)."""
    out = [0] * r
    e = x % r
    out[e] = (out[e] + 1) % x
    out[0] = (out[0] + a) % x
    return out


def iroot(n, k):
    """Floor of the k-th root of n, by integer binary search."""
    if k == 1:
        return n
    if k == 2:
        return isqrt(n)
    lo, hi = 1, 1 << ((n.bit_length() + k - 1) // k)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid**k <= n:
            lo = mid
        else:
            hi = mid - 1
    return lo


def perfect_power(x):
    """Return (base, exponent) for a nontrivial perfect power, else None."""
    for exponent in range(x.bit_length(), 1, -1):
        base = iroot(x, exponent)
        if base >= 2 and base**exponent == x:
            return base, exponent
    return None


def public_small_factor_stage(n, cutoff):
    """Deterministic trial division through a public cutoff."""
    assert n >= 2 and cutoff >= 2
    factors = {}
    rest = n
    for p in range(2, cutoff + 1):
        if rest % p == 0:
            exponent = 0
            while rest % p == 0:
                rest //= p
                exponent += 1
            factors[p] = exponent
        if rest == 1:
            break
    return factors, rest


def classify_public_small(x, cutoff):
    """Classify x by complete trial division, safe when sqrt(x) <= cutoff."""
    assert 2 <= x <= cutoff * cutoff
    root = perfect_power(x)
    if root is not None:
        return "perfect_power", root
    d = 2
    while d * d <= x:
        if x % d == 0:
            return "composite", (d, x // d)
        d += 1
    return "prime", None


def divisors_from_factors(factors):
    out = [1]
    for p, exponent in sorted(factors.items()):
        out = [d * p**k for d in out for k in range(exponent + 1)]
    return sorted(out)


def check_small_factor_stage():
    factors, cofactor = public_small_factor_stage(FIXTURE_N, PUBLIC_CUTOFF)
    assert factors == {2: 4, 3: 2, 5: 1, 7: 1, 11: 1}
    assert cofactor == 1
    assert FIXTURE_N <= PUBLIC_CUTOFF * PUBLIC_CUTOFF
    divisors = divisors_from_factors(factors)
    assert divisors[0] == 1 and divisors[-1] == FIXTURE_N
    assert len(divisors) == 120

    kinds = {
        x: classify_public_small(x, PUBLIC_CUTOFF) for x in divisors if x >= 2
    }
    primes = [x for x in divisors if x >= 2 and kinds[x][0] == "prime"]
    perfect = [x for x in divisors if x >= 2 and kinds[x][0] == "perfect_power"]
    composites = [x for x in divisors if x >= 2 and kinds[x][0] == "composite"]
    assert primes == [2, 3, 5, 7, 11]
    assert perfect == [4, 8, 9, 16, 36, 144]
    assert len(composites) == 108
    assert len(primes) + len(perfect) + len(composites) == 119
    assert kinds[4] == ("perfect_power", (2, 2))
    assert kinds[36] == ("perfect_power", (6, 2))
    assert kinds[6][0] == "composite"
    print(
        f"N = {FIXTURE_N} = 2^4 * 3^2 * 5 * 7 * 11; "
        f"public cutoff {PUBLIC_CUTOFF}; cofactor after trial stage {cofactor}"
    )
    print(
        f"{len(divisors) - 1} nontrivial divisors: {len(primes)} primes, "
        f"{len(perfect)} perfect powers, {len(composites)} other composites"
    )
    print(
        "prime/composite/perfect-power labels above come from complete trial "
        "division through sqrt(x), not from the finite AKS congruences"
    )
    return divisors, primes, perfect, composites


def check_precompute():
    bits = FIXTURE_N.bit_length()
    checks = 0
    for r in SMALL_RS:
        for a in SMALL_AS:
            powers = precompute_powers(FIXTURE_N, r, a, bits)
            assert len(powers) == bits
            direct = [a % FIXTURE_N, 1 % FIXTURE_N] + [0] * (r - 2)
            for j, power in enumerate(powers):
                assert power == direct, (r, a, j)
                direct = poly_mul_direct(direct, direct, FIXTURE_N, r)
                checks += 1
    print(
        f"precompute: {checks} powers from {len(SMALL_RS) * len(SMALL_AS)} "
        f"(r,a) pairs match sequential direct squaring modulo (N, X^r-1)"
    )


def check_direct_small_expansion():
    # Independent binomial expansion for small exponents: no repeated squaring
    # and no packed multiplication is involved.
    checks = 0
    for x in (2, 3, 4, 5, 6, 8, 9, 12):
        for r in (2, 3, 5, 7):
            for a in (1, 2, 3):
                exact = [comb(x, k) * a ** (x - k) for k in range(x + 1)]
                folded = [0] * r
                for k, c in enumerate(exact):
                    folded[k % r] += c
                expected = [c % x for c in folded]
                assert poly_pow_direct([a, 1], x, x, r) == expected
                checks += 1
    print(
        f"direct reference: {checks} small binomial expansions agree with the "
        "grade-school direct polynomial exponentiation"
    )


def check_identity_sweep(divisors, primes, perfect, composites):
    bits = FIXTURE_N.bit_length()
    passes = {}
    stats = {"mod_n": 0, "mod_x": 0, "singular_zero": 0, "singular_nonunit": 0}
    evaluations = 0
    for r in SMALL_RS:
        for a in SMALL_AS:
            powers = precompute_powers(FIXTURE_N, r, a, bits)
            for x in divisors:
                if x < 2:
                    continue
                assert FIXTURE_N % x == 0
                fast, folded = bit_selected_product(powers, x, FIXTURE_N, r)
                direct_n = poly_pow_direct([a, 1], x, FIXTURE_N, r)
                assert fast == direct_n, (x, r, a, "mod N")
                assert [c % x for c in fast] == [c % x for c in folded]
                fast_x = [c % x for c in fast]
                direct_x = poly_pow_direct([a, 1], x, x, r)
                assert [c % x for c in direct_n] == direct_x, (x, r, a, "reduction")
                assert fast_x == direct_x, (x, r, a, "mod x")
                passes[x, r, a] = fast_x == rhs_polynomial(x, r, a)
                evaluations += 1
                for c in folded:
                    remainder = c % x
                    if c >= FIXTURE_N:
                        stats["mod_n"] += 1
                    if c >= x:
                        stats["mod_x"] += 1
                    if c and remainder == 0:
                        stats["singular_zero"] += 1
                    if remainder and gcd(remainder, x) > 1:
                        stats["singular_nonunit"] += 1

    assert stats["mod_n"] > 0 and stats["mod_x"] > 0
    assert stats["singular_zero"] > 0 and stats["singular_nonunit"] > 0

    all_pairs_pass = [
        x
        for x in divisors
        if x >= 2
        and all(passes[x, r, a] for r in SMALL_RS for a in SMALL_AS)
    ]
    assert all_pairs_pass == primes
    for x in composites:
        assert not all(
            passes[x, r, a] for r in SMALL_RS for a in SMALL_AS
        ), f"composite {x} passed every finite test"
    perfect_passes = {
        x: sum(passes[x, r, a] for r in SMALL_RS for a in SMALL_AS)
        for x in perfect
    }
    print(
        f"identity sweep: {evaluations} (x,r,a) evaluations; the packed "
        f"Kronecker product equals the direct polynomial power modulo N and x"
    )
    print(
        f"  primes pass every tested (r,a): {primes}; only these divisors pass "
        f"all {len(SMALL_RS) * len(SMALL_AS)} tested parameter pairs"
    )
    print(
        f"  every non-perfect-power composite fails at least one tested pair "
        f"({len(composites)}/{len(composites)})"
    )
    print(
        "  perfect powers are excluded by the deterministic root test; their "
        f"finite pass counts are " + ", ".join(
            f"{x}:{perfect_passes[x]}" for x in perfect
        )
    )
    print(
        f"coefficient reductions: {stats['mod_n']} raw coefficients changed by "
        f"mod N, {stats['mod_x']} by mod x; {stats['singular_zero']} nonzero "
        f"singular coefficients became 0 mod x and "
        f"{stats['singular_nonunit']} nonzero remainders were nonunits mod x"
    )


def check_boundary_and_singular_reduction():
    # The largest possible convolution coefficient sits exactly at the packed
    # width boundary; verify the round trip and the reduction.
    r = 6
    f = [FIXTURE_N - 1] * r
    width = byte_width(min(len(f), len(f)) * (FIXTURE_N - 1) ** 2)
    packed = pack_coeffs(f, width)
    conv = unpack_coeffs(packed * packed, width, 2 * r - 1)
    expected = [
        min(i + 1, 2 * r - 1 - i, r) * (FIXTURE_N - 1) ** 2
        for i in range(2 * r - 1)
    ]
    assert conv == expected
    folded = [0] * r
    for i, c in enumerate(conv):
        folded[i % r] += c
    assert [c % FIXTURE_N for c in folded] == poly_mul_direct(
        f, f, FIXTURE_N, r
    )

    # Composite moduli make nonunit coefficient reduction unavoidable.  Also
    # include exact multiples of x and coefficients requiring reduction mod N
    # before the final mod x step.
    x = 36
    raw = [
        0,
        1,
        2,
        3,
        4,
        6,
        12,
        18,
        x,
        2 * x,
        x + 1,
        FIXTURE_N,
        FIXTURE_N + 1,
        2 * FIXTURE_N + 3,
    ]
    width = byte_width(max(raw))
    assert unpack_coeffs(pack_coeffs(raw, width), width, len(raw)) == raw
    remainders = [c % x for c in raw]
    assert [(c % FIXTURE_N) % x for c in raw] == remainders
    assert any(c and rem == 0 for c, rem in zip(raw, remainders))
    assert any(rem and gcd(rem, x) > 1 for rem in remainders)
    print(
        "coefficient controls: exact packed-width boundary, composite-modulus "
        "nonunits, exact multiples of x, and reduction modulo N before x passed"
    )


def check_nondivisor_control():
    # x | N is not decoration: reducing modulo N before modulo x changes the
    # polynomial when x does not divide N, so this control must not match.
    x = 25
    assert FIXTURE_N % x != 0
    powers = precompute_powers(FIXTURE_N, 2, 1, FIXTURE_N.bit_length())
    fast, _ = bit_selected_product(powers, x, FIXTURE_N, 2)
    direct = poly_pow_direct([1, 1], x, x, 2)
    assert [c % x for c in fast] != direct
    assert (FIXTURE_N % FIXTURE_N) % x != FIXTURE_N % x
    print(
        "nondivisor control: x = 25 does not divide N and the reduced packed "
        "product differs from the direct polynomial, confirming the x | N domain"
    )


def main():
    start = perf_counter()
    print("Python", python_version())
    divisors, primes, perfect, composites = check_small_factor_stage()
    check_precompute()
    check_direct_small_expansion()
    print(
        f"small r = {SMALL_RS} and a = {SMALL_AS} are test parameters, not "
        "AKS-selected moduli or the full AKS a-range"
    )
    check_identity_sweep(divisors, primes, perfect, composites)
    check_boundary_and_singular_reduction()
    check_nondivisor_control()
    print(
        f"finite identity evaluation verified in {perf_counter() - start:.3f}s; "
        "this is not a primality proof"
    )
    print("ALL PASS")


if __name__ == "__main__":
    main()
