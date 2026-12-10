"""Independent controls for the sparse finite-field shift solver.

Run: python3 checks/test_sparse_shift_finite_fields.py

The implementation is imported from the adjacent sparse_shift_finite_fields.py.
Expected answers here are computed independently of the solver:

* exhaustive formal substitution over every shift a in K^n for small fields
  F2, F3, F4, F9 and F11;
* Frobenius/subfield algebra for the planted 2^401-exponent coset;
* a direct uniqueness argument for the 32-variable sparse quadratic.

No random data, no point values on the base field, and no expansion of the
large exponent. The moduli are the little-endian monic polynomials
(0,1) for F_p, (1,1,1) for F4, and (1,0,1) for F9.
"""

from itertools import product
from math import comb
from platform import python_version
from time import perf_counter

try:
    from sparse_shift_finite_fields import solve
except ImportError as exc:
    raise SystemExit(
        "missing checks/sparse_shift_finite_fields.py (solve); "
        "place the implementation beside this test file and rerun"
    ) from exc


# --------------------------------------------------------------- field layer
_checked_fields = set()


def field_degree(modulus):
    return len(modulus) - 1


def field_size(p, modulus):
    return p ** field_degree(modulus)


def check_packed(value, p, modulus, where):
    e = field_degree(modulus)
    assert isinstance(value, int) and not isinstance(value, bool), (
        f"{where}: field element {value!r} is not an integer"
    )
    assert 0 <= value < p ** e, (
        f"{where}: packed element {value} outside [0,{p ** e}) for F_{p}^{e}"
    )


def decode(value, p, e):
    out = []
    for _ in range(e):
        value, digit = divmod(value, p)
        out.append(digit)
    assert value == 0, (value, p, e)
    return out


def encode(digits, p):
    value = 0
    for digit in reversed(digits):
        value = value * p + digit
    return value


def fadd(a, b, p, modulus):
    e = field_degree(modulus)
    return encode([(x + y) % p for x, y in zip(decode(a, p, e), decode(b, p, e))], p)


def fneg(a, p, modulus):
    e = field_degree(modulus)
    return encode([(-x) % p for x in decode(a, p, e)], p)


def fsub(a, b, p, modulus):
    return fadd(a, fneg(b, p, modulus), p, modulus)


def fscale(k, a, p, modulus):
    e = field_degree(modulus)
    return encode([(k * x) % p for x in decode(a, p, e)], p)


def fmul(a, b, p, modulus):
    e = field_degree(modulus)
    da, db = decode(a, p, e), decode(b, p, e)
    prod = [0] * (2 * e - 1)
    for i, x in enumerate(da):
        if x:
            for j, y in enumerate(db):
                prod[i + j] = (prod[i + j] + x * y) % p
    for d in range(2 * e - 2, e - 1, -1):
        c = prod[d]
        if c:
            for i in range(e):
                prod[d - e + i] = (prod[d - e + i] - c * modulus[i]) % p
    return encode(prod[:e], p)


def fpow(a, k, p, modulus):
    result = 1
    base = a
    while k:
        if k & 1:
            result = fmul(result, base, p, modulus)
        k >>= 1
        if k:
            base = fmul(base, base, p, modulus)
    return result


def frob_power(a, j, p, modulus):
    """a^(p^j), by j applications of Frobenius."""
    for _ in range(j):
        a = fpow(a, p, p, modulus)
    return a


def ensure_field(p, modulus):
    key = (p, tuple(modulus))
    if key in _checked_fields:
        return
    e = field_degree(modulus)
    assert e >= 1 and modulus[-1] == 1
    assert all(0 <= c < p for c in modulus)
    q = p ** e
    assert q <= 121, "controls only use the listed small fields"
    if e == 2:
        # A reducible quadratic has a root in F_p.
        for t in range(p):
            assert (t * t + modulus[1] * t + modulus[0]) % p, (
                f"modulus {tuple(modulus)} is reducible modulo {p}"
            )
    # Exhaustive Fermat, inverse, and (for the small fields used here)
    # associativity/distributivity checks of the independent field layer.
    for a in range(q):
        assert fpow(a, q, p, modulus) == a, (p, modulus, a)
        assert fmul(a, 1, p, modulus) == a, (p, modulus, a)
        if a:
            assert fmul(a, fpow(a, q - 2, p, modulus), p, modulus) == 1, (
                p, modulus, a
            )
    if q <= 25:
        for a, b, c in product(range(q), repeat=3):
            assert fmul(a, b, p, modulus) == fmul(b, a, p, modulus)
            assert fmul(fmul(a, b, p, modulus), c, p, modulus) == fmul(
                a, fmul(b, c, p, modulus), p, modulus
            )
            assert fmul(a, fadd(b, c, p, modulus), p, modulus) == fadd(
                fmul(a, b, p, modulus), fmul(a, c, p, modulus), p, modulus
            )
    _checked_fields.add(key)


def field_label(p, modulus):
    e = field_degree(modulus)
    return f"F_{p}" if e == 1 else f"F_{p}^{e}"


# ------------------------------------------------------------- polynomials
def normalize_poly(poly, p, modulus, n, where):
    out = {}
    for exponent, coef in poly.items():
        assert isinstance(exponent, tuple) and len(exponent) == n, (
            f"{where}: exponent {exponent!r} is not a length-{n} tuple"
        )
        assert all(isinstance(x, int) and not isinstance(x, bool) and x >= 0
                   for x in exponent), f"{where}: bad exponent {exponent!r}"
        check_packed(coef, p, modulus, where)
        if coef:
            out[exponent] = coef
    return out


def shift_poly(poly, a, p, modulus):
    """Formal f(X+a), expanding each monomial through the binomial theorem."""
    n = len(a)
    for i, value in enumerate(a):
        check_packed(value, p, modulus, f"shift coordinate {i}")
    out = {}
    zero = (0,) * n
    for exponent, coef in poly.items():
        if coef == 0:
            continue
        terms = {zero: coef}
        for i, m in enumerate(exponent):
            if m == 0:
                continue
            ai = a[i]
            powers = [1] * (m + 1)
            for j in range(1, m + 1):
                powers[j] = fmul(powers[j - 1], ai, p, modulus)
            binoms = [comb(m, k) % p for k in range(m + 1)]
            new = {}
            for term, c in terms.items():
                for k in range(m + 1):
                    b = binoms[k]
                    if b == 0:
                        continue
                    c2 = fscale(b, c, p, modulus)
                    if m - k:
                        c2 = fmul(c2, powers[m - k], p, modulus)
                    if c2 == 0:
                        continue
                    nxt = list(term)
                    nxt[i] = k
                    nxt = tuple(nxt)
                    new[nxt] = fadd(new.get(nxt, 0), c2, p, modulus)
            terms = new
            if not terms:
                break
        for term, c in terms.items():
            if c:
                out[term] = fadd(out.get(term, 0), c, p, modulus)
    return {term: c for term, c in out.items() if c}


def brute_solutions(p, modulus, n, f, g):
    q = field_size(p, modulus)
    gn = normalize_poly(g, p, modulus, n, "g")
    sols = set()
    for a in product(range(q), repeat=n):
        if shift_poly(f, a, p, modulus) == gn:
            sols.add(a)
    return sols


# ------------------------------------------------------- F_p linear algebra
def rank_mod_p(vectors, p, modulus, n):
    e = field_degree(modulus)
    rows = []
    for v in vectors:
        assert len(v) == n
        row = []
        for c in v:
            check_packed(c, p, modulus, "linear algebra")
            row.extend(decode(c, p, e))
        rows.append([x % p for x in row])
    rank = 0
    width = e * n
    for col in range(width):
        pivot = None
        for r in range(rank, len(rows)):
            if rows[r][col]:
                pivot = r
                break
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][col], -1, p)
        rows[rank] = [(x * inv) % p for x in rows[rank]]
        for r in range(len(rows)):
            if r != rank and rows[r][col]:
                factor = rows[r][col]
                rows[r] = [(x - factor * y) % p
                           for x, y in zip(rows[r], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def in_span(vector, basis, p, modulus, n):
    return (rank_mod_p(list(basis) + [vector], p, modulus, n)
            == rank_mod_p(basis, p, modulus, n))


def affine_span(offset, basis, p, modulus):
    assert len(basis) <= 8, "explicit span only for the small-output controls"
    span = set()
    for lambdas in product(range(p), repeat=len(basis)):
        vec = list(offset)
        for lam, direction in zip(lambdas, basis):
            if lam:
                for i in range(len(vec)):
                    vec[i] = fadd(vec[i], fscale(lam, direction[i], p, modulus),
                                  p, modulus)
        span.add(tuple(vec))
    return span


# --------------------------------------------------------------- API checks
def unpack_result(result, p, modulus, n, name):
    if result is None:
        return None
    assert isinstance(result, tuple) and len(result) == 2, (
        f"{name}: expected None or (offset, basis), got {type(result).__name__}"
    )
    offset, basis = result
    offset = tuple(offset)
    assert len(offset) == n, f"{name}: offset has length {len(offset)}, want {n}"
    for i, value in enumerate(offset):
        check_packed(value, p, modulus, f"{name}: offset[{i}]")
    basis = [tuple(v) for v in basis]
    for j, direction in enumerate(basis):
        assert len(direction) == n, (
            f"{name}: basis[{j}] has length {len(direction)}, want {n}"
        )
        for i, value in enumerate(direction):
            check_packed(value, p, modulus, f"{name}: basis[{j}][{i}]")
    return offset, basis


def run_solver(p, modulus, n, f, g, name):
    try:
        return solve(p, tuple(modulus), n, dict(f), dict(g))
    except Exception as exc:
        raise AssertionError(
            f"{name}: solve raised {type(exc).__name__}: {exc}"
        ) from exc


def check_brute_case(case):
    name = case["name"]
    p, modulus, n = case["p"], tuple(case["modulus"]), case["n"]
    ensure_field(p, modulus)
    f = normalize_poly(case["f"], p, modulus, n, f"{name}: f")
    g = normalize_poly(case["g"], p, modulus, n, f"{name}: g")
    expected = brute_solutions(p, modulus, n, f, g)
    evaluated = field_size(p, modulus) ** n
    # Deliberately pass the original sparse dictionaries: the zero-coefficient
    # control must exercise the solver's own normalization, not this oracle's.
    result = run_solver(p, modulus, n, case["f"], case["g"], name)

    if not expected:
        assert result is None, (
            f"{name}: exhaustive formal search found no shift, "
            f"but solve returned a nonempty coset"
        )
        return {"evaluated": evaluated, "solutions": 0, "dim": 0,
                "terms": (len(f), len(g))}

    assert result is not None, (
        f"{name}: exhaustive formal search found {len(expected)} shifts, "
        f"but solve returned None"
    )
    offset, basis = unpack_result(result, p, modulus, n, name)
    assert offset in expected, f"{name}: offset is not a formal solution"
    assert shift_poly(f, offset, p, modulus) == g, (
        f"{name}: returned offset fails independent formal substitution"
    )
    for j, direction in enumerate(basis):
        assert shift_poly(f, direction, p, modulus) == f, (
            f"{name}: returned direction {j} is not a period of f"
        )
    assert rank_mod_p(basis, p, modulus, n) == len(basis), (
        f"{name}: returned directions are F_p-linearly dependent"
    )
    directions = []
    for solution in expected:
        directions.append(tuple(fsub(solution[i], offset[i], p, modulus)
                                for i in range(n)))
    expected_dim = rank_mod_p(directions, p, modulus, n)
    assert len(basis) == expected_dim, (
        f"{name}: direction dimension {len(basis)}, exhaustive dimension "
        f"{expected_dim}"
    )
    span = affine_span(offset, basis, p, modulus)
    assert span == expected, (
        f"{name}: returned affine span has {len(span)} points, exhaustive "
        f"search has {len(expected)}"
    )
    return {"evaluated": evaluated, "solutions": len(expected),
            "dim": len(basis), "terms": (len(f), len(g))}


# ------------------------------------------------- planted large exponent
def check_huge_exponent():
    p, modulus, n = 2, (1, 1, 1), 2
    exponent_index = 401
    exponent = 1 << exponent_index
    ensure_field(p, modulus)
    f = {(exponent, 0): 1, (1, 0): 1}
    g = {(exponent, 0): 1, (1, 0): 1, (0, 0): 1}
    # In F4, a^(2^401) = a^2 because Frobenius has order 2 and 401 is odd.
    # Thus T_a(X^E+X)- (X^E+X) = a^2+a, whose image is {0,1} and whose
    # kernel is F2. g=f+1 produces the coset z+F2 in the first coordinate;
    # the second coordinate is unused. Independently checked by Frobenius.
    assert frob_power(2, exponent_index, p, modulus) == 3
    assert frob_power(3, exponent_index, p, modulus) == 2
    assert fadd(frob_power(2, exponent_index, p, modulus), 2, p, modulus) == 1
    assert fadd(frob_power(3, exponent_index, p, modulus), 3, p, modulus) == 1
    assert fadd(frob_power(0, exponent_index, p, modulus), 0, p, modulus) == 0
    assert fadd(frob_power(1, exponent_index, p, modulus), 1, p, modulus) == 0
    expected = {(a0, a1) for a0 in (2, 3) for a1 in range(4)}
    name = f"F4 planted exponent 2^{exponent_index} coset"
    result = run_solver(p, modulus, n, f, g, name)
    assert result is not None, f"{name}: solve returned None"
    offset, basis = unpack_result(result, p, modulus, n, name)
    assert offset in expected, f"{name}: offset not in the independent coset"
    generators = [(1, 0), (0, 1), (0, 2)]  # F2 in x0, F4 in unused x1
    assert rank_mod_p(generators, p, modulus, n) == 3
    for idx, direction in enumerate(basis):
        assert fadd(frob_power(direction[0], exponent_index, p, modulus),
                    direction[0], p, modulus) == 0, (
            f"{name}: direction {idx} is not a period by the binomial identity"
        )
        assert in_span(direction, generators, p, modulus, n), (
            f"{name}: direction {idx} leaves the predicted direction space"
        )
    assert rank_mod_p(basis, p, modulus, n) == len(basis) == 3, (
        f"{name}: direction basis has the wrong dimension"
    )
    for generator in generators:
        assert in_span(generator, basis, p, modulus, n), (
            f"{name}: predicted direction {generator} is missing"
        )
    span = affine_span(offset, basis, p, modulus)
    assert span == expected, f"{name}: affine span differs from the coset"
    for a in span:
        assert fadd(frob_power(a[0], exponent_index, p, modulus), a[0],
                    p, modulus) == 1, (
            f"{name}: shift {a} fails the independent Frobenius identity"
        )
    return {"exponent_bits": exponent.bit_length(), "solutions": len(expected),
            "dim": len(basis), "terms": (len(f), len(g))}


# ------------------------------------------ sparse high-dimensional unique
def check_highdim_unique():
    p, modulus, n = 3, (0, 1), 32
    ensure_field(p, modulus)
    target = tuple(1 + (i & 1) for i in range(n))
    f = {}
    g = {}
    for i in range(n):
        square = [0] * n
        square[i] = 2
        key = tuple(square)
        f[key] = 1
        g[key] = 1
        linear = [0] * n
        linear[i] = 1
        g[tuple(linear)] = (2 * target[i]) % p
    unshifted = [0] * n
    g[tuple(unshifted)] = sum(x * x for x in target) % p
    assert shift_poly(f, target, p, modulus) == g
    candidates = p ** n
    assert candidates == 3 ** 32 == 1853020188851841
    name = f"F3 high-dimensional unique shift (n={n})"
    result = run_solver(p, modulus, n, f, g, name)
    assert result is not None, f"{name}: solve returned None"
    offset, basis = unpack_result(result, p, modulus, n, name)
    assert offset == target, f"{name}: unique shift was not recovered"
    assert basis == [], f"{name}: unique shift must have an empty basis"
    assert shift_poly(f, offset, p, modulus) == g, (
        f"{name}: returned offset fails independent formal substitution"
    )
    # Equality of the coefficient of X_i in T_a f and in g forces a_i=b_i:
    # T_a f has coefficient 2 a_i there, and no other monomial contributes.
    for i in range(n):
        perturbed = list(target)
        perturbed[i] = (perturbed[i] + 1) % p
        assert shift_poly(f, perturbed, p, modulus) != g, (
            f"{name}: one-coordinate perturbation {i} also solves, "
            f"contradicting the coefficient proof"
        )
    return {"n": n, "candidates": candidates, "support_subsets": 1 << n,
            "digit_degree": 2, "solutions": 1, "dim": 0,
            "terms": (len(f), len(g))}


# ------------------------------------------------------------ deterministic data
def small_cases():
    tel2 = {(2, 0): 1, (1, 0): 1}
    tel3 = {(3, 0): 1, (1, 0): 2}
    f4_period = {(2, 0): 1, (1, 0): 1}
    f9_period = {(3, 0): 1, (1, 0): 2}
    f9_coupled = {(3, 0): 1, (1, 0): 1}
    f11_frozen = {(9, 0): 1, (0, 11): 1, (0, 1): 10}
    return [
        # F2: pointwise zero but formally nonzero, and its genuine all-shift twin.
        {"name": "F2 X^2+X pointwise vs formal: no",
         "p": 2, "modulus": (0, 1), "n": 2, "f": tel2, "g": {}},
        {"name": "F2 X^2+X pointwise vs formal: all shifts",
         "p": 2, "modulus": (0, 1), "n": 2, "f": tel2, "g": tel2},
        # A zero coefficient entry must be erased.
        {"name": "F2 square coset with zero input term",
         "p": 2, "modulus": (0, 1), "n": 2,
         "f": {(2, 0): 1, (1, 0): 0}, "g": {(2, 0): 1, (0, 0): 1}},
        # Exponent 4 = 100_2 has a high digit; s=t=1 forces the variable frozen.
        {"name": "F2 frozen high-digit variable, movable unused variable",
         "p": 2, "modulus": (0, 1), "n": 2,
         "f": {(4, 0): 1}, "g": {(4, 0): 1}},
        {"name": "F2 product unique zero shift",
         "p": 2, "modulus": (0, 1), "n": 2,
         "f": {(1, 1): 1}, "g": {(1, 1): 1}},
        {"name": "F2 zero polynomial all shifts",
         "p": 2, "modulus": (0, 1), "n": 2, "f": {}, "g": {}},
        # F3: the same pointwise/formal distinction, plus a unique affine offset.
        {"name": "F3 X^3-X pointwise vs formal: no",
         "p": 3, "modulus": (0, 1), "n": 2, "f": tel3, "g": {}},
        {"name": "F3 X^3-X pointwise vs formal: all shifts",
         "p": 3, "modulus": (0, 1), "n": 2, "f": tel3, "g": tel3},
        {"name": "F3 unique nonzero affine offset",
         "p": 3, "modulus": (0, 1), "n": 2,
         "f": {(2, 0): 1, (0, 1): 1},
         "g": {(2, 0): 1, (1, 0): 2, (0, 1): 1, (0, 0): 2}},
        # F4: constants, genuine non-K-linear periods, and pointwise vanishing.
        {"name": "F4 constant z all shifts",
         "p": 2, "modulus": (1, 1, 1), "n": 2,
         "f": {(0, 0): 2}, "g": {(0, 0): 2}},
        {"name": "F4 distinct constants: no",
         "p": 2, "modulus": (1, 1, 1), "n": 2,
         "f": {(0, 0): 2}, "g": {(0, 0): 3}},
        {"name": "F4 X^2+X non-K-linear period: zero offset",
         "p": 2, "modulus": (1, 1, 1), "n": 2,
         "f": f4_period, "g": f4_period},
        {"name": "F4 X^2+X non-K-linear period: nonzero coset",
         "p": 2, "modulus": (1, 1, 1), "n": 2,
         "f": f4_period, "g": {(2, 0): 1, (1, 0): 1, (0, 0): 1}},
        {"name": "F4 X^4-X pointwise zero, formally nonzero: no",
         "p": 2, "modulus": (1, 1, 1), "n": 2,
         "f": {(4, 0): 1, (1, 0): 1}, "g": {}},
        {"name": "F4 unused variable beside fixed variable",
         "p": 2, "modulus": (1, 1, 1), "n": 2,
         "f": {(1, 0): 1}, "g": {(1, 0): 1}},
        # F9: Frobenius coupling a^3-a and a^3+a, with and without an offset.
        {"name": "F9 X^3-X non-K-linear period: zero offset",
         "p": 3, "modulus": (1, 0, 1), "n": 2,
         "f": f9_period, "g": f9_period},
        {"name": "F9 X^3-X non-K-linear period: nonzero coset",
         "p": 3, "modulus": (1, 0, 1), "n": 2,
         "f": f9_period, "g": {(3, 0): 1, (1, 0): 2, (0, 0): 3}},
        {"name": "F9 X^3+X coupled Frobenius coset",
         "p": 3, "modulus": (1, 0, 1), "n": 2,
         "f": f9_coupled, "g": {(3, 0): 1, (1, 0): 1, (0, 0): 2}},
        {"name": "F9 X^9-X pointwise zero, formally nonzero: no",
         "p": 3, "modulus": (1, 0, 1), "n": 2,
         "f": {(9, 0): 1, (1, 0): 2}, "g": {}},
        # F11: digit 9 equals st=3*3, so x0 is frozen; x1^11-x1 is movable.
        {"name": "F11 frozen digit 9 beside movable x1^11-x1",
         "p": 11, "modulus": (0, 1), "n": 2,
         "f": f11_frozen, "g": f11_frozen},
    ]


# ------------------------------------------------------------------- driver
def main():
    started = perf_counter()
    print(f"Python {python_version()} (stdlib only); deterministic finite-field controls")
    total_cases = total_shifts = total_solutions = 0
    for case in small_cases():
        stats = check_brute_case(case)
        total_cases += 1
        total_shifts += stats["evaluated"]
        total_solutions += stats["solutions"]
        p, modulus = case["p"], tuple(case["modulus"])
        print(
            f"{case['name']}: {field_label(p, modulus)} n={case['n']} "
            f"terms={stats['terms'][0]}/{stats['terms'][1]} "
            f"exhaustive_shifts={stats['evaluated']} "
            f"solutions={stats['solutions']} dim={stats['dim']} OK"
        )

    huge = check_huge_exponent()
    total_cases += 1
    print(
        f"F4 planted exponent 2^401 coset: n=2 terms={huge['terms'][0]}/"
        f"{huge['terms'][1]} exponent_bits={huge['exponent_bits']} "
        f"closed_form_solutions={huge['solutions']} dim={huge['dim']} OK"
    )

    high = check_highdim_unique()
    total_cases += 1
    print(
        f"F3 high-dimensional unique shift: n={high['n']} "
        f"terms={high['terms'][0]}/{high['terms'][1]} "
        f"candidates={high['candidates']} "
        f"support_subsets={high['support_subsets']} "
        f"active_digit_degree={high['digit_degree']} "
        f"solutions={high['solutions']} dim={high['dim']} OK"
    )

    assert total_cases == len(small_cases()) + 2
    assert _checked_fields == {
        (2, (0, 1)), (3, (0, 1)), (2, (1, 1, 1)), (3, (1, 0, 1)),
        (11, (0, 1)),
    }
    print(
        f"{total_cases} cases; {total_shifts} exhaustive formal shifts; "
        f"{total_solutions} exhaustive solutions matched in affine spans; "
        f"fields checked by exhaustive Fermat/inverse/axiom tests: "
        f"{', '.join(sorted(field_label(p, m) for p, m in _checked_fields))}"
    )
    print(f"elapsed {perf_counter() - started:.3f}s")


if __name__ == "__main__":
    main()
