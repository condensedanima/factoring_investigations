"""Short CRT-polynomial list decoding of a signed integer.

``recover(bound, coordinates, degree)`` builds the exact congruence lattice

    H(r) = 0 (mod p)   for every listed residue r at every listed prime p,

scales coefficient k by ``bound**k``, runs proved LLL, and returns every
integer root in ``[-bound, bound]`` of the resulting short polynomial.  It
never receives the hidden integer and never factors an integer.

``coordinates`` is an iterable of ``(p, residues)`` pairs: the primes are
distinct (duplicates are merged), and each residue iterable may be empty.
Residues are reduced modulo p and duplicate classes are identified.  For a
prime with s distinct residues the lattice index is exactly

    p ** min(s, degree + 1),

so the full index is the product of these contributions.  Empty lists impose
no condition and contribute neither to the index nor to the modulus.

The exact sufficient condition is available as ``sufficient(bound,
coordinates, degree)``.  It uses only public inputs.  If it holds and the
hidden integer u lies in [-bound, bound] and in every nonempty residue list,
then u is an integer root of the constructed polynomial.

Requires fpylll.  Run ``python3 checks/short_log_crt_list.py --check`` for the
finite controls and ``log/short-log-crt-list.md`` for the interface and proof.
"""
from math import prod
from operator import index as _index
from typing import NamedTuple

from fpylll import IntegerMatrix, LLL


__all__ = [
    "ShortPolynomial",
    "congruence_lattice",
    "integer_roots",
    "recover",
    "short_polynomial",
    "sufficient",
]


class Prepared(NamedTuple):
    """Normalized public data for the congruence lattice."""

    bound: int
    degree: int
    dimension: int
    entries: tuple            # (p, sorted distinct residue classes)
    sizes: tuple              # min(number of classes, dimension) per entry
    modulus: int              # product of primes with a nonempty list
    index: int                # product p ** size


class ShortPolynomial(NamedTuple):
    """The LLL row and the exact lattice data used to obtain it."""

    coeffs: tuple             # increasing degree
    index: int
    modulus: int
    basis: tuple              # triangular unscaled congruence basis
    reduced: tuple            # scaled LLL rows
    scales: tuple             # bound**k, or 1 at bound 0


def _int(value, name):
    try:
        return _index(value)
    except TypeError as exc:
        raise TypeError(f"{name} must be an integer") from exc


def _prepare(bound, coordinates, degree):
    """Reduce residue classes, merge duplicate primes, and count the index."""
    bound = _int(bound, "bound")
    degree = _int(degree, "degree")
    if bound < 0:
        raise ValueError("bound must be nonnegative")
    if degree < 0:
        raise ValueError("degree must be nonnegative")
    n = degree + 1
    merged = {}
    for item in coordinates:
        try:
            p, residues = item
        except (TypeError, ValueError) as exc:
            raise ValueError("each coordinate must be a (prime, residues) pair") from exc
        p = _int(p, "prime")
        if p < 2:
            raise ValueError("moduli must be at least 2")
        bucket = merged.setdefault(p, set())
        for r in residues:
            bucket.add(_int(r, "residue") % p)
    entries = tuple((p, tuple(sorted(classes)))
                    for p, classes in sorted(merged.items()))
    sizes = tuple(min(len(classes), n) for _, classes in entries)
    index = prod(p ** s for (p, _), s in zip(entries, sizes))
    modulus = prod(p for p, classes in entries if classes)
    return Prepared(bound, degree, n, entries, sizes, modulus, index)


def _reduce_rows(basis):
    """Lower-triangular HNF reduction: keep entries below each diagonal small."""
    n = len(basis)
    for j in range(n):
        row = basis[j]
        for i in range(j - 1, -1, -1):
            h = basis[i][i]
            if h <= 0:
                raise ArithmeticError("basis lost its triangular shape")
            x = row[i]
            if x:
                q = (2 * x + h) // (2 * h)
                if q:
                    above = basis[i]
                    for k in range(i + 1):
                        row[k] -= q * above[k]


def _triangular_basis(prep):
    """Exact lower-triangular basis of all H vanishing on every listed class.

    A new residue r contributes the linear congruence H(r) = 0 (mod p).  With
    rows supported on degrees <= their index, its pivot is the first row on
    which evaluation at r is nonzero.  Replacing that row by p times itself
    and adjusting every higher row leaves a triangular basis and multiplies
    the index by p.  The process stops after min(s, degree+1) pivots because
    the remaining evaluation functionals are then identically zero.
    """
    n = prep.dimension
    basis = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    index = 1
    for p, classes in prep.entries:
        for r in classes[:n]:
            powers = [1] * n
            for k in range(1, n):
                powers[k] = powers[k - 1] * r % p
            pivot = -1
            for i in range(n):
                row = basis[i]
                value = sum(powers[k] * row[k] for k in range(i + 1)) % p
                if value:
                    pivot = i
                    inverse = pow(value, -1, p)
                    break
            if pivot < 0:
                raise ArithmeticError("a distinct residue failed to add a condition")
            prow = basis[pivot]
            for j in range(pivot + 1, n):
                row = basis[j]
                value = sum(powers[k] * row[k] for k in range(j + 1)) % p
                if value:
                    multiplier = value * inverse % p
                    if multiplier > p // 2:
                        multiplier -= p
                    for k in range(pivot + 1):
                        row[k] -= multiplier * prow[k]
            basis[pivot] = [p * value for value in prow]
            index *= p
        _reduce_rows(basis)
    diagonal = prod(basis[i][i] for i in range(n))
    if diagonal != index or index != prep.index:
        raise ArithmeticError("determinant/index invariant failed")
    return tuple(tuple(row) for row in basis)


def _lll(prep, basis):
    """Scale, run proved LLL, and unscale the first row exactly."""
    n = prep.dimension
    base = prep.bound if prep.bound else 1
    scales = [1] * n
    for k in range(1, n):
        scales[k] = scales[k - 1] * base
    matrix = IntegerMatrix(n, n)
    for i in range(n):
        row = basis[i]
        for k in range(n):
            matrix[i, k] = row[k] * scales[k]
    bits = max(1, max(abs(matrix[i, k]).bit_length()
                      for i in range(n) for k in range(n)))
    precision = max(192, 2 * bits + 128)
    LLL.reduction(matrix, delta=0.99, eta=0.51, method="proved",
                  float_type="mpfr", precision=precision)
    reduced = tuple(tuple(int(matrix[i, k]) for k in range(n))
                    for i in range(n))
    coeffs = []
    for k in range(n):
        quotient, remainder = divmod(reduced[0][k], scales[k])
        if remainder:
            raise ArithmeticError("LLL row is not divisible by the column scale")
        coeffs.append(quotient)
    return tuple(coeffs), reduced, tuple(scales)


def congruence_lattice(coordinates, degree):
    """Return (triangular basis, exact index, modulus) without LLL.

    The rows are integer coefficient vectors in increasing degree.  Every row
    vanishes at every listed residue modulo its prime, and the determinant of
    the basis (the product of its diagonal) is the exact lattice index.
    """
    prep = _prepare(0, coordinates, degree)
    return _triangular_basis(prep), prep.index, prep.modulus


def short_polynomial(bound, coordinates, degree):
    """Construct the short polynomial and return its full audit record."""
    prep = _prepare(bound, coordinates, degree)
    basis = _triangular_basis(prep)
    coeffs, reduced, scales = _lll(prep, basis)
    return ShortPolynomial(coeffs, prep.index, prep.modulus,
                           basis, reduced, scales)


def sufficient(bound, coordinates, degree):
    """Exact public sufficient condition for the chosen degree.

    Let n = degree+1, P be the product of primes with a nonempty list, I the
    exact lattice index, and D = I * max(bound,1)**(n(n-1)/2).  With the
    requested delta=0.99 and eta=0.51, fplll's proved guarantee is
    (0.98,0.52)-LLL reduction. Its squared Gram--Schmidt ratio bound is
    0.98-0.52**2 = 0.7096, above the conservative 489/1000 used here. Thus
    the first row has norm at most

        (1000/489)**((n-1)/4) * D**(1/n).

    Cauchy--Schwarz bounds |H(u)| by sqrt(n) times that norm.  If

        P > sqrt(n) * (1000/489)**((n-1)/4) * D**(1/n),

    then P | H(u) and |H(u)| < P, hence H(u) = 0.  The code compares the
    fourth power of both sides with integers only.
    """
    prep = _prepare(bound, coordinates, degree)
    if prep.modulus <= 1:
        return False
    n = prep.dimension
    base = prep.bound if prep.bound else 1
    scaled_det = prep.index * base ** (n * (n - 1) // 2)
    lhs = 489 ** (n * (n - 1)) * prep.modulus ** (4 * n)
    rhs = 1000 ** (n * (n - 1)) * n ** (2 * n) * scaled_det ** 4
    return lhs > rhs


def _nonnegative_roots(coeffs, bound):
    """Exact integer roots in [0, bound], using Budan--Fourier variation."""
    row = list(coeffs)
    while len(row) > 1 and row[-1] == 0:
        row.pop()
    if len(row) == 1:
        return set()
    derivatives = [row]
    while len(derivatives[-1]) > 1:
        current = derivatives[-1]
        derivatives.append([i * current[i] for i in range(1, len(current))])

    def value(poly, x):
        result = 0
        for coefficient in reversed(poly):
            result = result * x + coefficient
        return result

    def variation(x):
        last = 0
        changes = 0
        for poly in derivatives:
            current = value(poly, x)
            if current:
                sign = 1 if current > 0 else -1
                changes += last == -sign
                last = sign
        return changes

    roots = set()
    if row[0] == 0:
        roots.add(0)
    left, right = variation(0), variation(bound)
    if left > right:
        pending = [(0, bound, left, right)]
        while pending:
            lo, hi, vlo, vhi = pending.pop()
            if hi - lo == 1:
                if value(row, hi) == 0:
                    roots.add(hi)
            else:
                mid = (lo + hi) // 2
                vmid = variation(mid)
                if vmid > vhi:
                    pending.append((mid, hi, vmid, vhi))
                if vlo > vmid:
                    pending.append((lo, mid, vlo, vmid))
    return roots


def integer_roots(coeffs, radius):
    """Every integer root in [-radius, radius]; no coefficient factorization."""
    radius = _int(radius, "radius")
    if radius < 0:
        raise ValueError("radius must be nonnegative")
    row = tuple(_int(c, "coefficient") for c in coeffs)
    if not row:
        raise ValueError("at least one coefficient is required")
    while len(row) > 1 and row[-1] == 0:
        row = row[:-1]
    if len(row) == 1 and row[0] == 0:
        raise ValueError("the zero polynomial has infinitely many integer roots")
    if len(row) == 1:
        return []
    roots = set()
    if row[0] == 0:
        roots.add(0)
    roots.update(_nonnegative_roots(row, radius))
    negated = tuple(c if k % 2 == 0 else -c for k, c in enumerate(row))
    roots.update(-z for z in _nonnegative_roots(negated, radius) if z > 0)
    return sorted(roots)


def recover(bound, coordinates, degree):
    """Return all integer roots of the short CRT polynomial in [-bound, bound]."""
    return integer_roots(short_polynomial(bound, coordinates, degree).coeffs,
                         bound)


# --------------------------------------------------------------------------
# Isolated checks
# --------------------------------------------------------------------------

def _rank_mod(rows, p, n):
    matrix = [[x % p for x in row] for row in rows]
    rank = 0
    for column in range(n):
        pivot = None
        for i in range(rank, len(matrix)):
            if matrix[i][column]:
                pivot = i
                break
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], -1, p)
        matrix[rank] = [(x * inverse) % p for x in matrix[rank]]
        for i in range(len(matrix)):
            if i != rank and matrix[i][column]:
                factor = matrix[i][column]
                matrix[i] = [(a - factor * b) % p
                             for a, b in zip(matrix[i], matrix[rank])]
        rank += 1
        if rank == len(matrix):
            break
    return rank


def _consistent(u, coordinates):
    for p, residues in coordinates:
        classes = {r % p for r in residues}
        if classes and u % p not in classes:
            return False
    return True


def _det_bareiss(matrix):
    """Exact fraction-free determinant for the small audit matrices."""
    n = len(matrix)
    if n == 0:
        return 1
    a = [list(row) for row in matrix]
    sign = 1
    previous = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            for i in range(k + 1, n):
                if a[i][k]:
                    a[k], a[i] = a[i], a[k]
                    sign = -sign
                    break
            else:
                return 0
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * pivot - a[i][k] * a[k][j]) // previous
        previous = pivot
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[n - 1][n - 1]


def _check_root_lister():
    from random import Random

    rng = Random(20261206)
    for _ in range(1500):
        degree = rng.randint(1, 7)
        coeffs = [rng.randint(-9, 9) for _ in range(degree + 1)]
        if not any(coeffs):
            continue
        radius = rng.randint(0, 9)
        expected = [x for x in range(-radius, radius + 1)
                    if sum(c * x ** k for k, c in enumerate(coeffs)) == 0]
        assert integer_roots(coeffs, radius) == expected
    assert integer_roots([0, 625, 0, -50, 0, 1], 5) == [-5, 0, 5]
    assert integer_roots([1, 2, 1], 100) == [-1]
    assert integer_roots([6, -5, 1], 6) == [2, 3]
    assert integer_roots([-6, -5, 1], 6) == [-1, 6]
    assert integer_roots([1, 0, 1], 10) == []
    assert integer_roots([7], 10) == []
    return "1500 dense polynomials and endpoint/repeated/negative cases"


def _check_lattice():
    from random import Random

    rng = Random(20261206)
    primes = (3, 5, 7, 11, 13)
    trials = 0
    certified = 0
    oversized = 0
    empty_lists = 0
    for degree in range(5):
        n = degree + 1
        for _ in range(36):
            p, q = rng.sample(primes, 2)
            def classes(prime):
                cap = min(prime, n + (2 if rng.random() < 0.3 else 0))
                size = rng.randrange(0, cap + 1)
                return tuple(sorted(rng.sample(range(prime), size)))
            coordinates = [(p, classes(p)), (q, classes(q))]
            if rng.random() < 0.25:
                coordinates.append((rng.choice((17, 19)), ()))
            empty_lists += any(not residues for _, residues in coordinates)
            oversized += any(len(set(r % prime for r in residues)) > n
                             for prime, residues in coordinates)
            basis, index, modulus = congruence_lattice(coordinates, degree)
            diagonal = prod(row[i] for i, row in enumerate(basis))
            formula = prod(prime ** min(len(set(r % prime for r in residues)), n)
                           for prime, residues in coordinates)
            assert diagonal == index == formula
            assert prod(prime for prime, residues in coordinates if residues) == modulus
            independent = 1
            for prime, residues in coordinates:
                seen = sorted(set(r % prime for r in residues))
                rows = [[pow(r, k, prime) for k in range(n)] for r in seen]
                rank = _rank_mod(rows, prime, n)
                assert rank == min(len(seen), n)
                independent *= prime ** rank
            assert independent == index
            for i, row in enumerate(basis):
                assert row[i] > 0 and all(row[k] == 0 for k in range(i + 1, n))
                for prime, residues in coordinates:
                    for r in residues:
                        assert sum(row[k] * pow(r, k, prime)
                                   for k in range(n)) % prime == 0
            for bound in (0, 1, 2, 3):
                if sufficient(bound, coordinates, degree):
                    certified += 1
                    roots = recover(bound, coordinates, degree)
                    for u in range(-bound, bound + 1):
                        if _consistent(u, coordinates):
                            assert u in roots
            audit = short_polynomial(3, coordinates, degree)
            assert audit.index == index and audit.modulus == modulus
            assert abs(_det_bareiss(audit.reduced)) == index * 3 ** (n * (n - 1) // 2)
            for i in range(n):
                assert all(audit.reduced[i][k] % audit.scales[k] == 0
                           for k in range(n))
                short = [audit.reduced[i][k] // audit.scales[k] for k in range(n)]
                for prime, residues in coordinates:
                    for r in residues:
                        assert sum(short[k] * pow(r, k, prime)
                                   for k in range(n)) % prime == 0
            assert tuple(audit.coeffs) == tuple(
                audit.reduced[0][k] // audit.scales[k] for k in range(n))
            trials += 1
    assert oversized and empty_lists
    # Duplicate classes and duplicate prime entries merge without changing
    # the lattice or the index.
    mixed = congruence_lattice([(7, (3, 3, 4)), (7, [3]), (11, ())], 2)
    clean = congruence_lattice([(7, (3, 4))], 2)
    assert mixed[1:] == clean[1:] == (7 ** 2, 7)
    return f"{trials} small coordinate sets, {certified} certified bound cases"


def _next_prime_bits(rng, bits, used):
    from sympy import nextprime
    while True:
        candidate = int(nextprime(rng.randrange(1 << bits, 1 << (bits + 1))))
        if candidate not in used:
            used.add(candidate)
            return candidate


def _make_coordinates(bound, u, degree, size, rng, used=(), bits=64):
    n = degree + 1
    if not 1 <= size < n:
        raise ValueError("need 1 <= list size < degree+1 for a certified list")
    coordinates = []
    used = set(used)
    while True:
        p = _next_prime_bits(rng, bits, used)
        classes = {u % p}
        while len(classes) < size:
            classes.add(rng.randrange(p))
        coordinates.append((p, tuple(sorted(classes))))
        if sufficient(bound, coordinates, degree):
            return coordinates
        if len(coordinates) > 96:
            raise RuntimeError("could not reach the sufficient condition")


def _check_actual_recovery():
    from math import gcd, isqrt
    from random import Random
    from sympy import nextprime

    rng = Random(20261206)
    report = []

    # Exact CRT baseline: singletons determine u if P > 2*bound.
    bound = 1 << 70
    u = -rng.randrange(1 << 69, 1 << 70)
    coordinates = _make_coordinates(bound, u, 3, 1, rng, bits=64)
    roots = recover(bound, coordinates, 3)
    assert u in roots
    assert all(len(r) == 1 for _, r in coordinates)
    report.append(f"exact CRT singleton: |u|~2^{u.bit_length()}, {len(coordinates)} primes")

    # List case: every list has a decoy, so plain CRT has many combinations.
    bound = 1 << 70
    u = rng.randrange(1 << 69, 1 << 70)
    coordinates = _make_coordinates(bound, u, 3, 2, rng, bits=64)
    combinations = prod(len(r) for _, r in coordinates)
    roots = recover(bound, coordinates, 3)
    assert u in roots
    p = int(nextprime(rng.randrange(1 << 47, 1 << 48)))
    q = int(nextprime(rng.randrange(1 << 47, 1 << 48)))
    nmod = p * q
    g = 2
    while gcd(g, nmod) != 1:
        g += 1
    x = pow(g, u, nmod)
    for _ in range(4):
        a = rng.randrange(1 << 12)
        b = rng.randrange(1 << 12)
        assert pow(g, a, nmod) * pow(x, b, nmod) % nmod == pow(g, a + u * b, nmod)
    report.append(f"decoy list: {len(coordinates)} primes, {combinations} naive CRT "
                  f"combinations, u recovered and sampled graph values reproduced")

    # A recovered midpoint factors: u=(p+q)/2, then c^2-N is a square.
    p = int(nextprime(rng.randrange(1 << 31, 1 << 32)))
    q = int(nextprime(rng.randrange(1 << 31, 1 << 32)))
    if p == q:
        q = int(nextprime(q + 2))
    nmod = p * q
    midpoint = (p + q) // 2
    g = 2
    while gcd(g, nmod) != 1:
        g += 1
    x = pow(g, midpoint, nmod)
    coordinates = _make_coordinates(midpoint, midpoint, 3, 2, rng,
                                    used=(p, q), bits=64)
    roots = recover(midpoint, coordinates, 3)
    assert midpoint in roots
    assert pow(g, midpoint, nmod) == x
    delta = isqrt(midpoint * midpoint - nmod)
    assert delta * delta == midpoint * midpoint - nmod
    assert (midpoint - delta) * (midpoint + delta) == nmod
    report.append(f"midpoint {midpoint.bit_length()} bits recovered and N factored")

    # A genuinely negative short logarithm, verified in the same graph.
    u = -rng.randrange(1 << 70, 1 << 80)
    bound = 1 << 80
    coordinates = _make_coordinates(bound, u, 3, 2, rng, bits=64)
    roots = recover(bound, coordinates, 3)
    assert u in roots
    p = int(nextprime(rng.randrange(1 << 39, 1 << 40)))
    q = int(nextprime(rng.randrange(1 << 39, 1 << 40)))
    nmod = p * q
    g = 3
    while gcd(g, nmod) != 1:
        g += 1
    x = pow(g, u, nmod)
    assert x == pow(pow(g, -1, nmod), -u, nmod)
    for _ in range(4):
        a = rng.randrange(1 << 12)
        b = rng.randrange(1 << 12)
        assert pow(g, a, nmod) * pow(x, b, nmod) % nmod == pow(g, a + u * b, nmod)
    report.append(f"negative |u|~2^{u.bit_length()-1}, recovered and sampled graph values reproduced")
    return "; ".join(report)


def _check_controls():
    from random import Random

    rng = Random(20261206)
    bound = 1 << 60
    u = -rng.randrange(1 << 59, 1 << 60)
    degree = 3
    coordinates = _make_coordinates(bound, u, degree, 2, rng, bits=64)
    assert u in recover(bound, coordinates, degree)
    assert _consistent(u, coordinates)

    # Missing: delete u's class from one list.  The input is inconsistent and
    # the true value is not a root for this instance.
    missing = []
    for p, residues in coordinates:
        wrong = tuple(r for r in residues if r != u % p)
        missing.append((p, wrong))
    assert not _consistent(u, missing)
    assert u not in recover(bound, missing, degree)

    # Noisy: replace u's class in one list by a wrong class.
    noisy = []
    for index, (p, residues) in enumerate(coordinates):
        if index == 0:
            wrong = [r for r in residues if r != u % p]
            while len(wrong) < len(residues):
                candidate = rng.randrange(p)
                if candidate != u % p and candidate not in wrong:
                    wrong.append(candidate)
            noisy.append((p, tuple(sorted(wrong))))
        else:
            noisy.append((p, residues))
    assert not _consistent(u, noisy)
    assert u not in recover(bound, noisy, degree)

    # Empty lists carry no information.  All-empty is a genuine negative
    # control: the sufficient condition fails and no candidate is listed.
    empty = [(p, ()) for p, _ in coordinates]
    assert not sufficient(bound, empty, degree)
    assert recover(bound, empty, degree) == []

    # One empty list is harmless when the other primes still certify.
    partial = [(coordinates[0][0], ())] + list(coordinates[1:])
    if sufficient(bound, partial, degree):
        assert u in recover(bound, partial, degree)

    # Negative target: already recovered above; check the sign explicitly.
    assert u < 0 and u in recover(bound, coordinates, degree)
    return "missing and noisy targets absent; negative target recovered; empty-list controls passed"


def check():
    from importlib.metadata import version
    from platform import python_version

    print("CPython", python_version(), "fpylll", version("fpylll"))
    print("root listing:", _check_root_lister())
    print("lattice:", _check_lattice())
    print("recovery:", _check_actual_recovery())
    print("controls:", _check_controls())
    print("ALL PASS")


if __name__ == "__main__":
    from sys import argv
    if argv[1:] == ["--check"]:
        check()
    elif not argv[1:]:
        raise SystemExit("usage: short_log_crt_list.py --check")
    else:
        raise SystemExit("usage: short_log_crt_list.py --check")
