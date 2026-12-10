"""Finite oracle-labelled reference for the calibrated bin system and factor record.

Run: python3 checks/general_pzk_factor_record.py

Seeds are built from a known factorization.  The reference checks the bin
relations x_it = j x_is, the imposed zero rows of empty bins, and the weighted
sums sum_i x_it = y_t over Z/h^f, including nonunit equations.  Feasible sets
of linear forms are computed exactly by integer Smith normal form, not by
searching a solution range.  Target rows are combined by CRT to recover the
weighted values W_i = p_i^{e_i}, or 1 in an empty slot; exact prime-power
extraction, primality validation, and sorted product are checked.

The fixtures cover mixed exponents p^2 q, colliding and non-separated bins,
even moduli, prime powers, composite impostors with the correct product, and
erasures or inconsistent equations.  Exhaustive enumeration is confined to
small labelled parameter sets and is used only to cross-check the exact
algebra.  This is NOT a public square-predicate decision procedure: every seed
is oracle-labelled by its known factorization, and no such public claim is
made here.  The squareclass rails of claims/squareclass-cover-dual-rails.md
are not decided or tested; only the calibration record built on admitted seeds
and the calibration section of log/2026-12-09-general-pzk-isolation.md is
checked.
"""
from functools import cache
from itertools import combinations, permutations, product
from math import gcd, isqrt, prod


# ---------------------------------------------------------------- number theory

def sieve(n):
    marks = bytearray(b"\x01") * (n + 1)
    marks[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if marks[i]:
            marks[i * i:n + 1:i] = b"\x00" * (((n - i * i) // i) + 1)
    return [i for i in range(2, n + 1) if marks[i]]


def factor_trial(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d = 3 if d == 2 else d + 2
    if n > 1:
        out.append((n, 1))
    return out


def prime_power_factors(n):
    """Maximal prime-power factors of n as (prime, prime**exponent)."""
    return [(p, p ** e) for p, e in factor_trial(n)]


def is_prime(n):
    """Exact trial division for the small fixtures; not an AKS/complexity claim."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


@cache
def primitive(t):
    fs = [p for p, _ in factor_trial(t - 1)]
    return next(g for g in range(2, t)
                if all(pow(g, (t - 1) // p, t) != 1 for p in fs))


@cache
def log_table(t, d):
    alpha = pow(primitive(t), (t - 1) // d, t)
    table = {}
    v = 1
    for j in range(d):
        table[v] = j
        v = v * alpha % t
    return table


def elllog(t, d, x):
    """Log of x in the order-d subgroup of F_t^* (t prime, d | t-1)."""
    return log_table(t, d)[pow(x % t, (t - 1) // d, t)]


def crt(pairs):
    M = prod(m for _, m in pairs)
    return sum(r * (M // m) * pow(M // m, -1, m) for r, m in pairs) % M


def integer_nth_root(n, k):
    if k == 1:
        return n
    lo, hi = 0, 1
    while hi ** k <= n:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid
    return lo


def exact_power(W):
    """Largest exact power W = base**e with base >= 2, or (1, 0) for W = 1."""
    if W == 1:
        return (1, 0)
    for e in range(W.bit_length(), 0, -1):
        r = integer_nth_root(W, e)
        if r >= 2 and r ** e == W:
            return (r, e)
    return None


def prime_power_record(W):
    """(p, e) for a true prime power, else None.  Largest exact exponent."""
    if W == 1:
        return (1, 0)
    r = exact_power(W)
    if r is None:
        return None
    base, exponent = r
    if not is_prime(base):
        return None
    return (base, exponent)


# ------------------------------------------------ exact linear algebra over Z/d

def identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def snf_transform(A0):
    """Integer Smith form A = U D V with U, V unimodular, D diagonal."""
    A = [row[:] for row in A0]
    m = len(A)
    n = len(A[0]) if m else 0
    U = identity(m)
    V = identity(n)
    t = 0
    while t < min(m, n):
        pivot = None
        for i in range(t, m):
            for j in range(t, n):
                if A[i][j] and (pivot is None
                                or abs(A[i][j]) < abs(A[pivot[0]][pivot[1]])):
                    pivot = (i, j)
        if pivot is None:
            break
        i, j = pivot
        if i != t:
            A[t], A[i] = A[i], A[t]
            U[t], U[i] = U[i], U[t]
        if j != t:
            for r in range(m):
                A[r][t], A[r][j] = A[r][j], A[r][t]
            for r in range(n):
                V[r][t], V[r][j] = V[r][j], V[r][t]
        while True:
            changed = False
            for i in range(t + 1, m):
                if A[i][t] % A[t][t]:
                    q = A[i][t] // A[t][t]
                    A[i] = [A[i][c] - q * A[t][c] for c in range(n)]
                    U[i] = [U[i][c] - q * U[t][c] for c in range(m)]
                    A[t], A[i] = A[i], A[t]
                    U[t], U[i] = U[i], U[t]
                    changed = True
                    break
            if changed:
                continue
            for j in range(t + 1, n):
                if A[t][j] % A[t][t]:
                    q = A[t][j] // A[t][t]
                    for r in range(m):
                        A[r][j] -= q * A[r][t]
                    for r in range(n):
                        V[r][j] -= q * V[r][t]
                    for r in range(m):
                        A[r][t], A[r][j] = A[r][j], A[r][t]
                    for r in range(n):
                        V[r][t], V[r][j] = V[r][j], V[r][t]
                    changed = True
                    break
            if changed:
                continue
            for i in range(t + 1, m):
                if A[i][t]:
                    q = A[i][t] // A[t][t]
                    A[i] = [A[i][c] - q * A[t][c] for c in range(n)]
                    U[i] = [U[i][c] - q * U[t][c] for c in range(m)]
            for j in range(t + 1, n):
                if A[t][j]:
                    q = A[t][j] // A[t][t]
                    for r in range(m):
                        A[r][j] -= q * A[r][t]
                    for r in range(n):
                        V[r][j] -= q * V[r][t]
            bad = None
            for i in range(t + 1, m):
                for j in range(t + 1, n):
                    if A[i][j] % A[t][t]:
                        bad = (i, j)
                        break
                if bad:
                    break
            if bad is None:
                break
            i, j = bad
            A[t] = [A[t][c] + A[i][c] for c in range(n)]
            U[t] = [U[t][c] + U[i][c] for c in range(m)]
        t += 1
    return A, U, V


def snf_classify(A, b, d, forms, n=None):
    """Exact feasible cosets of linear forms under A x = b (mod d).

    Returns (True, [(base, step), ...]) where the feasible set of form is
    base + step*Z/d, or (False, None) for an inconsistent system.
    """
    m = len(A)
    if n is None:
        n = len(A[0]) if m else (len(forms[0]) if forms else 0)
    if m == 0:
        D, U, V = [], [], identity(n)
        c = []
    else:
        D, U, V = snf_transform(A)
        c = [sum(U[i][j] * b[j] for j in range(m)) for i in range(m)]
    y0 = [0] * n
    for i in range(min(m, n)):
        s = D[i][i]
        if s == 0:
            if c[i] % d:
                return False, None
        else:
            g = gcd(abs(s), d)
            if c[i] % g:
                return False, None
            mod = d // g
            y0[i] = 0 if mod == 1 else (
                (c[i] // g) * pow((s // g) % mod, -1, mod)) % mod
    for i in range(min(m, n), m):
        if c[i] % d:
            return False, None
    cosets = []
    for form in forms:
        w = [sum(form[r] * V[r][j] for r in range(n)) for j in range(n)]
        base = sum(w[i] * y0[i] for i in range(n)) % d
        gens = []
        for i in range(min(m, n)):
            s = D[i][i]
            if s == 0:
                gens.append(w[i])
            else:
                g = gcd(abs(s), d)
                gens.append(w[i] * (d // g))
        for i in range(min(m, n), n):
            gens.append(w[i])
        step = d
        for v in gens:
            step = gcd(step, v % d)
        cosets.append((base, step))
    return True, cosets


def coset_values(coset, d):
    base, step = coset
    return sorted((base + t * step) % d for t in range(d // step))


def unit_vector(index, n):
    v = [0] * n
    v[index] = 1
    return v


# ------------------------------------------------------------- calibration system

def build_system(d, rows, bins, scope="all"):
    """Oracle-labelled system over Z/d.

    bins is a list of slots, each a list of (prime, exponent) or empty.
    scope is 'all' (relations hold at every prime of a colliding bin),
    'first' (only the first retained component), or 'none'.
    """
    R, B = len(rows), len(bins)
    V = B * R
    idx = {(i, t): i * R + k for i in range(B) for k, t in enumerate(rows)}
    cache = {}

    def L(t, p):
        key = (t, p)
        if key not in cache:
            cache[key] = elllog(t, d, p)
        return cache[key]

    A, b, meta = [], [], []
    for t in rows:
        row = [0] * V
        for i in range(B):
            row[idx[(i, t)]] = 1
        y = sum(e * L(t, p) for slot in bins for p, e in slot) % d
        A.append(row)
        b.append(y)
        meta.append(("sum", t))
    for i, slot in enumerate(bins):
        if not slot:
            for t in rows:
                row = [0] * V
                row[idx[(i, t)]] = 1
                A.append(row)
                b.append(0)
                meta.append(("empty", i, t))
    if scope != "none":
        seen = set()
        for i, slot in enumerate(bins):
            if not slot:
                continue
            primes = ([p for p, _ in slot] if scope == "all"
                      else [slot[0][0]])
            for s in rows:
                for t in rows:
                    for j in range(d):
                        if all((L(t, p) - j * L(s, p)) % d == 0
                               for p in primes):
                            row = [0] * V
                            row[idx[(i, t)]] = (row[idx[(i, t)]] + 1) % d
                            row[idx[(i, s)]] = (row[idx[(i, s)]] - j) % d
                            if any(row):
                                key = tuple(row)
                                if key not in seen:
                                    seen.add(key)
                                    A.append(row)
                                    b.append(0)
                                    meta.append(("rel", i, s, t, j))
    return A, b, idx, meta


def oracle_solution(d, rows, bins):
    """Bin-sum vector: x_it is the weighted log of the bin's contents."""
    return [sum(e * elllog(t, d, p) for p, e in slot) % d
            for slot in bins for t in rows]


def residuals(A, b, x, d):
    return [sum(A[i][j] * x[j] for j in range(len(x))) % d - b[i] % d
            for i in range(len(A))]


def target_groups(targets):
    groups = {}
    for ell in targets:
        for _, d in prime_power_factors(ell - 1):
            groups.setdefault(d, []).append(ell)
    return groups


def det_mod(M, d):
    k = len(M)
    total = 0
    for perm in permutations(range(k)):
        inv = sum(1 for i in range(k) for j in range(i + 1, k)
                  if perm[i] > perm[j])
        term = 1
        for i in range(k):
            term *= M[i][perm[i]]
        total += (-1 if inv % 2 else 1) * term
    return total % d


def has_unit_entry(rows, p, d):
    return any(gcd(elllog(t, d, p), d) == 1 for t in rows)


def has_unit_minor(rows, primes, d):
    k = len(primes)
    if k == 0:
        return True
    if len(rows) < k:
        return False
    for combo in combinations(rows, k):
        M = [[elllog(t, d, p) for p in primes] for t in combo]
        if gcd(det_mod(M, d), d) == 1:
            return True
    return False


def find_favourable_pool(d, targets, occupied, N, primes, max_extra=8):
    """Deterministic small row pool with a full unit minor and unit entries."""
    base = sorted(set(targets))
    assert all((t - 1) % d == 0 and gcd(t, N) == 1 for t in base)
    candidates = [t for t in primes
                  if t > 2 and (t - 1) % d == 0 and gcd(t, N) == 1
                  and t not in base]
    for extra in range(max_extra + 1):
        for add in combinations(candidates[:max_extra], extra):
            pool = sorted(set(base) | set(add))
            if (all(has_unit_entry(pool, p, d) for p in occupied)
                    and has_unit_minor(pool, occupied, d)):
                return pool
    raise AssertionError(("no favourable row pool", d, targets, occupied))


def recover_record(bins, targets, pools, scope="all"):
    """CRT target rows into W_i; return (Ws, None) or (None, reason)."""
    groups = target_groups(targets)
    target_product = prod(targets)
    N = prod(p ** e for slot in bins for p, e in slot)
    assert target_product > N
    cosets = {}
    for d in sorted(pools):
        pool = pools[d]
        A, b, idx, meta = build_system(d, pool, bins, scope)
        forms, keys = [], []
        for i in range(len(bins)):
            for ell in groups[d]:
                if ell not in pool:
                    return None, ("target row missing", d, ell)
                forms.append(unit_vector(idx[(i, ell)], len(A[0])))
                keys.append((i, ell, d))
        consistent, parts = snf_classify(A, b, d, forms, len(A[0]))
        if not consistent:
            return None, ("inconsistent", d)
        for key, coset in zip(keys, parts):
            cosets[key] = coset
    Ws = []
    for i, slot in enumerate(bins):
        residues = []
        for ell in targets:
            pieces = []
            for _, dd in prime_power_factors(ell - 1):
                coset = cosets.get((i, ell, dd))
                if coset is None:
                    return None, ("missing coset", i, ell, dd)
                if coset[1] != dd:
                    return None, ("ambiguous", i, ell, dd, coset)
                pieces.append((coset[0], dd))
            log = crt(pieces)
            residues.append((pow(primitive(ell), log, ell), ell))
        Ws.append(crt(residues) % target_product)
    return Ws, None


def canonical_record(pairs, slots):
    pairs = sorted(pairs)
    return pairs + [(0, 0)] * (slots - len(pairs))


def validate_record(candidate, N, slots):
    if len(candidate) > slots:
        return False, "too many slots"
    if any(base < 2 or exponent < 1 for base, exponent in candidate):
        return False, "bad base or exponent"
    if len({base for base, _ in candidate}) != len(candidate):
        return False, "duplicate base"
    if any(not is_prime(base) for base, _ in candidate):
        return False, "composite base"
    if prod(base ** exponent for base, exponent in candidate) != N:
        return False, "wrong product"
    return True, "ok"


def record_from_W(Ws):
    pairs = []
    for W in Ws:
        if W == 1:
            continue
        rec = prime_power_record(W)
        if rec is None:
            return None, ("not a prime power with prime base", W)
        pairs.append(rec)
    return sorted(pairs), None


def brute_solutions(A, b, d, n):
    sols = []
    for x in product(range(d), repeat=n):
        if all(sum(A[i][j] * x[j] for j in range(n)) % d == b[i] % d
               for i in range(len(A))):
            sols.append(x)
    return sols


def brute_form_values(sols, form, d):
    return sorted({sum(form[j] * x[j] for j in range(len(form))) % d
                   for x in sols})


def check(name, condition, detail=""):
    assert condition, (name, detail)
    print(f"PASS {name}" + (f" [{detail}]" if detail else ""))


# ---------------------------------------------------------------------- tests

def test_mixed_p2q():
    N = 45
    bins = [[(3, 2)], [(5, 1)], []]
    targets = [7, 11, 13]
    groups = target_groups(targets)
    occupied = [p for slot in bins if len(slot) == 1 for p, _ in slot]
    primes = sieve(2000)
    pools = {d: find_favourable_pool(d, ts, occupied, N, primes)
             for d, ts in sorted(groups.items())}
    check("mixed p^2 q: favourable pools",
          all(t in pools[d] for d, ts in groups.items() for t in ts),
          str(pools))
    Ws, err = recover_record(bins, targets, pools)
    check("mixed p^2 q: CRT weighted values", err is None and Ws == [9, 5, 1],
          f"W={Ws}, err={err}")
    pairs, err = record_from_W(Ws)
    check("mixed p^2 q: exact prime powers", err is None
          and pairs == [(3, 2), (5, 1)], str(pairs))
    check("mixed p^2 q: sorted product", validate_record(pairs, N, len(bins))[0],
          f"product={prod(p ** e for p, e in pairs)}")
    check("mixed p^2 q: padding",
          canonical_record(pairs, len(bins)) == [(3, 2), (5, 1), (0, 0)],
          str(canonical_record(pairs, len(bins))))
    # Small-parameter exhaustive cross-check of every variable in each system.
    for d in sorted(pools):
        A, b, idx, meta = build_system(d, pools[d], bins)
        V = len(A[0])
        sols = brute_solutions(A, b, d, V)
        consistent, cosets = snf_classify(
            A, b, d, [unit_vector(j, V) for j in range(V)], V)
        check(f"exhaustive d={d}: consistency", consistent == bool(sols),
              f"|Z/{d}|^{V}={d ** V}, solutions={len(sols)}")
        for j, coset in enumerate(cosets):
            check(f"exhaustive d={d}: variable {j} coset",
                  brute_form_values(sols, unit_vector(j, V), d) ==
                  coset_values(coset, d),
                  f"coset={coset}")
        x = oracle_solution(d, pools[d], bins)
        check(f"exhaustive d={d}: oracle solution", not any(residuals(A, b, x, d)),
              f"residuals={residuals(A, b, x, d)}")


def test_prime_powers():
    for N, factors, targets in [
        (81, [(3, 4)], [5, 7, 11, 13]),
        (32, [(2, 5)], [3, 5, 7, 11]),
    ]:
        bins = [[(p, e) for p, e in factors], []]
        groups = target_groups(targets)
        occupied = [p for slot in bins if len(slot) == 1 for p, _ in slot]
        primes = sieve(2000)
        pools = {d: find_favourable_pool(d, ts, occupied, N, primes)
                 for d, ts in sorted(groups.items())}
        Ws, err = recover_record(bins, targets, pools)
        check(f"prime power N={N}: weighted values",
              err is None and Ws == [N, 1], f"W={Ws}, err={err}")
        pairs, err = record_from_W(Ws)
        check(f"prime power N={N}: exact base/exponent", err is None
              and pairs == factors, str(pairs))
        check(f"prime power N={N}: sorted product",
              validate_record(pairs, N, len(bins))[0], str(pairs))
        check(f"prime power N={N}: even modulus present",
              any(d % 2 == 0 for d in pools), f"moduli={sorted(pools)}")
        for d in sorted(pools):
            if d % 2 == 0:
                A, b, idx, meta = build_system(d, pools[d], bins)
                V = len(A[0])
                sols = brute_solutions(A, b, d, V)
                consistent, cosets = snf_classify(
                    A, b, d, [unit_vector(j, V) for j in range(V)], V)
                check(f"prime power N={N}: exhaustive even d={d}",
                      consistent == bool(sols)
                      and all(brute_form_values(sols, unit_vector(j, V), d) ==
                              coset_values(cosets[j], d) for j in range(V)),
                      f"|solutions|={len(sols)}")


def test_mixed_with_two():
    N, factors = 12, [(2, 2), (3, 1)]
    bins = [[(2, 2)], [(3, 1)], []]
    targets = [5, 7, 11]
    groups = target_groups(targets)
    occupied = [p for slot in bins if len(slot) == 1 for p, _ in slot]
    primes = sieve(2000)
    pools = {d: find_favourable_pool(d, ts, occupied, N, primes)
             for d, ts in sorted(groups.items())}
    Ws, err = recover_record(bins, targets, pools)
    check("mixed 2^2*3: weighted values", err is None and Ws == [4, 3, 1],
          f"W={Ws}, err={err}")
    pairs, err = record_from_W(Ws)
    check("mixed 2^2*3: exact powers", err is None and pairs == factors,
          str(pairs))
    check("mixed 2^2*3: sorted product",
          validate_record(pairs, N, len(bins))[0], str(pairs))


def test_collision_and_nonseparated():
    N = 45
    targets = [7, 11, 13]
    pools = {2: [7, 11, 13], 3: [7, 13], 4: [13, 17], 5: [11, 31]}
    collision = [[(3, 2), (5, 1)], [], []]
    A, b, idx, meta = build_system(2, pools[2], collision, scope="all")
    x = oracle_solution(2, pools[2], collision)
    check("collision, all components: oracle bin-sum witness",
          not any(residuals(A, b, x, 2)),
          f"residuals={residuals(A, b, x, 2)}")
    Ws, err = recover_record(collision, targets, pools, scope="all")
    check("collision, all components: consistent weighted value",
          err is None and Ws == [45, 1, 1], f"W={Ws}, err={err}")
    pairs, err = record_from_W(Ws)
    check("collision, all components: composite W rejected", pairs is None,
          str(err))
    check("collision, all components: impostor product check",
          prod(b ** e for b, e in [(45, 1)]) == N
          and not validate_record([(45, 1)], N, 3)[0],
          "product 45 is correct but the base is composite")

    # A retained single component sees only 3, while the sum also contains 5.
    A, b, idx, meta = build_system(2, pools[2], collision, scope="first")
    x = oracle_solution(2, pools[2], collision)
    check("collision, representative component: bin-sum witness violates",
          any(residuals(A, b, x, 2)),
          f"violations={[i for i, r in enumerate(residuals(A, b, x, 2)) if r]}")
    check("collision, representative component: inconsistency",
          not snf_classify(A, b, 2, [], len(A[0]))[0],
          f"d=2, equations={len(A)}")
    brute = brute_solutions(A, b, 2, len(A[0]))
    check("collision, representative component: exhaustive no solution",
          brute == [], f"|solutions|={len(brute)}")
    _, err = recover_record(collision, targets, pools, scope="first")
    check("collision record gate rejects inconsistency",
          err is not None and err[0] == "inconsistent", str(err))

    # Two bins whose columns over d=2 are identical: only the sum is known.
    nonsep_bins = [[(3, 2)], [(5, 1)], []]
    nonsep_targets = [7, 11]
    nonsep_pools = {2: [7, 11], 3: [7, 13], 5: [11, 31]}
    A, b, idx, meta = build_system(2, nonsep_pools[2], nonsep_bins)
    forms = [unit_vector(idx[(0, 7)], len(A[0]))]
    consistent, cosets = snf_classify(A, b, 2, forms, len(A[0]))
    check("non-separated bins: ambiguous target coset",
          consistent and cosets[0][1] != 2,
          f"x_(0,7) feasible set={coset_values(cosets[0], 2)}")
    Ws, err = recover_record(nonsep_bins, nonsep_targets, nonsep_pools)
    check("non-separated bins: record gate rejects ambiguity",
          err is not None and err[0] == "ambiguous", str(err))


def test_erasures_and_inconsistent():
    bins = [[(3, 2)], [(5, 1)], []]
    # Use the d=3 system: six variables, enough structure and small enough for
    # exhaustive comparison of every erasure mask in the scoped sweep below.
    pool = [7, 13]
    d = 3
    A, b, idx, meta = build_system(d, pool, bins)
    n = len(A[0])
    forms = [unit_vector(j, n) for j in range(n)]
    full_ok, _ = snf_classify(A, b, d, forms, n)
    check("erasure base system is consistent", full_ok,
          f"equations={len(A)}, variables={n}")

    # All erasure masks up through size three, plus a scoped larger sample.
    masks = [mask for size in range(4)
             for mask in combinations(range(len(A)), size)]
    larger = [(0, 1, 2, 3), (1, 3, 4, 5), (0, 2, 4, 6), (2, 3, 5, 6, 7)]
    masks += [tuple(sorted(set(m))) for m in larger if max(m) < len(A)]

    exact = 0
    ambiguous = 0
    target_ambiguous = None
    for mask in masks:
        keep = [r for r in range(len(A)) if r not in mask]
        A2 = [A[r] for r in keep]
        b2 = [b[r] for r in keep]
        sols = brute_solutions(A2, b2, d, n)
        ok, cosets = snf_classify(A2, b2, d, forms, n)
        if ok != bool(sols):
            exact = -10 ** 9
            break
        for j, coset in enumerate(cosets):
            if brute_form_values(sols, forms[j], d) != coset_values(coset, d):
                exact = -10 ** 9
                break
        if exact < 0:
            break
        exact += 1
        if any(coset[1] != d for coset in cosets):
            ambiguous += 1
        if cosets[idx[(0, 7)]][1] != d and target_ambiguous is None:
            target_ambiguous = (mask, cosets[idx[(0, 7)]])
    check("arbitrary erasures: every coset matches exhaustive search",
          exact == len(masks), f"{exact}/{len(masks)} masks exact")
    check("arbitrary erasures: some target becomes ambiguous",
          target_ambiguous is not None and ambiguous > 0,
          f"ambiguous masks={ambiguous}/{len(masks)}, first={target_ambiguous}")

    # Inconsistent equation: append x_(0,7) = wrong value.
    x0 = oracle_solution(d, pool, bins)
    expected = x0[idx[(0, 7)]]
    form = unit_vector(idx[(0, 7)], n)
    wrong = (expected + 1) % d
    ok, _ = snf_classify(A + [form], b + [wrong], d, [], n)
    check("inconsistent appended equation: exact infeasibility", not ok,
          f"x_(0,7)={wrong} against expected {expected}")
    check("inconsistent appended equation: exhaustive no solution",
          brute_solutions(A + [form], b + [wrong], d, n) == [], "0 solutions")

    # Inconsistent dependent row: change one true relation's right side.
    rel = next(i for i, m in enumerate(meta) if m[0] == "rel")
    b2 = b[:]
    b2[rel] = (b2[rel] + 1) % d
    ok, _ = snf_classify(A, b2, d, [], n)
    check("inconsistent relation RHS: exact infeasibility", not ok,
          f"row {rel}, {meta[rel]}")
    check("inconsistent relation RHS: exhaustive no solution",
          brute_solutions(A, b2, d, n) == [], "0 solutions")

    # Small deterministic nonunit examples, including a free direction.
    for d2, A2, b2, forms2, n2, expected2 in [
        (4, [[2]], [2], [[1]], 1, [[1, 3]]),
        (4, [[2]], [1], [[1]], 1, None),
        (9, [[3]], [3], [[1]], 1, [[1, 4, 7]]),
        (9, [[3, 0]], [0], [[1, 0], [0, 1]], 2,
         [[0, 3, 6], list(range(9))]),
    ]:
        ok, cosets = snf_classify(A2, b2, d2, forms2, n2)
        if expected2 is None:
            check(f"nonunit mod {d2}: infeasible 2x=1", not ok, "")
        else:
            got = [coset_values(c, d2) for c in cosets]
            check(f"nonunit mod {d2}: exact cosets", ok and got == expected2,
                  str(got))


def test_composite_impostors():
    N = 45
    true_pairs = [(3, 2), (5, 1)]
    assert record_from_W([5, 1, 9]) == ([(3, 2), (5, 1)], None)
    assert record_from_W([0, 5, 9])[0] is None
    check("true record validates", validate_record(true_pairs, N, 3)[0],
          str(true_pairs))
    impostors = [
        [(9, 1), (5, 1)],
        [(15, 1), (3, 1)],
        [(45, 1)],
        [(3, 1), (15, 1)],
    ]
    for cand in impostors:
        product_ok = prod(b ** e for b, e in cand) == N
        ok, why = validate_record(cand, N, 3)
        check("composite impostor with correct product rejected",
              product_ok and not ok and why == "composite base",
              f"{cand}, product={prod(b ** e for b, e in cand)}, reason={why}")
    bad, why = validate_record([(3, 1), (5, 1)], N, 3)
    wrong_product = prod(b ** e for b, e in [(3, 1), (5, 1)])
    check("wrong product rejected", not bad and why == "wrong product",
          f"product={wrong_product}, reason={why}")
    # Correct-product composite impostors for the prime-power fixture N=81.
    for cand in [[(9, 2)], [(3, 2), (9, 1)], [(27, 1), (3, 1)]]:
        product_ok = prod(b ** e for b, e in cand) == 81
        ok, why = validate_record(cand, 81, 2)
        check("prime-power composite impostor with correct product rejected",
              product_ok and not ok and why == "composite base",
              f"{cand}, product={prod(b ** e for b, e in cand)}, reason={why}")
    # The exact-power extractor is not a primality proof for an arbitrary base.
    for W, expected in [(4, (2, 2)), (8, (2, 3)), (9, (3, 2)),
                        (16, (2, 4)), (25, (5, 2)), (27, (3, 3)),
                        (32, (2, 5)), (64, (2, 6)), (81, (3, 4))]:
        check(f"exact power {W} is {expected}", prime_power_record(W) == expected,
              "")
    check("composite non-power 45 has no prime-power record",
          prime_power_record(45) is None, "")
    check("composite square 36 has no prime-power record",
          prime_power_record(36) is None, "")


def test_solver_fuzz():
    import random
    rng = random.Random(20261209)
    for d in [2, 4, 8, 9]:
        for trial in range(40):
            n = rng.randint(1, 3)
            m = rng.randint(0, 5)
            A = [[rng.randrange(d) for _ in range(n)] for _ in range(m)]
            b = [rng.randrange(d) for _ in range(m)]
            forms = [[rng.randrange(d) for _ in range(n)] for _ in range(3)]
            sols = brute_solutions(A, b, d, n)
            ok, cosets = snf_classify(A, b, d, forms, n)
            assert ok == bool(sols), (d, trial, "consistency")
            if ok:
                for form, coset in zip(forms, cosets):
                    assert brute_form_values(sols, form, d) == \
                        coset_values(coset, d), (d, trial, "coset")
        check(f"fuzz mod {d}: 40 random systems exact", True,
              "checked against exhaustive search, nonunit entries included")


def main():
    test_mixed_p2q()
    test_prime_powers()
    test_mixed_with_two()
    test_collision_and_nonseparated()
    test_erasures_and_inconsistent()
    test_composite_impostors()
    test_solver_fuzz()
    print("All scoped general-PZK calibration-record controls passed")
    print("Oracle-labelled reference only: no public square-predicate decision is claimed")


if __name__ == "__main__":
    main()
