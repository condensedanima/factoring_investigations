"""Run: python3 checks/additive_selector_labels.py (CPython 3.14.8, standard library).
Expected split overlaps for 3,5,7,11,13: 0, 1/6, 4/15, 16/45, 25/66.
Expected shared periods modulo 15: 1, 3, 5, 15. With two tags per fixed
share at 5 the wrong-sum compatibility is 37/648. Three one-tag shares at 13
have full common support and TV 20243/287496. For D=11 modulo 15,
P(a=0) has nonzero frequencies 3,6,9,12 besides DC. Last line: Checks passed.
All moduli and their prime powers are fixed fixtures; no factoring routine.
The share experiment has at least one share; an empty predicate list can
use D=1 to select every odd prime.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod


@cache
def units(n):
    return tuple(t for t in range(n) if gcd(t, n) == 1)


@cache
def masks(n, D):
    # (u+vs)^2 in (Z/n)[s]/(s^2-D). The norm tests invertibility.
    squares = Counter(((u*u + D*v*v) % n, 2*u*v % n)
                      for u, v in product(range(n), repeat=2)
                      if gcd(u*u - D*v*v, n) == 1)
    assert len(set(squares.values())) == 1
    # Label each actual masked output by the least scalar in its square coset.
    orbit = {}
    for h in units(n):
        if (h, 0) in orbit:
            continue
        for u, v in squares:
            z = h*u % n, h*v % n
            assert z not in orbit
            orbit[z] = h
    return squares, orbit


def tag_row(n, D, x):
    orbit = masks(n, D)[1]
    row = {}
    for b in units(n):
        for a in range(n):
            h = ((a+x)**2 - D*b*b) % n
            if (h, 0) in orbit:
                row[a, b] = orbit[h, 0]
    return row


def raw_tags(n, D, x):
    # Yield each public (a,b,h*w^2) once. Its number of w-preimages is constant.
    squares, orbit = masks(n, D)
    for b in units(n):
        for a in range(n):
            h = ((a+x)**2 - D*b*b) % n
            if gcd(h, n) == 1:
                for u, v in squares:
                    z = h*u % n, h*v % n
                    assert orbit[z] == orbit[h, 0]
                    yield a, b, z


def splits(D, p):
    return pow(D, (p-1)//2, p) == 1


def check_single(parts, D):
    n = prod(p**e for p, e in parts)
    local = [(p, p**(e-1), splits(D, p)) for p, e in parts]
    squares, orbit = masks(n, D)
    assert squares.total() == prod(l*l*((p-1)**2 if split else p*p-1)
                                   for p, l, split in local)
    assert squares[1, 0] == prod(4 if split else 2 for _, _, split in local)
    selected = [p for p, _, split in local if split]
    m = prod(selected)
    classes = {}
    for h in units(n):
        signs = tuple(pow(h, (p-1)//2, p) for p in selected)
        assert classes.setdefault(signs, orbit[h, 0]) == orbit[h, 0]
    assert len(set(classes.values())) == len(classes) == 2**len(selected)
    if len(parts) > 1:
        moduli = (p*l for p, l, _ in local)
        localsq = [(q, masks(q, D % q)[0]) for q in moduli]
        assert len(squares) == prod(len(sq) for _, sq in localsq)
        for (u, v), multiplicity in squares.items():
            assert multiplicity == prod(sq[u % q, v % q] for q, sq in localsq)

    base = tag_row(n, D, 0)
    a_per_b = prod(l*(p-2 if split else p) for p, l, split in local)
    assert Counter(b for a, b in base) == dict.fromkeys(units(n), a_per_b)
    for d in range(n):
        other = tag_row(n, D, d) if d else base
        compatible = sum(other.get(ab) == c for ab, c in base.items())
        # Each compatible (a,b) contributes exactly |squares| raw outputs.
        assert len(other) == len(base)
        assert compatible == prod(l*l*((p-3)**2//2 if split and d % p else
                                       (p-1)*(p-2 if split else p))
                                  for p, l, split in local)
        assert (base == other) == (d % m == 0)
        if d == 1:
            nonzero_overlap = Fraction(compatible, len(base))
    return nonzero_overlap


@cache
def columns(n, D):
    # At fixed b and actual square coset, these are all accepted t=a+x.
    cols = defaultdict(list)
    for (t, b), code in tag_row(n, D, 0).items():
        cols[b, code].append(t)
    return cols


def sum_counts(n, residue_sets):
    counts = [0]*n
    counts[0] = 1
    for residues in residue_sets:
        new = [0]*n
        for u, times in enumerate(counts):
            if times:
                for v in residues:
                    new[(u+v) % n] += times
        counts = new
    return counts


def check_raw_shares(n, Ds, histograms):
    # Enumerate actual shares and uncompressed masks independently of convolution.
    rows = [[tuple(raw_tags(n, D, v)) for v in range(n)] for D in Ds]
    orbits = [masks(n, D)[1] for D in Ds]
    for x in range(n):
        direct = Counter()
        for head in product(range(n), repeat=len(Ds)-1):
            shares = (*head, (x-sum(head)) % n)
            direct.update(product(*(r[v] for r, v in zip(rows, shares))))
        assert direct.total() == n**(len(Ds)-1)*prod(len(r[0]) for r in rows)
        for transcript, count in direct.items():
            keys = tuple((b, orbit[z]) for (_, b, z), orbit in zip(transcript, orbits))
            t = (x + sum(a for a, _, _ in transcript)) % n
            assert count == histograms[keys][t]


def check_shared(n, primes, Ds, *, raw=False, full_support=False):
    # For any fixed public vector, t_i=a_i+x_i determines share x_i.
    # The number of compatible share tuples is the convolution at x+sum(a_i).
    cols = [columns(n, D) for D in Ds]
    periods = set(range(1, n))
    marginal = [0]*n
    histograms = {} if raw else None
    variation = 0
    for keys in product(*cols):
        counts = sum_counts(n, (c[k] for c, k in zip(cols, keys)))
        if periods:
            periods = {d for d in periods if all(v == counts[(t+d) % n]
                                                 for t, v in enumerate(counts))}
        for t, v in enumerate(counts):
            marginal[t] += v
        if raw:
            histograms[keys] = counts
        if full_support:
            assert all(counts)
            variation += sum(abs(v-counts[t-1]) for t, v in enumerate(counts))
    total = sum(marginal)
    assert total == prod(sum(map(len, c.values())) for c in cols)
    common = [p for p in primes if all(splits(D, p) for D in Ds)]
    m = prod(common)
    assert periods == set(range(m, n, m))
    for p in primes:
        lam = Fraction(2, (p-1)*(p-2))**len(Ds) if p in common else Fraction(0)
        for t in range(p):
            mass = Fraction(sum(marginal[t::p]), total)
            assert mass == (1-lam)/p + (lam if t == 0 else 0)
    if raw:
        check_raw_shares(n, Ds, histograms)
    if full_support:
        tv = Fraction(variation, 2*total)
        assert tv == Fraction(20243, 287496)
        print(f"Three one-tag shares modulo {n}: full common support, TV(0,1)={tv}")
    return m


def check_repeated_shares():
    # Translate a to center the actual share at 0. For each raw transcript
    # retain every compatible displacement; repeated tags intersect these sets.
    n = 5
    single = []
    for D in (1, 4):
        rows = [set(raw_tags(n, D, x)) for x in range(n)]
        single.append(Counter(frozenset(d for d in range(n) if z in rows[d]) for z in rows[0]))
    wrong_sum = []
    for k in (1, 2):
        repeated = []
        for one in single:
            counts = one
            if k == 2:
                counts = Counter()
                for (u, cu), (v, cv) in product(one.items(), repeat=2):
                    counts[u & v] += cu*cv
            repeated.append(counts)
            for d in range(1, n):
                hits = sum(c for u, c in counts.items() if d in u)
                assert Fraction(hits, counts.total()) == Fraction(1, 6)**k
        left, right = repeated
        hits = sum(cu*cv for u, cu in left.items() for v, cv in right.items()
                   if any((1-d) % n in v for d in u))
        wrong_sum.append(Fraction(hits, left.total()*right.total()))
    assert wrong_sum == [Fraction(7, 18), Fraction(37, 648)]
    print("Two tags per fixed share modulo 5: wrong-sum compatibility", wrong_sum[1])


def fourier15(values, k):
    # Unnormalized DFT in Q[z]/Phi_15(z), z a primitive fifteenth root.
    coeff = [0]*15
    for x, v in enumerate(values):
        coeff[-k*x % 15] += v
    lower = (1, -1, 0, 1, -1, 1, 0, -1)  # Phi_15 = z^8 + lower terms
    for j in range(14, 7, -1):
        for i, c in enumerate(lower):
            coeff[j-8+i] -= coeff[j]*c
    return tuple(coeff[:8])


def check_public_fourier():
    n, D = 15, 11  # D nonsquare at 3, square at 5; product of signs -1.
    event = []
    for x in range(n):
        tags = tuple(raw_tags(n, D, x))
        event.append(Fraction(sum(a == 0 for a, _, _ in tags), len(tags)))
    assert event == [Fraction(1, 9) if x % 5 == 0 else Fraction(1, 18) for x in range(n)]
    transform = [fourier15(event, k) for k in range(n)]
    nonzero = [k for k in range(1, n) if any(transform[k])]
    assert transform[0] == (1, 0, 0, 0, 0, 0, 0, 0)
    assert nonzero == [3, 6, 9, 12]
    for k in nonzero:
        assert gcd(k, n) == 3 and transform[k] == (Fraction(1, 6), 0, 0, 0, 0, 0, 0, 0)
    print("D=11 modulo 15, P(a=0): non-DC Fourier support", nonzero)


def main():
    overlaps = []
    for p in (3, 5, 7, 11, 13):
        for D in range(1, p):
            overlap = check_single(((p, 1),), D)
            if D == 1:
                overlaps.append(str(overlap))
    print("Split one-tag overlaps (3,5,7,11,13):", ", ".join(overlaps))
    for p, e in ((3, 2), (3, 3), (5, 2)):
        for D in (1, 2, p+1, p+2):
            check_single(((p, e),), D)
    selectors = (1, 2, 7, 11)  # modulo 15: both, neither, 3 only, 5 only
    for e in (1, 2):
        for D in selectors:
            check_single(((3, e), (5, 1)), D)
    periods = {check_shared(15, (3, 5), Ds) for Ds in product(selectors, repeat=2)}
    assert periods == {1, 3, 5, 15}
    print("Shared periods modulo 15:", sorted(periods))
    for Ds in ((1, 4), (1, 2)):
        check_shared(9, (3,), Ds)
    check_shared(5, (5,), (1, 4), raw=True)
    check_shared(3, (3,), (1, 2, 1), raw=True)
    check_shared(13, (13,), (1, 1, 1), full_support=True)
    check_repeated_shares()
    check_public_fourier()
    # Oddness matters. At 8 the same residue modulo 2 need not give the same law.
    assert (0, 1, (7, 0)) in set(raw_tags(8, 1, 0)) - set(raw_tags(8, 1, 2))
    print("Checks passed.")


if __name__ == "__main__":
    main()
