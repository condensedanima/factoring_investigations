"""Small controls for log/fixed-quartic-decision-round.md; Python 3, stdlib.

The fixture knows 31 and 37. It checks scalar quartic decisions directly at
31*37; it is not a procedure for splitting an input integer.
"""

from itertools import combinations, permutations, product
from math import gcd, lcm


def quartic(t, y):
    return (y * y - t) ** 2 - 8 * y + 4 * t + 12


def rotate(word):
    return word[1:] + word[:1]


def add(left, right):
    return tuple(a ^ b for a, b in zip(left, right))


def sign(x, p):
    assert x % p
    return int(pow(x, (p - 1) // 2, p) != 1)


def quartic_controls():
    p, q = 31, 37
    n = p * q
    zero = (0, 0, 0)
    even = [word for word in product(range(2), repeat=3) if sum(word) % 2 == 0]

    # At the split prime use trace-zero projective triples (a,-1-a,1).
    # At the inert prime fix a regular irreducible Shanks cubic. One local
    # scalar for each relative sign class suffices for this finite fixture.
    split_scalars = {}
    for a in range(1, p - 1):
        b = (a, -a - 1, 1)
        x = [u * pow(v, -1, p) % p for u, v in zip(b, rotate(b))]
        t = sum(x) % p
        if (t * t + 3 * t + 9) % p:
            word = tuple(sign(i, p) for i in x)
            split_scalars.setdefault(word, t)
            assert sum(quartic(t, y) % p == 0 for y in range(p)) == (4 if word == zero else 0)
    assert set(split_scalars) == set(even)
    inert = next(t for t in range(q) if (t * t + 3 * t + 9) % q and all(
        (x**3 - t * x * x - (t + 3) * x - 1) % q for x in range(q)))
    assert sum(quartic(inert, y) % q == 0 for y in range(q)) == 1
    membership = {}
    for word, s in split_scalars.items():
        t = s + p * ((inert - s) * pow(p, -1, q) % q)
        assert gcd(t * t + 3 * t + 9, n) == 1
        membership[word] = any(quartic(t, y) % n == 0 for y in range(n))
    assert [w for w in even if membership[w]] == [zero]

    # Each pivot and its deck translate label all Kummer classes. Adding the
    # norm bit gives back all three input signs, with the pivot fixing a
    # cyclic convention rather than choosing a CRT component as a ring value.
    for pivot in even[1:]:
        deck = rotate(pivot)
        candidates = [zero, pivot, deck, add(pivot, deck)]
        for source in product(range(2), repeat=3):
            want = add(source, rotate(source))
            hits = [shift for shift in candidates if membership[add(want, shift)]]
            assert hits == [want]
            norm_bit = sum(source) % 2
            decode = [w for w in product(range(2), repeat=3)
                      if add(w, rotate(w)) == hits[0] and sum(w) % 2 == norm_bit]
            assert decode == [source]

    # A statistical bit can miss two of the three nonsquare classes. Its
    # C3-symmetrization separates zero without ever promising a pointwise
    # classifier on those nonsquares. The three probabilities are counted,
    # not estimated in this test.
    lone_class = (0, 1, 1)
    for w in even:
        rotations = [w, rotate(w), rotate(rotate(w))]
        assert rotations.count(lone_class) == (0 if w == zero else 1)
    print('Mixed cubic: four actual conic decisions; all 24 pivot/sign decodings passed.')


def order(perm):
    value = tuple(range(len(perm)))
    identity = value
    for k in range(1, 13):
        value = tuple(perm[i] for i in value)
        if value == identity:
            return k
    raise AssertionError(perm)


def group_controls():
    a4 = [p for p in permutations(range(4)) if sum(
        p[i] > p[j] for i, j in combinations(range(4), 2)) % 2 == 0]
    orders = [order(p) for p in a4]
    assert [orders.count(i) for i in (1, 2, 3)] == [1, 3, 8]
    assert lcm(*orders) == 6
    homs = [sum(d % i == 0 for i in orders) for d in (4, 5, 6, 7, 9, 25)]
    assert homs == [4, 1, 12, 1, 9, 1]
    for h in (3, 5, 7):
        even = {w for w in product(range(2), repeat=h) if sum(w) % 2 == 0}
        assert {add(w, rotate(w)) for w in even} == even
    print('Hom(C_d,A4) for d=4,5,6,7,9,25: 4,1,12,1,9,1; [C_h,V]=V for h=3,5,7.')


def prime_divisors(n):
    divisors = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            divisors.append(d)
            while n % d == 0:
                n //= d
        d += 1
    return divisors + ([n] if n > 1 else [])


def cyclic_controls():
    p, q = 31, 37
    # Enumerate only small prime conductors on the *same* toy modulus.
    # The order-five cyclotomic data are ground truth for the counterexample.
    rows = {}
    for ell in range(11, 501, 10):
        if ell in (p, q) or prime_divisors(ell) != [ell]:
            continue
        factors = prime_divisors(ell - 1)
        g = next(x for x in range(2, ell) if all(pow(x, (ell-1)//t, ell) != 1 for t in factors))
        labels = {pow(g, j, ell): j % 5 for j in range(ell - 1)}
        row = labels[p % ell], labels[q % ell]
        assert sum(row) % 5 == labels[p * q % ell]
        rows.setdefault((sum(row) % 5, 0 in row), (ell, row))
    collisions = [(s, rows[s, True], rows[s, False]) for s in range(1, 5)
                  if (s, True) in rows and (s, False) in rows]
    assert collisions
    s, (ell_a, a), (ell_b, b) = collisions[0]
    print(f'At 31*37, C5 rows {ell_a}:{a} and {ell_b}:{b} have aggregate {s}; only one has a zero.')


if __name__ == '__main__':
    quartic_controls()
    group_controls()
    cyclic_controls()
