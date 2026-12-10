"""2 mod a semiprime N = 7 mod 8: continued-fraction middle denominator.

python3 checks/native_two_pell_midpoint.py [N [--pairs] [--limit steps_per_walk]]
No N: run the small controls and the matched, rough-neighbor panel. Stdlib only.
"""
from argparse import ArgumentParser
from itertools import combinations
from math import gcd, isqrt
from platform import python_version
from typing import NamedTuple


class Hit(NamedTuple):
    kind: str
    value: int | None
    steps: int


def rows(n, multiplier, limit):
    """Signed norm of convergent j-1 is (-1)^j q; retain its numerator mod N."""
    if n < 15 or n % 8 != 7 or multiplier not in (1, 2):
        raise ValueError('expected a semiprime N = 7 mod 8 and multiplier 1 or 2')
    d = multiplier*n
    a0 = isqrt(d)
    p, q = 0, 1                   # Complete quotient (sqrt(d) + p)/q
    x0, x1 = 0, 1                 # Two preceding convergent numerators mod N
    j = 0
    while limit is None or j < limit:
        j += 1
        a = (a0+p)//q
        x0, x1 = x1, (a*x1+x0) % n
        p = a*q-p
        q = (d-p*p)//q
        yield j, q, x1


def walk(n, multiplier, limit=None):
    """Return a checked divisor, a checked root of 2, or a budget miss."""
    for j, q, x1 in rows(n, multiplier, limit):
        if q == 2:
            if x1*x1 % n != 2:
                raise ArithmeticError('invalid dyadic certificate')
            return Hit('root', x1, j)
        g = gcd(q, n)
        if 1 < g < n:
            return Hit('divisor', g, j)
        if q == 1:
            raise ArithmeticError('returned to the principal denominator without a witness')
    return Hit('miss', None, limit)


def combine(n, first, second):
    """Use a divisor as is, or compare the two possible public roots."""
    for h in (first, second):
        if h.kind == 'divisor':
            return 'divisor', h.value
    if first.kind == second.kind == 'root':
        g = gcd(first.value-second.value, n)
        if 1 < g < n:
            return 'cross-divisor', g
    for h in (first, second):
        if h.kind == 'root':
            return 'root', h.value
    return 'miss', None


def bucket_key(j, odd):
    # Equal odd square classes have equal valuations mod 2 and unit characters.
    key = (j % 2)*8 + odd % 8
    for prime in (3, 5):
        u, parity = odd, 0
        while u % prime == 0:
            u //= prime
            parity ^= 1
        key = 4*key + 2*parity + (pow(u, (prime-1)//2, prime) != 1)
    return key


def pairs(n, limit):
    """Seek signed norms in the same square class up to a factor of two."""
    # Virtual norm 1 includes ordinary and twice-square single denominators.
    buckets = {bucket_key(0, 1): [(1, 0, 1, (0, 0))]}
    for pair in zip(rows(n, 1, limit), rows(n, 2, limit)):
        for m, (j, q, x) in enumerate(pair, 1):
            row = (m, j)
            g = gcd(q, n)
            if 1 < g < n:
                return ('divisor', g), (row,)
            v = (q & -q).bit_length()-1
            odd = q >> v
            bucket = buckets.setdefault(bucket_key(j, odd), [])
            for old, w, y, other in bucket:
                product = odd*old
                t = isqrt(product)
                if t*t != product:
                    continue
                t <<= (v+w)//2
                xy = x*y % n
                if (v+w) % 2:
                    return ('root', xy*pow(t, -1, n) % n), (other, row)
                g = gcd(xy-t, n)
                if 1 < g < n:
                    return ('divisor', g), (other, row)
            bucket.append((odd, v, x, row))
    return ('miss', None), ()


def bit(n, result):
    kind, value = result
    if kind == 'miss':
        return None
    if kind == 'root':
        assert value*value % n == 2
        return True
    assert 1 < value < n and n % value == 0
    return value % 8 in (1, 7)    # A proper divisor is prime under the promise.


def run(n, limit=None):
    h, k = (walk(n, m, limit) for m in (1, 2))
    outcome = combine(n, h, k)
    print(f'N={n} limit={limit} N:{h.kind}:{h.value}@{h.steps} '
          f'2N:{k.kind}:{k.value}@{k.steps} {outcome[0]}={outcome[1]} square={bit(n, outcome)}')
    return h, k, outcome


def run_pairs(n, limit):
    result, refs = pairs(n, limit)
    print(f'N={n} pair-limit={limit} rows={refs} {result[0]}={result[1]} square={bit(n, result)}')
    return result


# Everything below here prepares controls. The walks and combiner only receive N.
def prime(r):
    return r == 2 or r > 2 and r % 2 and all(r % d for d in range(3, isqrt(r)+1, 2))


def largest_prime(m):
    d, last = 2, 1
    while d*d <= m:
        while m % d == 0:
            m //= d
            last = d
        d += 1 if d == 2 else 2
    return max(m, last)


def rough_prime(start, residue, modulus):
    r = start + (residue-start) % modulus
    while not (prime(r) and min(largest_prime(r-1), largest_prime(r+1)) > 4096):
        r += modulus
    return r


def controls():
    counts, examples = {}, {}
    for p, q in combinations((r for r in range(3, 200, 2) if prime(r)), 2):
        n = p*q
        if n % 8 != 7:
            continue
        h, k = (walk(n, m) for m in (1, 2))
        result = combine(n, h, k)
        truth = p % 8 in (1, 7)
        for item in ((h.kind, h.value), (k.kind, k.value), result):
            assert bit(n, item) == truth
        assert bit(n, pairs(n, max(h.steps, k.steps))[0]) == truth
        key = result[0]
        counts[key] = counts.get(key, 0)+1
        examples[key] = min(n, examples.get(key, n))
    print(f'Python {python_version()}; all distinct prime pairs below 200: {counts}; smallest: {examples}')
    for n in sorted(set(examples.values()) | {55, 1207}):
        run(n)
    for start in (2**18, 2**19, 2**32):
        for pc in (9, 5):
            p = rough_prime(start, pc, 16)
            q = rough_prime(7*start//4, -pow(p, -1, 4096) % 4096, 4096)
            n = p*q
            rough = min(largest_prime(r+d) for r in (p,q) for d in (-1,1))
            print(f'control p={p} q={q} N%4096={n%4096} min_largest_neighbor_prime={rough}')
            cap = n.bit_length()**2
            paired = run_pairs(n, cap)
            assert bit(n, paired) in (None, pc == 9)
            if start == 2**32:   # Run only the bounded experiment at this scale.
                continue
            h, k, res = run(n)
            assert bit(n, res) == (pc == 9)
            h2, k2, res2 = run(n, cap)
            for full, short in ((h,h2),(k,k2)):
                assert short == (full if full.steps <= cap else Hit('miss', None, cap))
            assert bit(n, res2) in (None, pc == 9)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('N', type=int, nargs='?')
    parser.add_argument('--limit', type=int)
    parser.add_argument('--pairs', action='store_true')
    args = parser.parse_args()
    if args.limit is not None and (args.N is None or args.limit < 0):
        parser.error('--limit needs N and a nonnegative budget')
    if args.N is None:
        if args.pairs:
            parser.error('--pairs needs N')
        controls()
    elif args.pairs:
        run_pairs(args.N, args.N.bit_length()**2 if args.limit is None else args.limit)
    else:
        run(args.N, args.limit)
