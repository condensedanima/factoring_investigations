"""Run: python3 checks/additive_interval_phase.py (CPython 3.14.8, standard library).
All large periods are planted. This checks finite interval laws, not a factor oracle
or an SZK circuit. Intervals contain H consecutive integers, including the start.

Example: N=5621760, m=124928, q=N/m=45, L=19. At P=m+3 and ell=7,
H=2230. Residue b=3 gives K=749567=6m-1; b=2 gives K=767414=6m+17846.
Their ideal TVs are 1/2230 and 1. At the bad public scale P=131072, ell=2,
b=1 gives K=2745344=22m-3072 and H=8192: both TV and information are 3/8.
An entropy test at a fixed threshold of 3/8 would have zero gap.

Expected after the version line:
  Cyclic TV, wrapped intervals and noisy encodings passed
  Good-scale CRT=45; bad-scale information=3/8; alias CRT=420
  Small-prime, prime-power, cofactor and strict endpoint controls passed
  Dither: 669 scales, 54858 leaves, 170 exceptional seeds out of 16777216
"""
from collections import Counter
from fractions import Fraction as F
from itertools import count
from math import fsum, isclose, log2, prod
from sys import version


def nint(a, b):
    return (2*a + b) // (2*b)  # ties toward +infinity, including negative a


def shift(N, P, ell, b):
    return nint(N - b*P, ell)


def lattice_tv(m, H, K):
    """H = qm+t: the q full turns cancel, leaving two t-arcs on Z/m."""
    t = H % m
    return F(min(K % m, (-K) % m, t, m-t), H)


def tv(a, b):
    assert a.total() == b.total()
    return F(sum(abs(a[x]-b[x]) for x in a.keys() | b.keys()), 2*a.total())


def entropy(law):
    total = law.total()
    return fsum(w/total * log2(total/w) for w in law.values() if w)


def information(a, b):
    assert a.total() == b.total()
    return entropy(a+b) - (entropy(a)+entropy(b))/2


def product_law(a, b):
    return Counter({(x, y): v*w for x, v in a.items() for y, w in b.items()})


def check_laws():
    for m in range(1, 10):
        N = 3*m
        for H in range(1, 2*m+4):
            start = N-1  # compare actual intervals wrapping on Z/N, then project
            a = Counter(((start+j) % N) % m for j in range(H))
            for K in range(-m-1, m+2):
                b = Counter(((start+K+j) % N) % m for j in range(H))
                v = lattice_tv(m, H, K)
                assert tv(a, b) == v
                if H <= m:  # on overlap U is fair; outside overlap Y determines U
                    assert isclose(information(a, b), float(v), abs_tol=1e-13)
    assert lattice_tv(7, 16, 3) == F(1, 8)  # two complete turns and a two-point tail

    # A binary symmetric channel: I is generally NOT the output TV. With far
    # disjoint inputs the optimal decoding error is delta and Fano is tight.
    a, b = Counter({0: 15, 1: 1}), Counter({0: 1, 1: 15})
    I = information(a, b)
    assert tv(a, b) == F(7, 8) and isclose(I, 1-entropy(a), abs_tol=1e-13)
    assert I < float(tv(a, b))
    joint = Counter({(u, y): w for u, law in enumerate((a, b)) for y, w in law.items()})
    fair = Counter({0: 1, 1: 1})
    independent = product_law(fair, a+b)
    # Two independent entropy-difference copies, one bit of padding: theta=1/2.
    gap = entropy(product_law(independent, independent)) - entropy(
        product_law(product_law(joint, joint), fair))
    assert isclose(gap, 2*(I-F(1, 2)), abs_tol=1e-13)

    # A decoder good only on average need not work on either fixed interval.
    # Publish a uniform origin A. Hiding A instead erases the entire phase signal.
    def observations(origins, K, public):
        law = Counter()
        for origin in origins:
            for j in range(2):
                r = ((origin+K+j) % 128) % 64
                y = -1 if r in (0, 1, 4, 5) else r
                law[(origin, y) if public else y] += 1
        return law

    assert observations([0], 0, True) == observations([0], 4, True)
    assert observations(range(128), 0, False) == observations(range(128), 4, False)
    a, b = (observations(range(128), k, True) for k in (0, 4))
    assert tv(a, b) >= 1-2*F(1, 16) and information(a, b) >= 1-entropy(Counter({0: 15, 1: 1}))


def row_primes(N):
    """Stop at the first primorial strictly greater than N; theta(L) ~ L."""
    primes, modulus = [], 1
    for p in count(2):
        if all(p % ell for ell in primes):
            primes.append(p)
            modulus *= p
            if modulus > N:
                return primes


def scale_bands(N, L):
    """Public grid. Round down within a band; stride 1 covers short bands exactly."""
    for j in range(N.bit_length()):
        low = max(1000*L, 1 << j)
        high = min(N+1, 2 << j)
        if low < high:
            yield range(low, high, max(1, (1 << j) // (2000*L)))


def cofactor(N, m, P, primes, good=False):
    """Supply planted labels only for fixtures with a constant information gap."""
    z, modulus = 0, 1
    for ell in primes:
        H = P // (8*ell)
        assert 0 < H <= m  # in these fixtures exact I = lattice TV
        hits = []
        for b in range(ell):
            K = shift(N, P, ell, b)
            J = lattice_tv(m, H, K)
            if good:
                d = min(K % m, (-K) % m)
                if b == (N//m) % ell:
                    assert 20*d < H
                else:
                    assert d > H and J == 1
            assert abs(J-F(3, 8)) >= F(1, 16)  # no off-promise bit assigned here
            if J < F(3, 8):
                hits.append(b)
        if len(hits) != 1:
            return None
        z += modulus * ((hits[0]-z)*pow(modulus, -1, ell) % ell)
        modulus *= ell
    assert modulus > N
    return z


def passes(N, q, B):
    return q is not None and q > 0 and N % q == 0 and 1 < N//q < B


def check_scales():
    m, q = 124928, 45
    N, P = m*q, m+3
    primes = row_primes(N)
    assert primes[-1] == 19 and 2000*19*abs(P-m) <= m
    assert (P//56, shift(N, P, 7, 3), shift(N, P, 7, 2)) == (2230, 749567, 767414)
    assert cofactor(N, m, P, primes, good=True) == q
    other = 131072
    assert any(P in band for band in scale_bands(N, 19))
    assert any(other in band for band in scale_bands(N, 19))
    assert lattice_tv(m, other//16, shift(N, other, 2, 1)) == F(3, 8)
    assert cofactor(N, m, 2*m, primes) is None  # ell=2: no near residue
    H = (1 << 22) // 16  # a bad scale with MORE than two turns, both b near
    assert H > 2*m and all(lattice_tv(m, H, shift(N, 1 << 22, 2, b)) < F(1, 20) for b in (0, 1))

    # All the small rows give b=2*(210 mod ell) at this wrong half scale.
    # The same unique CRT result is junk on one input and a real alias on the other.
    for m in (65536, 65537):
        N, P = 210*m, 32768
        primes = row_primes(N)
        assert primes[-1] == 23 and all(2*(210 % ell) < ell for ell in primes)
        assert any(P in band for band in scale_bands(N, 23))
        z = cofactor(N, m, P, primes)
        assert z == 420 and N % z == (m % 2)*210
        assert passes(N, z, P+1) == (m == 65536) and not passes(N, z, P)
        assert cofactor(N, m, 2*m, primes) is None  # ell=2: two near residues


def check_threshold(powers):
    N = prod(p**e for p, e in powers)
    primes = row_primes(N)
    L = primes[-1]
    # The first bounded trial divisor, if present, is prime. No unbounded trial division.
    small = next((d for d in range(2, min(N, 1000*L)+1) if N % d == 0), None)
    periods = {v for p, e in powers for v in (p, p**e, N//p)}
    cofactors = []
    for m in sorted(periods):
        if m < 1000*L:
            continue
        band = next(band for band in scale_bands(N, L) if band.start <= m < band.stop)
        grid = band[(m-band.start)//band.step]  # identify the planted witness for the finite check
        radius = m // (2000*L)
        assert 0 <= m-grid <= radius
        for P in {grid, max(1000*L, m-radius), min(N, m+radius)}:
            z = cofactor(N, m, P, primes, good=True)
            assert z == N//m and not passes(N, z, m) and passes(N, z, m+1)
        cofactors.append(z)
    least = min(p for p, _ in powers)
    for B in {0, 1, 2, least-1, least, least+1, 1000*L, N, N+1}:
        answer = (small is not None and small < B) or any(passes(N, z, B) for z in cofactors)
        assert answer == (least < B)
    assert not any(passes(N, z, N+2) for z in (None, 0, N, N+1))


def unpromised(J, s, R):
    # theta_s=(R+s)/(4R), k=16R independent copies, k*theta_s integer padding bits.
    return abs(16*R*J.numerator - 4*(R+s)*J.denominator) < J.denominator


def bad_seed(J, R):
    """The nearest threshold is the only possible bad seed: adjacent gaps differ by 4 bits."""
    s = nint(4*R*J.numerator, J.denominator)-R
    return s if 0 <= s < R and unpromised(J, s, R) else None


def check_dither():
    N = m = 13668
    primes = row_primes(N)
    bands = tuple(scale_bands(N, primes[-1]))
    scales = sum(map(len, bands))
    base = set()
    for band in bands:
        for P in band:
            for ell in primes:
                H = P//(8*ell)
                assert 0 < H <= m
                base.update(lattice_tv(m, H, shift(N, P, ell, b)) for b in range(ell))
    # Two genuine channels: the residue, and its independent flagged erasure.
    # Since H<=m, I=TV for the exact residue and erasure multiplies I by keep.
    keep = 1-F(1, 2**32)
    scores = base | {keep*v for v in base}
    T = 2*scales*sum(primes)  # count all leaves, including duplicates and all bad scales
    n = N.bit_length()
    R = 1 << (T*n*n-1).bit_length()
    bad = {s for J in scores if (s := bad_seed(J, R)) is not None}
    assert len(bad) <= T and T*n*n <= R
    safe = next(s for s in range(R) if s not in bad)
    assert all(not unpromised(J, safe, R) for J in scores)
    # At P=13056, ell=2, b=1, d/H=306/816. The erased leaf is strictly off
    # the threshold yet also violates the one-bit promise after amplification.
    tie = F(3, 8)
    assert lattice_tv(m, 13056//16, shift(N, 13056, 2, 1)) == tie
    assert tie in scores and keep*tie in scores and R//2 in bad
    assert 16*R*(keep*tie-tie) == -F(3, 128) and unpromised(keep*tie, R//2, R)
    assert not unpromised(tie+F(1, 16*R), R//2, R)  # a gap of exactly one IS promised
    # Enumerate every seed on a short grid as an independent nearest-index control.
    for J in scores:
        hits = [s for s in range(16) if unpromised(J, s, 16)]
        assert hits == ([] if bad_seed(J, 16) is None else [bad_seed(J, 16)])
    print(f'Dither: {scales} scales, {T} leaves, {len(bad)} exceptional seeds out of {R}')


if __name__ == '__main__':
    print('Python', version.split()[0])
    check_laws()
    print('Cyclic TV, wrapped intervals and noisy encodings passed')
    check_scales()
    print('Good-scale CRT=45; bad-scale information=3/8; alias CRT=420')
    for fixture in (((2, 1),), ((3, 4), (5, 2), (131071, 1)), ((65537, 1),),
                    ((131071, 3),), ((131071, 2), (524287, 2))):
        check_threshold(fixture)
    print('Small-prime, prime-power, cofactor and strict endpoint controls passed')
    check_dither()
