"""Two factor-free Fourier samplers and small deterministic cross-checks.

Run: python3 checks/full_center_construction_advance.py
The multi-probe sampler uses only the standard library and the existing certified
cosine routine. The prescribed-center sampler uses mpmath and, on large arcs,
the repo's SymPy cubic small-root routine. Reference enumeration is separate.
"""
from cmath import exp
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, pi, prod
from platform import python_version
from random import Random

from constructive_salie_probe import cos_abs_interval


def cosine_coin(n, z, sign, rng):
    """A bit of probability (1 + sign*cos(2*pi*z/n))/2, no float."""
    z %= n
    if not z:
        return sign == 1
    if 4*min(z, n-z) > n:
        sign = -sign
    u = bits = 0
    while True:
        bits += 8
        u = (u << 8) | rng.getrandbits(8)
        lo, hi = cos_abs_interval(z, n, bits)
        if sign < 0:
            lo, hi = -hi, -lo
        if 2*(u+1) <= (1 << bits)*(1+lo):
            return True
        if 2*u >= (1 << bits)*(1+hi):
            return False


def probe_record(n, w, m, rng):
    """Given the private uniform root of the sampled center, return all words."""
    words = tuple(rng.randrange(n) for _ in range(m))
    signs = tuple(1 if cosine_coin(n, w*k, 1, rng) else -1 for k in words)
    parity, shift = prod(signs), sum(words) % n
    while True:
        last = rng.randrange(n)
        if cosine_coin(n, w*(2*last+shift), parity, rng):
            return words, signs, last


def all_unit_square_record(n, m, rng):
    """Self-contained sampler of the full record for uniform unit-square centers."""
    while True:
        w = rng.randrange(n)
        if gcd(w, n) == 1:
            return w*w % n, *probe_record(n, w, m, rng)


def scramble(j, q):
    return j*(1+2*j) % q


def coarse_cell(n, block, k):
    """Native blocks of length block, merging the short last block."""
    count = max(1, n//block)
    cell = min(k//block, count-1)
    start = cell*block
    return start, n-start if cell == count-1 else block


def refined_word(start, length, j, width):
    q = 1 << (length-1).bit_length()
    return start, scramble(j, q)//width


def near_square_roots(n, a, radius):
    """All roots with |x|_N or |2x|_N at most radius, without factors or LLL."""
    roots = set()
    for d in (1, 2):
        residue = d*d*a % n
        inverse = pow(d, -1, n)
        for square in range(residue, radius*radius+1, n):
            h = isqrt(square)
            if h*h == square:
                roots.update((h*inverse % n, -h*inverse % n))
    return sorted(roots)


def prescribed_probe_record(n, a, m, block, epsilon, rng, width=None):
    """Joint prescribed-center sampler. The log gives the error and the m cutoff.

    Every returned frequency preserves its native coarse cell. Supplying width
    overrides the conservative sufficient dyadic width in the theorem.
    """
    epsilon = Fraction(epsilon)
    if not (0 < epsilon <= 1 and 1 <= block <= n and m >= 0):
        raise ValueError('invalid precision, block or probe count')
    num, den = epsilon.numerator, epsilon.denominator
    if width is None:
        scale = (4096*(m+1)*(n.bit_length()+1)**3*den+num-1)//num
        width = 1 << (scale*scale-1).bit_length()
    if width < 1 or width & (width-1):
        raise ValueError('width must be dyadic')
    radius = min(n//2, (4*(m+1)*n*den+block*num-1)//(block*num))
    roots = near_square_roots(n, a, radius)
    slot = rng.randrange(4)
    if slot < len(roots):
        words, signs, last = probe_record(n, roots[slot], m, rng)
    else:
        words = tuple(rng.randrange(n) for _ in range(m))
        signs = tuple(1 if rng.randrange(2) else -1 for _ in range(m))
        last = rng.randrange(n)

    def report(k):
        start, length = coarse_cell(n, block, k)
        return refined_word(start, length, k-start, width)

    return tuple(report(k) for k in words), signs, report(last)


def coarse_density(n, a, start, length, error, phase):
    """Rootless long-cell mean, using the repo's monic cubic on long search arcs.

    error is a positive Fraction. mpmath handles the geometric sums, at guarded
    precision; divisibility, root listing and cell endpoints use exact integers.
    phase(s) must return a unit phase to the active precision.
    """
    from mpmath import mp
    radius = min(n//2, (3*n*error.denominator+length*error.numerator-1)
                 // (length*error.numerator))
    if radius <= max(16, n.bit_length()**2):
        modes = {h % n for h in range(-radius, radius+1) if h*(h*h-4*a) % n == 0}
    else:
        from prescribed_cubic_progression import cubic_arc
        modes = cubic_arc(n, a, 1, 0, radius)
    with mp.workprec(2*n.bit_length()+error.denominator.bit_length()+32):
        angle = 2*mp.pi*mp.j/n

        def geom(h):
            h %= n
            if not h:
                return 1
            return (mp.exp(angle*(start*h % n))*mp.expm1(angle*(length*h % n))
                    / (length*mp.expm1(angle*h)))

        for h in modes - {0}:
            p = gcd(h, n)
            if p > 1:
                from sympy.ntheory import sqrt_mod
                q = n//p
                roots = [u+p*((v-u)*pow(p, -1, q) % q)
                         for u in sqrt_mod(a, p, all_roots=True)
                         for v in sqrt_mod(a, q, all_roots=True)]
                return mp.re(sum(phase(x)*mp.conj(phase(y))*geom(x-y)
                                 for x in roots for y in roots))/4
        result = mp.mpf(1)
        for h in modes - {0}:
            x = h*((n+1)//2) % n
            result += mp.re(phase(x)*mp.conj(phase(-x % n))*geom(h))/4
        return result


def prescribed_refined(n, a, block, width, epsilon, rng, phase=lambda x: 1):
    """Input has no root. Width is dyadic. Runtime depends on the coarse length.

    Returns (native block start, scrambled within-block bin). The theorem gives
    a sufficient width for TV accuracy; smaller choices are useful for fixtures.
    """
    from mpmath import mp
    if not (1 <= block <= n and width > 0 and width & (width-1) == 0):
        raise ValueError('use 1 <= block <= N and a positive dyadic width')
    error = Fraction(epsilon)/8
    if not 0 < error <= Fraction(1, 8):
        raise ValueError('use 0 < epsilon <= 1')
    bits = error.denominator.bit_length()+8
    while True:
        k = rng.randrange(n)
        start, length = coarse_cell(n, block, k)
        value = coarse_density(n, a, start, length, error, phase)
        with mp.workprec(bits+16):
            cutoff = int((1 << bits)*min(1, max(0, value/4)))
        if rng.getrandbits(bits) < cutoff:
            # The coin depends on the native block only. Use the proposal's j.
            return refined_word(start, length, k-start, width)


def check_probe(n, a, m):
    from math import sqrt
    e = [exp(2j*pi*k/n) for k in range(n)]
    roots = [x for x in range(n) if x*x % n == a]
    w = roots[0]
    v = next(x for x in roots if x not in (w, -w % n))
    c = sum(abs(e[w*k % n].real*e[v*k % n].real) for k in range(n))/n
    s = sum(abs(e[w*k % n].imag*e[v*k % n].imag) for k in range(n))/n
    delta = sum(abs(e[w*k % n].real-e[v*k % n].real) for k in range(n))/(2*n)
    assert delta >= 1/4-1e-12 and c+s <= 7/8+1e-12
    assert abs(c+s - sum(sqrt((1+b*e[w*k % n].real)*(1+b*e[v*k % n].real))/2
                            for k in range(n) for b in (1, -1))/n) < 1e-10
    mass = tv = 0.
    for ks in product(range(n), repeat=m):
        for bs in product((1, -1), repeat=m):
            amp = {x: prod((1+b*e[k*x % n])/2 for k, b in zip(ks, bs)) for x in roots}
            for last in range(n):
                at = {x: amp[x]*e[last*x % n] for x in roots}
                born = abs(sum(at.values()))**2/4
                pair = sum(abs(at[x]+at[-x % n])**2 for x in (w, v))/4
                algorithm = sum(abs(amp[x])**2*(1+prod(bs)*e[x*(2*last+sum(ks)) % n].real)
                                for x in (w, v))/2
                assert abs(algorithm-pair) < 1e-11
                mass += born
                tv += abs(born-pair)/2
    mass /= n**(m+1)
    tv /= n**(m+1)
    formula = ((c+s)**(m+1)+(c-s)**(m+1))/2
    assert abs(mass-1) < 1e-10 and abs(tv-formula) < 1e-10
    print(f'N={n} a={a} probes={m}: full TV={tv:.9f}, affinity={c+s:.9f}')


def check_integer_identities():
    """Equality of Laurent-polynomial coefficients, without complex arithmetic."""
    n, w = 35, 12

    def multiply(left, right):
        out = Counter()
        for i, a in left.items():
            for j, b in right.items():
                out[(i+j) % n] += a*b
        return {i: a for i, a in out.items() if a}

    def add(*terms):
        out = Counter()
        for i, v in terms:
            out[i % n] += v
        return {i: a for i, a in out.items() if a}

    def norm_square(poly):
        return multiply(poly, {(-i) % n: v for i, v in poly.items()})

    for ks in ((0, 0), (0, 12), (6, 6), (6, -6), (1, 13, 21)):
        for bs in product((1, -1), repeat=len(ks)):
            amp = {0: 1}
            for k, b in zip(ks, bs):
                amp = multiply(amp, add((0, 1), (w*k, b)))
            for k0 in (0, 1, 7, 17, 34):
                at = multiply(amp, {w*k0 % n: 1})
                orbit = add(*at.items(), *((-i, c) for i, c in at.items()))
                t, parity = w*(2*k0+sum(ks)), prod(bs)
                assert norm_square(orbit) == multiply(norm_square(amp),
                                                      add((0, 2), (t, parity), (-t, parity)))
    for q in (4, 8, 16):
        for t in range(1, q):
            for h in range(q):
                phase = [(h*j-t*scramble(j, q)) % q for j in range(q)]
                direct = Counter((x-y) % q for x in phase for y in phase)
                differenced = Counter()
                for j in range(q):
                    if 4*t*j % q == 0:
                        differenced[((h-t)*j-2*t*j*j) % q] += q
                # X^(q/2)=-1 in the dyadic cyclotomic ring.
                assert all(direct[i]-direct[i+q//2] == differenced[i]-differenced[i+q//2]
                           for i in range(q//2))
    print('Exact integer identities: parity fringe and dyadic quadratic differencing passed')


def check_prescribed_probes():
    n, a, m, block, width, radius = 35, 4, 2, 8, 4, 2
    e = [exp(2j*pi*k/n) for k in range(n)]
    roots = [x for x in range(n) if x*x % n == a]
    listed = near_square_roots(n, a, radius)
    assert set(listed) == {2, n-2}
    assert near_square_roots(77, 58, 1) == [38, 39]  # Only the doubled modes are near.
    assert near_square_roots(77, 4, 1) == []
    assert set(near_square_roots(n, a, n//2)) == set(roots)
    reports = []
    for k in range(n):
        start, length = coarse_cell(n, block, k)
        reports.append(refined_word(start, length, k-start, width))

    def flat_error(h):
        sums = Counter()
        for k, label in enumerate(reports):
            sums[label] += e[k*h % n]
        return sum(abs(s) for s in sums.values())/(2*n)

    born, model = Counter(), Counter()
    for ks in product(range(n), repeat=m):
        for bs in product((1, -1), repeat=m):
            amp = {x: prod((1+b*e[k*x % n])/2 for k, b in zip(ks, bs)) for x in roots}
            prefix = tuple(reports[k] for k in ks), bs
            for last in range(n):
                key = (*prefix, reports[last])
                born[key] += abs(sum(amp[x]*e[last*x % n] for x in roots))**2/4
                model[key] += (sum(abs(amp[x])**2*(1+prod(bs)*e[x*(2*last+sum(ks)) % n].real)
                                   for x in listed)+(4-len(listed))/2**m)/4
    unit = n**(m+1)
    tv = sum(abs(born[key]-model[key]) for key in born.keys() | model.keys())/(2*unit)
    w = roots[0]
    v = next(x for x in roots if x not in (w, -w % n))
    c = sum(abs(e[w*k % n].real*e[v*k % n].real) for k in range(n))/n
    s = sum(abs(e[w*k % n].imag*e[v*k % n].imag) for k in range(n))/n
    bound = ((c+s)**(m+1)+(c-s)**(m+1))/2
    bound += sum(min(1, m*flat_error(x)+flat_error(2*x)) for x in roots if x not in listed)/4
    assert abs(sum(born.values())/unit-1) < 1e-10 and abs(sum(model.values())/unit-1) < 1e-10
    assert tv < bound and 0 < tv < 1
    record = prescribed_probe_record(n, a, m, block, Fraction(1, 4), Random(1979), width)
    assert record in model
    print(f'N={n} prescribed two-probe refinement: TV={tv:.9f}, direct bound={bound:.9f}, '
          f'listed={listed}')


def check_large_prescribed():
    # The two Mersenne primes choose hostile centers. Neither sampler receives them.
    p, q = (1 << 127)-1, (1 << 521)-1
    n, m, epsilon = p*q, 12, Fraction(1, 4)
    block = isqrt(n)+1
    radius = (4*(m+1)*n*4+block-1)//block
    scale = 4096*(m+1)*(n.bit_length()+1)**3*4
    width = 1 << (scale*scale-1).bit_length()
    assert width < block and 2*radius+2 < q//4
    # Other roots of 1 are +/-1 mod q but not those integers; no second slow orbit.
    assert near_square_roots(n, 1, radius) == [1, n-1]
    witness = (q-1)//4
    assert gcd(witness, n) == 1
    a = witness*witness % n
    # Even modulo q, none of the roots or their doubles can be near zero.
    assert not near_square_roots(n, a, radius)
    for center, seed in ((1, 1), (a, 1979)):
        words, signs, last = prescribed_probe_record(n, center, m, block, epsilon, Random(seed))
        assert len(signs) == m and set(signs) <= {-1, 1}
        assert all(0 <= start < n and start % block == 0 and
                   0 <= cell*width < 1 << (coarse_cell(n, block, start)[1]-1).bit_length()
                   for start, cell in (*words, last))
    print(f'{n.bit_length()}-bit prescribed inputs: one or zero slow sign pairs, '
          f'{m+1} words, log2(width)={width.bit_length()-1}, block bits={block.bit_length()}')


def check_refinement():
    for q in (2, 4, 8, 16, 32):
        perm = [scramble(j, q) for j in range(q)]
        assert sorted(perm) == list(range(q))
        e = [exp(2j*pi*j/q) for j in range(q)]
        for t in range(1, q):
            d = q//gcd(t, q)
            for h in range(q):
                total = sum(e[(h*j-t*perm[j]) % q] for j in range(q))/q
                assert abs(total)**2 <= min(1, 4/d)+1e-12
                if h % (q//d):
                    assert abs(total) < 1e-12
    n, a, block, width = 77, 1, 18, 4
    roots = [x for x in range(n) if x*x % n == a]
    e = [exp(2j*pi*j/n) for j in range(n)]
    phase = lambda x: 1j**(x % 3)
    dens = [abs(sum(phase(x)*e[x*k % n] for x in roots))**2/4 for k in range(n)]
    born, model, sizes = Counter(), Counter(), Counter()
    means = {}
    for k in range(n):
        start, length = coarse_cell(n, block, k)
        key = refined_word(start, length, k-start, width)
        if start not in means:
            direct = sum(dens[start:start+length])/length
            means[start] = direct
            approx = coarse_density(n, a, start, length, Fraction(1, 16), phase)
            assert abs(approx-direct) < 1/16
        sizes[key] += 1
        born[key] += dens[k]/n
        model[key] += means[start]/n
    assert max(sizes.values()) <= width and len(means) > 1
    for start in means:
        assert abs(sum(born[key]-model[key] for key in born if key[0] == start)) < 1e-12
    assert abs(sum(born.values())-1) < 1e-12
    rng = Random(1979)
    assert prescribed_refined(n, a, block, width, Fraction(1, 4), rng, phase) in sizes
    print(f'N={n} a={a} local scramble: {len(means)} native blocks, '
          f'{len(sizes)} refined cells, max preimages={max(sizes.values())}, '
          f'TV at test width={sum(abs(born[k]-model[k]) for k in born)/2:.9f}')


if __name__ == '__main__':
    import mpmath
    import sympy
    print(f'Python {python_version()}, SymPy {sympy.__version__}, mpmath {mpmath.__version__}')
    for case in ((15, 4, 0), (15, 4, 1), (15, 4, 2), (35, 16, 1), (87, 4, 1)):
        check_probe(*case)
    check_integer_identities()
    check_refinement()
    check_prescribed_probes()
    check_large_prescribed()
    print('example unit-square center and exact signed-probe simulator:',
          all_unit_square_record(77, 4, Random(1979)))
