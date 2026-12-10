"""Exact public-mask controls. Run: python3 checks/radical_escape_factor.py

The radical routines take only N,k,P1,P2. They use neither a root of M nor
an integer factorizer. The separate norm parametrization is deliberately given
an oriented ternary seed; those seeds are not inputs to the radical routines.
"""
from itertools import product
from math import gcd


# Public part of fixed_witt_factoring.masked_prime_pair(N,k,11000+10*N+k).
PUBLIC = (
    (77, 1, 549956531, 519106787),
    (143, 2, 5592578371, 3917800787),
    (539, 1, 1194844562459, 738759489227),
    (1001, 2, 10734555671227, 14160361549843),
    (899, 1, 5855460788987, 6279876950531),
)
# Finite reference seeds from PARI qfsolve(<1,kN,-M>); checked below.
# Computing them here from just the public mask is NOT part of the algorithm.
ORIENTED = (
    (528353645, 9065844, -1),
    (-4035720619, -140224184, -1),
    (47473455763, 40416409296, -1),
    (-1968576169953, 272012789524, -1),
    (-36176157574559, -129439021967, 6),
)


def primitive(v):
    g = gcd(*v)
    assert g
    return tuple(x // g for x in v)


def dot(a, x, y):
    return sum(c * i * j for c, i, j in zip(a, x, y))


def gram(a, cols):
    return [[dot(a, x, y) for y in cols] for x in cols]


def det(rows):
    a = [list(row) for row in rows]
    last, sign = 1, 1
    for i in range(len(a) - 1):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return 0
        if i != j:
            a[i], a[j] = a[j], a[i]
            sign = -sign
        pivot = a[i][i]
        for r in range(i + 1, len(a)):
            for s in range(i + 1, len(a)):
                v = pivot * a[r][s] - a[r][i] * a[i][s]
                assert v % last == 0
                a[r][s] = v // last
        last = pivot
    return sign * a[-1][-1]


def old_forms(n, k, m, x, y):
    c = (1, -m, k * n, -k * n * m)
    shifts = [i * n * n for i in range(1, 5)]
    f = sum(q * ((1 - d) * i*i + d * j*j) for q, d, i, j in zip(c, shifts, x, y))
    g = sum(q * (d * i*i + (1 - d) * j*j) for q, d, i, j in zip(c, shifts, x, y))
    return f, g


def unit_torus(n, m):
    # Generic norm-one element (1+s*sqrt(M))/(1-s*sqrt(M)).
    # Never inspect any nontrivial factor, including a rejected gcd.
    for s in range(1, n):
        den = 1 - m * s*s
        if gcd(den, n) != 1:
            continue
        x = (1 + m * s*s) * pow(den, -1, n) % n
        y = 2 * s * pow(den, -1, n) % n
        if gcd(x * y * (x - 1), n) == 1:
            assert (x*x - m*y*y - 1) % n == 0
            return x, y
    raise AssertionError('no unit chart on this fixture')


def lift_square(n, precision, x, rhs):
    exponent = 1
    assert (x*x - rhs) % n == 0 and gcd(2*x, n) == 1
    while exponent < precision:
        exponent = min(exponent * 2, precision)
        modulus = n**exponent
        x = (x - (x*x - rhs) * pow(2*x, -1, modulus)) % modulus
    assert (x*x - rhs) % n**precision == 0
    return x


def bad_point(n, k, m, exponent, precision):
    """An exact extended point in a prescribed bad chart to precision N^b."""
    h, odd = divmod(exponent, 2)
    a, c = (k, 1) if odd else (1, k)
    u = a
    mod = n**precision
    # a*Norm(active) + c*N*Norm(inactive) = u*t^2.
    x, y = unit_torus(n, m)
    target_x2 = (u + c*n*m) * pow(a, -1, mod) + m*y*y
    x = lift_square(n, precision, x, target_x2)
    diagonal = (a, -a*m, c*n, -c*n*m, -u)
    w = (x, y, mod, 1, 1)
    base = (1, 0, 0, 0, 1)
    value = dot(diagonal, w, w)
    pair = dot(diagonal, w, base)
    assert value % mod == 0 and gcd(2*pair, n) == 1
    # Exact secant, projectively equal to w modulo N^b.
    z = primitive(tuple(value*e - 2*pair*j for e, j in zip(base, w)))
    assert dot(diagonal, z, z) == 0 and gcd(z[4], n) == 1
    assert all((j - z[4]*q) % mod == 0 for j, q in zip(z, w))
    active, inactive, t = z[:2], z[2:4], z[4]
    assert gcd(active[0]*active[1]*inactive[1]*t, n) == 1
    assert (active[0]**2 - m*active[1]**2) % n == t*t % n
    assert inactive[0] % mod == 0
    if odd:
        residual = tuple(n*i for i in inactive) + active
    else:
        residual = active + inactive
    old = tuple(n**h*i for i in residual)
    full = primitive(old + (t,))
    old, t = full[:4], full[4]
    assert gcd(t, n) == 1 and all(i % n**h == 0 for i in old)
    assert gcd(*(i // n**h for i in old), n) == 1
    assert all(gcd(i, n) in (1, n) for i in old)
    for b in old_forms(n, k, m, old, old):
        assert b == n**exponent * u * t*t
    return old, t, x % n, y % n


def border(n, k, m, odd, x, y):
    a, c = (k, 1) if odd else (1, k)
    u = a
    form = (a, -a*m, -u, c*n, -c*n*m)
    # e, N*f, N*g, and the two still inactive directions.
    cols = ((x, y, 1, 0, 0), (n, 0, 0, 0, 0), (0, n*u, -n*a*m*y, 0, 0),
            (0, 0, 0, 1, 0), (0, 0, 0, 0, 1))
    before = gram(form, cols)
    assert all(v % n == 0 for row in before for v in row)
    g = [[v // n for v in row] for row in before]
    assert det(g) % n == 0
    for offset in (1, 2, 3):
        v = (x+offset, 2*y+offset, offset, offset+1, offset+2)
        matrix = [row + [s] for row, s in zip(g, v)] + [list(v) + [17-offset]]
        d = det(matrix)
        divisor = a*x*c*v[2]
        assert gcd(divisor, n) == 1
        assert (-d - m*divisor*divisor) % n == 0
        assert -d * pow(divisor, -2, n) % n == m % n


def mul(x, y, d):
    a, b = x
    c, e = y
    return a*c - d*b*e, a*e + b*c


def norm_table(n, k, m, seed):
    a, b, c = seed
    d = k*n
    assert a*a + d*b*b == m*c*c and gcd(a*c, n) == 1
    anchor = a * pow(c, -1, n) % n
    units = ((1, 2), (2, 3), (4, 1))
    divisible = ((n, 1), (2*n, 1), (n*n, 2))
    use = units + divisible
    counts = [0, 0, 0, 0]
    for (l, w), (h, j) in product(use, repeat=2):
        assert gcd(l,w) == gcd(h,j) == 1
        left = mul((a,b), mul((l,w),(h,j),d), d)
        right = mul((c,0), mul((l,w),(h,-j),d), d)
        x = primitive((left[0], right[0], left[1], right[1]))
        assert old_forms(n,k,m,x,x) == (0,0)
        l0, h0 = l % n == 0, h % n == 0
        i = 2 if l0 != h0 else 0
        assert gcd(x[i+1], n) == 1
        root = x[i] * pow(x[i+1], -1, n) % n
        assert root == (-anchor if h0 else anchor) % n
        counts[2*int(l0) + int(h0)] += 1
    return tuple(counts)


def smooth_mixed(n, coeff, shift, radical, prime):
    """A good-prime certificate for simple determinant roots, including infinity."""
    pencil = []
    for i, (q,b) in enumerate(zip(coeff,shift), 1):
        r = i*n*n
        slope = q*(1-2*r)
        pencil.extend(((q*(1-r), slope, q*b), (q*r, -slope, 0)))

    def factors(skip=None):
        poly = [1]
        for i, (f,p,_) in enumerate(pencil):
            if i != skip:
                poly = [((f*x + p*y) % prime) for x,y in zip(poly+[0], [0]+poly)]
        return poly

    # Arrowhead determinant for the remaining member plus z*(F-G).
    poly = [radical*v for v in factors()]
    for i, (_,_,mixed) in enumerate(pencil):
        if mixed:
            for j, v in enumerate(factors(i)):
                poly[j] -= mixed*mixed*v
    a = [v % prime for v in poly]
    if not a[-1]:  # The ninth root at infinity must be simple.
        return False
    b = [(i*a[i]) % prime for i in range(1, len(a))]
    while b:
        inv = pow(b[-1], -1, prime)
        while len(a) >= len(b):
            t, offset = (a[-1]*inv) % prime, len(a)-len(b)
            for j, v in enumerate(b):
                a[offset+j] = (a[offset+j] - t*v) % prime
            while a and not a[-1]:
                a.pop()
        a, b = b, a
    return len(a) == 1


def random_secant_count(n, m):
    # Sum over all (W1-W5,W2); the other three coordinates do not affect
    # the local unit test. This finite count is not used by the sampler.
    unit = [gcd(j,n) == 1 for j in range(n)]
    squares = [j*j % n for j in range(n)]
    scaled = [(m % n)*s % n for s in squares]
    good = sum(unit[(s-t) % n] for s in squares for t in scaled)
    assert good == sum(unit)**2
    return good


def main():
    for (n, k, p, q), seed in zip(PUBLIC, ORIENTED):
        m = p*q
        count = 0
        for exponent, precision in product((2,3,6,7,12,13), (1,4,11)):
            old, t, x, y = bad_point(n,k,m,exponent,precision)
            border(n,k,m,exponent%2,x,y)
            # Nonzero mixed terms, by the public linear shift x -> x+B*t on
            # both copies of the diagonal plane. Its radical term survives.
            h = exponent//2
            shift = tuple(n**(h+2)*j for j in (1,-2,3,-1))
            coeff = (1,-m,k*n,-k*n*m)
            shifted = tuple(z - b*t for z,b in zip(old,shift))
            rad = dot(coeff,shift,shift) - n**exponent*(k if exponent%2 else 1)
            if precision == 1:
                assert any(smooth_mixed(n,coeff,shift,rad,r) for r in (101,1009,10007,65537))
            assert rad != 0 and gcd(t,n) == 1 and all(z % n == 0 for z in shifted)
            mixed = 2*t*dot(coeff,shift,shifted) + rad*t*t
            assert all(v + mixed == 0 for v in old_forms(n,k,m,shifted,shifted))
            count += 1
        signs = norm_table(n,k,m,seed)
        good = random_secant_count(n,m)
        print(f'N={n}: {count} primitive high-precision escapes; '
              f'{3*count} determinant transfers; raw secant units {good}/{n*n}; '
              f'oriented table counts {signs}')


if __name__ == '__main__':
    main()
