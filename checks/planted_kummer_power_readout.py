"""CPython 3.14, standard library. Run python3 checks/planted_kummer_power_readout.py.
Controls: exact complete Jacobi sums for 35, 55, 91; 324 direct factors and
27 complete roots among the 351 admissible seeds at N=11*41, 18 additional
splits by private comparison; an order-eight marker at p=101 with short
exponents failing. These are finite checks, not estimates of the family size.
Run with one odd semiprime as argument for a random trial with the theorem's
full cutoff (polynomial, but the n**8 sieve can be impractical).
"""
from math import gcd, isqrt, prod
from secrets import randbelow
import sys


def mul(z, w, n):
    a, b = z
    c, d = w
    return (a*c - b*d) % n, (a*d + b*c - b*d) % n


def inv(z, n):
    a, b = z
    k = pow((a*a - a*b + b*b) % n, -1, n)
    return (k*(a-b)) % n, (-k*b) % n


def power(z, e, n):
    w = (1, 0)
    while e:
        if e & 1:
            w = mul(w, z, n)
        e >>= 1
        if e:
            z = mul(z, z, n)
    return w


def primes(bound):
    ok = bytearray(b'\x01') * (bound + 1)
    for r in range(2, isqrt(bound) + 1):
        if ok[r]:
            ok[r*r::r] = bytes((bound - r*r)//r + 1)
    return (i for i in range(2, bound + 1) if ok[i])


def exponent(n, j, small_product):
    h = small_product * (n**j - 1)
    while h % 3 == 0:
        h //= 3
    return h


def public_readout(n, t, h):
    """Only the public Shanks parameter t, modulus n and 3-free exponent h."""
    w = mul((t, -3), inv((t+3, 3), n), n)
    k = 1 if h % 3 == 2 else 2
    u = power(w, (1+k*h)//3, n)
    a, b = power(u, 3, n)
    g = gcd(n, a-w[0], b-w[1])
    if g < n:
        return ('factor', g) if g > 1 else ('miss', None)
    a, b = mul(u, (-1, -1), n)
    y, imaginary = mul((a, b-1), inv((u[0]-1, u[1]), n), n)
    assert imaginary == 0 and (y**3 - t*y*y - (t+3)*y - 1) % n == 0
    return 'root', y


def plant(n, x):
    for v in (x, x+1, x*x+x+1):
        g = gcd(v, n)
        if g != 1:
            return ('factor', g) if g < n else ('reject', None)
    return 'parameter', (x**3 - 3*x - 1)*pow(x*(x+1), -1, n) % n


def compare(n, x, y):
    for _ in range(3):
        g = gcd(x-y, n)
        if 1 < g < n:
            return g
        y = -pow(1+y, -1, n) % n
    return None


def trial(n, b=1):
    bits = n.bit_length()
    j = 1 << ((bits**b).bit_length()-1)
    x = randbelow(n)
    kind, t = plant(n, x)
    if kind != 'parameter':
        return t
    # The first, cheaper attempt is optional.
    for small in (False, True):
        s = prod(r for r in primes(bits**8) if r != 3) if small else 1
        kind, value = public_readout(n, t, exponent(n, j, s))
        if kind == 'factor':
            return value
        if kind == 'root':
            return compare(n, x, value)
    return None


def cubic_log(z, n):
    """Exponent of (z/(n))_3, using ordinary Eisenstein Euclidean reciprocity."""
    a, b = z
    c, d = (n if n % 3 == 1 else -n), 0  # primary denominator
    ans = 0
    while (c, d) != (1, 0):
        norm = c*c-c*d+d*d
        # Round the two coordinates of (a+b*w)/(c+d*w) separately.
        s = (a*(c-d)+b*d + norm//2)//norm
        t = (b*c-a*d + norm//2)//norm
        a, b = a-s*c+t*d, b-s*d-t*c+t*d
        if not (a or b):
            raise ValueError('nonunit cubic-symbol numerator')
        j = i = 0
        while (a+b) % 3 == 0:  # divide by 1-w
            a, b = (2*a-b)//3, (a+b)//3
            j += 1
        while (a % 3, b % 3) != (1, 0):  # divide by -w
            a, b = a-b, a
            i += 1
        m, h = (c-1)//3, d//3
        ans += m*j - (m+h)*i
        a, b, c, d = c, d, a, b
    return ans % 3


def planted_tag(n, x):
    return cubic_log(mul((x,-1), inv((x+1,1),n), n), n)


def orientation_controls():
    p, q = 11, 41
    n = p*q
    fibers = {}
    for x in range(n):
        kind, t = plant(n, x)
        if kind != 'parameter':
            continue
        tag = planted_tag(n, x)  # computed without p,q
        local = []
        for r in (p,q):
            z = mul((x,-1), inv((x+1,1),r), r)
            w = power(z, 3, r)
            canonical = power(w, pow(3,-1,(r+1)//3), r)
            i = (canonical, mul(canonical,(0,1),r),
                 mul(canonical,(-1,-1),r)).index(z)
            local.append(i)
        assert tag == (local[0]-local[1]) % 3
        counts = fibers.setdefault(t, [0,0,0])
        counts[tag] += 1
    assert len(fibers) == 39 and all(cs == [3,3,3] for cs in fibers.values())
    print('All 351 factor-free reciprocity tags recover the oriented CRT difference; 39 equipartitioned fibers.')


def complete_sum(n, rs):
    # Local prime data only for this independent small reference computation.
    chars = []
    for r in rs:
        table = {}
        if r % 3 == 1:
            roots = [x for x in range(r) if (x*x+x+1) % r == 0]
            logs = [{pow(x,i,r):i for i in range(3)} for x in roots]
        else:
            logs = {(1,0):0, (0,1):1, (r-1,r-1):2}
        for a in range(r):
            for b in range(r):
                if (a*a-a*b+b*b) % r == 0:
                    continue
                if r % 3 == 1:
                    table[a,b] = sum(log[pow((a+b*x) % r, (r-1)//3, r)]
                                     for x, log in zip(roots, logs)) % 3
                else:
                    table[a,b] = logs[power((a,b), (r*r-1)//3, r)]
        chars.append(table)
    counts = [0]*3
    for a in range(n):
        for b in range(n):
            j = 0
            for r, table in zip(rs, chars):
                c = table.get((a % r, b % r))
                d = table.get(((1-a) % r, -b % r))
                if c is None or d is None:
                    break
                j += c+d
            else:
                counts[j % 3] += 1
    return counts[0]-counts[2], counts[1]-counts[2]


def controls():
    orientation_controls()
    for rs in ((5,7), (5,11), (7,13)):
        n = prod(rs)
        assert complete_sum(n, rs) == (n, 0)
    n = 11*41
    counts = {'factor':0, 'root':0, 'mixed':0}
    for x in range(n):
        kind, t = plant(n, x)
        if kind != 'parameter':
            continue
        how, value = public_readout(n, t, 4)
        counts[how] += 1
        if how == 'factor':
            assert value == 11
        elif compare(n, x, value):
            counts['mixed'] += 1
    assert counts == {'factor':324, 'root':27, 'mixed':18}
    print('Complete Jacobi sums: 35, 55, 91. At N=451:', counts)

    p, ell, order = 101, 17, 8  # (p+1)/3 = 2*17
    pool = list(primes(5000))
    # Search only for the control fixture, never in the factorer's trial.
    q, s = next((q,s) for q in pool if q > p and q % 9 == 5
                and pow(-q,order,ell) == 1 and pow(-q,order//2,ell) != 1
                for s in pool if s > 20 and (q+1) % s == 0
                and all(pow(p,2*j,s) != 1 for j in range(1,order+1)))
    n = p*q
    for x in range(1, n):
        kind, t = plant(n, x)
        if kind != 'parameter':
            continue
        if all(public_readout(n,t,exponent(n,j,10))[0] == 'miss'
               for j in range(1,order)):
            assert public_readout(n,t,exponent(n,order,10)) == ('factor', p)
            print(f'p={p}, q={q}, markers {ell},{s}, x={x}: seven misses, eighth gcd {p}.')
            break
    else:
        raise AssertionError('no separating fixture')


if __name__ == '__main__':
    if len(sys.argv) == 1:
        controls()
    else:
        print(trial(int(sys.argv[1])))
