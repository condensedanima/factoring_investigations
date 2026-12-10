"""One recursive split per packet, never a recursive call per row.

Run: python3 checks/anchored_partial_packet.py [N [degree]] (standard library).
Each call uses width bitlength(N)**degree. The method returns a verified proper
factor or None, not a primality certificate. On the default inputs it checks
prime, square, overlapping prime-power blocks, and a planted short square.
"""
from math import gcd, isqrt
from platform import python_version
import sys

from near_square_all_rows import coprimes, decompose
from paired_ideal_coupling_dec05 import crt, shortest
from selectable_reciprocal_rows import extract


def roots(value, starter, basis, width):
    """Flip coprime blocks, not single base elements inside repeated powers."""
    blocks = [basis[j]**e for j, e in decompose(value, basis)]
    flips = [(value // d) * ((-2*starter * pow(value // d, -1, d)) % d)
             for d in blocks]
    masks = {*range(min(width, 1 << len(blocks))), *(1 << j for j in range(len(blocks)))}
    out = set()
    for mask in masks:
        z = starter
        while mask:
            bit = mask & -mask
            z += flips[bit.bit_length()-1]
            mask -= bit
        out.update((z % value, -z % value))
    return sorted(out)


def split(n, degree=1, trace=None):
    if n < 2 or degree < 0:
        raise ValueError('expected N >= 2 and integer degree >= 0')
    if trace is not None:
        trace.append(n)
    if n % 2 == 0:
        return (2, 'even') if n != 2 else None
    s = isqrt(n)
    if s*s == n:
        return s, 'square'
    if n < 1024:
        return next(((p, 'base') for p in range(3, s+1, 2) if n % p == 0), None)
    m = s + 2 + (s & 1)
    a = m*m-n
    width = n.bit_length()**degree
    shifts = range(m+2, m+2*(width+1), 2)
    values = [a, *(z*z-n for z in shifts)]
    g = gcd(m, n)
    if g != 1:
        return g, 'anchor gcd'  # m < n above the fixed base
    for z in shifts:
        g = gcd(z, n)
        if 1 < g < n:
            return g, 'shift gcd'
    # This is the only recursive call, even when the anchor split is unbalanced
    # or the child returns None. The extra divisor is a hint, never a premise.
    assert 1 < a < n
    hint = split(a, degree, trace)
    basis = coprimes(values if hint is None else [*values, hint[0]])
    exposed = [(z, c, roots(c, z, basis, width)) for z, c in zip(shifts, values[1:])
               if gcd(z, n) == 1]
    probes = {(m, a), *((z % n, c) for z, c, _ in exposed)}
    invm = pow(m, -1, n)
    # Include the literal branch h=m and center every other orientation.
    for h in sorted({m, *(v if 2*v <= a else v-a for v in roots(a, m, basis, width))}):
        b, rem = divmod(h*h-n, a)
        assert rem == 0 and b != 0
        g = gcd(h, n)
        if 1 < g < n:
            return g, 'branch gcd'
        if g == n:
            continue
        w = h*invm % n
        probes.add((w, b))
        for z, c, slopes in exposed:
            if gcd(b, c) != 1:
                continue
            M = abs(b)*c
            invmask = pow(w*z % n, -1, n)
            for v in slopes:
                slope = crt(h % abs(b), abs(b), v, c)
                x, y = shortest(M, slope, n)
                if y == 0:
                    continue
                e, rem = divmod(x*x-n*y*y, b*c)
                assert rem == 0 and e != 0
                g = gcd(x, n)
                if 1 < g < n:
                    return g, 'row gcd'
                if g == 1:
                    probes.add((x*invmask % n, e))
    factor, _ = extract(n, sorted(probes))
    return (factor.value, factor.source) if factor else None


def run(n, degree):
    trace = []
    hit = split(n, degree, trace)
    if hit:
        assert 1 < hit[0] < n and n % hit[0] == 0
    assert all(1 < c < p and c.bit_length() <= (p.bit_length()+1)//2+3
               for p, c in zip(trace, trace[1:]))
    print(f'N={n} degree={degree} child chain={trace} result={hit}')
    return hit


if __name__ == '__main__':
    print('Python', python_version())
    if len(sys.argv) > 1:
        run(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    else:
        assert roots(225, 1, coprimes([225, 9, 15]), 4) == [1, 26, 199, 224]
        assert run(1031, 1) is None
        assert run(1031**2, 0) == (1031, 'square')
        # N = 304^2-27^2 lies on a known short-square family. No factor enters split.
        assert run(277*331, 1) is not None
        for n in (12367, 110021, 11706151):
            run(n, 1)
