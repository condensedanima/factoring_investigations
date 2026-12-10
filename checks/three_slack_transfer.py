"""Fixed-dimensional three-slack prefix algorithm and finite controls.

Run the controls with: python3 checks/three_slack_transfer.py
The ternary proposal is constructed from the common cap of the prefix boxes.
"""
from bisect import bisect_right
from itertools import product
from math import gcd, isqrt, prod
from random import SystemRandom
from typing import NamedTuple

from ternary_class_sampler import TernaryTrial, sample_three, small_points


def _v2(n):
    return (n & -n).bit_length() - 1  # n > 0


def _reduce(n):
    shift = _v2(n)//2 if n else 0
    return n >> (2*shift), shift


def _allowed(n):
    return n >= 0 and _reduce(n)[0] % 8 != 7


def _part_pairs(m, a, r, q):
    """Disjoint (signed minimum, signed outward step); zero step = singleton."""
    if r % q == 0:
        yield 0, 0
    limit = isqrt(m//a)
    for v in range(limit.bit_length()):
        two = 1 << (v+2)
        g = gcd(q, two)
        cofactor = q//g
        inv = pow(two//g, -1, cofactor)
        step = two*cofactor
        for sign, odd in product((1, -1), (1, 3)):
            b = odd << v
            delta = sign*r-b
            if delta % g:
                continue
            z = b + two*((delta//g * inv) % cofactor)
            for d in range(min(7, (limit-z)//step+1)):
                yield sign*(z+d*step), 0
            if z+7*step <= limit:
                yield sign*(z+7*step), sign*step


class Box(NamedTuple):
    base: tuple
    step: tuple
    counts: tuple
    bound: int


def _ceil_power(n):
    return 1 << (n-1).bit_length()  # n >= 1


def _boxes(m, axes):
    choices = [_part_pairs(m, a, r, q) for a, r, q in axes]
    for parts in product(*choices):
        base = tuple(x for x, _ in parts)
        M = m-sum(a*x*x for (a, _, _), x in zip(axes, base))
        if M < 0:
            continue
        steps = tuple(d for _, d in parts)
        mobile = [i for i, step in enumerate(steps) if step]
        if not mobile or not M:
            if _allowed(M):
                yield Box(base, steps, (1,)*len(axes),
                          _ceil_power(max(1, _reduce(M)[0])))
            continue
        h = min(1+_v2(axes[i][0])+_v2(abs(steps[i]))+_v2(abs(base[i]))
                for i in mobile)
        e = min(h, _v2(M))
        if e % 2 == 0 and h-e >= 3 and (M >> e) % 8 == 7:
            continue
        counts = tuple(1+(isqrt(x*x+M//a)-abs(x))//abs(d) if d else 1
                       for (a, _, _), (x, d) in zip(axes, parts))
        yield Box(base, steps, counts, _ceil_power(2*(M >> e)))


def sample_diagonal_three(m, coefficients, classes=None, rng=None):
    """Sample all signed ordered solutions, or return None for an empty shell.

    Three unrestricted unit axes are required. The number of remaining axes is
    fixed in the polynomial complexity statement. classes are (residue, modulus).
    All suffix trials have mass gamma/2**ceil(j/2) at dyadic bound A=2**j,
    with a common, possibly unknown gamma. No oracle or factorization is input.
    """
    coefficients = tuple(coefficients)
    classes = ((0, 1),)*len(coefficients) if classes is None else tuple(classes)
    if m < 0 or len(classes) != len(coefficients):
        raise ValueError('expected m >= 0 and one congruence per coefficient')
    axes = [(a, r, q) for a, (r, q) in zip(coefficients, classes)]
    if any(a <= 0 or q <= 0 for a, _, q in axes):
        raise ValueError('expected positive coefficients and moduli')
    tail = [i for i, (a, _, q) in enumerate(axes) if a == q == 1][-3:]
    if len(tail) < 3:
        raise ValueError('three unrestricted unit coefficients are required')
    if m == 0:
        return None if any(r % q for _, r, q in axes) else (0,)*len(axes)
    head = [i for i in range(len(axes)) if i not in tail]
    prefix = [axes[i] for i in head]
    rng = SystemRandom() if rng is None else rng
    if not prefix:
        return sample_three(m,rng)
    boxes, ends = [], []
    total = 0
    for box in _boxes(m, prefix):
        total += prod(box.counts) << (box.bound.bit_length()//2)
        ends.append(total)
        boxes.append(box)
    if not total:
        return None
    cap = max(box.bound for box in boxes)
    if cap <= 128:
        # Faster exact calibrated slots at bounded radii. r3(n) <= 18n for
        # n>=1 by choosing the first two coordinates and the last sign.
        cache = {}
        def raw_three(n, bound, rng):
            if n not in cache:
                cache[n] = tuple(small_points(n))
            slot = rng.randrange((18*(isqrt(cap)+1)) << (bound.bit_length()//2))
            return cache[n][slot] if slot < len(cache[n]) else None
    else:
        raw_three = TernaryTrial(cap)
    while True:
        box = boxes[bisect_right(ends, rng.randrange(total))]
        x = tuple(b+d*rng.randrange(c) if c != 1 else b
                  for b, d, c in zip(box.base, box.step, box.counts))
        n = m-sum(a*t*t for (a, _, _), t in zip(prefix, x))
        if n < 0:
            continue
        u, shift = _reduce(n)
        if u % 8 == 7:
            continue
        y = raw_three(u or 1, box.bound, rng)
        if y is None or (u == 0 and tuple(y) != (1, 0, 0)):
            continue
        ans = [0]*len(axes)
        for i, t in zip(head, x):
            ans[i] = t
        if u:
            for i, t in zip(tail, y):
                ans[i] = t << shift
        return tuple(ans)


def _cover_controls():
    rows = ((0,), (1,), (2,), (0, 1, 2))  # covers of different sizes
    U, d = 3, 3
    w = [U*16**(2*d-j)-16**j for j in range(d)]
    coeff = [sum(w[j] for j in row) for row in rows]
    for R in (0, U*16**d):
        m = R+sum(w)
        for x in product(range(-2, 3), repeat=len(rows)):
            cover = all(sum(xi*xi for row, xi in zip(rows, x) if j in row) == 1
                        for j in range(d))
            n = m-sum(a*xi*xi for a, xi in zip(coeff, x))
            assert _allowed(n) == cover and (not cover or n == R)
        q = 8
        while q <= 2*m:
            q *= 4
        K = 2*q
        r = [q//2-a for a in coeff]
        target = sum(b*b for b in r)+K*m
        for selected in product((0, 1), repeat=len(rows)):
            linear = target-sum((b-q*t)**2 for b, t in zip(r, selected))
            assert linear == K*(m-sum(a*t for a, t in zip(coeff, selected)))
        assert all(min((b+q)**2-b*b, (b-2*q)**2-b*b) > K*m for b in r)


def _box_control(m, axes):
    coords = []
    for a, r, q in axes:
        limit = isqrt(m//a)
        coords.append(range(-limit+(limit+r) % q, limit+1, q))

    def residual(x):
        return m-sum(a*t*t for (a, _, _), t in zip(axes, x))

    feasible = {x for x in product(*coords) if _allowed(residual(x))}
    seen = set()
    for box in _boxes(m, axes):
        M = residual(box.base)
        mobile = [i for i, d in enumerate(box.step) if d]
        if M and mobile:
            h, i = min((1+_v2(axes[k][0])+_v2(abs(box.step[k]))
                        +_v2(abs(box.base[k])), k) for k in mobile)
            e = min(h, _v2(M))
        for t in product(*(range(c) for c in box.counts)):
            x = tuple(b+d*j for b, d, j in zip(box.base, box.step, t))
            n = residual(x)
            if _allowed(n):
                assert x not in seen and _reduce(n)[0] <= box.bound
                seen.add(x)
            if not (M and mobile):
                continue
            contracted = [b+d*(j//(2*len(axes)))
                          for b, d, j in zip(box.base, box.step, t)]
            assert 2*residual(contracted) >= M
            for _ in range(8):
                n2 = residual(contracted)
                if _allowed(n2) and n2 > 0 and _v2(n2) == e:
                    break
                contracted[i] -= box.step[i]
            else:
                raise AssertionError(('no admissible inward step', m, x, box))
    assert seen == feasible


if __name__ == '__main__':
    _cover_controls()
    for m, axes in ((0, ()), (7, ()), (31, ((8, 0, 1),)),
                    (8199, ((8, 0, 1),)), (4096, ((1, 0, 1), (3, 1, 2))),
                    (2047, ((1, 5, 6), (2, 2, 8))), (243, ((1, 9, 16),))):
        _box_control(m, axes)
    from random import Random
    r = Random(124)
    for m, coeff, classes in ((24,(1,7,1,1),None),
                              (14,(3,1,1,1),((1,3),(0,1),(0,1),(0,1))),
                              (6,(1,1,1),None)):
        z = sample_diagonal_three(m,coeff,classes,r)
        assert z is not None and sum(a*x*x for a,x in zip(coeff,z))==m
        assert classes is None or all((x-b)%q==0 for x,(b,q) in zip(z,classes))
    assert sample_diagonal_three(31,(8,1,1,1),rng=r) is None
    print('Factor-free fixed-prefix sampler, prescribed classes and empty shell passed.')
    print('Exact cover, linear classes, cell coverage and ternary inward-step controls passed.')
