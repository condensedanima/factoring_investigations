"""Finite marked shortest-cell spectra; run python3 checks/marked_pell_spectrum.py.

CPython 3.14.8. The reference expands convergents through three unit periods
on small inputs. It measures a generic-only lag kernel, checks Fourier second
moments and a prefix template, and compares public binary samples with these
literal oriented cells. No factors enter the code.
"""
from bisect import bisect_right
from cmath import exp
from dataclasses import dataclass
from decimal import Decimal, localcontext
from itertools import product
from math import cos, isqrt, pi, sin
from platform import python_version

from compact_infrastructure_power import principal


@dataclass(frozen=True)
class Cell:
    start: float
    stop: float
    ideal: tuple[int, int]
    sign: int
    scalar: int


def cells(d):
    """Unfold the lower envelope using the ordinary convergents, not a repeated mask."""
    with localcontext() as ctx:
        ctx.prec = 90
        root = Decimal(d).sqrt()
        a0 = isqrt(d)
        m, den, digit = 0, 1, a0
        p0, p, q0, q = 0, 1, 1, 0
        points = [(1, 0)]
        unit = None
        while True:
            p0, p, q0, q = p, digit*p+p0, q, digit*q+q0
            points.append((p, q))
            if p*p-d*q*q == 1:
                if unit is None:
                    unit = Decimal(p)+q*root
                    assert (p % 4, q % 4) == (3, 0)
                # Third unit, allowing the final real place to round down.
                if Decimal(p)+q*root > unit**3 * Decimal('0.9999999999999999'):
                    break
            m = den*digit-m
            den = (d-m*m)//den
            digit = (a0+m)//den
        period = unit.ln()
        r = float(period)
        hull = []
        for x, y in points:
            norm = x*x-d*y*y
            plus = Decimal(x)+y*root
            a, b = plus*plus, (norm/plus)**2
            # Lines a + X*b, X = exp(4*t). Their intercepts increase.
            if hull and hull[-1][1] <= b:
                continue
            while hull:
                a0_, b0, start, _, _, _ = hull[-1]
                cross = (a-a0_)/(b0-b)
                if cross > start:
                    break
                hull.pop()
            pos = cross if hull else Decimal(0)
            mod = abs(norm)
            ideal = (mod, x*pow(y, -1, mod) % mod if mod > 1 else 0)
            sign = 1 if (x if x & 1 else y) % 4 == 1 else -1
            hull.append((a, b, pos, ideal, sign, x % d))
        out = []
        for i, (_, _, pos, ideal, sign, scalar) in enumerate(hull):
            start = max(0.0, float(pos.ln()/4)) if pos else 0.0
            stop = min(3*r, float(hull[i+1][2].ln()/4)) if i+1 < len(hull) else 3*r
            if stop > start:
                out.append(Cell(start, stop, ideal, sign, scalar))
        return period, out


def clip(data, a, b):
    return [Cell(max(c.start, a), min(c.stop, b), c.ideal, c.sign, c.scalar)
            for c in data if c.stop > a and c.start < b]


def lag_direct(data, r, shift):
    left = clip(data, 0, r)
    right = clip(data, shift, r+shift)
    return sum(a.sign*b.sign*max(0, min(a.stop, b.stop-shift)-max(a.start, b.start-shift))
               for a in left for b in right if a.ideal == b.ideal and a.ideal[0] != 1)/r


def coefficients(data, r, harmonic):
    """Integrate the actual marked lifts on two turns, including the sign at turn one."""
    values = {}
    for c in clip(data, 0, 2*r):
        if c.ideal[0] == 1:
            continue
        rate = -1j*pi*harmonic/r
        integral = (exp(rate*c.stop)-exp(rate*c.start))/(2*r*rate)
        values[c.ideal] = values.get(c.ideal, 0) + c.sign*integral
    return values


def raw_samples(d, period, data):
    hits = factors = generic = distant_generic = 0
    with localcontext() as ctx:
        ctx.prec = 90
        root = Decimal(d).sqrt()
        u = isqrt(4*d)+1
        u += (u-d) % 2 == 0
        omega = ((u+root)/(u-root)).ln()
        for k in (2, 7, 13, 71, 2**80+1, 2**80+14, 2**128+5):
            g, row = principal(d, k)
            if g is not None:
                assert 1 < g < d and d % g == 0
                factors += 1
                continue
            t = float((k*omega) % (2*period))
            possibilities = [c for c in data if any(c.start-.01 <= h <= c.stop+.01
                             for h in (t, t+2*float(period)))]
            assert any(c.ideal == (abs(row.e), row.h)
                       and row.w in (c.scalar, -c.scalar % d)
                       for c in possibilities)
            hits += 1
            generic += abs(row.e) != 1
            distant_generic += abs(row.e) != 1 and k.bit_length() > 70
    return hits, generic, distant_generic, factors


def translated_prefix(data, r, first):
    # Directly integrate the clipped two-lookup signal; the input to each
    # lookup is an actual cell on the unfolded orbit, not a predicted phase.
    b, spacing = 8, 20
    table = {c.ideal: c.sign for c in clip(data, 0, b) if c.ideal[0] != 1}
    base = sum(s*first.get(i, 0) for i, s in table.items())
    starts = [c.start for c in data]
    cuts = sorted({0, 2*r} | {v-j for v in starts for j in (0, spacing) if 0 < v-j < 2*r})
    integral = 0j
    rate = -1j*pi/r
    for a, b_ in zip(cuts, cuts[1:]):
        t = (a+b_)/2
        values = []
        for j in (0, spacing):
            c = data[bisect_right(starts, t+j)-1]
            values.append(c.sign*table.get(c.ideal, 0))
        assert sum(map(abs, values)) <= 1
        integral += max(-1, min(1, sum(values)))*(exp(rate*b_)-exp(rate*a))/(2*r*rate)
    assert abs(integral-base*(1+exp(-rate*spacing))) < 3e-12
    return abs(integral)


def check(d):
    period, data = cells(d)
    r = float(period)
    ordinary = [c for c in clip(data, 0, r) if c.ideal[0] != 1]
    widths = [c.stop-c.start for c in ordinary]
    assert len({c.ideal for c in ordinary}) == len(ordinary)
    for fraction in (0, .03, .21, .47, .83, 1, 1.07, 1.49):
        shift = fraction*r
        prediction = sum((-1)**j*max(0, width-abs(shift-j*r))
                         for j in range(-1, 4) for width in widths)/r
        assert abs(lag_direct(data, r, shift)-prediction) < 3e-12
    moments = 0
    for k in (1, 2, 3, 5):
        coeff = coefficients(data, r, k)
        expected = sum((2*sin(pi*k*width/(2*r))/(pi*k))**2 for width in widths) if k & 1 else 0
        assert abs(sum(abs(c)**2 for c in coeff.values())-expected) < 3e-12
        if len(coeff) <= 9:
            total = sum(abs(sum(s*c for s, c in zip(signs, coeff.values())))**2
                        for signs in product((-1, 1), repeat=len(coeff)))
            assert abs(total/2**len(coeff)-expected) < 3e-12
            moments += 1
    # Try *all* public dyadic prefix widths, without querying the regulator to
    # train a table. Use it only to judge the promised prefix afterwards.
    first = coefficients(data, r, 1)
    if d == 4897:
        print(f'two generic prefix lookups at N={d}: fundamental amplitude '
              f'{translated_prefix(data, r, first):.7f}')
    h = 1
    while h <= d*d:
        if 2*h >= r:  # the small unfolded reference ends at 3R
            break
        table = {c.ideal: c.sign for c in clip(data, 0, h) if c.ideal[0] != 1}
        signal = abs(sum(s*first.get(a, 0) for a, s in table.items()))
        if r/8 <= h <= r/4 and table:
            selected = [c for c in ordinary if c.ideal in table]
            span = max(c.stop for c in selected)-min(c.start for c in selected)
            mass = sum(c.stop-c.start for c in selected)/r
            assert signal+1e-12 >= cos(pi*span/(2*r))*mass
        h *= 2
    return r, len(widths), moments, raw_samples(d, period, data)


if __name__ == '__main__':
    print('Python', python_version())
    for n in (21, 77, 209, 437, 817, 2021, 4897, 17653):
        r, count, moments, raw = check(n)
        print(f'N={n}: R={r:.4f}, nonunit cells={count}, exhaustive moments={moments}, '
              f'raw (matches, generic, distant generic, factors)={raw}')
