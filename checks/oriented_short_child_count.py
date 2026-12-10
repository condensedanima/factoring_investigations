"""Counterexamples and scope for oriented-short-child-height-count.md.
Run: python3 checks/oriented_short_child_count.py (CPython 3.14, stdlib).
Expected: the proposed parent is not shortest; the unrestricted Pell rows
have child 1; keeping the same lattice slope preserves its orientation.
"""
from math import gcd


def main():
    c, h, s = 5, 3, 8
    m = s*s
    x = next(z for z in range(h, 100, c) if z*z >= 2*c*m and z % 2 and gcd(z,s) == 1)
    n = x*x-c*m
    assert m >= 10*c and (x,n) == (33,769)
    assert (x-m) % m == x % m and (x-m)**2+n < x*x+n
    assert ((x-m)**2-n)//m == 3 != c
    count = 0
    for base in (300, 301, 302, 1001, 10003):
        # (base,1) solves +1 for the nonsquare base^2-1.
        n = base*base-1
        m = s = 1
        while m*m <= 4*n:
            m, s = 9*m, 3*s
        x, y = base*s, s
        assert m == s*s and m*m > 4*n and 16*m <= 3*n
        assert x*x-n*y*y == m and y > 0
        assert 3*(x*x+n*y*y)**2 > 4*m*m*n
        count += 1
    c, h = 35, 11
    for y in range(1,c):
        for j in (-3, 0, 2):
            x = h*y+j*c
            if gcd(y,c) == 1:
                assert x*pow(y,-1,c) % c == h
            else:
                assert x % gcd(y,c) == 0
    print('N=769: (-31,1) is shorter than (33,1), with child 3 rather than 5.')
    print(f'{count} unrestricted Pell rows have child 1 and fail the required short-vector bound; orientation identity checked.')


if __name__ == '__main__':
    main()
