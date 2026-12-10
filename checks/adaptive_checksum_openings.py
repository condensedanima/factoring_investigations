"""CPython 3, stdlib. Exact adaptive two-opening experiment on 24 pads mod 35.
The finite example tests the likelihood argument, not the large-t asymptotic.
"""
from fractions import Fraction
from functools import cache
from platform import python_version


def main():
    n, t = 35, 24
    # A complete sign pair at each CRT place, disclosed only upon opening the pad.
    roots = [tuple(z for z in range(n) if z%5 in (k,-k%5) and z%7 in (l,-l%7))
             for k,l in [(1+i%2,1+i%3) for i in range(t)]]
    assert all(len(row)==4 for row in roots)

    @cache
    def rest(excluded):
        counts = [1]+[0]*(n-1)
        for i, row in enumerate(roots):
            if i not in excluded:
                counts = [sum(counts[(c-z)%n] for z in row) for c in range(n)]
        return counts

    den = 4**(t-2)
    base = Fraction(1,16*n)
    tvs = []
    for x in (0,2,17,34):
        total = Fraction(0)
        l1 = Fraction(0)
        largest = Fraction(0)
        for c in range(n):
            i = c%t
            for a in roots[i]:
                j = (i+1+(a+c)%(t-1))%t
                assert j != i
                counts = rest(tuple(sorted((i,j))))
                bound = max(abs(Fraction(n*v,den)-1) for v in counts)
                for b in roots[j]:
                    # This is precisely the honest leaf mass: no tests on unopened roots.
                    leaf = Fraction(counts[(c-x-a-b)%n],4**t)
                    total += leaf
                    l1 += abs(leaf-base)
                    assert abs(leaf/base-1) <= bound
                    largest = max(largest,bound)
        assert total == 1 and 0 < l1/2 <= largest/2 < Fraction(1,100)
        tvs.append(float(l1/2))
    print('CPython',python_version(), 'adaptive open-two TV at four messages:',*(f'{x:.3g}' for x in tvs))


if __name__ == '__main__':
    main()
