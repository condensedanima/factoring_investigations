"""Move actual quinary gluing outputs for the neighbor-switch note.

Run: python3 checks/quadric_neighbor_glue.py (requires Sage's Python package).
Public point generation uses N, a layer, and a fixed PRNG seed. Reference
counts alone use the labelled primes. The prime bands are finite test bands,
not the bounds for arbitrary inputs in the quinary existence theorem.
"""

from math import gcd, lcm
from random import Random

from sage.all import ZZ, block_diagonal_matrix, identity_matrix, matrix
from sage.version import version

from quadric_neighbor_switch import form, move, primitive, factor_test
from unimodular_completion_glue import glue


def tagged_point(n, h, rng):
    # G = a^2+b^2+M*z^2+2*u*v. Select an actual N-adic sublattice,
    # plus a random presentation of the Gram matrix for the point finder.
    ell = n**h
    m = n*ell*ell
    tag = rng.randrange(n)
    while gcd(tag, n) != 1:
        tag = rng.randrange(n)
    s = identity_matrix(ZZ, 5)
    for _ in range(6):
        i, j = rng.sample(range(5), 2)
        s.add_multiple_of_column(i, j, rng.choice((-2, -1, 1, 2)))
    g = matrix.diagonal(ZZ, [1, 1, m, 0, 0])
    g[3, 4] = g[4, 3] = 1
    # The e_z border has d=1-M*t, so d=2 times a fresh proved prime.
    prime = next(v for j in range(1, 401, 2) if (v := ZZ((1+m*j)//2)).is_prime(proof=True))
    d = 2*prime
    border = block_diagonal_matrix([g, matrix(ZZ, [[(1-d)//m]])])
    border[2, 5] = border[5, 2] = 1
    basis = block_diagonal_matrix([s, identity_matrix(ZZ, 1)])
    border = basis.transpose()*border*basis
    assert border.det() == d
    result = glue(border, 8*prime, rng, band=3000*d)
    assert result is not None
    w = s*result[0]
    den = lcm(*(int(v.denominator()) for v in w))
    a, b, z, u, v = primitive(tuple(int(v*den) for v in w))
    # The tag is an integral rotation of the ternary block, moving the
    # line e_U at N to (Z,U,V)=(tag,1,-tag^2). It preserves F.
    z, u, v = n*ell*z, 2*u, n*v
    pt = primitive((n*a, n*b, z+tag*u, u, v-2*tag*z-tag*tag*u))
    assert form(n, 1, pt) == 0
    return tag, pt


def check(p, q, h, seed):
    n = p*q
    assert p % 4 == 3 and q % 4 == 1
    tag, pt = tagged_point(n, h, Random(seed))
    d = factor_test(n, pt)
    prefix = f'N={n}, h={h}, seed={seed}, line={tag}'
    if d != n:
        assert d == p
        print(f'{prefix}: primitive solver pullback already gives {d}')
        return
    x, y, _, _, v = pt
    if v % (q*q):
        local = 2*(q-1)
    elif x % (q*q) or y % (q*q):
        local = q
    else:
        local = 0
    total = wins = 0
    for a in range(n):
        for b in range(n):
            if gcd(n, a, b) == 1:
                d = factor_test(n, move(n, 1, pt, (a, b, 1)))
                assert d in (p, n)
                wins += d == p
                total += 1
    assert total == (p*p-1)*(q*q-1) and wins == (p*p-1)*local
    print(f'{prefix}: radical solver pullback, {wins}/{total} moves give {p}')


if __name__ == '__main__':
    print('SageMath', version)
    for params in ((3, 5, 0, 3187), (3, 5, 1, 4021), (7, 13, 0, 5059)):
        check(*params)
