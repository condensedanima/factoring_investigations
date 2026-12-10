"""PYTHON 3.9+, fractions only. Exact finite controls for smooth-diagonal-quadric-systems-factoring.
Run: python3 checks/diagonal_block_mask.py. Expected: all listed systems pass all full minors and CRT exits.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, prod


def lagrange(nodes,j,t):
    return prod(Q(t-u,nodes[j]-u) for k,u in enumerate(nodes) if k!=j)


def mask(s,N,c):
    nodes = list(range(1,s+1))
    rows = [[] for _ in nodes]
    for i, coeff in enumerate(c,1):
        shifts=[u+i*N*N for u in nodes]
        for j,t in enumerate(shifts):
            weight=sum(lagrange(shifts,j,u) for u in nodes)
            for k,row in enumerate(rows):
                a = coeff*weight*lagrange(nodes,k,t)
                target=coeff if k==j else 0
                assert gcd(a.denominator,N)==1 and (a-target).numerator%(N*N)==0
                row.append(a)
    return rows


def det(a):
    if not a:
        return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in a[1:]]) for i,x in enumerate(a[0]))


def extractor(blocks,N,M):
    assert gcd(*(z for block in blocks for z in block))==1
    for block in blocks:
        for z in block:
            if 1 < (g:=gcd(z,N)) < N:
                return 'factor',g
    for i in (0,2):
        for block in blocks:
            a,b=block[i:i+2]
            if gcd(b,N)==1:
                u=a*pow(b,-1,N)%N
                assert u*u%N == M%N
                return ('primary' if i==0 else 'secondary'),u
    raise AssertionError('all blocks vanished modulo N')


def fixture(s,N,k,m,known_factor):
    M=m*m+k*N; c=[1,-M,k*N,-k*N*M]
    rows=mask(s,N,c)
    for cols in combinations(range(4*s),s):
        assert det([[row[i] for i in cols] for row in rows])
    for row in rows:
        assert [sum(row[i*s:(i+1)*s]) for i in range(4)]==c
    # The model conic has the point (m,1,1) and M is square mod N.
    # Multiplying m+sqrt(-kN) by h+j*sqrt(-kN) gives other exact points.
    # Flip signs independently across the diagonal copies: inputs are not all diagonal points.
    for h,j,expect in ((1,0,'primary'),(0,1,'secondary'),(known_factor,1,'factor')):
        point=(m*h-k*N*j,h,m*j+h,j)
        blocks=[[(-1 if (i*k0+k0)%3==2 else 1)*z for i,z in enumerate(point)] for k0 in range(s)]
        out=[blocks[jj][i] for i in range(4) for jj in range(s)]
        assert all(sum(a*z*z for a,z in zip(row,out))==0 for row in rows)
        kind,v=extractor(blocks,N,M); assert kind==expect
        if kind!='factor':
            roots=[u for u in range(N) if (u*u-M)%N==0]
            assert sum(1<gcd(u-v,N)<N for u in roots)==len(roots)-2
        else:
            assert N%v==0 and 1<v<N
    if s==2:
        aa=[i*N*N for i in range(1,5)]
        F=[a*b for a,t in zip(c,aa) for b in (1-t,t)]
        G=[a*b for a,t in zip(c,aa) for b in (t,1-t)]
        assert len(set(Q(x,y) for x,y in zip(F,G)))==8
        for i in range(4):
            assert F[2*i]-G[2*i] == -(F[2*i+1]-G[2*i+1]) != 0
        assert sum(a*z*z for a,z in zip(F,out))==sum(a*z*z for a,z in zip(G,out))==0
    print(f's={s} N={N}: full minors, split section, both unit exits, proper gcd passed')


if __name__=='__main__':
    for data in ((1,45,1,7,3),(2,45,2,7,3),(2,105,1,2,5),(3,77,1,3,7),(4,539,2,3,7)):
        fixture(*data)
    print('All diagonal intersection controls passed.')
