"""python3 checks/shor_nonlinear_coin_pilot.py. Fixed (p,q,a,k) menu below.
Exhaustive small-orbit diagnostics for a proposed classical conditional coin, not a factoring bound.
Compare the strongest true harmonic to fixed random signs (identical menu size, seed 4523).
"""
from math import gcd
from sys import version
import numpy as np


def jacobi(v, n):
    sign = 1
    v %= n
    while v:
        while v%2 == 0:
            v //= 2
            if n%8 in (3,5):
                sign = -sign
        if v%4 == n%4 == 3:
            sign = -sign
        v,n = n%v,v
    return sign if n==1 else 0


def nonlinear_coin(x, n, b, s, k):
    # The actual predictor: no periods, factors, tables, or real phase arithmetic.
    z = pow(b, x//s, n)
    return jacobi(1+z+b*pow(z, 1<<k, n), n)


def pilot(p,q,a,rng):
    n = p*q
    b = pow(a,1<<n.bit_length(),n)
    orbit,z = [],1
    while not orbit or z!=1:
        orbit.append(z)
        z = z*b%n
    r = len(orbit)
    assert r>1 and r%2
    h = 1<<(r.bit_length()-1)
    s = 1
    if 2*r>3*h:
        s,h = 3,4*h
    Q, R = 2*h,s*r
    x = np.arange(h)
    phase = (1-R/Q)*np.cos(2*np.pi*((R*x)%Q)/Q)/h
    work = np.array(orbit)
    powers = work
    # Cache only for the exhaustive reference measurement, never for nonlinear_coin.
    f = np.fromiter((jacobi(i,n) for i in range(n)),dtype=np.int8,count=n)
    best = ctl = 0.
    winning = 0
    for k in range(1,2*n.bit_length()+1):
        powers = (powers*powers)%n
        words = f[(1+work+b*powers)%n][x//s]
        for v in (0,h//7,h//2,h-1):
            assert nonlinear_coin(v,n,b,s,k)==words[v]
        score = abs(float(np.dot(phase,words)))
        if score>best:
            best,winning = score,k
        ctl = max(ctl,abs(float(np.dot(phase,rng.choice((-1.,1.),r)[x//s]))))
    print(f'{p}*{q}, a={a}, odd order={r}, clock={s}: best excess={best:.5f} (k={winning}), random-word control={ctl:.5f}')


if __name__=='__main__':
    print('Python',version.split()[0],'NumPy',np.__version__)
    rng = np.random.default_rng(4523)
    assert jacobi(0,77)==0 and jacobi(2,77)==-1
    for p,q in [(23,47),(47,59),(83,107),(167,179),(359,383)]:
        assert gcd(p,q)==1
        pilot(p,q,2,rng)
    print('ALL PASS')
