"""python3 checks/regev_full_integral_words.py. Fixed boxes, bases, matrices and moduli below.
Enumerate *whole small* QFT laws and CRT seed spaces as reference checks, not as a fast algorithm.
Expect lattice-word equalities for nonaliased fixtures, a TV discrepancy for the 323 alias, and exact CRT counts.
"""
from itertools import product
from math import gcd, prod
from sys import version
import numpy as np


def experiment(N, a, rows, D=8, R=2.):
    d = len(rows[0]); h = len(rows)
    coords = np.arange(-D//2,D//2); gauss = np.exp(-np.pi*(coords/R)**2)
    gauss /= np.linalg.norm(gauss)
    labels = {}; lifted = {}
    for ix in product(range(D),repeat=d):
        u = tuple(int(coords[i]) for i in ix)
        k = tuple(sum(c*x for c,x in zip(row,u)) for row in rows)
        z = prod(pow(base,2*v,N) for base,v in zip(a,k))%N
        val = prod(gauss[i] for i in ix)
        for store,label in ((labels,z),(lifted,k)):
            if label not in store: store[label] = np.zeros((D,)*d)
            store[label][ix] = val
    def quantum_law(store):
        return sum(abs(np.fft.fftn(box,norm='ortho'))**2 for box in store.values())
    P, U = quantum_law(labels), quantum_law(lifted)
    # Average over shared finite angles for an independent reference formula.
    M = [1<<((D-1)*sum(map(abs,row))).bit_length() for row in rows]
    denom = max(M); y = np.arange(D)
    cache = {}
    def axis(t):
        if t not in cache:
            amp = np.exp(2j*np.pi*np.outer(y/D-t/denom,coords))@gauss
            cache[t] = abs(amp)**2/D
        return cache[t]
    S = np.zeros_like(P)
    for t in product(*(range(m) for m in M)):
        law = 1
        for i in range(d):
            v = sum(row[i]*x*(denom//m) for row,x,m in zip(rows,t,M))%denom
            law = np.multiply.outer(law,axis(v))
        S += law/prod(M)
    delta = abs(P-S).sum()/2
    assert abs(S-U).sum()/2 < 1e-12 and abs(P.sum()-1)<1e-12
    assert (delta<1e-12)==(len(labels)==len(lifted))
    return delta, abs(S-1/S.size).sum()/2


def crt_counts():
    p,q=5,7; n=p*q; units = [i for i in range(n) if gcd(i,n)==1]
    for k in ((0,0),(0,2),(2,4),(-2,0),(1,-1),(3,6)):
        observed = sum(prod(pow(z,2*v,n) for z,v in zip(a,k))%n==1 for a in product(units,repeat=2))
        num = gcd(p-1,*[2*v for v in k])*gcd(q-1,*[2*v for v in k])
        assert observed*(p-1)*(q-1)==len(units)**2*num


def cubic_overlay():
    from quantum_wave_lattice import finite_phase_law, graph_law
    D, R, M, m = 8, 2., 32, 29
    N=m*m+m+1
    assert pow(m,3,N)==1 and pow(m,2,N)!=1
    actual=np.array(graph_law(N,(2,2*m),D,R)).reshape((D,D))
    both=np.zeros_like(actual); plain=np.zeros_like(actual)
    for v in range(M):
        first=finite_phase_law(D,R,v/M)
        plain+=np.outer(first,first)/M
        for j in range(3):
            both+=np.outer(first,finite_phase_law(D,R,v/M+j/3))/(3*M)
    e=abs(actual-both).sum()/2; gap=abs(actual-plain).sum()/2
    assert e<1e-12 and gap>0.1
    print(f'Public cubic component at N={N}: full-model TV {e:.2e}, ignoring the cubic phase TV {gap:.6f}')


if __name__=='__main__':
    print('Python',version.split()[0],'NumPy',np.__version__)
    crt_counts()
    for N,a,C,alias in [(107*167,(2,),((1,1,2),),False),
                          (1000000007*1000000009,(2,3),((1,0,1),(0,1,1)),False),
                          (323,(2,3),((1,0),(0,1)),True)]:
        delta, corr = experiment(N,a,C)
        assert (delta>1e-5)==alias
        if not alias: assert corr > 0.05
        print(f'N={N} rank={len(C)} axes={len(C[0])}: modular-versus-shared-phase TV {delta:.8f}; shared-phase-versus-fair TV {corr:.8f}')
    # Aliases exist at the edge but not on [-2,2]: ord_35(2^2)=6.
    tiny, _ = experiment(35,(2,),((1,),))
    t = np.arange(-4,4); mass=np.exp(-2*np.pi*(t/2.)**2)
    clipped = 2*np.sqrt(sum(mass[abs(t)>2])/sum(mass))
    assert 1e-9 < tiny <= clipped
    n=((1<<127)-1)*((1<<61)-1)
    assert 2**28*3**28 < n
    cert,_=experiment(n,(2,3),((1,0,1),(0,1,1)))
    assert cert < 1e-12
    print(f'Edge alias TV {tiny:.9f} <= {clipped:.6f}; ordinary-prime size certificate passed')
    cubic_overlay()
    print('ALL PASS')
