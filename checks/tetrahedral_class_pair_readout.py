"""CPython 3, stdlib. Exhaust two primes just above the small-prime cutoff,
all 16 ordered tetrahedral pairs, large-order and cubic character scores, and
finite controls for seed erasure and the false square-root-k amplification bound.
"""
from cmath import exp, pi
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt, sqrt
from platform import python_version

from shanks_cubic_readouts import Shanks
from shanks_parameter_symbol import symbol


Z = (12, 4, 3, 3)
I = (0, 0, 1, 2)


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def local(r):
    # Enumerate the fixed conic to count actual quartic roots for all t in O(r).
    squares = [[] for _ in range(r)]
    for x in range(r):
        squares[x*x % r].append(x)
    roots = Counter()
    for y in range(r):
        for z in squares[(-1-(y-1)**2) % r]:
            roots[(y*y-2+2*z) % r] += 1
    labels = {}
    for t in range(r):
        if not (t*t+3*t+9) % r:
            continue
        i = Shanks(t,r).kind()  # X^r compared to the three deck images.
        k = roots[t]
        assert (i==0 and k in (0,4)) or (i!=0 and k==1)
        labels[t] = (0 if k==4 else 1) if not i else i+1
    counts = Counter(labels.values())
    assert set(counts)==set(range(4))
    assert all(0 <= r+1-Z[c]*counts[c] <= 14 for c in counts)
    print('prime',r,'exact stratum sizes I,V,C1,C2:',*(counts[c] for c in range(4)))
    return labels,counts


def character_controls(r,labels,counts):
    # Faithful high-order character, not just Legendre symbols.
    divs = [q for q in range(2,r) if (r-1)%q==0 and prime(q)]
    g = next(a for a in range(2,r) if all(pow(a,(r-1)//q,r)!=1 for q in divs))
    chi = [0j]*r; quad = [0]*r; x=1
    for j in range(r-1):
        chi[x]=exp(2j*pi*j/(r-1)); quad[x]=(-1)**j; x=x*g % r
    for a in (0,1,7,19):
        for score in (chi,quad):
            sums = [0j]*4
            for t,c in labels.items():
                sums[c] += score[(t-a)%r]
            for c,total in enumerate(sums):
                assert abs(total)*Z[c] <= 24*sqrt(r)+15
        for c in range(4):
            positive = sum(quad[(t-a)**2 % r] for t,k in labels.items() if k==c)
            assert positive==counts[c]-(labels.get(a)==c)
    if r%3==1:
        w=next(x for x in range(2,r) if (x*x+x+1)%r==0)
        vals=[set() for _ in range(4)]
        for t,c in labels.items():
            f=(t-3*w)*pow(t-3*w*w,-1,r)%r
            vals[c].add(pow(f,(r-1)//3,r))
        assert vals==[{1},{1},{w*w%r},{w}]
        print('cubic exception: opposite nontrivial values on the two 3-cycle classes')


def pair_controls(p,q,first,second,sz1,sz2):
    n=p*q
    products=sorted({a*b for a,b in product(Z,repeat=2)},reverse=True)
    ideal=[Q(1,z) for z in products]
    assert min(b-a for a,b in zip(ideal,ideal[1:]))==Q(1,144)
    cuts=[int(n*(a+b)/2) for a,b in zip(ideal,ideal[1:])]
    mapping={}
    for c,d in product(range(4),repeat=2):
        key=(Z[c]*Z[d],(I[c]+I[d])%3)
        assert mapping.setdefault(key,tuple(sorted((c,d))))==tuple(sorted((c,d)))
    assert len(mapping)==10
    reps={}
    for t in range(min(p,q)):
        if t in first and t in second:
            reps.setdefault((first[t],second[t]),t)
        if len(reps)==16: break
    assert len(reps)==16
    for (c,d),t in reps.items():
        size=sz1[c]*sz2[d]
        assert all(max(Q(k,size),Q(size,k))**16>4 for k in cuts)
        z=products[sum(size>k for k in cuts)]
        assert min(products,key=lambda x:abs(Q(size,n)-Q(1,x)))==z
        orientation=symbol(t,n)
        assert mapping[z,orientation]==tuple(sorted((c,d)))
        if c>=2 and d>=2:
            assert (orientation!=0)==(c==d)
    print('six entropy bands and public cubic symbol decoded all sixteen ordered inputs up to swap')


def corrections():
    # Reversible sampling with retained, orthogonal seeds: every seed contributes
    # an independent amplitude at Fourier zero, unlike the pure class state.
    n=7; images=(0,2,4,5)*3
    amplitudes=[Q(1,len(images)*n) for _ in images]  # squared joint amplitudes
    coherent=Q(len(set(images))**2,len(set(images))*n)
    assert sum(amplitudes)==Q(1,n) and coherent==Q(4,7)
    delta=Q(1,100); k=4
    event=sum(delta**sum(bits)*(1-delta)**(k-sum(bits)) for bits in product((0,1),repeat=k) if any(bits))
    assert event==1-(1-delta)**k and 2*k*delta**2<event**2 and event<=k*delta
    print('Fourier zero: mixed 1/7, pure 4/7; product TV:',event)


if __name__=='__main__':
    print('CPython',python_version())
    p,q=(next(r for r in range(4097,4200) if r%3==a and prime(r)) for a in (1,2))
    f,fs=local(p); g,gs=local(q)
    character_controls(p,f,fs); character_controls(q,g,gs)
    pair_controls(p,q,f,g,fs,gs); corrections()
