"""CPython 3 stdlib. Test literal opaque-label intervals, adversarially choose
among eligible phase centers, and decode both sides of the cyclic boundary.
"""
from collections import Counter
from fractions import Fraction as Q
from math import gcd
from platform import python_version
from random import Random


def near(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def dist(x,r):
    return min(x%r,(-x)%r)


def unwrap(r,choices,B):
    b=[Q(a,B) for a in choices]; J=len(b)-1
    approx=b[-1]/2**J+sum(Q(near(2*x-y),2**(i+1)) for i,(x,y) in enumerate(zip(b,b[1:])))
    return near(r*approx)%r


def cases():
    rng=Random(221); B=128; erased=0; forced=0
    for r in (1,17,32,45,128,257,65536,2147483647):
        J=(8*r-1).bit_length()
        if r<32:
            labels=[('z',i) for i in range(r)]; rng.shuffle(labels)
            for s in range(r):
                assert next(x for x in range(r) if labels[x]==labels[s])==s
        if r==1: continue
        logs=range(r) if r<=45 else sorted({0,1,2,r-1,r-2,r//2,r//3,r//5})
        for s in logs:
            h=max(1,r//16)
            if r<=128:
                labels=[('opaque',i) for i in range(r)]; rng.shuffle(labels)
            for P in (Q(r),Q(r)*(1+Q(1,2**20))):
                grids=[]
                for j in range(J+1):
                    y=2**j; real=y*s % r
                    hits=[]
                    for a in range(B):
                        off=near(a*P/B); d=dist(real-off,r)
                        if d*2<h:
                            assert dist(Q(a,B)-Q(real,r),1)<Q(1,8)
                            hits.append(a)
                    assert hits
                    if r<=128 and j in (0,1,J):
                        for a in range(0,B,16):
                            off=near(a*P/B)
                            v,w=(Counter(labels[(z+t)%r] for z in range(h)) for t in (real,off))
                            assert Q(sum(abs(v[l]-w[l]) for l in labels),2*h)==min(Q(1),Q(dist(real-off,r),h))
                    grids.append(hits)
                for pick in (min,max,lambda xs:rng.choice(xs)):
                    choices=[pick(row) for row in grids]
                    assert unwrap(r,choices,B)==s
                    if s==r-1 and any(x==0 for x in choices) and any(x>=B//2 for x in choices): forced+=1
                # Explicit adversary near zero alternates sides of the circle on each level.
                if s==0 and r>=128:
                    extreme=[(max(row) if j%2 else min(row)) for j,row in enumerate(grids)]
                    assert max(extreme)>=B-4 and unwrap(r,extreme,B)==0
                    erased+=1
        print('opaque logarithms mod',r,'including nonunits' if any(gcd(s,r)>1 for s in logs) else '')
    assert forced and erased
    print('cross-zero paths:',forced,'adversarial alternating paths:',erased)


if __name__=='__main__':
    print('CPython',python_version()); cases()
