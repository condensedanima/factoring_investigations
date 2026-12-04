"""CPython 3, stdlib. Compare direct joint QFTs and difference-class Parseval.
Tests local repetitions on either/both axes, full-length and cyclic bins,
arbitrary fixed phases, 2-base graph, an outside-promise failure and public base mix.
Expected output: all listed cases pass, no random trials and no asymptotic inference.
"""
from cmath import exp
from collections import defaultdict
from itertools import product
from math import gcd, lcm, prod, sqrt, tau
from sys import version


def order(g,n):
    return next(i for i in range(1,n+1) if pow(g,i,n)==1)


def case(p,q,bases,A):
    N=p*q; ea=[exp(1j*tau*k/A) for k in range(A)]; en=[exp(1j*tau*k/N) for k in range(N)]
    y=[tuple(v for g in bases for v in (pow(g,a,N),pow(g,2*a,N))) for a in range(A)]
    assert len(set(y))==A
    phase=[exp(1j*tau*(a*a*a+2*a+1)/(A*A+3)) for a in range(A)]
    regs=2*len(bases); sets=[[(i+j)%A for j in range(k)] for i,k in ((0,1),(1,max(1,A//3)),(A-1,max(1,A//2)),(0,A))]
    bydiff=[]
    for I in sets:
        K=len(I); beta=[sum(ea[l*j%A] for j in I)/K for l in range(A)]
        b=defaultdict(complex)
        for a,t in product(range(A),repeat=2):
            if a!=t: b[tuple((x-z)%N for x,z in zip(y[a],y[t]))]+=phase[a]*phase[t].conjugate()*beta[(a-t)%A]/A
        bydiff.append(sum(abs(h)**2 for h in b.values()))
    mean=[0.]*len(sets); v=[0.]*len(sets); space=N**regs
    for seed in product(range(N),repeat=regs):
        h=[phase[a]*en[sum(s*t for s,t in zip(seed,ya))%N] for a,ya in enumerate(y)]
        probs=[abs(sum(h[a]*ea[j*a%A] for a in range(A))/A)**2 for j in range(A)]
        assert abs(sum(probs)-1)<1e-10
        for i,I in enumerate(sets):
            rel=sum(probs[j] for j in I)*A/len(I)-1; mean[i]+=rel/space; v[i]+=rel*rel/space
    for I,m,var,formula in zip(sets,mean,v,bydiff):
        assert abs(m)<1e-9 and abs(var-formula)<1e-9
        assert var<=(24 if regs==2 else 4+8*4**len(bases))/len(I)+1e-11
        if regs==2 and A<=min(order(bases[0],p),order(bases[0],q)):
            assert abs(var-(1/len(I)-1/A))<1e-10
    print(f'N={N}, bases={bases}, A={A}: direct QFT and all bin variances agree')


if __name__=='__main__':
    print('CPython',version.split()[0]);
    for args in ((3,5,(1,),1),(5,7,(16,),3),(7,11,(2,),3),(5,7,(2,),12),(5,11,(2,),16),(3,5,(4,7),4)): case(*args)
    # g=1 makes J exactly zero: after discarding 5 low bits of a 7-bit label TV=3/4.
    assert 1-32/128>sqrt(6/32)
    for q in (7,13,19):
        t=3; orders=[order(b,q) for b in range(1,q)]; bad=sum(lcm(*o)<q-1 for o in product(orders,repeat=t))/(q-1)**t
        den=q-1; primes=[s for s in range(2,den+1) if den%s==0 and all(s%h for h in range(2,int(s**.5)+1))]
        assert abs(bad-(1-prod(1-s**(-t) for s in primes)))<1e-12 and bad<=2**(-t)+2**(1-t)/(t-1)
    print('noninjective counterexample and random-base lcm law checked')
