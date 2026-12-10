"""N-only cyclic filter. python3 checks/folded_binomial_factor.py (CPython stdlib).
Fixed inputs are the eight public native trace moduli. No factors enter folded().
Compare the center with a coefficient guaranteed NOT to split before folding.
"""
from math import comb, gcd
from platform import python_version
from cm_cayley_mark import primes_to
from native_trace_lucas_control import PANEL


def cyclic_power(n, h, twist):
    # Pack nonnegative coefficients with enough headroom that the ordinary
    # integer product is the full convolution. Reduce X^h=twist afterwards.
    width=((h*(n-1)**2).bit_length()+7)//8
    def pack(a): return int.from_bytes(b''.join(v.to_bytes(width,'little') for v in a),'little')
    def unpack(v, length):
        b=v.to_bytes(length*width,'little')
        return [int.from_bytes(b[j:j+width],'little') for j in range(0,len(b),width)]
    def mul(a,b):
        coeff=unpack(a*b,2*h)
        return pack([(coeff[j]+twist*coeff[j+h])%n for j in range(h)])
    one_plus_x=pack([1,1]); a=one_plus_x
    for bit in bin(n-1)[3:]:
        a=mul(a,a)
        if bit=='1': a=mul(a,one_plus_x)
    return unpack(a,h)


def folded(n):
    center=(n-1)//2; hits=[[],[]]
    for h in primes_to(2*n.bit_length()):
        i=center%h; edge=0 if i else 1
        for twist in (1,-1,2):
            coeff=cyclic_power(n,h,twist)
            for idx,j in enumerate((i,edge)):
                g=gcd(coeff[j],n)
                if 1<g<n:
                    assert n%g==0
                    hits[idx].append((h,twist,g))
    return hits


def controls():
    # Direct short sums verify every folded index, both genuine center and edge.
    for n in (15,21,35,77,143):
        for h in (2,3,5,8,11):
            for t in (1,-1,2):
                folded_coeff=cyclic_power(n,h,t); want=[0]*h
                for k in range(n): want[k%h]=(want[k%h]+comb(n-1,k)*pow(t,k//h,n))%n
                assert folded_coeff==want
    for p in primes_to(120):
        for q in primes_to(120):
            if not (2<p<q<2*p): continue
            n=p*q
            assert gcd(comb(n-1,(n-1)//2),n)==p
            assert gcd(comb(n-1,0),n)==gcd(comb(n-1,1),n)==1


if __name__=='__main__':
    controls(); print('CPython',python_version(),'exact-coefficient and cyclic controls OK')
    totals=[0,0]
    for n,_,_ in PANEL:
        hits=folded(n)
        for j,bucket in enumerate(hits): totals[j]+=bool(bucket)
        print(n,'center',hits[0],'edge',hits[1])
    print('semiprimes split out of 8 by folded center, edge:',*totals)
