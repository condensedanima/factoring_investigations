"""Run: python3 checks/unrestricted_threshold_decode.py (CPython 3.14).
Reference implementation of the decoder, NOT a way to answer SD leaves.
Expected: repeated-prime, canonical bit list and strict-threshold controls passed.
"""
from functools import cache
from math import gcd,prod
from bounded_prime_threshold_szk import crt,elllog,pp,primitive,sieve
from nonadaptive_prime_power_profile import linear


def decode(ps,es):
    N=prod(p**e for p,e in zip(ps,es))
    ts=[p for p in sieve(25000) if p>2 and gcd(N,p)==1]
    ls=[]
    for l in ts:
        ls.append(l)
        if prod(ls)>N:
            break
    @cache
    def calibrated(h,D):
        rows=[t for t in ts if (t-1)%D==0][:32]
        anchors=[next(t for t in rows if elllog(t,h,p)) for p in ps]
        entries=[[elllog(t,D,p)*pow(elllog(v,D,p),-1,D)%D for p,v in zip(ps,anchors)] for t in rows]
        gamma=linear(entries,[elllog(t,D,N) for t in rows],h,D)
        return anchors,gamma  # feasible singleton-slot coordinates; dummy columns omitted
    out=set()
    good={}
    canonical=[]
    # Test every exponent up through the true exponents and several false ones.
    for i,p in enumerate(ps):
        powers=[]
        for l in ls:
            parts=[]
            for h,d in pp(l-1):
                anc,gamma=calibrated(h,d)
                j=elllog(l,d,p)*pow(elllog(anc[i],d,p),-1,d)%d
                parts.append((j*gamma[i]%d,d))
            powers.append((pow(primitive(l),crt(parts),l),l))
        W=crt(powers)
        passing=[]
        for e in range(1,7):
            residues=[]
            for l in ls:
                logs=[]
                for h,d in pp(l-1):
                    s=1
                    while e%(s*h)==0:
                        s*=h
                    anc,gamma=calibrated(h,s*d)
                    u,t=gamma[i],anc[i]
                    if u%s:
                        break
                    c=(u//s)*pow(e//s,-1,d)%d
                    if l==t:
                        j=1
                    else:
                        j,=[j for j in range(d) if (elllog(l,d,p)-j*elllog(t,d,p))%d==0]
                    logs.append((j*c%d,d))
                else:
                    residues.append((pow(primitive(l),crt(logs),l),l))
                    continue
                break
            if len(residues)==len(ls):
                x=crt(residues)
                if x>=2 and x**e==W:
                    passing.append((e,x))
                if x>1 and N%x==0:
                    out.add(x)
                    good[i,e]=x
        exponent,base=max(passing)
        canonical.append((base,exponent))
    width=(2*N-1).bit_length()
    def padded(pairs):
        return ''.join(f'{p:0{width}b}{e:0{width}b}' for p,e in sorted(pairs))+('0'*(2*width))*(width-len(pairs))
    assert padded(canonical)==padded(list(zip(ps,es)))
    assert all(good[i,e]==p for i,(p,e) in enumerate(zip(ps,es)))
    for B in [0,1,min(ps)-1,min(ps),min(ps)+1,max(ps),N,N+1]:
        assert any(x<B for x in out)==any(p<B for p in ps)


if __name__=='__main__':
    decode((13,17,23),(2,3,1))
    decode((19,),(4,))
    decode((31,23,17,29),(1,1,1,1))
    print('Repeated-prime, canonical bit list and strict-threshold controls passed')
