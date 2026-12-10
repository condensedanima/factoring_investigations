"""Run: python3 checks/nonadaptive_prime_power_profile.py (CPython 3.14).
Reference SD bits are evaluated from planted factors, not by a distinguisher.
Expected: small-bias, singleton naming, modular rank and prime-power CRT passed.
"""
from itertools import combinations
from math import gcd, prod
from bounded_prime_threshold_szk import crt, elllog, pp, primitive, sieve


def mul(x,y):  # F_16, X^4+X+1
    acc=0
    while y:
        if y&1:
            acc^=x
        x<<=1
        if x&16:
            x^=19
        y>>=1
    return acc


def tr(x):
    z=x
    for _ in range(3):
        x=mul(x,x)
        z^=x
    assert z in (0,1)
    return z


def check_bias():
    M=6
    outputs=[]
    for x in range(16):
        for y in range(16):
            acc=0
            for j in range(M):
                acc|=tr(y)<<j
                y=mul(y,x)
            outputs.append(acc)
    for mask in range(1,1<<M):
        bias=abs(sum((-1)**((v&mask).bit_count()%2) for v in outputs))
        assert bias<=(M-1)*16


def linear(a,ys,h,d):
    a=[row+[y] for row,y in zip(a,ys)]
    m=len(a[0])-1
    for j in range(m):
        idx=next(i for i in range(j,len(a)) if a[i][j]%h)
        a[j],a[idx]=a[idx],a[j]
        c=pow(a[j][j],-1,d)
        a[j]=[v*c%d for v in a[j]]
        for i,row in enumerate(a):
            if i!=j:
                k=row[j]
                a[i]=[(u-k*v)%d for u,v in zip(row,a[j])]
    assert all(not any(row) for row in a[m:])
    return [row[-1] for row in a[:m]]


def main():
    check_bias()
    # 2 is inert in Q(sqrt(5)); the degree-two row must instead be odd.
    # The enlarged cyclotomic witness pool works without using 2 or 5.
    assert any(t%8==1 and elllog(t,2,5)==1 for t in sieve(40))
    ps=(13,17,23,29)
    es=(2,3,1,2)
    n=prod(p**e for p,e in zip(ps,es))
    ts=[t for t in sieve(5000) if t>2 and gcd(n,t)==1]
    S=[2,3,5,7,11,19,31]
    def plus(a,p):
        return pow(a%p,(p-1)//2,p)==1
    def name(I):
        if not I:
            return None
        b=next((v for v in S if not any(plus(v,r) for r in I)),None)
        if b is None:
            return None
        pos=tuple(any(plus(v,r) for r in I) for v in S)
        if any(bit and any(plus(v*b,r) for r in I) for bit,v in zip(pos,S)):
            return None
        return pos
    for k in range(5):
        for subset in combinations(ps,k):
            assert (name(subset) is not None)==(k==1)
    tags={}
    for mask in range(1<<len(S)):
        D=prod(x for j,x in enumerate(S) if mask>>j&1)
        I=tuple(r for r in ps if plus(D,r))
        key=name(I)
        if key is not None:
            tags[key]=I[0]
    assert set(tags.values())==set(ps)
    ordered=list(tags.values())
    ls=[]
    for t in ts:
        ls.append(t)
        if prod(ls)>n:
            break
    out=[[] for _ in ordered]
    for l in ls:
        parts=[[] for _ in ordered]
        for h,d in pp(l-1):
            rows=[t for t in ts if (t-1)%d==0][:40]
            if l not in rows:
                rows.append(l)
            anchors=[next(t for t in rows if elllog(t,h,r)!=0) for r in ordered]
            B=[]
            for t in rows:
                row=[]
                for r,v in zip(ordered,anchors):
                    if t==v:
                        j=1
                    else:
                        queryA,queryB=elllog(t,d,r),elllog(v,d,r)
                        j,=[j for j in range(d) if (queryA-j*queryB)%d==0]
                    row.append(j)
                B.append(row)
            gamma=linear(B,[elllog(t,d,n) for t in rows],h,d)
            for j,a in enumerate(B[rows.index(l)]):
                parts[j].append((a*gamma[j]%d,d))
        for j,x in enumerate(parts):
            out[j].append((pow(primitive(l),crt(x),l),l))
    assert [crt(x) for x in out]==[r**es[ps.index(r)] for r in ordered]
    print('Small-bias, singleton naming, modular rank and prime-power CRT passed')


if __name__=='__main__':
    main()
