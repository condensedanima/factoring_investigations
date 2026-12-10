"""python3 checks/pooled_cm_order_trial.py -- standard library, no factoring oracle.
Fixed seed, four semiprimes each at 9-, 13-, 17-bit factor sizes; only N goes
into trial(). Outputs are checked by powering and division, never inferred from ranks.
Compares the exact same sampled rows with/without a shared leftover norm factor
and separately within one CM field versus across six. The cohort is a finite control.
"""
from fractions import Fraction
from hashlib import shake_256
from math import gcd, isqrt, lcm
from platform import python_version
from cm_cayley_mark import primes_to


def axpy(a,b,c):
    for k,v in b.items():
        u=a.get(k,0)+c*v
        if u: a[k]=u
        else: a.pop(k,None)


def reduce_row(row, combination, basis, insert=True):
    while row:
        p=min(row); v=row[p]
        if p not in basis:
            if insert:
                basis[p]=({i:Fraction(x,v) for i,x in row.items()},
                          {i:Fraction(x,v) for i,x in combination.items()})
            return None
        r,z=basis[p]; axpy(row,r,-v); axpy(combination,z,-v)
    return combination


def cleared(z):
    mult=lcm(*(x.denominator for x in z.values()))
    return mult,{i:int(v*mult) for i,v in z.items()}


def factor_small(a,ps):
    f={}
    for p in ps:
        if p*p>a: break
        while a%p==0:
            f[p]=f.get(p,0)+1; a//=p
    if a!=1: f[a]=1
    return f


def field_rows(N,m,j,A,bmax,ps):
    D=m*m-j*N; pending={}; out=[]; direct=[]
    for b in range(1,bmax+1):
        for a in range(1,A+1):
            minus=a-m*b; plus=a+m*b
            if not minus or gcd(a,b)!=1 or gcd(minus*plus,N)!=1: continue
            h=a*a-D*b*b
            if gcd(h,2*D)!=1: continue
            alg={}
            for p in ps:
                if h%p: continue
                e=0
                while h%p==0: h//=p; e+=1
                u=a*pow(b,-1,p)%p
                assert u*u%p==D%p and u
                alg[p]=e if u<p-u else -e
            lo=factor_small(abs(minus),ps); hi=factor_small(plus,ps)
            # X/Y = (a²-D b²)/((a-mb)(a+mb)) == 1 mod N. If a
            # product is a rational square, its rational root gives a CRT test.
            ratio={p:abs(e) for p,e in alg.items()}; axpy(ratio,lo,-1); axpy(ratio,hi,-1)
            if minus<0: ratio[-1]=1
            d=minus*plus; f=j*b*b; common=gcd(d,f)
            # This tag identifies the exact rational 1+N*f/d across fields.
            direct.append((h,ratio,(d//common,f//common)))
            rat=lo.copy(); axpy(rat,hi,-1)
            if h==1:
                out.append((True,alg,rat)); continue
            # A composite leftover is usable too: agreement up to one global
            # sign modulo h makes every prime-power orientation agree.
            u=a*pow(b,-1,h)%h; flip=1 if u<h-u else -1
            label=h,min(u,h-u)
            if label not in pending: pending[label]=flip,alg,rat; continue
            sign,alg0,rat0=pending[label]
            axpy(alg,alg0,-sign*flip); axpy(rat,rat0,-sign*flip)
            out.append((False,alg,rat))
    return out,direct


def relations(N,rows,partials):
    sources=[]; basis={}; out=[]
    for smooth,a,w in rows:
        if not partials and not smooth: continue
        i=len(sources); sources.append(w)
        z=reduce_row(dict(a),{i:1},basis)
        if z is None: continue
        _,z=cleared(z); r={}
        for i,e in z.items(): axpy(r,sources[i],e)
        if not r: continue
        unit=1
        for p,e in r.items(): unit=unit*pow(p,12*e,N)%N
        assert unit==1,(N,r)
        out.append(r)
    return out


def certify(N,rels):
    basis={}
    for i,r in enumerate(rels): reduce_row(dict(r),{i:1},basis)
    orders={}; splits={}
    for p in (2,3,5,7):
        z=reduce_row({p:1},{},basis,False)
        if z is None: continue
        h,coeff=cleared(z); witness={}
        for i,v in coeff.items(): axpy(witness,rels[i],-v)
        assert witness=={p:h}
        E=12*h
        assert pow(p,E,N)==1
        orders[p]=E; odd=E//(E&-E); u=pow(p,odd,N)
        for _ in range((E&-E).bit_length()):
            g=gcd(u-1,N)
            if 1<g<N:
                assert N%g==0
                splits[p]=g; break
            if u==1: break
            u=u*u%N
    return orders,splits


def direct_splits(N,rows,partials):
    pending={}; basis={}; positions={}; sources=[]; splits=set(); roots=distinct=0; ids={}
    def bit(tag): return 1<<ids.setdefault(tag,len(ids))
    for h,raw,tag in rows:
        vec=raw.copy(); paired=None
        if h>1:
            if not partials: continue
            s=isqrt(h)
            if s*s==h:
                axpy(vec,{s:2},1)
            else:
                if h not in pending: pending[h]=vec,tag; continue
                v,paired=pending[h]; axpy(vec,v,1); axpy(vec,{h:2},1)
        mask=0
        for p,e in vec.items():
            if e&1: mask |= 1<<positions.setdefault(p,len(positions))
        used=1<<len(sources); sources.append((vec,bit(tag)^(bit(paired) if paired is not None else 0)))
        while mask:
            pivot=mask.bit_length()-1
            if pivot not in basis:
                basis[pivot]=(mask,used); break
            b,c=basis[pivot]; mask^=b; used^=c
        if mask: continue
        total={}; singles=0
        while used:
            b=used&-used; used-=b; row,rawbits=sources[b.bit_length()-1]
            axpy(total,row,1); singles^=rawbits
        assert all(not e%2 for e in total.values())
        w=1
        for p,e in total.items(): w=w*pow(p,e//2,N)%N
        assert w*w%N==1
        roots+=1; distinct+=bool(singles); g=gcd(w-1,N)
        if not singles: assert g in (1,N)
        if 1<g<N:
            assert N%g==0
            splits.add(g)
    return roots,distinct,splits


def trial(N):
    n=N.bit_length(); A=8*n; ps=primes_to(6*n); bmax=12
    tables=[field_rows(N,m,j,A,bmax,ps) for m in (1,2,3) for j in (1,2)]
    stats=[]; witness=None
    for partial in (False,True):
        fields=[relations(N,rows,partial) for rows,_ in tables]
        raw=[certify(N,r) for r in fields]
        pooled=certify(N,[r for block in fields for r in block]); orders,splits=pooled
        assert set().union(*(o.keys() for o,_ in raw))<=orders.keys()
        assert set().union(*(s.keys() for _,s in raw))<=splits.keys()
        stats.append((any(o for o,_ in raw),bool(orders),any(s for _,s in raw),bool(splits)))
        if splits and witness is None:
            p=min(splits); witness=(p,orders[p],splits[p])
    assert all(not b or c for b,c in zip(stats[0],stats[1]))
    all_rat=[r for _,rows in tables for r in rows]
    binary=[direct_splits(N,all_rat,partial) for partial in (False,True)]
    return stats,witness,binary


def next_prime(u):
    while any(u%p==0 for p in range(3,isqrt(u)+1,2)): u+=2
    return u


def modulus(bits,i):
    def draw(j):
        v=int.from_bytes(shake_256(f'cm-order-cohort-v1/{bits}/{i}/{j}'.encode()).digest(8),'big')
        return next_prime((1<<(bits-1)) | (v%((1<<(bits-1))-64)) | 1)
    p=draw(0); j=1; q=draw(j)
    while p==q: j+=1; q=draw(j)
    return p*q


if __name__=='__main__':
    # Recovery controls require a genuinely mixed square root, not just an
    # even exponent: 34^2 == 1 mod 77, gcd(34-1,77)=11.
    assert direct_splits(77,[(1,{34:2},0)],False)==(1,1,{11})
    partials=[(13,{2:1,3:1},0),(13,{2:3,3:1,17:2},1)]
    assert direct_splits(77,partials,True)==(1,1,{11})
    assert direct_splits(77,[partials[0]]*2,True)==(1,0,set())
    assert certify(77,[{2:30}])[1]=={2:7}
    print('CPython',python_version(),'; columns: within-order pooled-order within-split pooled-split')
    for bits in (9,13,17):
        totals=[[0]*4 for _ in range(2)]; binary_totals=[[0,0,0] for _ in range(2)]
        for i in range(4):
            N=modulus(bits,i); stats,proof,binary=trial(N)
            for a,flags in enumerate(stats):
                for j,ok in enumerate(flags): totals[a][j]+=ok
            if proof: print('  N, base, verified exponent, divisor:',N,*proof)
            for a,(roots,distinct,splits) in enumerate(binary):
                binary_totals[a][0]+=roots; binary_totals[a][1]+=distinct; binary_totals[a][2]+=bool(splits)
                if splits: print('  direct ratio square: N, divisor',N,min(splits),'partials',bool(a))
        print('factor bits',bits,'smooth only',totals[0],'; with leftover pairs',totals[1])
        print('  direct binary dependencies, nonduplicated dependencies and inputs split:',binary_totals)
