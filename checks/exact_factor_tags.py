"""Exact endpoint controls for the semiprime factor-record protocol.
python3 checks/exact_factor_tags.py; Python stdlib. Prime factors in the last
control label the mathematical truth, not a verifier's computational oracle.
"""
from collections import Counter
from itertools import product
from math import gcd
from platform import python_version

from bounded_prime_threshold_szk import crt,elllog,pp,sieve


MOD=15
UNITS=tuple(w for w in range(MOD) if gcd(w,MOD)==1)


def bound(tree):
    if isinstance(tree,bool):
        return tree
    gate,x,y=tree
    return (bound(x) or bound(y)) if gate=='or' else (bound(x) and bound(y))


def openings(tree,b):
    if isinstance(tree,bool):
        yield from UNITS
        return
    gate,x,y=tree
    shares=(b,) if gate=='or' else (0,1)
    for a in shares:
        c=b if gate=='or' else a^b
        for u,v in product(openings(x,a),openings(y,c)):
            yield (u,v) if gate=='or' else (a,u,v)


def commit(tree,b,o):
    if isinstance(tree,bool):
        assert o in UNITS
        return o*o*(2 if tree else 4)**b%MOD
    gate,x,y=tree
    if gate=='or':
        u,v=o
        return commit(x,b,u),commit(y,b,v)
    a,u,v=o
    assert a in (0,1)
    return commit(x,a,u),commit(y,a^b,v)


def switch(tree,b,o):
    assert not bound(tree)
    if isinstance(tree,bool):
        return o*pow(2,2*b-1,MOD)%MOD
    gate,x,y=tree
    if gate=='or':
        u,v=o
        return switch(x,b,u),switch(y,b,v)
    a,u,v=o
    if not bound(x):
        return a^1,switch(x,a,u),v
    return a,u,switch(y,a^b,v)


def comp(tree,b):
    return Counter(commit(tree,b,o) for o in openings(tree,b))


def challenge(c):
    def digits(z):
        return z//2 if isinstance(z,int) else sum(map(digits,z))
    return (0,1,None)[digits(c)%3]


def transcript(tree):
    real,sim=Counter(),Counter()
    initial=tuple(openings(tree,0))
    # Relative integer weights: force a precommitment abort on one of 256 coins.
    real['early-abort']=len(initial)
    sim['early-abort']=len(initial)  # Only the zero guess keeps this abort.
    for o in initial:
        c=commit(tree,0,o)
        b=challenge(c)
        view=None if b is None else o if b==0 else switch(tree,0,o)
        real[c,b,view]+=255
    for guess in (0,1):
        for o in openings(tree,guess):
            c=commit(tree,guess,o)
            b=challenge(c)
            if guess==(0 if b is None else b):
                sim[c,b,None if b is None else o]+=255
    assert real==sim and real.total()==256*len(initial)
    return {v[1] for v in real if v!='early-abort'}


def unit_cosets(n,d,t):
    units=[(a,b) for a,b in product(range(n),repeat=2) if gcd(a*a-d*b*b,n)==1]
    c0=Counter(((a*a+d*b*b)%n,2*a*b%n) for a,b in units)
    c1=Counter(((t*x)%n,(t*y)%n) for x,y in c0.elements())
    return c0,c1


def marks(p,q,ell,d,rows,missing):
    n=p*q
    target=elllog(ell,d,p)
    out=set()
    for t in rows:
        c=elllog(t,d,n)
        if gcd(c,d)!=1 or (t,0) in missing or elllog(t,d,q)!=0:
            continue
        for j in range(d):
            if (t,j+1) not in missing and (target-j*elllog(t,d,p))%d==0:
                out.add(j*c%d)
    return out


def controls():
    print('Python',python_version())
    for a,b,c in product((False,True),repeat=3):
        for tree,result in ((('and',('or',a,b),c),(a or b) and c),(('or',('and',a,b),c),(a and b) or c)):
            e,f=comp(tree,0),comp(tree,1)
            assert e.total()==f.total()
            assert (e==f)==(not result) and bool(e.keys().isdisjoint(f))==result
            if not result:
                for o in openings(tree,0):
                    v=switch(tree,0,o)
                    assert commit(tree,0,o)==commit(tree,1,v) and switch(tree,1,v)==o
                assert transcript(tree)=={0,1,None}
    # These are actual square masks over Z/77[sqrt(D)], not local-sign fixtures.
    n=77
    chars=lambda d:tuple(pow(d,(r-1)//2,r)==1 for r in (7,11))
    names={}
    for d in range(2,n):
        if gcd(d,n)==1 and sum(chars(d))==1:
            names.setdefault(chars(d),d)
    for sig,d in names.items():
        for sig2,t in names.items():
            x,y=unit_cosets(n,d,t)
            assert (x==y)==(sig==sig2) and x.keys().isdisjoint(y)==(sig!=sig2)
    p,q=97,107
    ells=(3,7,11,19)
    rr=[]
    for ell in ells:
        logs={}
        for h,d in pp(ell-1):
            rows=[t for t in sieve(350) if t>2 and t not in (p,q,ell) and (t-1)%d==0]
            true=elllog(ell,d,p)
            assert marks(p,q,ell,d,rows,set())=={true}
            # Deleting arbitrary true equalities must at worst erase a rail.
            for r in range(7):
                bad={(t,j) for t in rows for j in range(d+1) if (t+2*j+r)%5<3}
                assert marks(p,q,ell,d,rows,bad)<={true}
            assert not marks(p,q,ell,d,rows,{(t,0) for t in rows})
            logs[h]=true,d
        values=[u for u in range(1,ell) if all(elllog(ell,d,u)==b for b,d in logs.values())]
        assert values==[p%ell]
        rr.append((values[0],ell))
    assert crt(rr)==p
    print('Modulo-77 cosets, composed openings, exact challenge-dependent transcripts with aborts, one-sided rails and CRT passed.')


if __name__=='__main__':
    controls()
