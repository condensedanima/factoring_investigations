"""python3 checks/native_pell_relation_control.py -- CPython stdlib, public N only.
Six moduli frozen by native_two_pell_midpoint, then one fixed SHAKE-selected
pair of each character at 48 and 64 bits per prime. Same B=n^2 and total 2B
raw denominators for both algorithms. No factoring of opaque remainders.
"""
from hashlib import shake_256
from itertools import chain, islice
from math import gcd, isqrt, prod
from platform import python_version
from native_two_pell_midpoint import rows
from cm_cayley_mark import primes_to

FROZEN=(176936222719,141473312767,514807148543,630595469311,
        32281863593197752319,32282210733943807999)


class Base:
    def __init__(self,bound):
        primes=primes_to(bound)[1:]; self.bits={p:2<<i for i,p in enumerate(primes)}
        def node(lo,hi):
            if hi-lo==1: return (primes[lo],None,None)
            mid=(lo+hi)//2; l=node(lo,mid); r=node(mid,hi)
            return (l[0]*r[0],l,r)
        self.tree=node(0,len(primes)); self.twobit=2<<len(primes)

    def smooth_part(self,q,negative,keep_two):
        mask=int(negative); v=(q&-q).bit_length()-1; rem=q>>v
        if keep_two and v&1: mask|=self.twobit
        def strip(rad,node):
            nonlocal rem,mask
            if rad==1: return
            if rad in self.bits:
                while rem%rad==0: rem//=rad; mask^=self.bits[rad]
                return
            left=gcd(rad,node[1][0]); strip(left,node[1]); strip(rad//left,node[2])
        strip(gcd(rem,self.tree[0]),self.tree)
        return mask,rem


def search(n,base,budget,pooled):
    ds=(1,2) if pooled else (1,)
    probes=chain.from_iterable(zip(*(rows(n,d,None) for d in ds)))
    tails={}; basis={}; usable=[]; root=None
    for step,(j,q,x) in enumerate(islice(probes,budget),1):
        g=gcd(q,n)
        if 1<g<n: return root,(g,step,'gcd')
        assert g==1
        mask,c=base.smooth_part(q,j%2,not pooled)
        if c!=1:
            if c in tails:
                prev,old,y=tails[c]; mask^=prev; q=q//c*old
                x=x*y*pow(c,-1,n)%n
            else:
                s=isqrt(c)
                if s*s!=c:
                    tails[c]=mask,q//c,x; continue
                q//=c; x=x*pow(s,-1,n)%n
        witness=1<<len(usable); usable.append((q,x))
        while mask:
            pivot=mask.bit_length()-1
            if pivot not in basis: basis[pivot]=mask,witness; break
            other,used=basis[pivot]; mask^=other; witness^=used
        if mask: continue
        vals=[]; value=1
        while witness:
            b=witness&-witness; witness-=b; u,v=usable[b.bit_length()-1]
            vals.append(u); value=value*v%n
        total=prod(vals); dyadic=((total&-total).bit_length()-1)&1
        t=isqrt(total>>dyadic); assert (t*t)<<dyadic==total
        z=value*pow(t,-1,n)%n; assert z*z%n==1<<dyadic
        if dyadic:
            assert pooled
            if root is None: root=(z,step); continue
            g=gcd(z-root[0],n); kind='two roots'
        else:
            g=gcd(z-1,n); kind='square'
        if 1<g<n:
            assert n%g==0
            return root,(g,step,kind)
    return root,None


def prime64(n):
    # Deterministic Miller--Rabin for odd 3 <= n < 2^64 (test-input generator only).
    assert 3<=n<2**64 and n%2
    d=n-1; s=(d&-d).bit_length()-1; d>>=s
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0: continue
        x=pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True


def holdout(bits,residue):
    def draw(mod8,tag):
        h=int.from_bytes(shake_256(f'native-pell-v1/{bits}/{tag}/{residue}'.encode()).digest(8),'big')
        v=((1<<(bits-1))|(h%((1<<(bits-1))-65536)))//8*8+mod8
        while not prime64(v): v+=8
        return v
    return draw(residue,'p')*draw(-residue%8,'q')


if __name__=='__main__':
    print('CPython',python_version(),'; results: (root,probe), (divisor,probe,route)')
    for n in FROZEN+tuple(holdout(b,r) for b in (48,64) for r in (1,5)):
        cap=n.bit_length()**2; base=Base(cap)
        regular=search(n,base,2*cap,False); mixed=search(n,base,2*cap,True)
        print(n,'one-field CFRAC:',regular[1],'; pooled Pell:',mixed,flush=True)
