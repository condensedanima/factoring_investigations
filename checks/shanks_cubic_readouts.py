"""CPython 3.14, standard library. python3 checks/shanks_cubic_readouts.py.
Exhaust every unramified t at 11,17,19,31; on one algebra of each local type
enumerate the entire trace-zero plane and check uniform encoding multiplicities.
"""
from collections import Counter
from itertools import product
from math import gcd


class Shanks:
    one=(1,0,0)
    x=(0,1,0)

    def __init__(self,t,r):
        self.t,self.r=t,r
        self.sx=tuple(a%r for a in (-2,-t-1,1))
        self.sx2=self.mul(self.sx,self.sx)

    def mul(self,x,y):
        t,r=self.t,self.r
        z=[0]*5
        for i,v in enumerate(x):
            for j,w in enumerate(y):
                z[i+j]+=v*w
        for i in (4,3):
            z[i-3]+=z[i]; z[i-2]+=(t+3)*z[i]; z[i-1]+=t*z[i]
        return tuple(v%r for v in z[:3])

    def deck(self,b):
        return tuple((b[0]*o+b[1]*v+b[2]*w)%self.r for o,v,w in zip(self.one,self.sx,self.sx2))

    def power(self,b,k):
        y=self.one
        while k:
            if k&1:
                y=self.mul(y,b)
            k//=2
            if k:
                b=self.mul(b,b)
        return y

    def tr(self,b):
        return (3*b[0]+self.t*b[1]+(self.t*self.t+2*self.t+6)*b[2])%self.r

    def kind(self):
        labels=[self.x,self.sx,self.deck(self.sx)]
        assert len(set(labels))==3
        return labels.index(self.power(self.x,self.r))

    def reencode(self):
        t,r=self.t,self.r
        out=Counter()
        for i,j in product(range(r),repeat=2):
            b=((-self.tr((0,i,j))*pow(3,-1,r))%r,i,j)
            s=self.deck(b); s2=self.deck(s)
            norm=self.mul(self.mul(b,s),s2)
            assert self.tr(b)==0 and norm[1:]==(0,0)
            if not norm[0]:
                continue
            inv=pow(norm[0],-1,r)
            x=tuple(c*inv%r for c in self.mul(self.mul(b,b),s2))
            assert self.mul(self.deck(x),tuple((a+z)%r for a,z in zip(self.one,x)))==((r-1),0,0)
            T=self.tr(x)
            if (T*T+3*T+9)%r:
                out[T]+=1
        return out


def main():
    for r in (11,17,19,31):
        params={t:Shanks(t,r).kind() for t in range(r) if (t*t+3*t+9)%r}
        e=2 if r%3==1 else 0
        count=Counter(params.values())
        assert [count[j] for j in range(3)]==[(r-e-2)//3,(r+1-e)//3,(r+1-e)//3]
        for j in range(3):
            a=next(t for t,v in params.items() if v==j)
            assert Shanks(a,r).reencode()==Counter({t:3*(r-1) for t in params if params[t]==j})
        print(f'r={r}: {tuple(count[j] for j in range(3))}; each same-type parameter has {3*(r-1)} preimages')
    n=11*19
    t=next(i for i in range(n) if (i*i+3*i+9)%19==0 and i%11==0)
    assert gcd(n,t*t+3*t+9)==19
    print('Composite discriminant control: 19')


if __name__=='__main__':
    main()
