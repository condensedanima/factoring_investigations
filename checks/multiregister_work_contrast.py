"""CPython 3, stdlib. Direct QFT vs exact enumeration of the mixed shift proposal.
Expected: agreement on uniform, truncated Gaussian, complex/zero amplitudes,
global signs, multiple copies and the Ekerå–Håstad rectangular control; the
uniform harmonic exposes a mixed square root with probability at least 9/16.
"""
from cmath import exp
from itertools import product
from math import cos, exp as real_exp, gcd, lcm, pi, prod, sqrt, tau
from sys import version


def model(shape):
    box = list(product(*(range(q) for q in shape)))
    index = {z:i for i,z in enumerate(box)}
    M = lcm(*shape)
    roots = [exp(1j*tau*j/M) for j in range(M)]
    chars = [[roots[sum(x*y*(M//q) for x,y,q in zip(z,k,shape))%M] for z in box] for k in box]
    return box,index,chars


def contraction(N, shape, copies, raw, test, original=False):
    box,index,chars = model(shape)
    norm = sqrt(sum(abs(raw(z))**2 for z in box))
    a = [raw(z)/norm for z in box]
    def units(z):
        start=0; out=[]
        for bases in copies:
            out.append(prod(pow(b,v,N) for b,v in zip(bases,z[start:start+len(bases)]))%N)
            start+=len(bases)
        assert start==len(z)
        return out
    work = [units(z) for z in box]
    def labels(row):
        if original: return tuple(row),tuple(row)
        return tuple(u*u%N for u in row),tuple(min(u,N-u) for u in row)
    labelsets = list(zip(*(labels(row) for row in work)))
    f = [test(y) for y in box]; size=len(box)
    spec = [sum(v*c for v,c in zip(f,ch))/size for ch in chars]
    B = sum(abs(v) for v in spec)
    direct=[]; hit=0.; mixed_fraction=None
    for labels_by_z in labelsets:
        answer=0.
        for i,ch in enumerate(chars):
            amplitudes={}
            for x,(az,lab) in enumerate(zip(a,labels_by_z)):
                amplitudes[lab]=amplitudes.get(lab,0j)+az*ch[x]
            answer+=f[i]*sum(abs(u)**2 for u in amplitudes.values())/size
        direct.append(answer)
    est=[0j,0j]
    for ik,k in enumerate(box):
        coeff=spec[ik]; hit_k=0.
        for i,z in enumerate(box):
            zp=tuple((v-h)%q for v,h,q in zip(z,k,shape)); j=index[zp]
            density=(abs(a[i])**2+abs(a[j])**2)/2
            if not density: continue
            weight=a[i]*a[j].conjugate()/density
            assert abs(weight)<1+1e-12
            eq2,eqsign=(labels[i]==labels[j] for labels in labelsets)
            for e,ok in enumerate((eq2,eqsign)):
                if ok: est[e]+=coeff*density*weight
            if not original:
                ratios=[u*pow(v,-1,N)%N for u,v in zip(work[i],work[j])]
                good=all(x*x%N==1 for x in ratios) and any(x not in (1,N-1) for x in ratios)
                assert good==(eq2 and not eqsign) and (not eqsign or eq2)
                if good:
                    assert any(1<gcd(x-1,N)<N for x in ratios)
                    hit_k+=density
        if k==(1,1): mixed_fraction=hit_k
        hit+=abs(coeff)*hit_k/B
    assert max(abs(x-y) for x,y in zip(est,direct))<1e-10
    assert abs(direct[0]-direct[1]) <= B*hit+1e-10
    print(f'N={N} box={shape}: direct={direct[0]:.9f}/{direct[1]:.9f}, shift hit={hit:.6f}')
    return hit,mixed_fraction,direct


def lifts():
    checks=0
    for N in (15,35,66,391):
        for k,E,a in product((1,2,3),(1,2,3,8,16,22),range(1,45)):
            if gcd(a,N)!=1: continue
            m=N**(k-1)*E
            assert gcd(pow(a,m,N**k)-1,N**k)==gcd(pow(a,m,N)-1,N)**k
            checks+=1
    assert gcd(2**4-1,15**2)==15!=gcd(2**4-1,15)**2
    print(f'{checks} saturated lift valuations and an unsaturated counterexample pass')


if __name__=='__main__':
    print('CPython',version.split()[0])
    cos2=lambda z:cos(tau*sum(z)/4)
    h,frac,out=contraction(35,(4,4),((2,3),),lambda z:1,cos2)
    assert frac>=9/16-1e-10 and abs(h-(out[0]-out[1]))<1e-10
    contraction(35,(4,4),((2,3),),lambda z:real_exp(-pi*sum((v-2)**2 for v in z)/4),lambda z:int((z[0]+z[1])%4<2))
    contraction(35,(4,4),((2,3),),lambda z:0j if z[0]==z[1] else (1j)**(z[0]+z[1]**2)*(1+z[1]),lambda z:int(z[0]==1 or z[1]==2))
    assert contraction(15,(8,),((14,),),lambda z:1,lambda z:int(z[0]<=3))[0]<1e-12
    contraction(35,(4,2,4,2),((2,3),(2,3)),lambda z:1,lambda z:int((z[0]+z[2])%4<=1 and z[1]==z[3]))
    contraction(391,(16,8),((3,pow(3,-5,391)),),lambda z:1,lambda z:int((3*z[0]+1)%16<=4 and 1<=(3*z[1]+2)%8<=3),True)
    lifts()
