"""Run python3 checks/ternary_seed_lines.py (stdlib). Exact small chart counts.
Checks the table, local rank, normalized Hopf inputs and two rejected inferences
in the ternary-seed log. No asymptotic conclusion is inferred from these data.
"""
from collections import Counter
from math import gcd,isqrt
from platform import python_version
from spinor_content_factor import factor,roots


def triples(m):
    for x in range(-isqrt(m),isqrt(m)+1):
        r=m-x*x
        for y in range(-isqrt(r),isqrt(r)+1):
            for z in roots(r-y*y):
                yield x,y,z


def hopf_counts(n,good):
    total=hits=0
    for d in range(isqrt(n)+1):
        for a,b,c in triples(n-d*d):
            u,v,w=a*a+b*b-c*c-d*d,2*(b*c-a*d),2*(b*d+a*c)
            if gcd(u,v,w)!=1 or gcd(w,n)!=1:
                continue
            inv=pow(w,-1,n)
            hits+=((u*inv%n,v*inv%n) in good)
            total+=1
    return hits,total


def main():
    expected={13:(4,8,0),21:(24,8,0),33:(24,24,0),35:(16,16,0),
              65:(24,0,24),77:(48,48,0),105:(32,32,64),15:(0,16,0)}
    hopf={21:(120,152),33:(120,216),35:(40,88),65:(64,128),77:(240,432)}
    print('Python',python_version())
    for n,counts in expected.items():
        chart={(a,b) for a in range(n) for b in range(n) if (a*a+b*b+1)%n==0}
        minima={}
        for j in (1,2,3):
            for x,y,z in triples(j*n):
                for a,b in chart:
                    if (a*z-x)%n==0 and (b*z-y)%n==0:
                        minima.setdefault((a,b),j)
        assert len(minima)==len(chart) and Counter(minima.values())==Counter(dict(enumerate(counts,1)))
        good={line for line,j in minima.items() if j==1}
        if n in hopf: assert hopf_counts(n,good)==hopf[n]
        for a,b in chart:
            # Gram on (c, n*e1, n*e2) for the bilinear form dot/n.
            k=(a*a+b*b+1)//n
            assert k*n*n-n*(a*a+b*b)==n
            for p in factor(n):
                assert (a*a%p or b*b%p)  # a nonzero 2x2 minor; determinant zero
        if n==21: assert (17,2) in good and (4,5) not in good
        print(n,len(chart),'chart lines,',len(good),'containing a norm-one vector')
    assert (8*8+1)%65==0 and 8*8+1==65 and gcd(8,65)==1
    assert 13*17==10**2+11**2==221 and 221%5==(-2**2)%5
    assert [pow(-5,(p-1)//2,p) for p in (13,17)]==[12,16]
    print('Finite line, Hopf and negative-transfer controls passed.')


if __name__=='__main__':
    main()
