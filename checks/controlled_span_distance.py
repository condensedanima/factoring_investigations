"""Run: python3 checks/controlled_span_distance.py (CPython 3.14; no libraries).
Exact distributions in the ideal polarized experiment and the public expanded
systems. Expected: ideal zero/disjoint laws and gated nonfield systems passed.
"""
from collections import Counter
from itertools import product


def span(cols,d,k):
    image={(0,)*k}
    for col in cols:
        image={tuple((a+c*b)%d for a,b in zip(x,col)) for x in image for c in range(d)}
    return image


def laws(cols,active,target,d,b):
    counts=Counter()
    for w in product(range(d), repeat=len(cols)):
        enc=tuple(x for x,y in zip(w,active) if not y)
        z=tuple((b*u+sum(c[j]*x for x,c in zip(w,cols)))%d for j,u in enumerate(target))
        counts[z,enc]+=1
    return counts


def expanded(B,y,d,i,u):
    m,n=len(B),len(B[0])
    k=m*n+m+1
    cols=[]
    for j in range(n):
        z=[0]*k
        for t in range(m):
            z[t*n+j]=-1
        z[-1]=int(i==j)
        cols.append(z)
    for t,row in enumerate(B):
        for j,c in enumerate(row):
            z=[0]*k
            z[t*n+j]=1
            z[m*n+t]=c
            cols.append(z)
    return span(cols,d,k),(0,)*(m*n)+tuple(y)+(u,)


def main():
    for d,cols in [(4,[(2,0),(0,2),(1,1)]),(6,[(2,0),(3,0),(0,3)])]:
        for active in product((False,True),repeat=len(cols)):
            H=span([c for c,x in zip(cols,active) if x],d,2)
            for target in [(0,0),(1,0),(2,0),(1,1),(0,2)]:
                L,R=[laws(cols,active,target,d,b) for b in (0,1)]
                assert (L==R) if target in H else L.keys().isdisjoint(R.keys())
    for B,y in [([[2,0]],[2]),([[1,0],[0,0]],[3,0]),([[1,1],[0,2]],[2,1])]:
        for i in range(2):
            for u in range(4):
                exists=any(w[i]==u and all(sum(a*b for a,b in zip(row,w))%4==t for row,t in zip(B,y)) for w in product(range(4),repeat=2))
                image,target=expanded(B,y,4,i,u)
                assert (target in image)==exists
    print('Ideal zero/disjoint laws and gated nonfield systems passed')


if __name__=='__main__':
    main()
