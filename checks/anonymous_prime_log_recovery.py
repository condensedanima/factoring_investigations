"""CPython, fpylll, SymPy. Run python3 checks/anonymous_prime_log_recovery.py.
Known primes generate auxiliary log labels, not inputs to decode(). On 120
auxiliary primes give two unordered log classes for one prime degree, or only
one alternately chosen factor label. Corrupt one in five. Check divisors of
an LLL polynomial in Z[X]; no trial search or supplied labeling in the decoder.
"""
from importlib.metadata import version
from math import prod
from sys import version_info
from fpylll import IntegerMatrix, LLL
from sympy import Poly, Symbol, factorint, primerange, primitive_root


def fixture(p,q,single):
    rows=[]; good=1; each=[1,1]
    for ell in primerange(1009,32000):
        h=max(factorint(ell-1))
        if (ell-1)//h not in (2,4): continue
        g=int(primitive_root(ell)); t=1; observed={}
        for j in range(ell-1):
            if t in (p%ell,q%ell): observed[t]=j%h
            if len(observed)==2: break
            t=t*g%ell
        i=len(rows); pair=[observed[p%ell],observed[q%ell]]
        if single: labels=[pair[i%2]]
        else: labels=pair if i%2 else pair[::-1]
        if i%5==0:
            labels=[(v+1)%h for v in labels]
        else:
            good*=ell; each[i%2]*=ell
        rows.append((int(ell),g,int(h),labels))
        if len(rows)==120: break
    assert len(rows)==120 and any((ell-1)//h==4 for ell,g,h,labels in rows)
    return rows,(min(each) if single else good)


def decode(N,rows,d):
    lists=[]
    for ell,g,h,labels in rows:
        roots={pow(g,j,ell) for a in labels for j in range(a,ell-1,h)}
        lists.append((ell,roots))
    s=max(len(A) for _,A in lists); P=1; coeffs=[0]*s
    # Pad the local monic vanishing polynomials to the same degree. CRT
    # gives J. Use the monic remainders of X^i to keep an identity upper block.
    for ell,A in lists:
        J=[1]
        for a in A:
            K=[0]*(len(J)+1)
            for i,v in enumerate(J):
                K[i]=(K[i]-a*v)%ell; K[i+1]=(K[i+1]+v)%ell
            J=K
        J=[0]*(s-len(A))+J
        inv=pow(P,-1,ell)
        coeffs=[z+P*((b-z)*inv%ell) for z,b in zip(coeffs,J)]
        P*=ell
    B=IntegerMatrix(d+1,d+1)
    for i in range(s): B[i,i]=P
    rem=[-c%P for c in coeffs]  # X^s modulo J and P
    for i in range(s,d+1):
        B[i,i]=1
        for j,c in enumerate(rem): B[i,j]=(-c)%P
        last=rem[-1]
        rem=[(v-last*c)%P for v,c in zip([0]+rem[:-1],coeffs)]
    # The products of the local moduli exceed double's exponent range after
    # squaring in Gram--Schmidt. MPFR supports the required exponent range.
    LLL.reduction(B,delta=0.75,method='proved',float_type='mpfr',precision=2*P.bit_length()+128)
    H=Poly.from_list(list(B[0])[::-1],gens=Symbol('x'))
    factors={int(x) for x in H.ground_roots() if x.is_Integer and 1<x<N and N%int(x)==0}
    return factors,s


def main():
    print('Python',version_info[:3],'fpylll',version('fpylll'),'SymPy',version('sympy'))
    p,q=11,17
    for single,d in ((False,20),(True,28)):
        rows,G=fixture(p,q,single)
        factors,width=decode(p*q,rows,d)
        P=prod(row[0] for row in rows)
        assert G**(4*(d+1)) > ((d+1)*(p*q)**d)**(4*(d+1))*2**(d*(d+1))*P**(4*width)
        assert factors=={p,q}
        print(f'single={single}: {len(rows)} prime rows, {len(rows)//5} corrupted, maximum list {width}, recovered {sorted(factors)}.')


if __name__=='__main__':
    main()
