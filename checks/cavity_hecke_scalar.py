#!/usr/bin/env python3
"""Exact finite-field reference for the general-prime cavity Hecke scalar.

Requires `gp` (PARI polmodular). Run without arguments for the differential
controls, or e.g. `python cavity_hecke_scalar.py 11 3 0 1728 19 2` to set
ell,k,u,v,p,a. Assumes p prime distinct from ell. The CRT controls use public
prime factors only; the script is not a factor-discovery implementation.
"""
import argparse
import subprocess
import sys

GP = r'''
default(parisizemax,536870912);
ck(b,msg)={if(!b,error(msg))};
exact(A,B,z)={if(poldegree(B,z)==0,return(A/B));my(V=divrem(A,B,z));ck(V[2]==0,"inexact polynomial division");V[1]};
\\ x=outgoing endpoint, y=vertex; H(x,y) symmetric and monic in each.
spheres(H,L,w,d)={my(V=vector(L+1));V[1]=y-w;if(L,V[2]=subst(H,x,w));for(j=1,L-1,V[j+2]=exact(polresultant(subst(V[j+1],y,x),H,x),V[j]^if(j==1,d,d-1),y));V};
cavity(H,V,v,b,d)={my(num=1,den=1,P,C);for(i=0,b,P=if(i,V[i+1],v-y);if((b-i)%2,den*=P,num*=subst(P,y,x)));num=divrem(num,H,x)[2];C=sum(j=0,d-1,x^j*exact(polcoef(num,j,x),den,y));ck(divrem(C*den-num,H,x)[2]==0,"bad cavity quotient");C};
\\ Use only monic coefficient reduction modulo the whole sphere. The subsequent
\\ resultant is computed over Fp[y,T], NOT by inverting in a nonreduced algebra.
red(A,P)={sum(i=0,poldegree(A,x),x^i*divrem(polcoef(A,i,x),P,y)[2])};
packet(H,f,P,d)={my(G=polresultant(red(H,P),'T+red(f,P),x),z=0,U=1,M=P,D,W,g,c);ck(polcoef(G,d,'T)==1,"edge norm not monic");for(j=0,d,if(poldegree(M,y)<=0,break);c=polcoef(G,j,'T);D=poldegree(M,y);g=gcd(M,lift(Mod(c,M)^D));g=g/pollead(g,y);saturations+=(poldegree(g,y)>poldegree(gcd(M,c),y));W=exact(M,g,y);if(poldegree(W,y)>0,z+=j*poldegree(W,y);U*=polresultant(W,c,y));M=g);ck(poldegree(M,y)==0,"unfinished primary partition");[z,U]};
calc(H,u,v,a,b,d)={my(V=spheres(H,b,v,d),S=spheres(H,a-1,u,d),f=cavity(H,V,v,b,d),g,z=0,U=1,pos=0,neg=0,Q);g=divrem(substvec(f,[x,y],[y,x]),H,x)[2];for(i=0,a-1,Q=packet(H,if(i%2,g,f),S[a-i],d);ck(Q[2]!=0,"nonunit stripped product");if(i%2,neg+=Q[1];U/=Q[2],pos+=Q[1];U*=Q[2]));z=pos-neg;ck(z>=0,"negative final zero count");[if(z,0,U),pos,neg]};
count=0;zeros=0;cancels=0;nonzero_earlier=0;saturations=0;
runone(H,e,k,uu,vv,p,av,verbose)={my(u=Mod(uu,p),v=Mod(vv,p),S=spheres(H,k,u,e+1),r=subst(S[k+1],y,v),q,earlier=0);for(i=0,k-1,if(subst(S[i+1],y,v)==0,earlier=1));for(i=1,#av,q=calc(H,u,v,av[i],k-av[i],e+1);if(q[1]!=r,error(Str("mismatch ",[e,k,uu,vv,p,av[i],q,r])));count++;zeros+=(r==0);cancels+=(q[2]>0 && q[2]==q[3]);nonzero_earlier+=(earlier && r!=0);if(verbose,print([e,k,uu,vv,p,av[i],lift(r),q[2],q[3]])));lift(r)};
'''

TESTS = r'''
for(ii=1,3,e=[2,3,11][ii];H0=polmodular(e);pairs=[[0,0],[1728,1728],[0,1728],[-3375,16581375],[7,9]];pr=if(e==11,[13,19],[5,13,17]);for(j=1,#pr,p=pr[j];H=H0*Mod(1,p);for(m=1,#pairs,uv=pairs[m];for(k=1,if(e==11,3,5),av=if(e==11 && k==3,[1,3],vector(k,i,i));runone(H,e,k,uv[1],uv[2],p,av,0)))));
\\ Include the genuine midpoint (a=2,b=1) also at genus one and exceptional j.
e=11;H0=polmodular(e);for(j=1,2,p=[13,19][j];runone(H0*Mod(1,p),e,3,0,1728,p,[2],1));
\\ Concrete zero cancellation, including a shorter collision but nonzero final.
for(j=1,5,ctl=[[2,2,7,7,13,2],[3,2,1728,1728,17,2],[3,3,2,7,17,2],[3,4,-3375,16581375,13,3],[11,2,0,0,19,2]][j];e=ctl[1];p=ctl[5];runone(polmodular(e)*Mod(1,p),e,ctl[2],ctl[3],ctl[4],p,[ctl[6]],1));
\\ Public-factor CRT: combine two independently verified field residues and
\\ compare with full endpoint polynomial evaluated over Z then reduced mod pq.
e=3;H0=polmodular(e);p=11;q=17;u=-3375;v=16581375;for(k=1,3,c1=runone(H0*Mod(1,p),e,k,u,v,p,[max(1,k\2)],0);c2=runone(H0*Mod(1,q),e,k,u,v,q,[max(1,k\2)],0);value=lift(chinese(Mod(c1,p),Mod(c2,q)));S=spheres(H0,k,u,e+1);ck(value==lift(Mod(subst(S[k+1],y,v),p*q)),"integer-vs-CRT mismatch");print(["CRT",k,p*q,c1,c2,value]));
ck(zeros>0 && zeros<count && cancels>0 && nonzero_earlier>0 && saturations>0,"missing adversarial coverage");print(["counts: comparisons, zero, positive-cancel-to-nonzero, nonzero-with-earlier-collision, strictly-enlarged-primary-gcds",count,zeros,cancels,nonzero_earlier,saturations]);print("all cavity checks passed");
'''


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('case', type=int, nargs='*', metavar='N')
    args = cli.parse_args()
    if not args.case:
        controls = TESTS
        marker = 'all cavity checks passed'
    else:
        if len(args.case) != 6:
            cli.error('expected ell k u v p a')
        ell, k, u, v, p, a = args.case
        if ell < 2 or p < 2 or k < 1 or not 1 <= a <= k or p == ell:
            cli.error('need distinct primes ell,p and 1 <= a <= k')
        controls = (f'ck(isprime({ell}) && isprime({p}),"prime required");'
                    f'runone(polmodular({ell})*Mod(1,{p}),{ell},{k},{u},{v},'
                    f'{p},[{a}],1);print("case passed");\n')
        marker = 'case passed'
    result = subprocess.run(['gp', '-q', '-f'], input=GP+controls, text=True,
                            capture_output=True)
    print(result.stdout, end='')
    print(result.stderr, file=sys.stderr, end='')
    if result.returncode or marker not in result.stdout or any(
            '***' in line and 'Warning:' not in line for line in result.stderr.splitlines()):
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
