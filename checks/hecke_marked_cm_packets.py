#!/usr/bin/env python3
"""Exact PARI controls for the three marked CM packets and the first two same-field lifts.
Run: python checks/hecke_marked_cm_packets.py (or run this source directly).
Reference environment: Python 3.14.8, gp/PARI 2.19.0 development 31294-19e00f7164.
Only gp on PATH is required. The largest polclass call has discriminant -7*9^6.
"""
import subprocess
import sys

GP = r'''
allocatemem(256000000);
check(b,str)={if(!b,error(str))};
J=(x+256)^3/x^2;K=(x+16)^3/x;
T(d)={my(H=polclass(d),W=gcd(numerator(subst(H,x,J)),numerator(subst(H,x,K))));W/pollead(W)};
G=polmodular(3);F=x^4+y^4-x^3*y^3-72*x^2*y^2*(x+y)-900*x*y*(x^2+y^2)+28422*x^2*y^2-294912*x*y*(x+y)-16777216*x*y;
P=gcd(numerator(subst(subst(G,x,J),y,subst(J,x,y))),numerator(subst(subst(G,x,K),y,subst(K,x,y))));check(P/polcoef(polcoef(P,4,x),0,y)==F,"level-2 correspondence");
Ds=[-8,-4,-56];Ts=matrix(3,5,i,j,T(Ds[i]*9^(j-1)));
check(Ts[1,1]==x-64 && Ts[2,1]==x+64 && Ts[3,1]==x^4-127232*x^3-13082624*x^2-521142272*x+16777216,"base packets");
pathpol(H,a,L)={my(V=vector(L+1),U,D);V[1]=y-a;V[2]=subst(H,x,a);for(j=1,L-1,U=polresultant(subst(V[j+1],y,x),H,x);D=divrem(U,V[j]^if(j==1,4,3));check(D[2]==0,"nonbacktracking division");V[j+2]=D[1]);V};
U=matrix(3,5,i,j,subst(Ts[i,j],x,-4096)/64^poldegree(Ts[i,j]));check(U[1,2]==618625 && U[2,2]==-8319 && U[3,1]==524964097,"first normalized values");
for(a=1,3,S=U[1,a+1]*U[2,a+1]^2*U[3,a]^2;C=subst(polclass(-7*9^(2*a)),x,16581375);check(denominator(S)==1 && valuation(S,2)==0 && C%S==0,"integer packet divisor"));
Ps=[11,47,97,131,241];Expected=[[1,1,1,1],[47,1,47,47],[97,1,1,97],[1,1,131,131],[1,1,1,241]];
for(i=1,#Ps,p=Ps[i];A=pathpol(F,Mod(-4096,p),4);R=matrix(3,5,j,h,Mod(subst(Ts[j,h],x,-4096),p));for(j=1,3,for(h=1,4,B=polresultant(subst(Ts[j,1],x,y),A[h+1],y);V=if(j==2,R[j,h+1]^2,R[j,h+1]*prod(z=1,h,R[j,z]^2));check(B==V,"marked packet recursion")));Z=vector(4,a,gcd(lift(R[1,a+1]*R[2,a+1]^2*R[3,a]^2),p));check(Z==Expected[i],"hostile/ordinary control");print([p,Z]));
S4=16*(x-1)^2/x;H4=256*x*(x-1);F4=x^4+y^4+y^3*(-256*x^3+384*x^2-132*x)+y^2*(384*x^3-762*x^2+384*x)+y*(-132*x^3+384*x^2-256*x);
P=gcd(numerator(subst(subst(F,x,S4),y,subst(S4,x,y))),numerator(subst(subst(F,x,H4),y,subst(H4,x,y))));check(P/polcoef(polcoef(P,4,x),0,y)==F4,"level-4 correspondence");
b=Mod('b,'b^2+7);A2=(1+3*b)/2;B2=1/A2;B1=(-47+45*b)/2;
check(subst(S4,x,A2)==B1 && subst(H4,x,A2)==-4096 && subst(S4,x,B2)==B1 && subst(H4,x,B2)==B1,"level-4 endpoints");
S8=(x+1)^2/(4*x);H8=x^2;F8=x^4+6*x^2*y^2+y^4+y^3*(-16*x^3+12*x)+y*(12*x^3-16*x);S16=(x^2+1)/(2*x);F16=x^4-4*x^3*y^3+6*x^2*y^2-4*x*y+y^4;
B3=(-3+b)/8;A3=1/B3;B4=(-1-b)/4;A4=1/B4;
for(i=1,2,S=[S8,S16][i];H=H8;U=[F4,F8][i];V=[F8,F16][i];B=[B3,B4][i];A=1/B;Bprev=[B2,B3][i];Aprev=1/Bprev;P=gcd(numerator(subst(subst(U,x,S),y,subst(S,x,y))),numerator(subst(subst(U,x,H),y,subst(H,x,y))));check(P/polcoef(polcoef(P,4,x),0,y)==V,"higher level correspondence");check(subst(S,x,B)==Bprev && subst(H,x,B)==Bprev && subst(S,x,A)==Bprev && subst(H,x,A)==Aprev,"higher level endpoints"));
links=[F,F4,F8,F16];As=[-4096,A2,A3,A4];Bs=[B1,B2,B3,B4];norms=matrix(4,4);for(i=1,4,V=pathpol(links[i],Bs[i],4);for(j=1,4,norms[i,j]=norm(subst(V[j+1],y,As[i]))));
M1=norms[2,1];C4=subst(polclass(-7*9^4),x,16581375);check(denominator(M1)==1 && M1%2==1 && C4%M1==0,"odd level-four integer divides the original C4");
check(norms[2,1]==6890625,"level-4 depth one");for(i=2,4,for(j=1,2,Q=denominator(norms[i-1,2*j]/norms[i,j]);check(Q==2^valuation(Q,2),"iterated divisor")));for(i=1,4,print(["same-field level",2^i,"gcd with 11,47,97,131,241 by depth",vector(4,j,vector(5,h,gcd(numerator(norms[i,j]),Ps[h])))]));
print("all marked CM packet checks passed");
'''

if __name__ == '__main__':
    subprocess.run(['gp', '--version'], check=True)
    result = subprocess.run(['gp', '-q', '-f'], input=GP, text=True, capture_output=True)
    print(result.stdout, end='')
    print(result.stderr, end='', file=sys.stderr)
    if result.returncode or '***   ' in result.stderr.replace('***   Warning:', '') or 'all marked CM packet checks passed' not in result.stdout:
        raise SystemExit(1)
