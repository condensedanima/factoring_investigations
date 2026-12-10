\\ PARI/GP. Run: gp -q checks/composite_hecke_construction.gp
\\ Coordinates in the Hurwitz basis 1,i,j,(1+i+j+k)/2.
D2 = [2,0,0,1;0,2,0,1;0,0,2,1;0,0,0,1];
rot = [0,-1;1,-1];

matbasis(n,randomrange=0) = {
  my(t=2*n-1, a, b, ab, ci=[0,-1;1,0], cj);
  if(randomrange,
    my(step=4*n,Y=step^6,lo=(Y-t+step-1)\step,hi=(2*Y-t)\step);
    until(isprime(t),t=2*n-1+step*(lo+random(hi-lo+1))),
    while(!isprime(t), t+=4*n));
  ab=qfbcornacchia(1,t); a=ab[1]; b=ab[2]; cj=[a,b;b,-a];
  if((a*a+b*b+1)%n, error("conic"));
  [matid(2), ci, cj, lift(Mod(matid(2)+ci+cj+ci*cj,n)/2)]
};

neighbors(n,H,v) = {
  my(C=matrix(2,4,i,j,(H[j]*v)[i]%n));
  my(K=matkerint(matconcat([C,-n*matid(2)])));
  my(B=matrix(4,4,i,j,K[i,j]), U=D2*B);
  my(m=qfminim(U~*U,4*n,,2));
  if(m[1]!=24 || m[2]!=4*n, error("minimal vectors"));
  B*m[3]  \\ Twelve representatives up to sign.
};

localtest(n,H,h) = {
  my(A=sum(i=1,4,h[i]*H[i]), adj=[A[2,2],-A[1,2];-A[2,1],A[1,1]]);
  my(W=A*rot*adj, d=n);
  for(i=1,2,for(j=1,2,d=gcd(d,W[i,j]))); d
};

sample_hecke(n) = {
  my(H=matbasis(n,1), v, V, h);
  until(gcd(n,gcd(v[1],v[2]))==1, v=[random(n),random(n)]~);
  V=neighbors(n,H,v); h=(1-2*random(2))*V[,1+random(matsize(V)[2])];
  [D2*h,localtest(n,H,h)]  \\ Twice the quaternion coordinates and the gcd.
};

key4(w,m) = sum(i=1,4,(w[i]+m)*(2*m+1)^(i-1));
line(r,i) = if(i==r,[0,1]~,[1,i]~);
c3(r) = if(r==3,1,if(r%3==1,2,0));

shellcheck(p,q) = {
  my(n=p*q,H=matbasis(n), m=sqrtint(n), seen=Map(), fixed=0, hits=0, ctr=0);
  my(w,v,V,h,d,k,s,t,actual=0);
  \\ CRT and the factors are used only to exhaust the independent reference lines.
  for(i=0,p,for(j=0,q,
    v=vector(2,k,lift(chinese(Mod(line(p,i)[k],p),Mod(line(q,j)[k],q))))~;
    V=neighbors(n,H,v); d=gcd(n,matdet(matconcat([v,rot*v])));
    fixed+=(d==n); hits+=(d!=1 && d!=n);
    for(c=1,matsize(V)[2],
      h=V[,c]; if(localtest(n,H,h)!=d, error("kernel readout"));
      w=D2*h; if(w~*w!=4*n,error("norm")); ctr+=2;
      if(w[4]%2==0,
        w=w/2; forstep(s=-1,1,2,k=key4(s*w,m);
          if(mapisdefined(seen,k),error("repeated representation")); mapput(seen,k,1))));
  ));
  for(x=-m,m,for(y=-m,m,for(z=-m,m,
    if(issquare(n-x*x-y*y-z*z,&t),
      for(k=0,(t!=0),w=[x,y,z,(-1)^k*t];
        if(!mapisdefined(seen,key4(w,m)),error("missed representation")); actual++))
  )));
  if(ctr!=24*(p+1)*(q+1) || actual!=8*(p+1)*(q+1) || #seen!=actual,error("shell size"));
  if(fixed!=c3(p)*c3(q) || hits!=c3(p)*(q+1-c3(q))+c3(q)*(p+1-c3(p)),error("orbit counts"));
  print("N=",n," Hurwitz=",ctr," four_squares=",actual," fixed=",fixed," one_local=",hits)
};

frob(P,t) = if(#P==1,P,[P[1]^t,P[2]^t]);
knownprime(p,q) = {
  my(n=p*q,t=4*n-1,P,Q,y,R,m,lam);
  while(!isprime(t),t+=4*n);
  my(s=ffgen(Mod(1,t)*('b^2+1),'b),E=ellinit([-1,0],s));
  if(ellcard(ellinit([-1,0],t))!=t+1,error("prime trace")); m=(t+1)/n;
  for(x=0,t-1,if(issquare(Mod(x^3-x,t),&y),
    P=ellmul(E,[x+0*s,lift(y)+0*s],m);
    \\ In this finite control only, certify the chosen basis using the factors.
    if(ellmul(E,P,p)!=[0] && ellmul(E,P,q)!=[0],break)));
  if(ellmul(E,P,n)!=[0] || ellmul(E,P,p)==[0] || ellmul(E,P,q)==[0],error("anchor"));
  Q=[-P[1],s*P[2]];
  if(frob(P,t)!=P || frob(Q,t)!=ellneg(E,Q), error("Frobenius lines"));
  R=elladd(E,ellmul(E,P,p),ellmul(E,Q,q));
  lam=lift(chinese(Mod(-1,p),Mod(1,q)));
  if(frob(R,t)!=ellmul(E,R,lam),error("mixed Frobenius label"));
  print("known_prime=",t," N=",n," mixed_label=",lam," gcd(label-1,N)=",gcd(lam-1,n))
};

print("PARI ",version());
for(i=1,4,my(z=[[3,5],[7,11],[7,19],[11,23]][i]); shellcheck(z[1],z[2]));
{my(n=77,H=matbasis(n),V=neighbors(n,H,[1,3]~),d=localtest(n,H,V[,1]));
 if(d!=7,error("public split")); print("N-only fixed-line trial: ",d)}
knownprime(7,11);
{my(n=272953, draw=sample_hecke(n));
 if(draw[1]~*draw[1]!=4*n,error("public random-range sampler"));
 print("random-range N=",n," sampled norm=",draw[1]~*draw[1]/4)}
quit
