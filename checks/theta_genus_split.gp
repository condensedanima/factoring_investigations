\\ Run: gp -fq checks/theta_genus_split.gp. Uses PARI's reduced form products.
\\ The coefficient subroutine explicitly expands a mod-2 support on these small
\\ orders. Neither order, class number, factorization nor genus signs are inputs.
fvec(f) = Vec(f);
vform(v) = Qfb(v[1],v[2],v[3]);
sxor(U,V) = setunion(setminus(U,V),setminus(V,U));
bitcoeff(f,m) = {
  my(one=qfbpow(f,0), B=qfbcomp(f,f), g=one, S=[], digits=binary(m), U);
  for(i=1,#digits,
    U=Set(vector(#S,j,fvec(qfbcomp(g,vform(S[j])))));
    S=sxor(S,U); g=qfbcomp(g,g);
    if(digits[i], g=qfbcomp(g,B); S=sxor(S,[fvec(g)])));
  return(setsearch(S,fvec(one)) != 0);
};
frombits(D,f) = {
  my(J=2*(logint(-D,2)+1)+1, q=0, e);
  for(j=0,J, q=2*q+bitcoeff(f,2^j));
  e=(2^J)\q;
  if(fvec(qfbpow(f,e))[1]==1,return(e),return(2*e));
};
above(D,p) = {
  forstep(b=(-D)%2,2*p-1,2,
    if((b^2-D)%(4*p)==0, return(qfbred(Qfb(p,b,(b^2-D)/(4*p))))));
  error("prime did not split");
};
readamb(N,f) = {
  my(v=fvec(f),a=v[1],b=v[2],c=v[3],d=0);
  if(a==1,return(0));
  if(N%4==3,
    if(b==a,d=a,if(a==c,d=2*a-b)),
    if(b==0,d=a,if(b==a,d=a/2,if(a==c,d=a-b/2))));
  if(d>1 && d<N && N%d==0,return(d),return(0));
};
extract(N,H) = {
  my(s=0,g,z,one,d,h,c,v);
  for(i=1,#H, if(H[i][2]>s,s=H[i][2];g=H[i][1]));
  if(!s,return([0,0]));
  one=qfbpow(g,0); z=qfbpow(g,2^(s-1)); d=readamb(N,z);
  if(d,return([d,0]));
  for(i=1,#H,
    h=H[i][1]; c=0;
    for(j=0,s-1,
      v=qfbpow(qfbcomp(h,qfbpow(g,-c)),2^(s-j-1));
      if(v!=one && v!=z,
        d=readamb(N,v); if(!d,error("second boundary form did not split"));
        return([d,1]));
      if(v==z,c+=2^j)));
  return([0,0]);
};
theta_split(N,bound) = {
  my(D=if(N%4==3,-N,-4*N), H=List(),f,d,s);
  forprime(p=3,bound,
    \\ Deliberately skip direct trial-division successes to exercise the reduction.
    if(kronecker(D,p)!=1,next);
    f=above(D,p); d=frombits(D,f);
    if(fvec(qfbpow(f,d))[1]!=1,error("incorrect order multiple"));
    forprime(t=2,d,if(d%t==0 && fvec(qfbpow(f,d/t))[1]==1,error("nonminimal order")));
    s=valuation(d,2); listput(H,[qfbpow(f,d/2^s),s]));
  return(extract(N,Vec(H)));
};
main() = {
  my(ns=[15,21,33,35,39,55,65,77,85,91,119,133,45,63,135,325,539,105,165], ans, via=0);
  for(i=1,#ns,
    ans=theta_split(ns[i],53);
    if(ans[1]<=1 || ans[1]>=ns[i] || ns[i]%ans[1],error("failed modulus ",ns[i]));
    via+=ans[2]);
  \\ Force the non-splitting ramified form to be selected first at equal height.
  ans=extract(65,[[Qfb(2,2,33),1],[Qfb(5,0,13),1]]);
  if(ans!=[5,1],error("failed independent-involution test"));
  if(theta_split(119,1)!=[0,0],error("empty small-prime list"));
  print("PARI ",version(),"; exact bit-to-factor splits: ",#ns,"/",#ns,
        "; second involution needed: ",via,"; forced public-class and empty-list controls passed");
};
iferr(main(),E,print(E);quit(1)); quit(0);
