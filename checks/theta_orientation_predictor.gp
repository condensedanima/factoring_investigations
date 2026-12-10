\\ Run: gp -fq checks/theta_orientation_predictor.gp. No random input.
\\ D=-pq, p=3, q=5 mod 8. The candidate itself is just the sign of b in the
\\ reduced representative of A^m (ties +). Knowing the order is used ONLY
\\ to score it on a whole cycle. The comparison feature is invariant to inversion.
progprime(start,r) = {
  my(x=start+(r-start)%8); while(!isprime(x),x+=8);return(x);
};
cyclescore(N) = {
  my(A=qfbred(Qfb(2,1,(N+1)/8)), one=qfbpow(A,0), f=A, d=1, ss=0,uu=0,target,v);
  while(f!=one, f=qfbcomp(f,A); d++);
  if(d%2,error("genus parity failed")); f=one;
  for(m=0,d-1,
    target=if(2*m<d,1,-1);
    v=Vec(f); ss+=target*if(v[2]>=0,1,-1); uu+=target*if(v[1]%2,1,-1);
    f=qfbcomp(f,A));
  if(f!=one || abs(uu)>2,error("inverse-pair bound failed"));
  return([d,ss,uu]);
};
main() = {
  my(bits=[8,10,12,14,16],p,q,score,zeros=0);
  print("PARI ",version(),"; columns: fixture prime bits, seed, order, signed numerator, unsigned numerator");
  for(i=1,#bits, for(j=0,2,
    p=progprime(2^(bits[i]-1)+33*j,3);q=progprime(5*2^(bits[i]-3)+57*j,5);
    score=cyclescore(p*q);zeros+=(score[2]==0);
    print(bits[i]," ",j," ",score[1]," ",score[2]," ",score[3])));
  print("complete cycles checked: ",3*#bits,"; exact signed-zero controls: ",zeros);
};
iferr(main(),E,print(E);quit(1));quit(0);
