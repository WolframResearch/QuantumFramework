read("order.gp");
checkDimensions(limit) = {
  my(nonmax=0,rows=vector(limit-3));
  for(d=4,limit,
    my(D=(d-3)*(d+1),K=bnfinit(x^2-D,1),f=sqrtint(D/K.disc));
    if(!bnfcertify(K) || f^2*K.disc!=D,error("base field"));
    my(primes=factor(d)[,1]);
    my(phi=d^2*prod(i=1,#primes,
      my(p=primes[i]); (1-1/p)*(1-kronecker(D,p)/p)));
    my(h=orderRow(K,1,f)[1],b=h*phi/if(d==4,6,3),e=if(d%2,1,2));
    my(obs=orderRow(K,d,f),next=if(e==1,obs,orderRow(K,e*d,f)));
    if(obs[2]!=b || obs[3]!=b || next[2]!=e*b || next[4]!=2*e*b,error("degree at ",d));
    if(f>1,nonmax++);
    rows[d-3]=[d,f,h,obs[2],next[2],next[4]];
    if(d<=16 || d==54,print([d,D,f,h,phi,b,2*b,2*e*b,4*e*b]))
  );
  if(type(getenv("SIC_TABLE"))=="t_STR",write(getenv("SIC_TABLE"),rows));
  print("PASS ",limit-3," dimensions including ",nonmax," nonmaximal orders")
}
iferr(checkDimensions(200),err,print(err);quit(1))
quit
