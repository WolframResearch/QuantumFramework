read("order.gp");

require(ok,msg) = if(!ok,error(msg));
phaseCheck(R,C,k) = {
  my(t=Mod(C,R)/Mod(deriv(R),R), P=polcyclo(k), n=poldegree(P)/2);
  my(a=2,b=t,v=polcoef(P,n));
  for(i=1,n,v+=polcoef(P,n+i)*b;[a,b]=[b,t*b-a]);
  require(v==0,"real cyclotomic polynomial")
}
overlap(d,rows,full=1) = {
  my(D=(d-3)*(d+1),rad=core(D),K=bnfinit(y^2-rad,1),h=Mod(y,y^2-rad));
  my(f=sqrtint(D/K.disc), j=d+1, k=if(d%2,d,2*d));
  require(bnfcertify(K)==1 && f^2*K.disc==D,"base");
  my(R,T,C);
  [R,T,C]=apply(a->sum(i=1,#a,(a[i][1]+a[i][2]*h)*x^(i-1)/2),rows);
  my(n=poldegree(R));
  require(poldegree(T)<n && poldegree(C)<n && polcoef(R,0)!=0,"row shape");
  require(pollead(R)==1 && Mod(T-x*deriv(R),R)==0,"trace identity");
  phaseCheck(R,C,k);
  my(A=sum(i=0,n,polcoef(R,i)*(x^2+j)^i*x^(n-i)),W);
  if(d%2,
    my(B=A*subst(A,x,-x));
    W=sum(i=0,2*n,polcoef(B,2*i)*x^i),
    require(subst(R,x,-x)==R && subst(C,x,-x)==C,"parity");
    W=sum(i=0,n,polcoef(A,2*i)*x^i)
  );
  my(ray=bnrinit(K,[d*f,[1,0]],1),H=orderKernel(ray,d,f),b=abs(matdet(H)));
  print("d=",d," D=",K.disc," f=",f," maximal=",ray.no," order=",b," polynomial=",poldegree(W));
  require(poldegree(W)==b,"target degree");
  require(matsize(nffactor(K,W))==[1,2],"irreducibility");
  require(W!=conj(W),"rational descent");
  print("  squared overlap absolute degree ",2*b);
  if(!full,return());
  require(rnfisabelian(K,W)==1,"abelianity");print("  abelian");
  my(cond=rnfconductor(K,W,2)[1]);
  print("  conductor ",cond);
  require(denominator(d*f*cond[1]^-1)==1 && cond[2][2]==0,"conductor");
  require(rnfnormgroup(ray,W)==H,"Artin kernel");
  my(next=orderRow(K,k,f));
  require(next[2]==b*(k/d) && next[4]==2*next[2],"tower");
  print("  absolute degrees ",2*[b,next[2],next[4]])
}

run() = {
  my(dir=getenv("SIC_ROWS"),large=getenv("SIC_LARGE")=="1");
  my(dims=if(large,[11,13,14,15,16],[4,5,6,7,8,9,10,12]));
  require(type(dir)=="t_STR","Set SIC_ROWS to the export directory");
  for(i=1,#dims,
    my(d=dims[i],data=concat(readstr(Str(dir,"/d",d,".json"))));
    require(setminus(Set(Vec(Vecsmall(data))),Set(Vec(Vecsmall("0123456789-[],"))))==[],"row format");
    overlap(d,eval(data),!large)
  );
  print(if(large,"PASS squared overlap degrees","PASS overlap field identifications"))
}
iferr(run(),err,print(err);quit(1))
quit
