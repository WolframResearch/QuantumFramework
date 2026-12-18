read("order.gp");
check(ok,msg)=if(!ok,error(msg));
test() = {
  my(K=bnfinit(y^2-13,1),pair=orderRay(K,12,3,[1,0]));
  check(bnfcertify(K),"quadratic");
  print(orderData(pair));
  my(J=bnfinit(y^2+1,1),P=orderRay(J,1,3,[]));
  check(bnfcertify(J),"Gaussian");
  print(orderData(P));
  my(A=orderGenerators(P));
  print(A);
  check(#A==1 && orderMatches(P,A[1]),"Gaussian class field");
  check(!orderMatches(P,x^2-2) && !orderMatches(P,x^2-1),"negative controls");
  my(F=bnfinit(y^3-4*y+1,1),Q=orderRay(F,1,3,[0,1,1]));
  check(bnfcertify(F),"cubic");
  print(orderData(Q));
  my(B=orderGenerators(Q));
  print(B);
  check(#B==1 && orderMatches(Q,B[1]),"cubic base");
  my(U=orderRay(F,1,1,[0,0,0]));
  print(orderData(U));
  check(orderData(U)[2]==1 && orderGenerators(U)==[] && orderMatches(U,x-1),"trivial");
  check(orderCompositumMatches(U,[x-1]) && !orderCompositumMatches(U,[x^2-2]),"trivial compositum");
  check(orderCompositumMatches(pair,orderGenerators(pair)),"order 3");
  my(M=bnfinit(y^2-2805,1));
  check(bnfcertify(M),"real quadratic");
  my(g,S,polys,f);
  f = x^9-459*x^7+3*y*x^6+32589*x^5+747*y*x^4-448596*x^3-11601*y*x^2+1737180*x+43180*y;
  g = x^3+(3*y-183)*x+18*y-952;
  S = x^8-(4144305+78265*y)/2*x^6+(6191119275+116895075*y)/2*x^4
      -(2158263916875+40751060625*y)/2*x^2+(208055015437500+3928363312500*y)/2;
  polys = [x^2-5, x^2-17, polcyclo(108), f, g, S];
  for(i=1,3,
    my(V=orderRay(M,[54,108,108][i],1,[1,i==3]),G=polys);
    if(i<3, my(u=Mod(x,polcyclo(54*i)));G[3]=minpoly(u+1/u));
    print([orderData(V),apply(poldegree,G)]);
    check(orderCompositumMatches(V,G),"ray compositum");
    check(!orderCompositumMatches(V,G[1..5]),"proper subfield")
  );
  print("PASS order fields")
}
iferr(test(),err,print(err);quit(1))
quit
