\\ Ray class numbers of Z + f O_K at integral level m, by quotient of a maximal ray group.
orderKernel(ray,m,f) = {
  my(H=matdiagonal(ray.cyc));
  forstep(a=1,m*f,m,
    if(gcd(a,m*f)==1,H=mathnf(concat(H,bnrisprincipal(ray,a,0))))
  );
  H
}
orderRow(K,m,f) = {
  my(r=K.r1);
  vector(2^r,j,my(places=vector(r,i,bittest(j-1,i-1)),
      ray=bnrinit(K,[m*f,places],1));
    abs(matdet(orderKernel(ray,m,f))))
}

\\ K is a certified bnf, places a bit vector in PARI's real embedding order.
orderRay(K,m,f,places) = {
  if(type(m)!="t_INT" || m<1 || type(f)!="t_INT" || f<1,error("invalid level or order"));
  my(ray=bnrinit(K,[m*f,places],1));
  [ray,orderKernel(ray,m,f)]
}
\\ Return invariant factors (largest first), relative degree and minimal conductor.
orderData(pair) = {
  my(ray=pair[1],H=pair[2],cyc=select(t->t>1,matsnf(H)));
  [cyc,abs(matdet(H)),bnrconductor(ray,H)]
}
\\ A compositum presentation avoids expanding one high-degree polynomial.
orderGenerators(pair) = if(abs(matdet(pair[2]))==1,[],bnrclassfield(pair[1],pair[2],0));
\\ Input is a monic relative polynomial, in a variable above the base variable.
orderMatches(pair,T) = {
  my(ray=pair[1],H=pair[2],K=ray.bnf);
  if(pollead(T)!=1 || poldegree(T)!=abs(matdet(H)),return(0));
  if(poldegree(T)==1,return(1));
  if(matsize(nffactor(K,T))!=[1,2] || !rnfisabelian(K,T),return(0));
  if(rnfconductor(K,T,2)[1]!=bnrconductor(ray,H),return(0));
  rnfnormgroup(ray,T)==H
}

\\ Check a proposed compositum, including conductors, in one common ray basis.
orderCompositumMatches(pair,polys) = {
  my(ray=pair[1],H=pair[2],K=ray.bnf,r=#ray.cyc,meet=matid(r));
  for(i=1,#polys,
    my(T=polys[i]);
    if(poldegree(T)==1 && pollead(T)==1,next);
    if(!r,return(0));
    if(pollead(T)!=1 || matsize(nffactor(K,T))!=[1,2] || !rnfisabelian(K,T),return(0));
    my(c=rnfconductor(K,T,2)[1]);
    if(denominator(c[1]^-1*ray.mod[1])!=1 || (#c[2] && vecmin(ray.mod[2]-c[2])<0),return(0));
    my(N=rnfnormgroup(ray,T));
    if(abs(matdet(N))!=poldegree(T),return(0));
    meet=mathnf(meet*matkerint(concat(meet,N))[1..r,])
  );
  meet==H
}
