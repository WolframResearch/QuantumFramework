\\ PARI/GP 2.19.1. The variable y denotes the product of the three radicals.
check(ok, msg) = if(!ok, error(msg));
verify() = {
  K = bnfinit(y^2-2805, 1);
  check(bnfcertify(K)==1 && K.disc==2805 && K.cyc==[2,2], "base field");
  ray = bnrinit(K, [108,[1,1]], 1);
  check(ray.no==7776 && ray.cyc==[36,18,6,2], "ray group");
  check(bnrconductor(ray)==[108*matid(2),[1,1]], "full conductor");

  f = x^9-459*x^7+3*y*x^6+32589*x^5+747*y*x^4-448596*x^3-11601*y*x^2+1737180*x+43180*y;
  g = x^3+(3*y-183)*x+18*y-952;
  S = x^8-(4144305+78265*y)/2*x^6+(6191119275+116895075*y)/2*x^4
      -(2158263916875+40751060625*y)/2*x^2+(208055015437500+3928363312500*y)/2;
  polys = [x^2-5, x^2-17, polcyclo(108), f, g, S];
  expected = [2,4,144,1296,3888,7776];
  meet = matid(4);
  for(i=1,#polys,
    T = polys[i];
    check(matsize(nffactor(K,T))==[1,2], "factorization");
    check(rnfisabelian(K,T)==1, "abelianity");
    cond = rnfconductor(K,T,2)[1];
    check(denominator(108*cond[1]^-1)==1, "finite conductor");
    if(i!=3,
      check(denominator(54*cond[1]^-1)==1, "level 54");
      check(cond[2]==if(i==6,[1,0],[0,0]), "real places")
    );
    N = rnfnormgroup(ray,T);
    check(abs(matdet(N))==poldegree(T), "norm index");
    \\ Project the integral kernel of [meet | N] onto its first four coordinates.
    meet = mathnf(meet*matkerint(concat(meet,N))[1..4,]);
    idx = abs(matdet(meet));
    print(i," conductor ",cond," combined index ",idx);
    check(idx==expected[i], "intersection index")
  );
  for(i=1,2,
    m = 54*i;
    small = bnrinit(K, [m,[1,0]]);
    check(bnrconductor(small)==[m*matid(2),[1,0]], "one-place conductor");
    print(m," negative place only, order ",small.no);
    check(small.no==1944*i, "one-place order")
  );
  print("PASS ray54")
}
iferr(verify(), err, print(err); quit(1))
quit
