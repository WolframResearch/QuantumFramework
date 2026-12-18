\\ Check the maximal-order ray degrees in even dimensions. PARI/GP 2.19.1.
checkEven(limit) = {
  my(n=0, fundamental=0);
  forstep(d=4,limit,2,
    my(D=(d-3)*(d+1), K=bnfinit(x^2-D,1));
    if(!bnfcertify(K), error("base field at d=",d));
    my(primes=factor(d)[,1]);
    my(phi=d^2*prod(i=1,#primes,
      my(p=primes[i]); (1-1/p)*(1-kronecker(K.disc,p)/p)));
    \\ Sign the fundamental unit to be positive at the selected real place.
    my(u=K.fu[1]);
    if(nfeltembed(K,u)[1]<0, u=-u);
    my(G=idealstar(K,d,2));
    my(r=denominator(ideallog(K,u,G)~ / matdiagonal(G.cyc)));
    my(a=K.no*phi/r);
    my(obs=[bnrinit(K,[d,[1,0]]).no, bnrinit(K,[2*d,[1,0]]).no,
            bnrinit(K,[2*d,[1,1]]).no]);
    if(obs!=a*[1,2,4], error("ray degrees at d=",d," ",obs));
    if(K.disc==D && d>4,
      fundamental++;
      if(r!=3, error("unit order at d=",d))
    );
    if(setsearch([4,8,12,16,42,54],d),
      print("d=",d," D_K=",K.disc," h=",K.no," Phi=",phi," r=",r," absolute degrees ",2*obs)
    );
    n++
  );
  print("PASS ",n," dimensions, including ",fundamental," fundamental cases with d>=6")
}
iferr(checkEven(200), err, print(err); quit(1))
quit
