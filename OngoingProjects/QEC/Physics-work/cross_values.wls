(* Each frozen decoder's exact failure polynomial evaluated at both rates, with its first terms. *)
rep = Get["OngoingProjects/QEC/StimCrossCheck/import/out/package-polynomials.m"];
Scan[
    Function[k, With[{f = rep[k]},
        WriteString[$Output, ToString[k, InputForm], ": degree ", Exponent[f, p], ", at 1/1000 ", ToString[N[f /. p -> 1/1000, 13]],
            ", at 3/1000 ", ToString[N[f /. p -> 3/1000, 13]], ", first terms ",
            ToString[Coefficient[f, p, #] & /@ {2, 3}, InputForm], "\n"]]],
    Select[Keys[rep], Length[#] === 3 &]
];
WriteString[$Output, ToString[Coefficient[#, p, 2] & /@ rep[{2, "limit"}], InputForm], "\n"];
