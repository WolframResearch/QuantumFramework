(* 2D: the 16-decision repair of experiment.md, scored by the package's exact routine
   on the two-round model read from Stim.  Both tables are frozen, so each failure is a
   polynomial in p; the claim is that their difference starts at 6224 p^2/225 and stays
   positive on (0, 1/100]. *)
PacletDirectoryLoad[FileNameJoin[{Directory[], "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Get[FileNameJoin[{Directory[], "OngoingProjects", "QEC", "QECCore", "QECCore.wl"}]];
Needs["Wolfram`QuantumFramework`QEC`"];
scope = "Wolfram`QuantumFramework`QEC`PackageScope`";
say[x___] := WriteString[$Output, x, "\n"];
qec = FileNameJoin[{Directory[], "OngoingProjects", "QEC"}];
a = First[QECStimDetectorModel[File[FileNameJoin[{qec, "StimCrossCheck", "import", "memory-d3-r2.stim"}]], 3/1000 -> p]];
fixed = Import[FileNameJoin[{qec, "Physics-work", "step2-fixtures", "fixed.json"}], "RawJSON"];
risk = AssociationMap[Symbol[scope <> "demExactFailure"][a, 1, AssociationThread[Range[0, 2^16 - 1], fixed[#]]] &, {"correlated", "patch"}];
delta = Expand[risk["correlated"] - risk["patch"]];
say["changed decisions: ", Count[MapThread[Unequal, {fixed["correlated"], fixed["patch"]}], True]];
say["p^2 terms: ", InputForm[Coefficient[risk["correlated"], p, 2]], " and ", InputForm[Coefficient[risk["patch"], p, 2]]];
say["difference: degree ", Exponent[delta, p], ", lowest order ", Exponent[delta, p, Min], ", begins ",
    InputForm[Coefficient[delta, p, 2]], " p^2 + ", InputForm[Coefficient[delta, p, 3]], " p^3"];
say["roots of difference/p^2 in [0, 1/100]: ", CountRoots[Cancel[delta / p^2], {p, 0, 1/100}]];
say["difference/p^2 at 0 and 1/100: ", InputForm[Cancel[delta / p^2] /. p -> 0], ", ", N[Cancel[delta / p^2] /. p -> 1/100, 10]];
say["at 3/1000: correlated ", NumberForm[N[risk["correlated"] /. p -> 3/1000, 16], 13], ", repaired ", NumberForm[N[risk["patch"] /. p -> 3/1000, 16], 13]];
