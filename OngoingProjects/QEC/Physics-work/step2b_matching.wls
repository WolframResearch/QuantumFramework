(* Matching against the optimum on one and two rounds: each decoder's failure as a
   polynomial in p, its p^2 coefficient, and its value at p = 1/1000 and 3/1000. *)
PacletDirectoryLoad[FileNameJoin[{Directory[], "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Get[FileNameJoin[{Directory[], "OngoingProjects", "QEC", "QECCore", "QECCore.wl"}]];
Needs["Wolfram`QuantumFramework`QEC`"];
scope = "Wolfram`QuantumFramework`QEC`PackageScope`";
say[x___] := WriteString[$Output, x, "\n"];
here = FileNameJoin[{Directory[], "OngoingProjects", "QEC", "StimCrossCheck"}];
row[name_, f_] := say["  ", name, ": p^2 ", InputForm[Coefficient[f, p, 2]], ", lowest order ", Exponent[f, p, Min],
    ", at 1/1000 ", NumberForm[N[f /. p -> 1/1000, 16], 13], ", at 3/1000 ", NumberForm[N[f /. p -> 3/1000, 16], 13]];
Scan[Function[r, Module[{dem, a, nd, stimTable, f},
    dem = QECStimDetectorModel[File[FileNameJoin[{here, "import", "memory-d3-r" <> ToString[r] <> ".stim"}]], 3/1000 -> p];
    a = First[dem]; nd = a["Detectors"];
    say["== ", r, " round(s)"];
    row["matching, weights at 1/1000", dem["LogicalErrorRate", "Matching"]];
    (* the package's matching built on the model with p = 3/1000, its decisions read back from package_side.wls *)
    row["matching, weights at 3/1000", Symbol[scope <> "demExactFailure"][a, 1, AssociationThread[Range[0, 2^nd - 1],
        Import[FileNameJoin[{here, "matching", "out", "package-r" <> ToString[r] <> ".json"}], "RawJSON"]["decisions"]]]];
    stimTable = AssociationThread[Range[0, 2^nd - 1], Import[FileNameJoin[{here, "matching", "out", "python-r" <> ToString[r] <> ".json"}], "RawJSON"]["stim_decisions"]];
    row["pairing on Stim's graph (ordinary PyMatching), weights at 3/1000", Symbol[scope <> "demExactFailure"][a, 1, stimTable]];
    row["maximum likelihood at 1/1000", dem["LogicalErrorRate", {"MaximumLikelihood", 1/1000}]];
    row["maximum likelihood at 3/1000", dem["LogicalErrorRate", {"MaximumLikelihood", 3/1000}]];
]], {1, 2}];
