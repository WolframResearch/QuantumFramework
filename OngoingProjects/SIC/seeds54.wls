(* Export four analytic seeds and their aligned Weyl label matrices. *)
PacletDirectoryLoad[FileNameJoin[{Directory[], "QuantumFramework"}]]
Needs["Wolfram`QuantumFramework`"]

If[Length[$ScriptCommandLine] != 2, Exit[2]];
MemoryConstrained[Block[{$AllowInternet = False, $ProgressReporting = False},
    seeds = Wolfram`QuantumFramework`PackageScope`quadraticSICSeeds[54, 44];
    If[! MatchQ[seeds, {{-1 | 1, _List, _List} ..}] || Length[seeds] != 4 ||
        Dimensions[seeds[[All, 2]]] =!= {4, 54, 2} || Dimensions[seeds[[All, 3]]] =!= {4, 486, 2, 2},
        Print["Unexpected seed data"]; Exit[1]
    ];
    If[! StringQ[Export[Last[$ScriptCommandLine], seeds, "RawJSON", "Compact" -> True]], Exit[1]]
], 440000000, Exit[1]]
