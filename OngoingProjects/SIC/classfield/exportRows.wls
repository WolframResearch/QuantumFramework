(* Export the three polynomials used in the field proof.
   Reuse a d<number>.wxf certificate in the output directory if present. *)
PacletDirectoryLoad[FileNameJoin[{Directory[], "QuantumFramework"}]]

Needs["Wolfram`QuantumFramework`"]

exportRows[dir_, d_] := Module[{name, data, f, r, t, rows, proof},
    name = FileNameJoin[{dir, "d" <> ToString[d]}];
    data = If[FileExistsQ[name <> ".wxf"],
        Import[name <> ".wxf", "WXF"],
        Wolfram`QuantumFramework`PackageScope`quadraticSICCertificate[d, Max[210, 3 d^2]]
    ];
    If[! MatchQ[data, {_List, _List, _List}], Exit[1]];
    proof = Wolfram`QuantumFramework`PackageScope`verifyStarkSICCertificate[d, data];
    If[ ! AssociationQ[proof],
        Print[proof];
        Exit[1]
    ];
    {f, r, t} = data;
    If[
        ! MatchQ[f, {_Integer ? Negative, 0, 1}] || ! SquareFreeQ[-First[f]] || ! IntegerQ[Sqrt[(d + 1) (d - 3) / (-First[f])]],
        Exit[1]
    ];
    rows = 2 {r, First[t], t[[-If[EvenQ[d], d, Quotient[d, 2]]]]};
    If[! VectorQ[Flatten[rows], IntegerQ], Exit[1]];
    If[! StringQ[Export[name <> ".json", rows, "RawJSON", "Compact" -> True]], Exit[1]];
    Print[{d, -First[f], Length[r] - 1, proof["Branches"]}]
]

args = Rest[$ScriptCommandLine];

If[! MatchQ[args, {_String, __String}] || ! AllTrue[Rest[args], StringMatchQ[#, DigitCharacter..]&], Exit[2]];

MemoryConstrained[
    Block[{$AllowInternet = False, $ProgressReporting = False},
        Scan[exportRows[First[args], FromDigits[#]]&, Rest[args]]
    ],
    810000000,
    Exit[1]
]
