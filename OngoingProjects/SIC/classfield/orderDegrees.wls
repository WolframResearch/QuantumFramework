(* Run from the PureMath source checkout. Uses no SIC input data. *)
PacletDirectoryLoad[FileNameJoin[{Directory[], "PureMath"}]]

Needs["WolframInstitute`PureMath`"]

checkDegree[d_] := Module[{disc, field, f, h, phi, b, e, observed},
    disc = (d + 1) (d - 3);
    field = QuadraticField[Times @@ (First /@ Select[FactorInteger[disc], OddQ[Last[#]]&])];
    f = Sqrt[disc / field["Discriminant"]];
    h = RayClassNumber[field, 1, {}, "OrderConductor" -> f];
    phi = d^2 Times @@ ((1 - 1 / #) (1 - KroneckerSymbol[disc, #] / #)& /@ (First /@ FactorInteger[d]));
    b = h phi / If[d === 4, 6, 3];
    e = If[EvenQ[d], 2, 1];
    observed = {
        RayClassNumber[field, d, {1}, "OrderConductor" -> f],
        RayClassNumber[field, e d, {1}, "OrderConductor" -> f],
        RayClassNumber[field, e d, All, "OrderConductor" -> f]
    };
    If[ ! IntegerQ[b] || observed =!= b {1, e, 2 e},
        Print[{"Degree mismatch", d, h, phi, b, observed}];
        Exit[1]
    ];
    If[d <= 16 || d === 54, Print[{d, disc, f, h, phi, 2 observed}]];
    Join[{d, f, h}, observed]
]

MemoryConstrained[
    Block[{$AllowInternet = False, $ProgressReporting = False},
        rows = checkDegree /@ Range[4, 200];
        If[StringQ[Environment["SIC_TABLE"]],
            If[Import[Environment["SIC_TABLE"], "RawJSON"] =!= rows, Print["PARI table mismatch"]; Exit[1]];
            Print["PASS PARI table"]
        ];
        Print["PASS 197 ray degree comparisons"]
    ],
    800000000,
    Exit[2]
]
