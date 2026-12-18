(* Run from the repository root. See README.md for guarded examples. *)
PacletDirectoryLoad[FileNameJoin[{Directory[], "QuantumFramework"}]]
Needs["Wolfram`QuantumFramework`"]

arguments = Rest[$ScriptCommandLine];
If[! MatchQ[arguments, {"certificate" | "quadratic" | "ghost" | "verify", _String, _String}] ||
        ! StringMatchQ[arguments[[2]], DigitCharacter ..] ||
        (First[arguments] =!= "verify" && ! StringMatchQ[Last[arguments], DigitCharacter ..]),
    Print["Expected certificate, quadratic or ghost with dimension and digits, or verify with dimension and WXF path."];
    Exit[2]
];
dimension = FromDigits[arguments[[2]]];
source = If[First[arguments] === "verify", Last[arguments], FromDigits[Last[arguments]]];
If[dimension < If[MemberQ[{"quadratic", "verify"}, First[arguments]], 4, 5] ||
        (IntegerQ[source] && source < 1), Exit[2]];

(* Independently check the reconstructed projector in the computational
   basis. The d^2 displacements suffice by Weyl covariance. *)
checkPreview[p_] := Module[{d = Length[p], overlaps},
    overlaps = Flatten[Table[
        Abs[Sum[p[[1 + Mod[k + b, d], k + 1]] Exp[2 Pi I a k/d], {k, 0, d - 1}]]^2,
        {a, 0, d - 1}, {b, 0, d - 1}
    ]];
    Max[Abs[p - ConjugateTranspose[p]], Abs[p . p - p], Abs[Tr[p] - 1],
        Abs[Rest[overlaps] - 1/(d + 1)]] < 10^-40
]

runCertificate[mode_, d_, wp_] := Module[{data, search, verify, result},
    search = First[AbsoluteTiming[
        data = Switch[mode,
            "verify", Import[wp, "WXF"],
            "quadratic", Wolfram`QuantumFramework`PackageScope`quadraticSICCertificate[d, wp],
            "certificate", Wolfram`QuantumFramework`PackageScope`starkSICCertificate[d, wp]
        ];
    ]];
    If[FailureQ[data] || ! MatchQ[data, {_List, _List, _List}], Return[data]];
    Print[<|If[StringQ[wp], "LoadSeconds", "SearchSeconds"] -> search, "Degrees" -> (Length /@ Take[data, 2] - 1)|>];
    verify = First[AbsoluteTiming[
        result = Wolfram`QuantumFramework`PackageScope`verifyStarkSICCertificate[d, data];
    ]];
    If[FailureQ[result], Return[result]];
    If[! TrueQ[checkPreview[result["ProjectorPreview"]]], Return[Failure["Preview", <||>]]];
    Join[KeyDrop[result, "ProjectorPreview"],
        <|"Dimension" -> d, "VerificationSeconds" -> verify, "PreviewChecked" -> True|>]
]

result = MemoryConstrained[Block[{$AllowInternet = False, $ProgressReporting = False},
    If[First[arguments] === "ghost",
        Wolfram`QuantumFramework`PackageScope`starkSICGhostResidual[dimension, source],
        runCertificate[First[arguments], dimension, source]]
], 440000000, Failure["MemoryLimit", <||>]];
Print[ToString[result, InputForm]];
Exit[If[AssociationQ[result], 0, 1]]
