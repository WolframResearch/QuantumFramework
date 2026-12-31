(* Ladder operators need the function WeylAlgebra, which comes with Wolfram Language 15.  Without it every
   calculation with them is refused, with the reason, and never gives a value. *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`SecondQuantization`"];

ladderHere = Symbol["Wolfram`QuantumFramework`SecondQuantization`PackageScope`ladderAlgebraQ"];
ladderAsked[f_] := {
    f[BosonicNormalOrder][ladderA ** SuperDagger[ladderA], {ladderA}],
    f[BosonicVEV][ladderA ** SuperDagger[ladderA], {ladderA}],
    f[BosonicMatrixElement][{1, 1}, SuperDagger[ladderA] ** ladderA, {ladderA}],
    f[ToTruncatedOperator][ladderA, {ladderA}] // Replace[_QuantumOperator -> "operator"]
};

(* where the function is there, the values; where it is not, only refusals *)
VerificationTest[
    ladderHere[],
    $VersionNumber >= 15,
    TestID -> "Ladder-version-has-the-Weyl-algebra"
]

If[ladderHere[],
    VerificationTest[
        ladderAsked[Identity],
        {1 + SuperDagger[ladderA] ** ladderA, 1, 1, "operator"},
        TestID -> "Ladder-version-values"
    ]
]

(* the same calls as on a version without the function *)
VerificationTest[
    Block[{WeylAlgebra, Wolfram`QuantumFramework`SecondQuantization`PackageScope`ladderAlgebraQ = (False &)}, ladderAsked[Identity]],
    {$Failed, $Failed, $Failed, $Failed},
    {BosonicNormalOrder::ladversion, BosonicVEV::ladversion, BosonicMatrixElement::ladversion, ToTruncatedOperator::ladversion},
    TestID -> "Ladder-version-refusal"
]
