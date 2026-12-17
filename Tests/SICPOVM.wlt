BeginTestSection["SICPOVM - exact measurement operators"]

VerificationTest[
    QuantumMeasurementOperator["SICPOVM"]["Dimensions"],
    {4, 2, 2},
    TestID -> "SICPOVM-bare-qubit"
]

VerificationTest[
    With[{m = QuantumMeasurementOperator["SICPOVM"[4], {3}, "Label" -> "test"]},
        {m["Targets"], m["Label"], m["POVMQ"]}
    ],
    {{{3}}, "test", True},
    TestID -> "SICPOVM-target-label"
]

VerificationTest[
    QuantumMeasurementOperator["SICPOVM"[1]],
    Failure["UnsupportedDimension", _],
    {QuantumMeasurementOperator::sicdim},
    SameTest -> MatchQ,
    TestID -> "SICPOVM-no-numerical-fallback"
]

(* Compute the effects independently from the Kraus operators. The Gram
   matrix for the effects has diagonal 1/d^2, off-diagonal 1/(d^2 (d+1)). *)
VerificationTest[
    With[{m = QuantumMeasurementOperator["SICPOVM"[3]]},
        {ops = Normal[#["MatrixRepresentation"]] & /@ Values[m["Operators"]]},
        {effects = ConjugateTranspose[#] . # & /@ ops},
        {rows = Flatten /@ effects},
        AllTrue[RootReduce[Flatten[{
            effects - Normal[m["POVMElements"]],
            Total[effects] - IdentityMatrix[3],
            36 rows . ConjugateTranspose[rows] - 3 IdentityMatrix[9] - 1
        }]], # === 0 &]
    ],
    True,
    TestID -> "SICPOVM-qutrit-exact-Gram"
]

(* Use every pair of outcomes, including the three-qubit Hoggar orbit. *)
sicMeasurementQ[d_] := With[
    {m = QuantumMeasurementOperator["SICPOVM"[d]]},
    {k = Normal[N[m["Tensor"]]], e = Normal[N[m["POVMElements"]]]},
    {p = d e, rows = d (Flatten /@ e)},
    m["Dimensions"] === {d^2, d, d} && Precision[m["Tensor"]] === Infinity &&
    Max[Abs[Flatten[{
        (ConjugateTranspose[#] . # & /@ k) - e,
        Total[e] - IdentityMatrix[d],
        (Tr /@ p) - 1,
        (# . # & /@ p) - p,
        rows . ConjugateTranspose[rows] - (1 + d IdentityMatrix[d^2]) / (d + 1)
    }]]] < 10^-12
]

VerificationTest[
    Block[{$AllowInternet = False}, Select[{2, 3, 4, 5, 6, 7, 8, 9, 10, 19}, ! sicMeasurementQ[#] &]],
    {},
    TestID -> "SICPOVM-offline-Kraus-and-Gram"
]

VerificationTest[
    With[{m = QuantumMeasurementOperator["SICPOVM"[8, Method -> "Stark", WorkingPrecision -> 180]]},
        {p = 8 N[m["POVMElements"], 45]},
        Precision[m["Tensor"]] === Infinity &&
            Max[Abs[(Tr[First[p] . #] & /@ p) - (1 + 8 UnitVector[64, 1])/9]] < 10^-38
    ],
    True,
    TestID -> "SICPOVM-Stark-even-dimension"
]

VerificationTest[
    QuantumMeasurementOperator["SICPOVM"[5, Method -> "Stark", WorkingPrecision -> 5]],
    Failure["SICConstruction", KeyValuePattern["Stage" -> "IntegerRelation"]],
    {QuantumMeasurementOperator::siccert},
    SameTest -> MatchQ,
    TestID -> "SICPOVM-Stark-insufficient-precision"
]

VerificationTest[
    With[{m = QuantumMeasurementOperator["SICPOVM"[5]], psi = {1, I, 0, 0, 0}/Sqrt[2]},
        {p = m[QuantumState[psi, {5}]]["ProbabilitiesList"]},
        Length[p] == 25 && Precision[p] === Infinity &&
            Max[Abs[N[p, 35] - (Conjugate[psi] . # . psi & /@ N[m["POVMElements"], 35])]] < 10^-30
    ],
    True,
    TestID -> "SICPOVM-d5-exact-input-Born-rule"
]

EndTestSection[]
