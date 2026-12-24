(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Surface.wlt

   Step 5 of the API redesign: the public surface after the renames.

   Three things are pinned.  A Pauli is written as a string or as its row, and the row
   functions carry its phase.  The renamed heads and the
   properties that replace free functions give the same answers under the new
   spelling.  The retired names, kept for one release with a
   warning, are gone.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";
qecPauliVector = Symbol[qecScope <> "pauliVector"];
qecPauliString = Symbol[qecScope <> "pauliString"];
qecPauliProduct = Symbol[qecScope <> "pauliProduct"];
qecPauli[name_] := Symbol[qecScope <> "pauli" <> name];
qecPauliMatrix[p_] := qecPauli["RowMatrix"][qecPauliVector[p]];
qecHammingMatrix = Symbol[qecScope <> "classicalHammingMatrix"];

steane = QECCode["SteaneCode"];
five = QECCode["5QubitCode"];


(* ============================================================================
   Pauli operators
   ============================================================================ *)

VerificationTest[
    {qecPauliVector["XZZXI"], qecPauliString[{1, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0}]},
    {{1, 0, 0, 1, 0, 0, 1, 1, 0, 0, 0}, "XZZXI"},
    TestID -> "QEC-Surface-Pauli-canonical-form-is-the-row"
]

VerificationTest[
    {qecPauliString[qecPauliVector["-iXY"]], qecPauliVector["-iXY"], qecPauli["Weight"]["-iXY"], qecPauli["Phase"]["-iXY"],
     qecPauli["Qubits"][qecPauliVector["-iXY"]], Symbol[qecScope <> "rowSupport"][qecPauliVector["-iXY"]],
     HermitianMatrixQ[qecPauliMatrix["-iXY"]], HermitianMatrixQ[qecPauliMatrix["-XY"]]},
    {"-iXY", {1, 1, 0, 1, 3}, 2, 3, 2, {1, 2}, False, True},
    TestID -> "QEC-Surface-Pauli-properties"
]

VerificationTest[
    {qecPauliVector[{1, 0, 5}], qecPauliVector[qecPauliVector["X"]]},
    {{1, 0, 1}, qecPauliVector["X"]},
    TestID -> "QEC-Surface-Pauli-normalizes-phase-and-is-idempotent"
]

VerificationTest[
    {qecPauliString[qecPauliProduct["X", "Z"]], qecPauliString[qecPauliProduct["XX", "ZZ", "YY"]]},
    {"-iY", "-II"},
    TestID -> "QEC-Surface-Pauli-product-carries-the-Z4-phase"
]

VerificationTest[
    {qecPauli["CommuteQ"]["XZZXI", "IXZZX"], qecPauli["CommuteQ"]["X", "Z"]},
    {True, False},
    TestID -> "QEC-Surface-Pauli-commutation"
]

(* The product of two Paulis is the product of their matrices, sign and factor of i
   included, on every pair of two qubits. *)
VerificationTest[
    With[{all = Flatten[Outer[StringJoin, {"I", "X", "Y", "Z"}, {"I", "X", "Y", "Z"}]]},
        And @@ Flatten @ Table[
            Normal[qecPauliMatrix[qecPauliProduct[a, b]]] === Normal[qecPauliMatrix[a] . qecPauliMatrix[b]],
            {a, all}, {b, all}
        ]
    ],
    True,
    TestID -> "QEC-Surface-Pauli-product-matches-the-matrices"
]

VerificationTest[
    Normal[qecPauliMatrix["Y"]],
    {{0, -I}, {I, 0}},
    TestID -> "QEC-Surface-Pauli-as-a-matrix"
]

(* A row goes wherever a string goes. *)
VerificationTest[
    {five["Syndrome", qecPauliVector["XIIII"]] === five["Syndrome", "XIIII"], qecPauli["Q"][qecPauliVector["XX"]]},
    {True, True},
    TestID -> "QEC-Surface-Pauli-row-is-accepted-where-a-string-is"
]

VerificationTest[
    FailureQ[qecPauliVector["XQ"]],
    True,
    {QECCode::pauli},
    TestID -> "QEC-Surface-Pauli-refuses-a-bad-string"
]

VerificationTest[
    FailureQ[qecPauliVector[{1, 2, 0}]],
    True,
    {QECCode::paulirow},
    TestID -> "QEC-Surface-Pauli-refuses-a-bad-row"
]


(* ============================================================================
   The renamed heads and the new properties
   ============================================================================ *)

VerificationTest[
    Head[QECCircuit[steane, "FaultTolerant"[{"Reset" -> 1, "H" -> 1, "Measurement" -> 1}]]],
    QECCircuit,
    TestID -> "QEC-Surface-fault-tolerant-circuit-head"
]

VerificationTest[
    StringQ[QECCircuit[QECCode["BitFlipCode"], "Circuit"[1/100], 1]["Stim"]],
    True,
    TestID -> "QEC-Surface-Stim-writer"
]

VerificationTest[
    With[{bf = QECCode["BitFlipCode"], noise = qecNoise["Circuit"[1/100]]},
        Hash[StringDelete[QECDetectorModel[bf, noise, 2]["Stim"], StartOfLine ~~ "#" ~~ Shortest[___] ~~ "\n"], "SHA256", "HexString"]
    ],
    "fb5979a39e55eea0956782fcbd021181bf3dad9a572a40ca550f4fcf66e3b844",
    TestID -> "QEC-Surface-detector-model-gives-its-Stim-source"
]

VerificationTest[
    {Head[QECCode["Catalog"]], MemberQ[Normal[Keys[QECCode["Catalog"]]], "SteaneCode"]},
    {Dataset, True},
    TestID -> "QEC-Surface-catalog-is-asked-of-the-head"
]

VerificationTest[
    QECCode["CSS"[{{0, 0, 0, 1, 1, 1, 1}, {0, 1, 1, 0, 0, 1, 1}, {1, 0, 1, 0, 1, 0, 1}}]]["Parameters"],
    {7, 1, 3},
    TestID -> "QEC-Surface-Hamming-matrix-is-an-ordinary-matrix"
]


(* ============================================================================
   The retired names are gone (they were kept for one release, with a warning)
   ============================================================================ *)

VerificationTest[
    Select[
        {"QECPauliVector", "QECPauliString", "QECPauliWeight", "QECPauliCommuteQ", "QECPauliProduct",
         "QECPauliPhase", "QECPauli", "QECPauliQ", "QECNoiseModel", "QECNoiseModelQ", "QECRegister", "QECRegisterQ",
         "QECTransversalGate", "QECTransversalGateQ", "QECFaultTolerant", "QECStimCircuit", "QECCodeCatalog", "QECClassicalHammingMatrix"},
        Names["Wolfram`QuantumFramework`QEC`" <> #] =!= {} &
    ],
    {},
    TestID -> "QEC-Surface-retired-names-are-gone"
]

VerificationTest[
    {MatchQ[QECCode["BitFlipCode"]["StimCircuit"], _[_]["StimCircuit"]],
     MatchQ[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/100], 1]["StimString"], _[_]["StimString"]]},
    {True, True},
    {QECCode::undefprop, QECDetectorModel::undefprop},
    TestID -> "QEC-Surface-retired-properties-are-gone"
]

VerificationTest[
    (* the text without its comment lines, against a stored one *)
    Hash[StringRiffle[Select[StringSplit[#, "\n"], ! StringStartsQ[#, "#"] &], "\n"], "SHA256", "HexString"] & /@ {
        QECCode["BitFlipCode"]["Stim", "Circuit"[1/100], 2],
        QECCircuit[QECCode["BitFlipCode"], "Circuit"[1/100], 2]["Stim"]},
    ConstantArray["cb7726060c8d39753804490e95e325ed27c22cafb9019fd96e9989d791f2fa3d", 2],
    TestID -> "QEC-Surface-Stim-as-a-code-property"
]
