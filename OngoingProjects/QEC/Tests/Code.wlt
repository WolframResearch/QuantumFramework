(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Code.wlt

   Building the code object and reading it back: validation of the generators,
   the direct properties, and the two-way traffic with PauliStabilizer.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

(* Transitional: the rebuilt QEC core still lives under OngoingProjects/QEC/.
   Once it moves into Kernel/QEC/ and PacletInfo.wl lists its context, this Get
   disappears and the Needs above is enough.  The repo root is found from the
   loaded paclet, which RunTests.wls points at this checkout through
   PacletDirectoryLoad, so the tests always run against the source tree. *)
Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

(* Derived properties are memoised on the code's data.  A kernel that already
   held results from an earlier load would let those outrank the definitions just
   read, so the tests would silently check the old package. *)
QECClearCache[];

qecPauliProduct = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliProduct"];

qecPauliString = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];

(* The row functions and helpers that Pauli strings and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliVector = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliVector"];

qecFive = {"XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"};


(* ============================================================================
   Construction
   ============================================================================ *)

VerificationTest[Head[QECCode[{"ZZI", "IZZ"}]], QECCode, TestID -> "QEC-Code-head"]

VerificationTest[QECCode[{"ZZI", "IZZ"}]["Parameters"], {3, 1, 1}, TestID -> "QEC-Code-parameters-bitflip"]

VerificationTest[QECCode[qecFive]["Parameters"], {5, 1, 3}, TestID -> "QEC-Code-parameters-five"]

VerificationTest[
    QECCode[{"IIIXXXX", "XIXIXIX", "IXXIIXX", "IIIZZZZ", "ZIZIZIZ", "IZZIIZZ"}]["Parameters"],
    {7, 1, 3},
    TestID -> "QEC-Code-parameters-steane"
]

VerificationTest[
    QECCode[{StringRepeat["X", 8], StringRepeat["Z", 8]}]["Parameters"],
    {8, 6, 2},
    TestID -> "QEC-Code-parameters-distance-two"
]

VerificationTest[QECCode[{"ZZI", "IZZ"}]["Qubits"], 3, TestID -> "QEC-Code-qubits"]

VerificationTest[QECCode[{"ZZI", "IZZ"}]["StabilizerCount"], 2, TestID -> "QEC-Code-stabilizer-count"]

VerificationTest[QECCode[{"ZZI", "IZZ"}]["LogicalQubits"], 1, TestID -> "QEC-Code-logical-qubits"]

VerificationTest[QECCode[{"ZZI", "IZZ"}]["Generators"], {"ZZI", "IZZ"}, TestID -> "QEC-Code-generators"]

VerificationTest[
    QECCode[{"ZZI", "IZZ"}]["CheckMatrix"],
    {{0, 0, 0, 1, 1, 0}, {0, 0, 0, 0, 1, 1}},
    TestID -> "QEC-Code-check-matrix"
]

VerificationTest[QECCode[{"-ZI", "IZ"}]["Signs"], {-1, 1}, TestID -> "QEC-Code-signs"]

VerificationTest[QECCode[{"-ZI", "IZ"}]["Phases"], {2, 0}, TestID -> "QEC-Code-phases"]

VerificationTest[QECCode[{"-ZI", "IZ"}]["Generators"], {"-ZI", "IZ"}, TestID -> "QEC-Code-signed-generators"]

(* Rows are accepted as readily as strings, and give the same code. *)
VerificationTest[
    QECCode[qecPauliVector /@ {"ZZI", "IZZ"}] === QECCode[{"ZZI", "IZZ"}],
    True,
    TestID -> "QEC-Code-from-rows"
]


(* ============================================================================
   Validation
   ============================================================================ *)

VerificationTest[FailureQ[Quiet[QECCode[{"XXX", "ZZZ"}]]], True, TestID -> "QEC-Code-reject-noncommuting"]

VerificationTest[FailureQ[Quiet[QECCode[{"ZZI", "IZZ", "ZIZ"}]]], True, TestID -> "QEC-Code-reject-dependent"]

VerificationTest[FailureQ[Quiet[QECCode[{"ZQI", "IZZ"}]]], True, TestID -> "QEC-Code-reject-bad-letter"]

VerificationTest[FailureQ[Quiet[QECCode[{"ZZI", "IZZZ"}]]], True, TestID -> "QEC-Code-reject-ragged"]

VerificationTest[FailureQ[Quiet[QECCode[{"ZI", "IZ", "ZZ"}]]], True, TestID -> "QEC-Code-reject-overcomplete"]

(* Each rejection issues its own message, and the non-commuting one names the
   offending pair.  Check fires only for the message it is given, so these assert
   which message came out, not merely that something failed. *)
VerificationTest[
    Quiet[Check[QECCode[{"XXX", "ZZZ"}], "fired", QECCode::noncomm]],
    "fired",
    TestID -> "QEC-Code-noncommuting-message"
]

VerificationTest[
    Quiet[Check[QECCode[{"ZZI", "IZZ", "ZIZ"}], "fired", QECCode::dep]],
    "fired",
    TestID -> "QEC-Code-dependent-message"
]

VerificationTest[
    Quiet[Check[QECCode[{"ZI", "IZ", "ZZ"}], "fired", QECCode::overcomplete]],
    "fired",
    TestID -> "QEC-Code-overcomplete-message"
]

(* QEC-03.  A generator with phase i or -i has eigenvalues +-i and no +1 eigenspace, so
   it defines an empty code space whatever the commutation and rank checks say.  Both
   odd phases are refused, in string and row form, with the message naming the
   generator; a sign of -1 and the Hermitian letter Y are still valid. *)
VerificationTest[
    FailureQ /@ {QECCode[{"iZZ"}], QECCode[{"-iZZ"}]},
    {True, True},
    {QECCode::phase, QECCode::phase},
    TestID -> "QEC-Code-reject-odd-phase-strings"
]

VerificationTest[
    FailureQ /@ {QECCode[{{0, 0, 1, 1, 1}}], QECCode[{{0, 0, 1, 1, 3}}]},
    {True, True},
    {QECCode::phase, QECCode::phase},
    TestID -> "QEC-Code-reject-odd-phase-rows"
]

(* the failure names the offending generator, not the first one *)
VerificationTest[
    QECCode[{"ZZI", "iIZZ"}]["MessageParameters"],
    {"iIZZ", I},
    {QECCode::phase},
    TestID -> "QEC-Code-odd-phase-message-names-the-generator"
]

(* the eigenvalue argument behind the refusal: iZZ has no +1 eigenvector *)
VerificationTest[
    {Length[NullSpace[I KroneckerProduct[PauliMatrix[3], PauliMatrix[3]] - IdentityMatrix[4]]],
     Length[NullSpace[-KroneckerProduct[PauliMatrix[3], PauliMatrix[3]] - IdentityMatrix[4]]]},
    {0, 2},
    TestID -> "QEC-Code-odd-phase-generator-has-no-plus-one-eigenspace"
]

VerificationTest[
    {QECCode[{"-ZZ"}]["LogicalQubits"], QECCode[{"YY"}]["LogicalQubits"], QECCode[{"-ZZ"}]["Signs"]},
    {1, 1, {-1}},
    TestID -> "QEC-Code-signed-and-Y-generators-still-valid"
]

(* the Pauli layer keeps the full four-phase algebra: X Z = -i Y *)
VerificationTest[
    {qecPauliString[qecPauliProduct["X", "Z"]], EvenQ[Last[qecPauliVector["iZZ"]]]},
    {"-iY", False},
    TestID -> "QEC-Code-pauli-layer-keeps-odd-phases"
]


(* ============================================================================
   Properties
   ============================================================================ *)

VerificationTest[
    AllTrue[QECCode[{"ZZI", "IZZ"}]["Properties"], StringQ],
    True,
    TestID -> "QEC-Code-properties-list"
]

VerificationTest[
    MemberQ[QECCode[{"ZZI", "IZZ"}]["Properties"], "Distance"],
    True,
    TestID -> "QEC-Code-properties-contains-distance"
]

VerificationTest[
    MatchQ[Quiet[QECCode[{"ZZI", "IZZ"}]["NoSuchKey"]], _[_]["NoSuchKey"]],
    True,
    TestID -> "QEC-Code-unknown-property"
]

VerificationTest[
    Quiet[Check[QECCode[{"ZZI", "IZZ"}]["NoSuchKey"], "fired", QECCode::undefprop]],
    "fired",
    TestID -> "QEC-Code-unknown-property-message"
]

VerificationTest[
    QECCode[{"ZZI", "IZZ"}]["GeneratorVectors"],
    qecPauliVector /@ {"ZZI", "IZZ"},
    TestID -> "QEC-Code-generator-vectors"
]


(* ============================================================================
   Traffic with the engine
   ============================================================================ *)

VerificationTest[
    Head[QECCode[{"ZZI", "IZZ"}]["PauliStabilizer"]],
    PauliStabilizer,
    TestID -> "QEC-Code-to-pauli-stabilizer"
]

VerificationTest[
    Normal[QECCode[{"ZI", "IZ"}]["State"]["StateVector"]],
    {1, 0, 0, 0},
    TestID -> "QEC-Code-state-vector"
]

VerificationTest[
    QECCode[{"ZI", "IZ"}]["PauliStabilizer"]["Expectation", "ZZ"],
    1,
    TestID -> "QEC-Code-expectation"
]

VerificationTest[
    QECCode[PauliStabilizer[2]]["Parameters"],
    {2, 0, Infinity},
    TestID -> "QEC-Code-from-pauli-stabilizer"
]

VerificationTest[
    QECCode[PauliStabilizer[2]["X", 1]]["Signs"],
    {-1, 1},
    TestID -> "QEC-Code-from-pauli-stabilizer-signs"
]

(* A code built from a state's stabilizers has no logical qubits, so its distance
   is Infinity: there is nothing left to protect. *)
VerificationTest[
    QECCode[PauliStabilizer[3]["H", 1]["CNOT", 1, 2]]["LogicalQubits"],
    0,
    TestID -> "QEC-Code-state-has-no-logical-qubits"
]

VerificationTest[
    Module[{code = QECCode[{"XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"}]},
        AllTrue[code["Generators"], code["PauliStabilizer"]["Expectation", #] === 1 &]
    ],
    True,
    TestID -> "QEC-Code-stabilizer-roundtrip"
]


(* A phase is a power of i, so 4 more is the same generator, and -2 is the sign -1. *)
VerificationTest[
    With[{rows = QECCode["BitFlipCode"]["GeneratorVectors"]},
        {QECCode[rows + ConstantArray[{0, 0, 0, 0, 0, 0, 4}, 2]] === QECCode[rows], QECCode[rows - ConstantArray[{0, 0, 0, 0, 0, 0, 2}, 2]]["Generators"]}],
    {True, {"-ZZI", "-IZZ"}},
    TestID -> "QEC-Code-phases-are-powers-of-i"
]
