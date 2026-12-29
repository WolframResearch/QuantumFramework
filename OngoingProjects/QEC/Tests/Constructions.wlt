(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Constructions.wlt

   Codes built out of codes: CSS, concatenation, qubit removal, pasting
   (Gottesman thesis sec. 3.5 and 8.6, QECC book ch. 5).

   The regression anchors live here.  Two of them are exact reconstructions of
   textbook codes by an entirely different route -- the Steane code as a CSS code
   over the classical Hamming matrix, and the Shor code as the phase-flip code
   concatenated with the bit-flip code -- and a third reproduces Gottesman's own
   worked surgery on the five-qubit code.  If a refactor breaks the algebra, these
   are what notice.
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

(* The row functions and helpers that Pauli strings and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliWeight = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliWeight"];
qecHammingMatrix = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`classicalHammingMatrix"];


(* ============================================================================
   CSS
   ============================================================================ *)

VerificationTest[
    QECCode["CSS"[qecHammingMatrix[3]]]["Parameters"],
    {7, 1, 3},
    TestID -> "QEC-CSS-hamming-parameters"
]

(* The Steane code exactly: the generators come out in a different order, so the
   claim is about the stabilizer group, checked with signs in both directions. *)
VerificationTest[
    Module[{css = QECCode["CSS"[qecHammingMatrix[3]]], steane = QECCode["SteaneCode"]},
        AllTrue[steane["GeneratorVectors"], css["StabilizerMemberQ", #] &] &&
        AllTrue[css["GeneratorVectors"], steane["StabilizerMemberQ", #] &]
    ],
    True,
    TestID -> "QEC-CSS-reproduces-steane"
]

VerificationTest[
    Sort[QECCode["CSS"[qecHammingMatrix[3]]]["Generators"]] === Sort[QECCode["SteaneCode"]["Generators"]],
    True,
    TestID -> "QEC-CSS-reproduces-steane-generators"
]

VerificationTest[QECCode["CSS"[{{1, 1, 1, 1}}, {{1, 1, 1, 1}}]]["Parameters"], {4, 2, 2}, TestID -> "QEC-CSS-four-qubit"]

VerificationTest[QECCode["CSS"[{{1, 1, 1, 1}}]]["Distance"], 2, TestID -> "QEC-CSS-single-matrix"]

VerificationTest[QECCode["CSS"[qecHammingMatrix[3]]]["CSSQ"], True, TestID -> "QEC-CSS-is-css"]

VerificationTest[FailureQ[Quiet[QECCode["CSS"[{{1, 1, 0}}, {{1, 0, 0}}]]]], True, TestID -> "QEC-CSS-reject-non-orthogonal"]

VerificationTest[FailureQ[Quiet[QECCode["CSS"[{{1, 1}}, {{1, 1, 1}}]]]], True, TestID -> "QEC-CSS-reject-dimension-mismatch"]

VerificationTest[
    Quiet[Check[QECCode["CSS"[{{1, 1, 0}}, {{1, 0, 0}}]], "fired", QECCode::cssorth]],
    "fired",
    TestID -> "QEC-CSS-orthogonality-message"
]


(* ============================================================================
   Concatenation
   ============================================================================ *)

VerificationTest[
    QECCode["Concatenated"[QECCode["PhaseFlipCode"], QECCode["BitFlipCode"]]]["Parameters"],
    {9, 1, 3},
    TestID -> "QEC-Concatenate-shor-parameters"
]

(* The Shor code exactly, again as a statement about the group. *)
VerificationTest[
    Module[{built = QECCode["Concatenated"[QECCode["PhaseFlipCode"], QECCode["BitFlipCode"]]], shor = QECCode["ShorCode"]},
        AllTrue[shor["GeneratorVectors"], built["StabilizerMemberQ", #] &] &&
        AllTrue[built["GeneratorVectors"], shor["StabilizerMemberQ", #] &]
    ],
    True,
    TestID -> "QEC-Concatenate-reproduces-shor"
]

VerificationTest[
    Sort[QECCode["Concatenated"[QECCode["PhaseFlipCode"], QECCode["BitFlipCode"]]]["Generators"]] === Sort[QECCode["ShorCode"]["Generators"]],
    True,
    TestID -> "QEC-Concatenate-reproduces-shor-generators"
]

(* [[n1,k,d1]] outer with [[n2,1,d2]] inner gives [[n1 n2, k, d1 d2]]. *)
VerificationTest[
    QECCode["Concatenated"[QECCode[{StringRepeat["X", 4], StringRepeat["Z", 4]}], QECCode["BitFlipCode"]]]["Parameters"],
    {12, 2, 2},
    TestID -> "QEC-Concatenate-multi-logical"
]

VerificationTest[
    QECCode["Concatenated"[QECCode["BitFlipCode"], QECCode["BitFlipCode"]]]["Parameters"],
    {9, 1, 1},
    TestID -> "QEC-Concatenate-repetition-squared"
]

VerificationTest[
    FailureQ[Quiet[QECCode["Concatenated"[QECCode["PhaseFlipCode"], QECCode[{StringRepeat["X", 4], StringRepeat["Z", 4]}]]]]],
    True,
    TestID -> "QEC-Concatenate-reject-inner-with-many-logicals"
]

(* A Y in an outer generator translates to i Xbar Zbar, which must come back
   Hermitian: the resulting code must be constructible at all, and its generator
   phases must be real. *)
VerificationTest[
    Module[{outer = QECCode[{"XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"}], built},
        built = QECCode["Concatenated"[outer, QECCode["BitFlipCode"]]];
        ! FailureQ[built] && SubsetQ[{0, 2}, DeleteDuplicates[built["Phases"]]]
    ],
    True,
    TestID -> "QEC-Concatenate-Y-stays-hermitian"
]

(* d1 d2 is a lower bound on the concatenated distance, not an equality: the
   bit-flip code has quantum distance 1 but corrects bit flips at weight 3, and
   concatenating it under the [[5,1,3]] code buys distance 5, not 3.  The witness
   below realises it, and weights 1 to 4 are ruled out exhaustively by the search. *)
VerificationTest[
    QECCode["Concatenated"[QECCode[{"XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"}], QECCode["BitFlipCode"]]]["Parameters"],
    {15, 1, 5},
    TestID -> "QEC-Concatenate-five-with-bitflip"
]

VerificationTest[
    Module[{code = QECCode["Concatenated"[QECCode["5QubitCode"], QECCode["BitFlipCode"]]]},
        qecPauliWeight[code["MinimumWeightLogical"]] === code["Distance"] &&
        code["LogicalPauliQ", code["MinimumWeightLogical"]]
    ],
    True,
    TestID -> "QEC-Concatenate-distance-witness"
]

(* Where both factors have a genuine quantum distance, the product is attained. *)
VerificationTest[
    QECCode["Concatenated"[QECCode["PhaseFlipCode"], QECCode["BitFlipCode"]]]["Distance"],
    3,
    TestID -> "QEC-Concatenate-shor-distance"
]


(* ============================================================================
   Qubit removal
   ============================================================================ *)

VerificationTest[QECCode["QubitRemoved"[QECCode["5QubitCode"]]]["Parameters"], {4, 2, 2}, TestID -> "QEC-Remove-five-parameters"]

(* Gottesman's own worked example: removing a qubit from the [[5,1,3]] code
   leaves the [[4,2,2]] code with these two generators. *)
VerificationTest[
    QECCode["QubitRemoved"[QECCode["5QubitCode"]]]["Generators"],
    {"XZZX", "YXXY"},
    TestID -> "QEC-Remove-five-generators"
]

VerificationTest[QECCode["QubitRemoved"[QECCode["SteaneCode"]]]["Parameters"], {6, 2, 2}, TestID -> "QEC-Remove-steane"]

VerificationTest[Head[QECCode["QubitRemoved"[QECCode["5QubitCode"], 3]]], QECCode, TestID -> "QEC-Remove-specific-qubit"]

(* [[n,k,d]] becomes [[n-1,k+1,d-1]] whichever qubit is taken. *)
VerificationTest[
    Module[{code = QECCode["5QubitCode"]},
        DeleteDuplicates[
            Table[Quiet[QECCode["QubitRemoved"[code, q]]], {q, 5}] /. c_QECCode :> c["Parameters"]
        ]
    ],
    {{4, 2, 2}},
    TestID -> "QEC-Remove-any-qubit-same-parameters"
]

VerificationTest[FailureQ[Quiet[QECCode["QubitRemoved"[QECCode["BitFlipCode"]]]]], True, TestID -> "QEC-Remove-reject-no-pivot"]

VerificationTest[
    FailureQ[QECCode["QubitRemoved"[QECCode["Repetition"[5]]]]],
    True,
    {QECCode::nopivot},
    TestID -> "QEC-Remove-nopivot-message"
]


(* ============================================================================
   Pasting
   ============================================================================ *)

VerificationTest[
    QECCode["Pasted"[
        QECCode[{StringRepeat["X", 4], StringRepeat["Z", 4]}],
        QECCode[{StringRepeat["X", 4], StringRepeat["Z", 4]}], 1, 1
    ]]["Parameters"],
    {8, 5, 2},
    TestID -> "QEC-Paste-parameters"
]

VerificationTest[
    QECCode["Pasted"[
        QECCode[{StringRepeat["X", 4], StringRepeat["Z", 4]}],
        QECCode[{StringRepeat["X", 4], StringRepeat["Z", 4]}], 1, 1
    ]]["Generators"],
    {"XXXXIIII", "IIIIXXXX", "ZZZZZZZZ"},
    TestID -> "QEC-Paste-generators"
]

VerificationTest[
    FailureQ[Quiet[QECCode["Pasted"[QECCode["BitFlipCode"], QECCode["SteaneCode"], 1, 1]]]],
    True,
    TestID -> "QEC-Paste-reject-unequal-pairing"
]

VerificationTest[
    FailureQ[Quiet[QECCode["Pasted"[QECCode["BitFlipCode"], QECCode["PhaseFlipCode"], 5, 1]]]],
    True,
    TestID -> "QEC-Paste-reject-bad-solo-count"
]

VerificationTest[
    Quiet[Check[QECCode["Pasted"[QECCode["BitFlipCode"], QECCode["SteaneCode"], 1, 1]], "fired", QECCode::pairing]],
    "fired",
    TestID -> "QEC-Paste-pairing-message"
]

(* Pasting is a tensor construction: the two blocks keep their own qubits. *)
VerificationTest[
    QECCode["Pasted"[QECCode["BitFlipCode"], QECCode["PhaseFlipCode"], 2, 2]]["Qubits"],
    6,
    TestID -> "QEC-Paste-qubit-count"
]


(* ============================================================================
   Signs through the constructions, and what is refused
   ============================================================================ *)

(* Generators acting alone keep their sign; a product across the blocks has the product
   of the two signs. *)
VerificationTest[
    With[{c1 = QECCode[{"-XXXX", "ZZZZ"}], c2 = QECCode[{"-XX", "-ZZ"}]},
        QECCode["Pasted"[c1, c2, #, #]]["Generators"] & /@ {0, 1, 2}],
    {
        {"XXXXXX", "-ZZZZZZ"},
        {"-XXXXII", "-IIIIXX", "-ZZZZZZ"},
        {"-XXXXII", "ZZZZII", "-IIIIXX", "-IIIIZZ"}
    },
    TestID -> "QEC-Paste-signs"
]

(* The inner code ZZ has logical X = XX and logical Z = IZ, so logical Y = i XX IZ = XY. *)
VerificationTest[
    QECCode["Concatenated"[QECCode[{"-YY"}], QECCode[{"ZZ"}]]]["Generators"],
    {"ZZII", "IIZZ", "-XYXY"},
    TestID -> "QEC-Concatenate-signs"
]

(* What is left after a removal, with the identity put back on the removed qubit, is in
   the stabilizer of the first code, sign included. *)
VerificationTest[
    With[{code = QECCode[{"-XZZXI", "IXZZX", "-XIXZZ", "ZXIXZ"}]},
        Table[
            With[{gens = QECCode["QubitRemoved"[code, q]]["Generators"]},
                {Length[gens], AllTrue[gens, Function[g, With[{body = StringDelete[g, "-"]},
                    code["StabilizerMemberQ", If[body === g, "", "-"] <> StringInsert[body, "I", q]]]]]}],
            {q, 5}]
    ],
    ConstantArray[{2, True}, 5],
    TestID -> "QEC-Remove-signs"
]

(* The stabilizer of Shor's code has elements of weight two, below its distance 3, and
   removing a qubit then leaves a code of distance one, not two. *)
VerificationTest[
    {QECCode["ShorCode"]["Parameters"], QECCode["QubitRemoved"[QECCode["ShorCode"], 1]]["Parameters"]},
    {{9, 1, 3}, {8, 2, 1}},
    TestID -> "QEC-Remove-distance-with-light-stabilizers"
]

VerificationTest[
    FailureQ /@ {QECCode["QubitRemoved"[QECCode["5QubitCode"], 0]], QECCode["QubitRemoved"[QECCode["5QubitCode"], 6]]},
    {True, True},
    {QECCode::noqubit, QECCode::noqubit},
    TestID -> "QEC-Remove-refuses-a-qubit-the-code-does-not-have"
]

VerificationTest[
    First /@ {QECCode["Concatenated"[QECCode["5QubitCode"]]], QECCode["QubitRemoved"["5QubitCode"]], QECCode["Pasted", QECCode["5QubitCode"], 1]},
    {"InvalidArguments", "InvalidArguments", "InvalidArguments"},
    {QECCode::invalidArgs, QECCode::invalidArgs, QECCode::oldform},
    TestID -> "QEC-Constructions-refuse-other-arguments"
]


(* ---- the order of the gates in a check ---- *)

(* A check taken over unchanged keeps the order of its gates, on the qubits it now has: beside another
   code, in the inner blocks of a concatenated code, pasted alone, and after a qubit that it does not
   contain is removed.  A check of a code without an order has its qubits in increasing order. *)
VerificationTest[
    With[{s = QECCode["Surface"[3]], o = QECCode["Surface"[3]]["CheckOrder"]},
        {QuantumTensorProduct[s, QECCode["SteaneCode"]]["CheckOrder"] === Join[o, QECCode["SteaneCode"]["CheckOrder"] + 9],
         QuantumTensorProduct[QECCode["SteaneCode"], s]["CheckOrder"] === Join[QECCode["SteaneCode"]["CheckOrder"], o + 7],
         QECCode["Concatenated"[QECCode["BitFlipCode"], s]]["CheckOrder"][[;; 24]] === Join[o, o + 9, o + 18],
         QECCode["Pasted"[s, QECCode[{"XX", "ZZ"}], 7, 1]]["CheckOrder"][[;; 8]] === Append[o[[;; 7]], {10, 11}],
         QECCode["QubitRemoved"[s, 1]]["CheckOrder"]}],
    {True, True, True, True, {{1, 2}, {4, 5, 7, 8}, {6, 7}, {1, 4, 2, 5}, {3, 6, 4, 7}, {5, 8}}},
    TestID -> "QEC-Constructions-a-check-keeps-the-order-of-its-gates"
]
