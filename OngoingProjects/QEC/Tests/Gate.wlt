(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Gate.wlt

   What a gate does to Paulis.  The package has one table for each gate, calculated from
   the framework's matrix, and carries errors, stabilizers and observables with it.  Here
   the matrices are written out, and every answer is compared with the product of matrices
   U P U^dagger or U^dagger P U, sign included.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

gtScope = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> #] &;

(* V is the square root of X whose matrix has 1 + i on the diagonal *)
gtMatrices = <|
    "I" -> {{1, 0}, {0, 1}}, "X" -> {{0, 1}, {1, 0}}, "Y" -> {{0, -I}, {I, 0}}, "Z" -> {{1, 0}, {0, -1}},
    "H" -> {{1, 1}, {1, -1}} / Sqrt[2], "S" -> {{1, 0}, {0, I}}, "Sdg" -> {{1, 0}, {0, -I}},
    "V" -> {{1 + I, 1 - I}, {1 - I, 1 + I}} / 2, "Vdg" -> {{1 - I, 1 + I}, {1 + I, 1 - I}} / 2,
    "CNOT" -> {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}}, "CZ" -> DiagonalMatrix[{1, 1, 1, -1}],
    "SWAP" -> {{1, 0, 0, 0}, {0, 0, 1, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}}|>;

(* i^e E(x, z), with E = X, Y or Z on a qubit that has an x bit, both bits or a z bit *)
gtPauli[row_] := With[{n = (Length[row] - 1) / 2},
    I^Last[row] Fold[KroneckerProduct, {{1}}, Table[PauliMatrix[{row[[q]], row[[n + q]]} /. {{0, 0} -> 0, {1, 0} -> 1, {1, 1} -> 2, {0, 1} -> 3}], {q, n}]]]

(* a gate on two qubits, or one on a pair of qubits of two *)
gtUnitary[{g_, 1}] := KroneckerProduct[gtMatrices[g], IdentityMatrix[2]]
gtUnitary[{g_, 2}] := KroneckerProduct[IdentityMatrix[2], gtMatrices[g]]
gtUnitary[{g_, 1, 2}] := gtMatrices[g]
gtUnitary[{g_, 2, 1}] := gtMatrices["SWAP"] . gtMatrices[g] . gtMatrices["SWAP"]

gtGates = Join[Tuples[{{"I", "X", "Y", "Z", "H", "S", "Sdg", "V", "Vdg"}, {1, 2}}], Flatten /@ Tuples[{{"CNOT", "CZ", "SWAP"}, {{1, 2}, {2, 1}}}]];
gtRows = Append[#, 0] & /@ Tuples[{0, 1}, 4];
gtEqualQ[a_, b_] := Simplify[a - b] === ConstantArray[0, Dimensions[a]]


(* ---- one gate ---- *)

(* the package's matrices are the framework's, so this pins the convention every sign is read in *)
VerificationTest[
    Select[Keys[gtMatrices], ! gtEqualQ[gtScope["gateMatrix"][#], gtMatrices[#]] &],
    {},
    TestID -> "QEC-Gate-matrices"
]

(* U P U^dagger for all sixteen Paulis of two qubits, with the sign *)
VerificationTest[
    Select[gtGates, Function[g, With[{u = gtUnitary[g]},
        ! And @@ MapThread[gtEqualQ[gtPauli[#2], u . gtPauli[#1] . ConjugateTranspose[u]] &, {gtRows, gtScope["carryPaulis"][gtRows, {g}]}]]]],
    {},
    TestID -> "QEC-Gate-forward-with-signs"
]

(* U^dagger P U, the direction of an observable: S and its inverse differ only in this *)
VerificationTest[
    Select[gtGates, Function[g, With[{u = gtUnitary[g]},
        ! And @@ MapThread[gtEqualQ[gtPauli[#2], ConjugateTranspose[u] . gtPauli[#1] . u] &, {gtRows, gtScope["carryPaulisBack"][gtRows, {g}]}]]]],
    {},
    TestID -> "QEC-Gate-backward-with-signs"
]

(* the rule without signs is the same rule *)
VerificationTest[
    Select[gtGates, Transpose[gtScope["carryBits"][Transpose[gtRows[[All, ;; 4]]], #, "Rows"]] =!= gtScope["carryPaulis"][gtRows, {#}][[All, ;; 4]] &],
    {},
    TestID -> "QEC-Gate-rule-without-signs"
]

(* What a fault flips.  An error E before a gate flips the parity of an observable Q after it when
   U E U^dagger anticommutes with Q.  The observables are X and Z of each qubit. *)
VerificationTest[
    Select[gtGates, Function[g, With[{u = gtUnitary[g], paulis = gtPauli /@ gtRows[[{9, 5, 3, 2}]]},
        gtScope["carryBits"][Table[Boole[! gtEqualQ[e . q, q . e]], {e, paulis}, {q, paulis}], g, "Parities"] =!=
            Table[With[{moved = u . e . ConjugateTranspose[u]}, Boole[! gtEqualQ[moved . q, q . moved]]], {e, paulis}, {q, paulis}]]]],
    {},
    TestID -> "QEC-Gate-what-a-fault-flips"
]


(* ---- circuits ---- *)

(* three signed Paulis through twelve gates on two qubits, forward, back, and there and back *)
gtCircuits = BlockRandom[RandomChoice[gtGates, {12, 12}], RandomSeeding -> 4];
gtSigned = {{1, 0, 1, 1, 2}, {0, 1, 1, 0, 0}, {1, 1, 0, 1, 3}};

VerificationTest[
    AllTrue[gtCircuits, Function[gates, With[{u = Dot @@ Reverse[gtUnitary /@ gates], there = gtScope["carryPaulis"][gtSigned, gates], back = gtScope["carryPaulisBack"][gtSigned, gates]},
        AllTrue[Transpose[{gtSigned, there, back}], gtEqualQ[gtPauli[#[[2]]], u . gtPauli[#[[1]]] . ConjugateTranspose[u]] && gtEqualQ[gtPauli[#[[3]]], ConjugateTranspose[u] . gtPauli[#[[1]]] . u] &] &&
            gtScope["carryPaulisBack"][there, gates] === gtSigned]]],
    True,
    TestID -> "QEC-Gate-circuits-against-matrices"
]

(* a gate on many qubits at once is the same gate on each of them in turn *)
VerificationTest[
    With[{rows = BlockRandom[Join[RandomInteger[1, {10, 12}], RandomInteger[3, {10, 1}], 2], RandomSeeding -> 5], carry = gtScope["carryPaulis"]},
        {carry[rows, {{"S", Range[6]}, {"H", Range[6]}}] === carry[rows, Join[Table[{"S", q}, {q, 6}], Table[{"H", q}, {q, 6}]]],
         carry[rows, {{"CNOT", {1, 2, 3}, {4, 5, 6}}}] === carry[rows, Table[{"CNOT", q, q + 3}, {q, 3}]]}],
    {True, True},
    TestID -> "QEC-Gate-many-qubits-at-once"
]

(* T takes X to (X + Y)/Sqrt[2], and an unknown name says nothing about Paulis: both are refused *)
VerificationTest[
    FailureQ[gtScope["framePropagate"][{{"H", 1}, {#, 1}}, 1, {}]] & /@ {"T", "NoSuchGate"},
    {True, True},
    {QECDetectorModel::nonclifford, QECDetectorModel::nonclifford},
    TestID -> "QEC-Gate-only-Clifford-gates-carry-Paulis"
]


(* ---- the signs of an encoder ---- *)

(* The encoder is right when the state it makes has the value +1 for every generator and every logical
   Z.  The framework's stabilizer simulation says so, for codes with minus signs too. *)
VerificationTest[
    Select[
        {"5QubitCode", "SteaneCode", "ShorCode", "Surface"[3], {"-XZZXI", "IXZZX", "-XIXZZ", "ZXIXZ"}, {"-YYYY", "ZZZZ"}, {"-XX", "-ZZ"}},
        ! QECCode[#]["EncodingCircuitValidQ"] &],
    {},
    TestID -> "QEC-Gate-encoder-signs-against-the-stabilizer-simulation"
]

(* a circuit that leaves no definite value of a generator is not an encoder *)
VerificationTest[
    FailureQ[gtScope["signFixup"][First[QECCode[{"XX", "ZZ"}]], {"H" -> 1}]],
    True,
    {QECCode::encoder},
    TestID -> "QEC-Gate-a-circuit-that-does-not-encode-is-refused"
]
