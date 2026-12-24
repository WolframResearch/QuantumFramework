(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Register.wlt

   Several blocks of one code, and the one gate between them.

   Everything before this file lives on a single block, which is enough for a
   memory experiment and not enough for anything that computes: a logical qubit
   is a BLOCK, so a logical two-qubit gate is a gate between two of them, and
   Got26 Theorem 13.2 needs 2m blocks for a gate touching m.

   The load-bearing test is QEC-Register-transversal-CNOT-is-the-logical-CNOT.
   Steane EC already rested on that claim (sec. 12.3.1) and this is where it is
   checked rather than cited, by conjugating the logical operators through the
   gate and reading the images off.  Its companion is the negative one: on a
   non-CSS code the same gate takes eight of the eight register generators out of
   the stabilizer group, so it is not a logical operation at all.  Both halves
   are needed -- preserving the group and acting as the CNOT are different
   claims, and a gate can do the second on the Z operators while failing the
   first.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

(* The row functions and helpers that Pauli strings and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliVector = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliVector"];
qecPauliString = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];
qecPauliProduct = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliProduct"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";

qecPropagate = Symbol[qecScope <> "framePropagate"];
qecTransversal = Symbol[qecScope <> "transversalConjugate"];

steane = QECCode["SteaneCode"];
five = QECCode["5QubitCode"];

qecBlockQubits = Symbol[qecScope <> "blockQubits"];
qecBlockCode = Symbol[qecScope <> "blockCode"];
qecBlockLogicals = Symbol[qecScope <> "blockLogicals"];

(* the CNOT applied qubit by qubit from the first block to the second, and the Pauli
   operators of the two blocks *)
cnot = steane["TransversalGate", "CNOT"];
cnot5 = five["TransversalGate", "CNOT"];
logicals = qecBlockLogicals[First[steane], 2];
logicals5 = qecBlockLogicals[First[five], 2];
qecGenerators[code_, blocks_] := QECCode[qecBlockCode[First[code], blocks]]["Generators"]

(* The image of a Pauli under a circuit, without its sign, by following it gate by gate as
   an error: a second route, independent of the gate matrices the package uses. *)
qecConjugate[instr_, nq_, row_] := Append[Flatten[qecPropagate[instr, nq,
    {0, #1, {#2, #3}} & @@@ DeleteCases[Transpose[{Range[nq], row[[1 ;; nq]], row[[nq + 1 ;; 2 nq]]}], {_, 0, 0}]]["Frame"]], 0]

(* The product of two Pauli strings, as a string. *)
qecProd[s1_, s2_] := qecPauliString[qecPauliProduct[s1, s2]]

(* Where a gate sends each generator of the two blocks. *)
qecImages[g_, code_] := qecPauliString[qecConjugate[g["Instructions"], g["Qubits"], qecPauliVector[#]]] & /@ qecGenerators[code, 2]


(* ============================================================================
   The layout
   ============================================================================ *)

(* Block b owns qubits (b-1)n+1 .. bn, stated once so nothing has to guess it. *)
VerificationTest[
    {qecBlockQubits[7, 1], qecBlockQubits[7, 2]},
    {Range[7], Range[8, 14]},
    TestID -> "QEC-Register-blocks-are-laid-out-in-order"
]

VerificationTest[
    With[{two = QECCode[qecBlockCode[First[steane], 2]]},
        {cnot["Blocks"], cnot["Qubits"], cnot["LogicalQubits"], two["Qubits"], Length[two["Generators"]], two["LogicalQubits"]}],
    {2, 14, 2, 14, 12, 2},
    TestID -> "QEC-Register-counts-scale-with-the-blocks"
]

(* One block has to be the identity on everything, which is what keeps the rest of
   the package unaffected by this file existing. *)
VerificationTest[
    {qecBlockCode[First[steane], 1] === First[steane], qecGenerators[steane, 1] === steane["Generators"],
     (qecPauliString /@ # &) /@ qecBlockLogicals[First[steane], 1] === steane["LogicalOperators"]},
    {True, True, True},
    TestID -> "QEC-Register-of-one-block-is-the-code-itself"
]

(* Each block's logical operators, as register-wide Paulis with identity elsewhere. *)
VerificationTest[
    Map[qecPauliString, logicals, {2}],
    <|"X" -> {"IIXIXXIIIIIIII", "IIIIIIIIIXIXXI"},
      "Z" -> {"IZIZIZIIIIIIII", "IIIIIIIIZIZIZI"}|>,
    TestID -> "QEC-Register-logical-operators-sit-inside-their-block"
]


(* ============================================================================
   The one gate between blocks
   ============================================================================ *)

(* Transversal by construction: qubit q of one block touches qubit q of the other
   and nothing else. *)
VerificationTest[
    cnot["Instructions"],
    Table["CNOT" -> {q, q + 7}, {q, 7}],
    TestID -> "QEC-Register-transversal-CNOT-is-qubit-by-qubit"
]

(* THE test.  Conjugating the logical operators through the gate gives the action
   of a CNOT on the logical pair, which is the claim Steane EC rests on. *)
VerificationTest[
    cnot["LogicalOperatorImages"],
    With[{
        x = qecPauliString /@ logicals["X"],
        z = qecPauliString /@ logicals["Z"]
    },
        <|{"X", 1, 1} -> qecProd[x[[1]], x[[2]]], {"X", 2, 1} -> x[[2]],
          {"Z", 1, 1} -> z[[1]],                  {"Z", 2, 1} -> qecProd[z[[1]], z[[2]]]|>
    ],
    TestID -> "QEC-Register-transversal-CNOT-is-the-logical-CNOT"
]

(* Acting correctly on the logical operators is only half of it: the gate also has
   to map the stabilizer group to itself, or it takes the state out of the code
   space and the logical action is beside the point. *)
VerificationTest[
    With[{group = QECCode[qecGenerators[steane, 2]]},
        Count[qecImages[cnot, steane], g_ /; ! group["StabilizerMemberQ", g]]
    ],
    0,
    TestID -> "QEC-Register-transversal-CNOT-preserves-the-code-space"
]

(* And the negative.  On a non-CSS code the same gate is not a logical operation:
   every one of the eight register generators leaves the group.  This is the same
   restriction Steane error correction enforces, seen at its source rather than at the
   gadget that inherits it. *)
VerificationTest[
    With[{group5 = QECCode[qecGenerators[five, 2]]},
        {five["CSSQ"], Count[qecImages[cnot5, five], g_ /; ! group5["StabilizerMemberQ", g]],
         Length[qecGenerators[five, 2]]}
    ],
    {False, 8, 8},
    TestID -> "QEC-Register-a-non-CSS-code-has-no-transversal-CNOT"
]

(* The Z half of the action still comes out right on a non-CSS code, which is why
   the group test is the one that decides.  Checking the logical action alone
   would have passed half the time and been wrong. *)
VerificationTest[
    With[{
        act = AssociationThread[{{"X", 1, 1}, {"X", 2, 1}, {"Z", 1, 1}, {"Z", 2, 1}},
            qecPauliString[qecConjugate[cnot5["Instructions"], cnot5["Qubits"], #]] & /@
                Catenate[Values[logicals5]]],
        x = qecPauliString /@ logicals5["X"],
        z = qecPauliString /@ logicals5["Z"]
    },
        {act[{"Z", 2, 1}] === qecProd[z[[1]], z[[2]]],
         act[{"X", 1, 1}] === qecProd[x[[1]], x[[2]]]}
    ],
    {True, False},
    TestID -> "QEC-Register-the-Z-half-alone-would-have-fooled-us"
]


(* ============================================================================
   Refusals
   ============================================================================ *)

(* A CNOT is between two different blocks, numbered from one, and the logical action is
   refused with it, by the same message and nothing after it. *)
VerificationTest[
    FailureQ[steane["TransversalGate", "CNOT" -> #]] & /@ {{2, 2}, {1, 2, 3}},
    {True, True},
    {QECCircuit::blocks, QECCircuit::blocks},
    TestID -> "QEC-Register-a-CNOT-needs-two-different-blocks"
]

VerificationTest[
    FailureQ[steane["LogicalAction", "CNOT" -> #]] & /@ {{2, 2}, {0, 1}},
    {True, True},
    {QECCircuit::blocks, QECCircuit::blocks},
    TestID -> "QEC-Register-logical-action-needs-two-different-blocks"
]


(* -ZZ and ZZ fix different states, so a block keeps the sign of its code; two copies of
   the code are then the two-block code, signs included. *)
VerificationTest[
    qecGenerators[QECCode[{"-ZZ"}], 2],
    {"-ZZII", "-IIZZ"},
    TestID -> "QEC-Register-generators-keep-signs"
]

VerificationTest[
    With[{code = QECCode[{"XZZXI", "-IXZZX", "XIXZZ", "-ZXIXZ"}]},
        QECCode[qecGenerators[code, 3]]["Signs"]],
    Join @@ ConstantArray[{1, -1, 1, -1}, 3],
    TestID -> "QEC-Register-signs-in-every-block"
]

(* The CNOT sends the generator -ZZ of the target block to -ZZ on both blocks, while the
   code there has (-ZZ)(-ZZ) = +ZZ on both.  So two blocks of a code with a sign -1 leave
   the code space, as two blocks of a non-CSS code do, and no logical action is reported;
   with every sign +1 it is the CNOT. *)
VerificationTest[
    Append[
        QECCode[#]["TransversalGate", "CNOT"]["LogicalOperatorImages"] & /@ {{"-ZZ"}, {"ZZI", "-IZZ"}, {"-XXI", "IXX"}},
        cnot5["LogicalOperatorImages"]],
    ConstantArray[Missing["NotTransversal"], 4],
    TestID -> "QEC-Register-no-logical-action-outside-the-code-space"
]

VerificationTest[
    QECCode[{"ZZ"}]["TransversalGate", "CNOT"]["LogicalOperatorImages"],
    <|{"X", 1, 1} -> "XXXX", {"X", 2, 1} -> "IIXX", {"Z", 1, 1} -> "IZII", {"Z", 2, 1} -> "IZIZ"|>,
    TestID -> "QEC-Register-logical-CNOT-when-the-signs-are-positive"
]


(* A CNOT between any two of three blocks, on every Pauli of the register: the sign too
   agrees with the matrices.  The block is one qubit, so the matrices are 8 x 8. *)
VerificationTest[
    With[{one = IdentityMatrix[2], up = {{1, 0}, {0, 0}}, down = {{0, 0}, {0, 1}}},
        {place = Function[{m, q}, KroneckerProduct @@ ReplacePart[{one, one, one}, q -> m]]},
        {gate = Function[{c, t}, place[up, c] + place[down, c] . place[PauliMatrix[1], t]],
         matrix = Symbol[qecScope <> "pauliRowMatrix"]},
        Table[
            AllTrue[
                Tuples[{{0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 1}, {0, 2}}],
                Normal[matrix[qecTransversal["CNOT", #, 1, pair]]] === Normal[gate @@ pair . matrix[#] . gate @@ pair] &
            ],
            {pair, Permutations[{1, 2, 3}, {2}]}
        ]
    ],
    ConstantArray[True, 6],
    TestID -> "QEC-Register-CNOT-between-any-two-blocks-with-signs"
]
