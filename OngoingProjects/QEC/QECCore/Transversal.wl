(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[transversalMatrix]
PackageScope[transversalAction]
PackageScope[transversalConjugate]
PackageScope[transversalStabilizerImages]
PackageScope[transversalDecompose]
PackageScope[transversalLogicalAction]
PackageScope[transversalInstructions]
PackageScope[transversalGateNames]
PackageScope[transversalGeneratorImages]
PackageScope[transversalName]
PackageScope[transversalValidQ]
PackageScope[transversalCliffordWords]
PackageScope[transversalScan]
PackageScope[buildTransversalGate]
PackageScope[$transversalOneQubitGates]
PackageScope[$transversalTwoQubitGates]


(* ============================================================================ *)
(* Transversal gates: which Cliffords a code performs by acting qubit by qubit. *)
(*                                                                              *)
(* Got26 sec. 11.2: the transversal gates of a stabilizer code are the          *)
(* symmetries of its stabilizer.  U applied to every qubit separately is a      *)
(* valid gate gadget exactly when it maps the stabilizer group to itself; what  *)
(* it then does to the logical operators is the logical gate it performs.  Both *)
(* halves of that sentence are computed here rather than asserted.              *)
(*                                                                              *)
(* WHY THIS FILE NEEDS PHASES, AND THE FRAME PROPAGATOR WILL NOT DO.  Every     *)
(* conjugation up to now went through framePropagate, which drops signs -- fine *)
(* for Register.wl's question, "is this the logical CNOT", because the CNOT     *)
(* action has no signs in it.  It is not fine here.  The whole point of         *)
(* sec. 11.3 is a sign: on the 7-qubit code the transversal S sends             *)
(*                                                                              *)
(*     Xbar = X^7 -> Y^7    and    Y^7 = i^7 X^7 Z^7 = -i Xbar Zbar = -Ybar     *)
(*                                                                              *)
(* (eq. 11.22), so the transversal S performs the logical S^dagger, NOT the     *)
(* logical S.  A sign-blind conjugation reports "S" here and is wrong.  Hence   *)
(* the Z4 phase of Pauli.wl is carried all the way through, and membership is   *)
(* asked of codeStabilizerElement, which knows a generator's true phase, rather *)
(* than of gf2MemberQ, which only knows its symplectic part: U S U^dagger must  *)
(* land on +1 eigenoperators, not on their negatives.                           *)
(*                                                                              *)
(* THE ACTION TABLES ARE DERIVED, NOT TYPED IN.  A hand-written table of        *)
(* H: X -> Z, S: X -> Y, S: Y -> -X is exactly the kind of thing that acquires  *)
(* a wrong sign and then reports a plausible answer forever.  So the tables are *)
(* computed once from the gate's own matrix -- the engine's matrix, checked      *)
(* against it in the tests -- by conjugating each Pauli and reading the          *)
(* coefficient off a trace.  Adding a gate is adding a matrix.                   *)
(*                                                                              *)
(* WHAT COMES OUT, for the 7-qubit code (sec. 11.3, and the reason the chapter  *)
(* singles this code out):                                                      *)
(*                                                                              *)
(*     transversal H     -> logical H                                           *)
(*     transversal S     -> logical S^dagger      (the sign above)              *)
(*     transversal CNOT  -> logical CNOT          (eq. 11.23-11.26)             *)
(*                                                                              *)
(* and H, S and CNOT generate the Clifford group, so the whole logical Clifford *)
(* group is available transversally.  The pattern behind the S is the book's    *)
(* own remark: the transversal U gives the logical U*, the complex conjugate,   *)
(* which is checked here as a test rather than repeated as a slogan.            *)
(*                                                                              *)
(* AND THE CONTRAST, which is why the scan is worth having: on the 5-qubit code *)
(* neither H nor S nor the transversal CNOT preserves the stabilizer, but SH    *)
(* does -- the cyclic Clifford X -> Y -> Z -> X -- so the code is not without   *)
(* transversal gates, it has a different one.  Asking a code which Cliffords it *)
(* admits (code["TransversalGate", All]) answers that in one call.              *)
(*                                                                              *)
(* References: Got26 sec. 11.2 (transversal gates as stabilizer symmetries),    *)
(* sec. 11.3 (the 7-qubit code, eq. 11.18-11.26), sec. 11.4 (transversal CNOT   *)
(* and CSS codes), sec. 12.3.1 (Steane EC, the first consumer of the CNOT).     *)
(* ============================================================================ *)

QECCircuit::transversal = "`1` is not a transversal gate specification. Use one of `2`, a list of them, or one of the two-block gates `3`.";
QECCircuit::blockcount = "The number of blocks must be Automatic or an integer no smaller than `1`, the last block the gate acts on; got `2`.";
QECCircuit::blocks = "The gate `1` acts on `2` different block(s), numbered from 1; got `3`.";
QECCircuit::phase = "The conjugate of a Pauli by `1` is not a Pauli times a fourth root of unity; the gate is not Clifford.";


$transversalOneQubitGates = {"I", "X", "Y", "Z", "H", "S", "Sdg", "V", "Vdg"};

$transversalTwoQubitGates = {"CNOT", "CZ", "SWAP"};

(* The engine's own matrices, READ FROM the engine rather than copied from it: the
   table this replaced was a literal transcription of Kernel/QuantumOperator, and a
   transcription is a second copy of a convention.  Now there is one.  V is Sqrt[X],
   so it sends Z to -Y; the two daggers are the engine's own "Dagger", which is also
   how the circuit bridge draws them (Gadget.wl).  The tests still compare the table
   against QuantumOperator[name], now as a check that the read did what it says. *)
$transversalGateMatrix = Join[
    AssociationMap[
        Normal[Wolfram`QuantumFramework`QuantumOperator[#]["MatrixRepresentation"]] &,
        {"I", "X", "Y", "Z", "H", "S", "V", "CNOT", "CZ", "SWAP"}
    ],
    Association[
        (# <> "dg") -> Normal[Wolfram`QuantumFramework`QuantumOperator[#]["Dagger"]["MatrixRepresentation"]] & /@ {"S", "V"}
    ]
];

$transversalRootPhase = <|1 -> 0, I -> 1, -1 -> 2, -I -> 3|>;


(* ---- the gate as a matrix ---- *)

transversalMatrix[gate_String] := Lookup[$transversalGateMatrix, gate, $Failed]

(* A list is a sequence in TIME order, so the matrices multiply the other way. *)
transversalMatrix[seq_List] := Fold[#2 . #1 &, IdentityMatrix[2], transversalMatrix /@ seq]

transversalQubits[gate_String] /; MemberQ[$transversalTwoQubitGates, gate] := 2
transversalQubits[_String] := 1
transversalQubits[_List] := 1


(* ---- the action on the Pauli group, computed from the matrix ---- *)

(* Every Pauli on nq qubits as a row without a sign, in a fixed order. *)
transversalPatterns[nq_Integer] := qecMemoKey[transversalPatterns[nq]] =
    Append[Flatten[Transpose[#]], 0] & /@ Tuples[Values[$pauliLetterXZ], nq]

(* U E U^dagger = i^c E' for a Clifford U.  E' is found by the only nonzero trace
   overlap and c by the coefficient, which must be a fourth root of unity -- if it
   is not, the matrix was not Clifford and saying so beats returning nonsense. *)
transversalAction[gate_, nq_Integer] := qecMemoKey[transversalAction[gate, nq]] = With[
    {u = transversalMatrix[gate], basis = transversalPatterns[nq]},
    {matrices = Normal[pauliRowMatrix[#]] & /@ basis},
    AssociationThread[Most /@ basis, pauliImage[u . # . ConjugateTranspose[u], basis, matrices, gate] & /@ matrices]
]

(* The one basis Pauli with a nonzero trace overlap, and its coefficient as a power
   of i; a coefficient that is not a fourth root of unity means the gate was not
   Clifford. *)
pauliImage[m_, basis_List, matrices_List, gate_] := Replace[
    FirstCase[
        Transpose[{basis, matrices}],
        {w_, e_} :> With[{c = Simplify[Tr[ConjugateTranspose[e] . m] / Length[e]]}, {w, c} /; ! PossibleZeroQ[c]],
        Missing["NotFound"],
        {1}
    ],
    {
        {w_, c_} /; KeyExistsQ[$transversalRootPhase, Simplify[c]] :> Append[Most[w], $transversalRootPhase[Simplify[c]]],
        _ :> qecMessageFailure[QECCircuit::phase, gate]
    }
]


(* ---- conjugation of a Pauli row by the transversal gate ---- *)

(* The gate acts on the given blocks of n qubits each, one block or a pair, inside a row
   that may hold more.  Factors on different qubits commute and are each Hermitian in the
   E(x, z) convention, so the image is read off qubit by qubit and the phases simply add. *)
transversalConjugate[gate_, row_List, n_Integer, blocks_List] := With[
    {halves = Partition[symplecticPart[row], n]},
    {acted = Join[blocks, Length[halves] / 2 + blocks]},
    {images = Transpose[transversalAction[gate, Length[blocks]] /@ Transpose[halves[[acted]]]]},
    Append[Catenate[ReplacePart[halves, Thread[acted -> Most[images]]]], Mod[phasePart[row] + Total[Last[images]], 4]]
]


(* ---- is it a gate gadget at all ---- *)

(* Image of every generator, and whether it is still a stabilizer WITH ITS SIGN:
   codeStabilizerMemberQ compares the true phase of the group element too.  An image
   equal to minus a generator preserves the group as a set of Paulis but not the code
   space, and is not a gate. *)
transversalStabilizerImages[a_Association, gate_, nq_Integer] := transversalStabilizerImages[a, gate, Range[nq], nq]

(* on the given blocks, in the order the gate takes them, of a register of so many blocks *)
transversalStabilizerImages[a_Association, gate_, blocks_List, count_Integer] := With[
    {code = blockCode[a, count]},
    stabilizerImage[code, #, transversalConjugate[gate, #, a["Qubits"], blocks]] & /@ codeVectors[code]
]

stabilizerImage[code_Association, gen_List, image_List] := <|
    "Generator" -> pauliString[gen],
    "Image" -> pauliString[image],
    "StabilizerQ" -> codeStabilizerMemberQ[code, image]
|>

transversalValidQ[a_Association, gate_, nq_Integer] :=
    AllTrue[transversalStabilizerImages[a, gate, nq], #["StabilizerQ"] &]


(* ---- what it does to the logical qubits ---- *)

(* A Pauli in N(S) is (a product of logical operators) times (a stabilizer element)
   times a sign.  The exponents come from commutation -- anticommuting with Zbar_j
   is exactly what an Xbar_j factor does -- and the sign is what is left once the
   logical part and the stabilizer part are divided out.  That sign is the answer
   in sec. 11.3, so it is returned, not discarded. *)
transversalDecompose[a_Association, v_Association, w_List] := With[
    {n = a["Qubits"], ex = symplecticProduct[w, #] & /@ v["Z"], ez = symplecticProduct[w, #] & /@ v["X"]},
    (* the logical factors w carries, and their product with the sign of their order *)
    {logical = MapAt[
        Mod[# + Total[ex ez], 4] &,
        Replace[Join[Pick[v["X"], ex, 1], Pick[v["Z"], ez, 1]], {{} :> pauliIdentity[n], factors_ :> Fold[pauliProduct, factors]}],
        -1
    ]},
    {elt = codeStabilizerElement[a, Append[Mod[symplecticPart[w] + symplecticPart[logical], 2], 0]]},
    If[ MissingQ[elt],
        Missing["NotInNormalizer"],
        Join[ex, ez, {Mod[Last[w] - Last[pauliProduct[logical, elt]], 4]}]
    ]
]

(* The logical action as a list of Pauli strings on the logical qubits: the images
   of Xbar_1..Xbar_k first, then of Zbar_1..Zbar_k. *)
transversalLogicalAction[a_Association, gate_, nq_Integer] := transversalLogicalAction[a, gate, Range[nq], nq]

transversalLogicalAction[a_Association, gate_, blocks_List, count_Integer] := With[
    {code = blockCode[a, count], logicals = blockLogicals[a, count]},
    Replace[
        transversalDecompose[code, logicals, transversalConjugate[gate, #, a["Qubits"], blocks]],
        r_List :> pauliString[r]
    ] & /@ Join[logicals["X"], logicals["Z"]]
]


(* ---- naming the logical gate ---- *)

(* The same action, computed on bare qubits: the images of X_j and Z_j identify a
   Clifford up to a global phase, which is all a gate gadget determines anyway. *)
transversalGeneratorImages[gate_, nq_Integer] := With[
    {t = transversalAction[gate, nq], z = gf2Zero[nq]},
    pauliString[t[#]] & /@ Join[
        Join[Normal @ UnitVector[nq, #], z] & /@ Range[nq],
        Join[z, Normal @ UnitVector[nq, #]] & /@ Range[nq]
    ]
]

(* One representative of each of the 24 one-qubit Cliffords, as a word in H and S,
   with the named gates preferred as labels: the naming table is built by looking
   up an action, so a gate that has a name gets it and the rest keep their word. *)
transversalCliffordWords[nq_Integer] := qecMemoKey[transversalCliffordWords[nq]] = DeleteDuplicatesBy[
    Join[{{}}, Catenate[Tuples[{"H", "S"}, #] & /@ Range[6]]],
    transversalGeneratorImages[#, nq] &
]

(* The naming table, images -> label.  The named gates go in LAST so that they win
   the key they share with a word: the transversal S of the 7-qubit code is to be
   reported as "Sdg", not as "SSS". *)
transversalGateNames[nq_Integer] := qecMemoKey[transversalGateNames[nq]] = Association[gateNameRules[nq]]

gateNameRules[1] := Join[
    transversalGeneratorImages[#, 1] -> wordLabel[#] & /@ transversalCliffordWords[1],
    transversalGeneratorImages[#, 1] -> # & /@ $transversalOneQubitGates
]
gateNameRules[2] := transversalGeneratorImages[#, 2] -> # & /@ $transversalTwoQubitGates
gateNameRules[_Integer] := {}

wordLabel[{}] := "I"
wordLabel[w_List] := StringJoin[w]

transversalName[action_List, nq_Integer] := Lookup[transversalGateNames[nq], Key[action], Missing["NotNamed"]]


(* ---- the circuit ---- *)

(* Qubit by qubit, which is the definition.  A sequence is gate-major, so its depth
   is the length of the sequence and not the number of qubits.  "I" emits nothing:
   an identity gate is not a fault location of its own, it is a wait, and waits are
   the noise model's business (Noise.wl), not this file's. *)
transversalInstructions[gate_, n_Integer] := transversalInstructions[gate, n, Range[transversalQubits[gate]]]

transversalInstructions["I", _Integer, _List] := {}

(* on the given blocks: one, or a control and a target *)
transversalInstructions[gate_String, n_Integer, blocks_List] := Thread[{gate, Sequence @@ (blockQubits[n, #] & /@ blocks)}]

transversalInstructions[seq_List, n_Integer, blocks_List] := Catenate[transversalInstructions[#, n, blocks] & /@ seq]


(* ---- construction ---- *)

transversalGateQ[gate_String] :=
    MemberQ[$transversalOneQubitGates, gate] || MemberQ[$transversalTwoQubitGates, gate]

transversalGateQ[seq_List] := AllTrue[seq, StringQ[#] && MemberQ[$transversalOneQubitGates, #] &]

transversalGateQ[_] := False

Options[buildTransversalGate] = {"Blocks" -> Automatic};

(* The record of QECCircuit[code, "TransversalGate"[gate]], or the refusal.  The gate is
   written as for QuantumCircuitOperator, with blocks in place of qubits: "H" acts on the
   first block and "CNOT" on the first two, "CNOT" -> {3, 1} from the third to the first.  The
   circuit has as many blocks as the last one acted on, or "Blocks" of them.  A
   dagger is spelled as the framework spells it, SuperDagger["S"]; the layer's own name for
   it is "Sdg". *)
buildTransversalGate[code_QECCode, spec_, opts : OptionsPattern[]] /; ! FreeQ[spec, _SuperDagger] :=
    buildTransversalGate[code, spec /. SuperDagger[g_String] :> internalOp[SuperDagger[g]], opts]
buildTransversalGate[code_QECCode, gate_ -> blocks_, opts : OptionsPattern[]] :=
    transversalRecord[First[code], gate, Flatten[{blocks}], OptionValue["Blocks"]]
buildTransversalGate[code_QECCode, gate_, opts : OptionsPattern[]] := transversalRecord[First[code], gate, Automatic, OptionValue["Blocks"]]

transversalRecord[_, gate_, _, _] /; ! transversalGateQ[gate] :=
    qecMessageFailure[QECCircuit::transversal, gate, $transversalOneQubitGates, $transversalTwoQubitGates]
transversalRecord[a_, gate_, Automatic, count_] := transversalRecord[a, gate, Range[transversalQubits[gate]], count]
transversalRecord[_, gate_, blocks_, _] /; ! (MatchQ[blocks, {__Integer ? Positive}] && DuplicateFreeQ[blocks] && Length[blocks] === transversalQubits[gate]) :=
    qecMessageFailure[QECCircuit::blocks, gate, transversalQubits[gate], blocks]
transversalRecord[a_, gate_, blocks_, Automatic] := transversalRecord[a, gate, blocks, Max[blocks]]
transversalRecord[_, _, blocks_, count_] /; ! (IntegerQ[count] && count >= Max[blocks]) :=
    qecMessageFailure[QECCircuit::blockcount, Max[blocks], count]
transversalRecord[a_, gate_, blocks_, count_] := <|
    "Code" -> a,
    "Gate" -> gate,
    "ActsOn" -> blocks,
    "Blocks" -> count,
    "Qubits" -> count a["Qubits"],
    "Instructions" -> transversalInstructions[gate, a["Qubits"], blocks]
|>

(* The scan: which one-qubit Cliffords are transversal on this code, and what each
   one does.  Twenty-four candidates, one representative per class. *)
transversalScan[a_Association] := Association[
    transversalName[transversalGeneratorImages[#, 1], 1] -> transversalLogicalAction[a, #, 1] & /@
        Select[transversalCliffordWords[1], transversalValidQ[a, #, 1] &]
]


(* ---- properties ---- *)

gadgetPropertyNames["TransversalGate"] = {
    "Gate", "Blocks", "LogicalQubits", "TransversalQ", "StabilizerImages", "LogicalAction", "LogicalGate", "LogicalOperatorImages"
};

gadgetProperty["TransversalGate", a_Association, "Gate"] := a["Gate"]
gadgetProperty["TransversalGate", a_Association, "Blocks"] := a["Blocks"]
gadgetProperty["TransversalGate", a_Association, "LogicalQubits"] := a["Blocks"] codeLogicalQubits[a["Code"]]
gadgetProperty["TransversalGate", a_Association, "TransversalQ"] := transversalGateValidQ[a]

transversalGateValidQ[a_Association] := transversalValidQ[a["Code"], a["Gate"], Length[a["ActsOn"]]]

gadgetProperty["TransversalGate", a_Association, "StabilizerImages"] := Dataset @ transversalStabilizerImages[
    a["Code"], a["Gate"], a["ActsOn"], a["Blocks"]
]

(* A gate that is not transversal has no logical action: the images are there to be looked
   at, but they are not a gate on the code space. *)
gadgetProperty["TransversalGate", a_Association, "LogicalAction" | "LogicalGate" | "LogicalOperatorImages"] /; ! transversalGateValidQ[a] :=
    Missing["NotTransversal"]

(* Reported as an association Xbar_j / Zbar_j -> image, which is how sec. 11.3
   writes it, the logical qubits counted block after block. *)
gadgetProperty["TransversalGate", a_Association, "LogicalAction"] := With[
    {action = transversalLogicalAction[a["Code"], a["Gate"], a["ActsOn"], a["Blocks"]]},
    {k = Length[action] / 2},
    AssociationThread[Join[{"X", #} & /@ Range[k], {"Z", #} & /@ Range[k]], action]
]

(* the logical gate on the blocks acted on, in the order the gate takes them *)
gadgetProperty["TransversalGate", a_Association, "LogicalGate"] :=
    logicalGateName[transversalLogicalAction[a["Code"], a["Gate"], Length[a["ActsOn"]]]]

(* The physical images of the logical operators of the blocks the gate acts on:
   {"X", block, j} -> the image of Xbar_j of that block, on the qubits of all blocks. *)
gadgetProperty["TransversalGate", a_Association, "LogicalOperatorImages"] := With[
    {n = a["Code"]["Qubits"], k = codeLogicalQubits[a["Code"]], logicals = blockLogicals[a["Code"], a["Blocks"]]},
    Association @ Flatten @ Table[
        {name, b, j} -> pauliString[transversalConjugate[a["Gate"], logicals[name][[(b - 1) k + j]], n, a["ActsOn"]]],
        {name, {"X", "Z"}}, {b, a["ActsOn"]}, {j, k}
    ]
]

(* names exist for one and two logical qubits *)
logicalGateName[action_List] /; Length[action] <= 4 := transversalName[action, Length[action] / 2]
logicalGateName[_List] := Missing["NotNamed"]
