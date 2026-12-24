(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECRegister]

PackageScope[registerIndex]
PackageScope[registerLift]
PackageScope[registerLabelMatrix]
PackageScope[registerData]
PackageScope[blockQubits]
PackageScope[blockPauli]
PackageScope[blockCode]
PackageScope[blockLogicals]


(* ============================================================================ *)
(* Several blocks of one code, and gates between them.                          *)
(*                                                                              *)
(* Everything up to here lives on a single block: QECCode is n physical qubits  *)
(* carrying k logical ones, and a circuit numbers its qubits 1..n with ancillas *)
(* after.  That is enough for a memory experiment, which is why the p^2 of the  *)
(* previous file could be measured without this one.  It is not enough for      *)
(* anything that computes.                                                      *)
(*                                                                              *)
(* A logical qubit is a BLOCK.  A logical two-qubit gate is therefore a gate    *)
(* between two blocks, and Got26 Theorem 13.2 needs 2m blocks for a gate        *)
(* touching m of them, so blocks have to be addressable before chapter 13 can   *)
(* start.  ErrorCorrection.wl already used a second block by hand, for its      *)
(* ancilla; this file is that idea made general.                                *)
(*                                                                              *)
(* THE LAYOUT is the obvious one and is fixed here so that nothing has to guess *)
(* it: block b owns qubits (b-1)n+1 .. bn, in order.  A single-block register   *)
(* is then the identity on everything, which is the regression test that keeps  *)
(* the rest of the package honest.                                              *)
(*                                                                              *)
(* THE LABEL MATRIX IS BLOCK DIAGONAL, and its layout needs care.  A code's     *)
(* label matrix has its X and Z halves EXCHANGED, so that a plain matrix        *)
(* product computes symplectic products (ErrorRate.wl).  Lifting a block's rows *)
(* into a register therefore scatters each row into two windows, one in each    *)
(* half of the register's columns, not into one contiguous run.  Getting that   *)
(* wrong gives a matrix that still has the right shape and quietly reports the  *)
(* wrong syndromes.                                                             *)
(*                                                                              *)
(* THE TRANSVERSAL CNOT is the one two-block gate this file builds, and it is   *)
(* the one the rest of the roadmap needs: for a CSS code, a CNOT applied qubit  *)
(* by qubit between two blocks is the LOGICAL CNOT.  Steane EC already rests on *)
(* that (sec. 12.3.1) and this file is where the claim is finally checked       *)
(* rather than cited, by conjugating the logical operators through the gate and *)
(* reading the images off:                                                      *)
(*                                                                              *)
(*     Xbar_c -> Xbar_c Xbar_t      Zbar_c -> Zbar_c                            *)
(*     Xbar_t -> Xbar_t             Zbar_t -> Zbar_c Zbar_t                     *)
(*                                                                              *)
(* which is the action of a CNOT on the logical pair.  Note it is CSS-only, and *)
(* for the same reason Steane EC is: on a non-CSS code the transversal CNOT     *)
(* does not preserve the stabilizer group, so it is not a logical operation at  *)
(* all.  "LogicalAction" reports what the gate actually does, so a code for     *)
(* which it is not the CNOT says so instead of being assumed into one.          *)
(*                                                                              *)
(* References: Got26 sec. 11.2 (transversal gates and CSS codes), sec. 12.3.1   *)
(* (Steane EC, which is the first consumer), Theorem 13.2 and sec. 13.2 (gate   *)
(* teleportation, which is why blocks must be addressable at all).              *)
(* ============================================================================ *)

QECRegister::oldform = "Gates are written as for QuantumCircuitOperator, gate -> qubits: `1`, not `2`.";
QECRegister::usage = "QECRegister[code, b] represents b blocks of a code laid out in order, so that block j owns qubits (j-1)n+1 through jn.\nreg[prop] gives a property; reg[\"Properties\"] lists them.\nreg[\"TransversalCNOT\", c, t] gives the instructions of a transversal CNOT from block c to block t, and reg[\"LogicalAction\", c, t] what it does to the logical operators, or Missing[\"NotTransversal\"] when it does not preserve the code space.";

QECRegister::blocks = "The number of blocks must be a positive integer; got `1`.";
QECRegister::block = "`1` is not a block of this register; it has `2`.";
QECRegister::same = "A transversal CNOT needs two different blocks; got `1` twice.";


(* ---- the layout ---- *)

(* Block b, local qubit q, in register numbering.  One line, stated once, so that
   no consumer has to reconstruct it. *)
registerIndex[n_Integer, b_Integer, q_Integer] := (b - 1) n + q

blockQubits[n_Integer, b_Integer] := registerIndex[n, b, 1] - 1 + Range[n]

(* A single-block instruction list, moved into block b.  Op names and arity are
   untouched; only the qubit slots move. *)
registerLift[instr_List, n_Integer, b_Integer] := Replace[instr, {
    {op_String, q_Integer} :> {op, registerIndex[n, b, q]},
    {op_String, x_Integer, y_Integer} :> {op, registerIndex[n, b, x], registerIndex[n, b, y]}
}, {1}]

acceptEitherSpelling[registerLift];


(* ---- several blocks as one code ---- *)

(* A Pauli on the n qubits of one block, sign included, as a Pauli on the whole register:
   the identity on every other block. *)
blockPauli[row_List, n_Integer, b_Integer, blocks_Integer] := embedPauli[row, (b - 1) n, (blocks - b) n]

(* The rows placed in block 1, then in block 2, and so on. *)
onEveryBlock[rows_List, n_Integer, blocks_Integer] := Catenate @ Table[blockPauli[#, n, b, blocks] & /@ rows, {b, blocks}]

(* The stabilizer of several blocks is the direct sum.  Built as an ordinary code
   association, it lets the code's own functions answer for the register, signs and all. *)
blockCode[a_Association, 1] := a
blockCode[a_Association, blocks_Integer] := qecMemoKey[blockCode[a, blocks]] = With[
    {rows = onEveryBlock[codeVectors[a], a["Qubits"], blocks]},
    <|"CheckMatrix" -> symplecticPart /@ rows, "Phases" -> phasePart /@ rows, "Qubits" -> blocks a["Qubits"]|>
]

(* The logical operators of the blocks, block by block rather than from the standard form
   of the whole: a gate between blocks is read by what it does to THIS block's logical
   qubit and THAT block's. *)
blockLogicals[a_Association, 1] := codeLogicalVectors[a]
blockLogicals[a_Association, blocks_Integer] := qecMemoKey[blockLogicals[a, blocks]] =
    onEveryBlock[#, a["Qubits"], blocks] & /@ codeLogicalVectors[a]

(* The label matrix keeps the checks and the logical operators of a block together.  Its
   rows have their halves exchanged, which places them the same way. *)
registerLabelMatrix[a_Association, blocks_Integer] := qecMemoKey[registerLabelMatrix[a, blocks]] =
    symplecticPart /@ onEveryBlock[Append[#, 0] & /@ codeLabelMatrix[a], a["Qubits"], blocks]


(* ---- construction ---- *)

QECRegister[code_QECCode] := QECRegister[code, 1]

QECRegister[code_QECCode, blocks_Integer ? Positive] := QECRegister[<|"Code" -> First[code], "Blocks" -> blocks|>]

QECRegister[code_QECCode, blocks_] := qecMessageFailure[QECRegister::blocks, blocks]


(* ---- properties ---- *)

$registerProperties = {
    "Code", "Blocks", "BlockQubits", "Qubits", "StabilizerCount", "LogicalQubits",
    "BlockRange", "Index", "Lift", "LabelMatrix", "LogicalVectors", "Generators",
    "TransversalCNOT", "LogicalAction", "CSSQ", "Properties"
};

registerData[QECRegister[a_Association]] := a

QECRegister[_Association]["Properties"] := $registerProperties

QECRegister[a_Association]["Blocks"] := a["Blocks"]
QECRegister[a_Association]["Code"] := QECCode[a["Code"]]
QECRegister[a_Association]["BlockQubits"] := a["Code"]["Qubits"]
QECRegister[a_Association]["Qubits"] := a["Blocks"] a["Code"]["Qubits"]
QECRegister[a_Association]["CSSQ"] := codeCSSQ[a["Code"]]
QECRegister[a_Association]["StabilizerCount"] := a["Blocks"] codeStabilizerCount[a["Code"]]
QECRegister[a_Association]["LogicalQubits"] := a["Blocks"] codeLogicalQubits[a["Code"]]

QECRegister[a_Association]["LabelMatrix"] := registerLabelMatrix[a["Code"], a["Blocks"]]
QECRegister[a_Association]["LogicalVectors"] := blockLogicals[a["Code"], a["Blocks"]]

(* Every block's generators, as register-wide Pauli strings, each with the sign it has
   in the code: -ZZ and ZZ fix different states. *)
QECRegister[a_Association]["Generators"] := pauliString /@ codeVectors[blockCode[a["Code"], a["Blocks"]]]

QECRegister[a_Association]["BlockRange", b_Integer] /; 1 <= b <= a["Blocks"] :=
    blockQubits[a["Code"]["Qubits"], b]

QECRegister[a_Association]["BlockRange", b_Integer] := qecMessageFailure[QECRegister::block, b, a["Blocks"]]

QECRegister[a_Association]["Index", b_Integer, q_Integer] :=
    registerIndex[a["Code"]["Qubits"], b, q]

(* Gates are spelled as for QuantumCircuitOperator, gate -> qubits, going in and coming
   out; the old tuple spelling is refused with the new one shown. *)
QECRegister[a_Association]["Lift", instr_List, b_Integer] /; AnyTrue[instr, oldInstructionQ] := With[
    {first = First[Select[instr, oldInstructionQ]]},
    qecFailure["InvalidArguments", QECRegister::oldform, instructionRule[instructionTuple[first]], first]
]
QECRegister[a_Association]["Lift", instr_List, b_Integer] :=
    instructionRules[registerLift[instructionTuples[instr], a["Code"]["Qubits"], b]]

QECRegister[a_Association]["TransversalCNOT", c_Integer, t_Integer] := Which[
    ! (1 <= c <= a["Blocks"]), qecMessageFailure[QECRegister::block, c, a["Blocks"]],
    ! (1 <= t <= a["Blocks"]), qecMessageFailure[QECRegister::block, t, a["Blocks"]],
    c === t, qecMessageFailure[QECRegister::same, c],
    True, instructionRules[transversalInstructions["CNOT", a["Code"]["Qubits"], {c, t}]]
]

(* The claim, checked rather than cited: conjugate each block's logical operators
   through the transversal CNOT and report the images.  For a CSS code these come
   back as the CNOT action on the logical pair; for a code where they do not, this
   says so, which is the point of computing it.  A CNOT that takes the blocks out of the
   code space has no logical action.  Signs count: the CNOT sends -ZZ on the target block
   to -ZZ on both blocks, while the code there has (-ZZ)(-ZZ) = +ZZ on both. *)
QECRegister[a_Association]["LogicalAction", c_Integer, t_Integer] := Replace[
    QECRegister[a]["TransversalCNOT", c, t],
    _List :> If[ transversalValidQ[a["Code"], "CNOT", 2],
        registerLogicalAction[a, c, t],
        Missing["NotTransversal"]
    ]
]

(* Three iterators over a body that is a single Rule, so the Table is three levels
   deep and Flatten takes it to a flat list of rules.  Flatten on an Association is
   an error, not a no-op, which is how this was caught. *)
registerLogicalAction[a_Association, c_Integer, t_Integer] := With[
    {n = a["Code"]["Qubits"], v = blockLogicals[a["Code"], a["Blocks"]], k = codeLogicalQubits[a["Code"]]},
    Association @ Flatten @ Table[
        {name, b, j} -> pauliString[transversalConjugate["CNOT", v[name][[(b - 1) k + j]], n, {c, t}]],
        {name, {"X", "Z"}}, {b, {c, t}}, {j, k}
    ]
]


(* ---- formatting ---- *)

QECRegister /: MakeBoxes[
    obj : QECRegister[a_Association] /; KeyExistsQ[a, "Blocks"],
    form : (StandardForm | TraditionalForm)
] := BoxForm`ArrangeSummaryBox[
    QECRegister,
    obj,
    None,
    {
        BoxForm`SummaryItem[{"Blocks: ", a["Blocks"]}],
        BoxForm`SummaryItem[{"Qubits: ", a["Blocks"] a["Code"]["Qubits"]}],
        BoxForm`SummaryItem[{"Logical qubits: ", a["Blocks"] codeLogicalQubits[a["Code"]]}]
    },
    {
        BoxForm`SummaryItem[{"Code: ", QECCode[a["Code"]]["Parameters"]}],
        BoxForm`SummaryItem[{"CSS: ", codeCSSQ[a["Code"]]}]
    },
    form,
    "Interpretable" -> False
]
