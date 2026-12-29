(* ::Package:: *)

(* ============================================================================
   Tests/QEC/ErrorCorrection.wlt

   Steane error correction (Got26 sec. 12.3), and the slot it fills in the
   fault-tolerant Pauli measurement of Measurement.wl.

   The load-bearing test is QEC-EC-additivity-one-fault-one-data-error, which is
   sec. 12.3.3's claim: the classical error is e + f + g, so correcting by it
   leaves f + g, and one ancilla fault can leave only one data error.  That is
   what makes Steane EC need no repetition, and it is why this gadget and not
   Shor EC fills the measurement's slot.

   Its companion is QEC-EC-preparation-is-where-fault-tolerance-is-missing.  The
   ancilla is prepared by the code's own non-fault-tolerant encoder, so a fault
   there does reach several data qubits.  Got26 says so plainly and defers the
   fix to chapter 13; the two tests together turn that from a caveat into a
   measured split.

   The ancilla states are checked against the engine, not asserted: |0_L> and
   |+_L> have to stabilise every generator and be +1 eigenstates of Z-bar and
   X-bar respectively.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";

qecFrame      = Symbol[qecScope <> "framePropagate"];
qecEngGates   = Symbol[qecScope <> "instructionEngineGates"];
qecEngInstr   = Symbol[qecScope <> "engineGateInstructions"];
qecApply      = Symbol[qecScope <> "applyGates"];
qecCodeData   = Symbol[qecScope <> "codeData"];
qecWires      = Symbol[qecScope <> "codeLogicalWires"];
qecZeroInstr  = Symbol[qecScope <> "codeEncodedZeroInstructions"];
qecPlusInstr  = Symbol[qecScope <> "codeEncodedPlusInstructions"];
qecOneQubit   = Symbol[qecScope <> "$circuitOneQubitOps"];
qecTwoQubit   = Symbol[qecScope <> "$circuitTwoQubitOps"];

steane = QECCode["SteaneCode"];
bitFlip = QECCode["BitFlipCode"];
five = QECCode["5QubitCode"];

ec = QECCircuit[steane, "SteaneCorrection"];

(* Run a preparation as an actual stabilizer state, to check what it prepares. *)
qecPrepared[instrs_, n_] := qecApply[PauliStabilizer[n], qecEngGates[instrs]]


(* ============================================================================
   The new instruction vocabulary
   ============================================================================ *)

(* The encoder speaks SWAP and Pauli gates, so the instruction language had to
   grow them.  SWAP exchanges both halves of the frame. *)
VerificationTest[
    qecFrame[{{"SWAP", 1, 2}}, 2, {{0, 1, {1, 0}}, {0, 2, {0, 1}}}]["Frame"],
    {{0, 1}, {1, 0}},
    TestID -> "QEC-EC-swap-exchanges-the-frame"
]

(* A deterministic Pauli conjugates every Pauli to itself up to a sign, and signs
   are dropped, so X and Z move no frame bit -- but they are still instructions,
   because a gate the noise model cannot see is a fault location silently lost. *)
VerificationTest[
    {qecFrame[{{"X", 1}, {"Z", 1}}, 1, {{0, 1, {1, 1}}}]["Frame"],
     MemberQ[qecOneQubit, "X"], MemberQ[qecOneQubit, "Z"],
     MemberQ[qecTwoQubit, "SWAP"]},
    {{{1}, {1}}, True, True, True},
    TestID -> "QEC-EC-pauli-gates-are-locations-but-not-frame-moves"
]

(* The two converters are inverses, which is what keeps the encoder and the
   instruction list from drifting apart. *)
VerificationTest[
    With[{instr = {{"H", 1}, {"CNOT", 1, 2}, {"CZ", 2, 3}, {"SWAP", 1, 3}, {"X", 2}, {"Z", 3}}},
        qecEngInstr[qecEngGates[instr], 0] === instr
    ],
    True,
    TestID -> "QEC-EC-engine-and-instruction-forms-round-trip"
]


(* ============================================================================
   The encoded ancilla states
   ============================================================================ *)

(* Derived, not assumed: the wire whose |+> input makes the encoded state a +1
   eigenstate of logical X.  It lands on the last k, which is the standard form's
   convention -- recorded here rather than relied on. *)
VerificationTest[
    {qecWires[qecCodeData[steane]], qecWires[qecCodeData[five]], qecWires[qecCodeData[bitFlip]]},
    {{7}, {5}, {3}},
    TestID -> "QEC-EC-logical-wires-are-the-last-k"
]

(* |0_L>: stabilised by every generator, and a +1 eigenstate of Z-bar. *)
VerificationTest[
    With[{s = qecPrepared[qecZeroInstr[qecCodeData[steane], 0], 7]},
        {AllTrue[steane["Generators"], s["Expectation", #] === 1 &],
         s["Expectation", First[steane["LogicalZ"]]]}
    ],
    {True, 1},
    TestID -> "QEC-EC-prepares-encoded-zero"
]

(* |+_L>: the same generators, and a +1 eigenstate of X-bar instead. *)
VerificationTest[
    With[{s = qecPrepared[qecPlusInstr[qecCodeData[steane], 0], 7]},
        {AllTrue[steane["Generators"], s["Expectation", #] === 1 &],
         s["Expectation", First[steane["LogicalX"]]]}
    ],
    {True, 1},
    TestID -> "QEC-EC-prepares-encoded-plus"
]


(* ============================================================================
   Shape
   ============================================================================ *)

(* Two halves, each an encoded block of n ancillas and n measurements. *)
VerificationTest[
    {ec["DataQubits"], ec["AncillaQubits"], ec["Qubits"], ec["Measurements"]},
    {7, Range[8, 14], 14, 14},
    TestID -> "QEC-EC-two-halves-on-one-reused-ancilla-block"
]

(* Bit-flip half: data is the control, so bit flips copy into the ancilla
   (fig. 12.8a).  Phase half: ancilla is the control and a transversal Hadamard
   precedes the readout (fig. 12.8b).

   Only the tail of each half is the interaction -- everything before it is the
   encoder, which has CNOTs and Hadamards of its own on the ancilla block.  Taking
   the last 2n and 3n instructions is how the two are told apart here; the gadget
   itself does it by region. *)
VerificationTest[
    {Take[ec["BitFlipInstructions"], -14],
     Take[ec["PhaseInstructions"], -21]},
    {Join[Table["CNOT" -> {q, q + 7}, {q, 7}], Table["Measurement" -> q + 7, {q, 7}]],
     Join[Table["CNOT" -> {q + 7, q}, {q, 7}], Table["H" -> q + 7, {q, 7}],
          Table["Measurement" -> q + 7, {q, 7}]]},
    TestID -> "QEC-EC-the-two-transversal-CNOTs-run-opposite-ways"
]

(* The data-ancilla interaction is one CNOT per position and nothing else. *)
VerificationTest[
    {ec["TransversalQ"], QECCircuit[bitFlip, "SteaneCorrection"]["TransversalQ"],
     QECCircuit[steane, "SteaneCorrection"[7], "Order" -> "PhaseFirst"]["TransversalQ"]},
    {True, True, True},
    TestID -> "QEC-EC-data-ancilla-interaction-is-transversal"
]

(* Section 12.3.3: no repetition at all, unlike Shor EC and unlike the cat
   measurement.  That is the property that makes this the right sub-gadget. *)
VerificationTest[
    ec["RepetitionsNeeded"],
    1,
    TestID -> "QEC-EC-needs-no-repetition"
]

(* The regions are a partition: every fault index is preparation or interaction,
   never both and never neither. *)
VerificationTest[
    With[{r = ec["Regions"]},
        {Sort[Join[r["Preparation"], r["Interaction"]]] === Range[0, ec["InstructionCount"]],
         Intersection[r["Preparation"], r["Interaction"]]}
    ],
    {True, {}},
    TestID -> "QEC-EC-regions-partition-the-gadget"
]


(* ============================================================================
   The property the gadget exists for, and the one it still lacks
   ============================================================================ *)

(* THE test.  Additivity: a single fault in the interaction leaves at most one
   data error, for either order and either CSS code. *)
VerificationTest[
    {ec["DataWeights"],
     QECCircuit[steane, "SteaneCorrection"[7], "Order" -> "PhaseFirst"]["DataWeights"],
     QECCircuit[bitFlip, "SteaneCorrection"]["DataWeights"]},
    {{0, 1}, {0, 1}, {0, 1}},
    TestID -> "QEC-EC-additivity-one-fault-one-data-error"
]

(* And its companion.  The ancilla preparation is the code's non-fault-tolerant
   encoder, so a fault there does reach several data qubits.  This is the open
   assumption, measured rather than caveated. *)
VerificationTest[
    {Max[ec["PreparationDataWeights"]], Max[QECCircuit[bitFlip, "SteaneCorrection"]["PreparationDataWeights"]]},
    {4, 3},
    TestID -> "QEC-EC-preparation-is-where-fault-tolerance-is-missing"
]

(* A fault of a two-qubit gate can act on both qubits.  In the encoder of the state |+> of the
   code with checks XIXII and ZIZII this leaves up to three errors, one more than any error on
   one qubit does. *)
VerificationTest[
    Union[QECCircuit[QECCode[{"XIXII", "ZIZII"}], "SteaneCorrection"]["PreparationDataWeights"]],
    {0, 1, 2, 3},
    TestID -> "QEC-EC-a-fault-acts-on-both-qubits-of-a-gate"
]

VerificationTest[
    Length[ec["OpenAssumptions"]] === 1 &&
        StringContainsQ[First[ec["OpenAssumptions"]], "not fault"],
    True,
    TestID -> "QEC-EC-names-its-open-assumption"
]


(* ============================================================================
   Filling the measurement gadget's slot
   ============================================================================ *)

(* Without the sub-gadget the measurement handles ancilla faults only; with it,
   Theorem 12.1's structure is complete. *)
VerificationTest[
    With[{
        m0 = QECCircuit[steane, "PauliMeasurement"[First[steane["LogicalZ"]]]],
        m1 = QECCircuit[steane, "PauliMeasurement"[First[steane["LogicalZ"]]], "ErrorCorrection" -> "Steane"]
    },
        {m0["MeasurementCorrectQ"], m1["MeasurementCorrectQ"],
         m0["Qubits"], m1["Qubits"], m1["DataWeights"]}
    ],
    {False, True, 11, 18, {0, 1}},
    TestID -> "QEC-EC-fills-the-measurement-slot"
]

(* The measurement inherits the sub-gadget's open assumption rather than hiding it
   behind that True. *)
VerificationTest[
    QECCircuit[steane, "PauliMeasurement"[First[steane["LogicalZ"]]], "ErrorCorrection" -> "Steane"]["OpenAssumptions"]
        === ec["OpenAssumptions"],
    True,
    TestID -> "QEC-EC-open-assumptions-are-inherited"
]


(* ============================================================================
   Refusals
   ============================================================================ *)

(* Steane EC runs on transversal CNOT being the logical CNOT, which is a CSS
   property.  The five-qubit code is not CSS and is refused rather than silently
   producing a gadget that does not measure what it claims. *)
VerificationTest[
    FailureQ[QECCircuit[five, "SteaneCorrection"]],
    True,
    {QECCircuit::steanecss},
    TestID -> "QEC-EC-needs-a-CSS-code"
]

VerificationTest[
    FailureQ[QECCircuit[five, "PauliMeasurement"["ZZZZZ"], "ErrorCorrection" -> "Steane"]],
    True,
    {QECCircuit::correctioncss},
    TestID -> "QEC-EC-the-measurement-refuses-a-non-CSS-code-too"
]

VerificationTest[
    FailureQ[QECCircuit[steane, "SteaneCorrection"[7], "Order" -> "Sideways"]],
    True,
    {QECCircuit::order},
    TestID -> "QEC-EC-order-must-name-a-half"
]

VerificationTest[
    MatchQ[ec["Nonsense"], _[_]["Nonsense"]],
    True,
    {QECCircuit::undefprop},
    TestID -> "QEC-EC-unknown-property-is-refused"
]

(* ---- the signs of the code, with no faults at all ----

   Pauli frames carry no signs, so these run the gadgets on stabilizer states.  Each code
   is one with some generators at -1; the last has all of them. *)
qecSteaneSigned[k_List] := QECCode[MapAt["-" <> # &, QECCode["SteaneCode"]["Generators"], List /@ k]];
qecSignedCodes = {QECCode[{"-ZZ"}], QECCode[{"-ZZI", "-IZZ"}], QECCode[{"-XXI", "IXX"}],
    qecSteaneSigned[{1}], qecSteaneSigned[{5}], qecSteaneSigned[Range[6]]};

(* The generators and the logical Z of the data block, padded to nq qubits, in the state
   the unitary part of a circuit leaves. *)
qecSignedValues[code_, instr_, nq_] := With[
    {state = Symbol[qecScope <> "applyGates"][PauliStabilizer[nq], Symbol[qecScope <> "instructionEngineGates"][instr]],
     zbar = Symbol[qecScope <> "pauliString"][First[Symbol[qecScope <> "codeLogicalVectors"][First[code]]["Z"]]]},
    state["Expectation", # <> StringRepeat["I", nq - code["Qubits"]]] & /@ Append[code["Generators"], zbar]
]

(* Both preparations of |0_L> leave every generator, sign included, and the logical Z at
   +1. *)
VerificationTest[
    Table[
        Union[qecSignedValues[code, Symbol[qecScope <> "encodedZeroPreparation"][First[code], mode, 0, code["Qubits"]], 2 code["Qubits"]]],
        {code, qecSignedCodes}, {mode, {"Verified", "Encoder"}}],
    ConstantArray[{{1}, {1}}, 6],
    TestID -> "QEC-SteaneEC-preparation-keeps-the-signs-of-the-code"
]

(* Error correction with no faults leaves an encoded state alone: its ancillas are in the
   code whose signs are all +1, whatever the signs of the data's code.  The bare encoder
   uses one ancilla block twice, reset in between; here the second half has its own, since
   the state is followed without measuring. *)
VerificationTest[
    Table[
        With[{a = First[code], n = code["Qubits"]},
            {pieces = Symbol[qecScope <> "steanePieces"][a, n, order, mode][[All, 2]]},
            {gadget = Catenate @ If[mode === "Encoder",
                Join[pieces[[;; 2]], Replace[pieces[[3 ;;]], q_Integer /; q > n :> q + n, {3}]],
                pieces]},
            Union[qecSignedValues[code,
                Join[qecZeroInstr[a, 0], gadget],
                If[mode === "Encoder", 3 n, 5 n]]]],
        {code, qecSignedCodes}, {mode, {"Verified", "Encoder"}}, {order, {"BitFlipFirst", "PhaseFirst"}}],
    ConstantArray[{1}, {6, 2, 2}],
    TestID -> "QEC-SteaneEC-correction-keeps-the-signs-of-the-code"
]


(* ---- a CSS code typed with other generators ---- *)

(* The gadget is built from the X checks and the Z checks of the group, so it is the same one. *)
VerificationTest[
    With[{typed = QECCode[{"IYYIIYY", "YIYIYIY", "IIIYYYY", "IZZIIZZ", "ZIZIZIZ", "IIIZZZZ"}], steane = QECCode["SteaneCode"]},
        {typed == steane, SameQ @@ (Lookup[First[QECCircuit[#, "SteaneCorrection", "Ancilla" -> "Verified"]], "Instructions"] & /@ {typed, steane}),
         QECCircuit[typed, "SteaneCorrection"]["MaxDataWeight"], QECCircuit[QECCode[{"YYYY", "ZZZZ"}], "SteaneCorrection"]["TransversalQ"]}],
    {True, True, 1, True},
    TestID -> "QEC-ErrorCorrection-other-generators-same-gadget"
]

(* YZY and XIX generate -ZZZ.  The ancilla of the phase half is the +1 state of XIX and ZZZ, so the CNOTs
   from it onto the data leave the data's ZZZ at -1: the state after them has every generator of the
   data's code at +1.  The state of data and ancilla is the framework's stabilizer state. *)
VerificationTest[
    With[{a = Wolfram`QuantumFramework`QEC`PackageScope`cssForm[First[QECCode[{"YZY", "XIX"}]]], unsigned = Wolfram`QuantumFramework`QEC`PackageScope`unsignedCode},
        {QECCode[a]["Generators"], QECCode[unsigned[a]]["Generators"],
         With[{joint = PauliStabilizer[QuantumTensorProduct[QECCode[a], QECCode[unsigned[a]]]["PauliStabilizer"]["Stabilizers"]]["ApplyCircuit", Table["CNOT" -> {q + 3, q}, {q, 3}]]},
            joint["Expectation", # <> "III"] & /@ {"-ZZZ"}]}],
    {{"XIX", "-ZZZ"}, {"XIX", "ZZZ"}, {1}},
    TestID -> "QEC-ErrorCorrection-signs-of-the-pure-checks"
]
