(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECSyndromeCircuit]

PackageScope[circuitData]
PackageScope[circuitInstructions]
PackageScope[circuitQubitCount]
PackageScope[codeCircuitInstructions]
PackageScope[generatorInstructions]
PackageScope[framePropagate]
PackageScope[framePropagateBatch]
PackageScope[frameZero]
PackageScope[frameSensitivities]
PackageScope[circuitSchedule]
PackageScope[circuitIdleQubits]
PackageScope[circuitInstructionLayers]
PackageScope[circuitIdleAnchor]
PackageScope[circuitIdleSlots]
PackageScope[instructionEngineGates]
PackageScope[engineGateInstructions]
PackageScope[$circuitOneQubitOps]
PackageScope[$circuitTwoQubitOps]
PackageScope[$circuitMeasureOps]
PackageScope[basisGate]
PackageScope[unbasisGate]
PackageScope[letterAt]
PackageScope[rotation]


(* ============================================================================ *)
(* The syndrome-extraction circuit.                                             *)
(*                                                                              *)
(* Up to here a check was measured by fiat: codeSyndrome multiplies the error by *)
(* the check matrix and reads off anticommutations.  That is the right object at *)
(* code-capacity level, where measurement is assumed perfect.  It is also the    *)
(* thing that has to go if the noise is going to be honest, because in a real    *)
(* device a check is not a matrix product -- it is a subcircuit, and every gate  *)
(* and every readout in it can fail.                                            *)
(*                                                                              *)
(* So: one ancilla per generator.  This is the construction of Gottesman, QECC     *)
(* book sec. 12.1.1, figure 12.1a -- and that section is titled "Non-Fault-        *)
(* Tolerant Measurement of Paulis", which is the honest name for what this is.  The *)
(* book's version puts the ancilla in |+> and applies controlled-P from ancilla to  *)
(* data; conjugating each data qubit by the rotation that sends its letter to Z      *)
(* turns that into a controlled-Z ladder, and since H.CZ.H = CNOT the ancilla's two *)
(* Hadamards are absorbed into the ladder.  Gate for gate it is the same circuit,    *)
(* with the basis change written out instead of folded into "controlled-P".  To      *)
(* measure a                                                                        *)
(* Pauli generator g, rotate each data qubit in g's support so that g's letter    *)
(* there becomes Z, CNOT each of those data qubits into the ancilla, rotate back, *)
(* and measure the ancilla in Z.  The ancilla ends up holding the parity of the   *)
(* rotated qubits, which is exactly the eigenvalue of g.                          *)
(*                                                                              *)
(*   X on a data qubit -> H       (H X H = Z)                                    *)
(*   Y on a data qubit -> V       (V Y V^-1 = Z, V = sqrt(X), the engine's "V")   *)
(*   Z on a data qubit -> nothing                                                 *)
(*                                                                              *)
(* Layout: data qubits are 1..n and the ancilla of generator j is n + j.  The     *)
(* ancillas are reset and reused every round, so an r-round circuit still runs    *)
(* on n + m qubits, not n + r m.                                                  *)
(*                                                                              *)
(* WHAT THIS CIRCUIT IS NOT, and it is not a rough edge.                          *)
(*                                                                              *)
(* Bare ancillas are the difference between fault tolerant and not, not a         *)
(* limitation alongside gate scheduling.  Book sec. 12.1.1: "a single faulty gate *)
(* can cause multiple data errors, even if the fault doesn't directly affect the  *)
(* data block", and "if the code only corrects 1 error, it isn't strong enough to *)
(* function properly".  The fix is a verified ancilla: cat states (sec. 12.1.2 -   *)
(* 12.1.3) feeding Shor EC (sec. 12.2), or Steane EC (sec. 12.3), or Knill EC     *)
(* (sec. 12.4).  Roadmap item 5.                                                  *)
(*                                                                              *)
(* Using it anyway is a deliberate, sourced choice rather than a shortcut.  Book  *)
(* sec. 12.5.1: "Frequently people using surface codes don't even bother with     *)
(* Shor EC, instead using the non-FT measurement technique of section 12.1.1      *)
(* instead.  They're willing to put up with the fact that one fault can cause     *)
(* multiple errors."  That concession is specific to the surface/LDPC setting; it  *)
(* is not a general licence, and nothing here should be read as claiming the       *)
(* extraction is fault tolerant for an arbitrary stabilizer code.                  *)
(*                                                                              *)
(* THE MECHANISM, worked out for *this* CNOT direction, because the book's is      *)
(* mirrored and the naive transcription is wrong.  Figure 12.1b has an X on the    *)
(* ancilla halfway through the ladder corrupting several data qubits, which holds  *)
(* when the ancilla is the control.  Here the ancilla is the *target*, so:         *)
(*                                                                              *)
(*   - an X on the ancilla reaches no data qubit at all.  X lives on the target    *)
(*     and CNOT only carries X from control to target, so it sits there until the  *)
(*     measurement and flips that one outcome.  It is a pure readout error.        *)
(*   - a Z (hence also a Y) on the ancilla is the one that spreads.  CNOT carries  *)
(*     Z from target back to control, and the ancilla keeps its Z, so it lands on  *)
(*     every data qubit the ladder has *still to touch*.  After the un-rotation    *)
(*     the residual is exactly the un-extracted tail of the generator: a Z mid-    *)
(*     ladder on the 5-qubit code's XZZXI leaves IZZXI, IIZXI or IIIXI depending   *)
(*     on where it struck -- and, being a sub-product of the generator, it does    *)
(*     not fire that generator's own check in that round.  A Z before the first    *)
(*     CNOT leaves the whole generator, which is a stabilizer and harmless; a Z    *)
(*     after the last leaves nothing.  Only mid-ladder hurts.                      *)
(*                                                                              *)
(* This is what turns a distance-three code's logical error rate from order p^2    *)
(* into order p, and it is a defect of the *gadget*, not a property of circuit-     *)
(* level noise: a gadget satisfying the book's gate and error-correction           *)
(* propagation properties (sec. 10.2) keeps the p^2.                               *)
(*                                                                              *)
(* SCHEDULING, and idling.  The generators are extracted one after another rather  *)
(* than interleaved into parallel layers, so the instruction list is sequential.    *)
(* The *circuit* is not: instructions on disjoint qubits share a time step, and     *)
(* circuitSchedule recovers those layers from the flat list by ASAP scheduling.     *)
(* Idle mechanisms hang off them (DetectorModel.wl), so a waiting qubit is a fault  *)
(* location like any other -- which is what book sec. 10.1.1, Definition 10.1 asks  *)
(* for, listing preparation, gate, *wait* and measurement.                          *)
(*                                                                              *)
(* The "Idle" rate still DEFAULTS to zero, and that default is optimistic rather   *)
(* than neutral.  Do not read it as "there is no time step to idle in" -- that      *)
(* inference is exactly the one sec. 15.5.2 forbids, since it resolves an           *)
(* ill-defined time step by *defining* one (the longest gate) and charging the      *)
(* padding as storage error.  And sequential extraction means *more* waiting, not   *)
(* less: sec. 15.5.1 shows partial parallelism multiplying the storage rate         *)
(* (p_S -> 3 p_S and p_G -> p_G + 2 p_S at one-third parallelism) and states that   *)
(* "to have a threshold, it is essential to do parallel gates, at least when the    *)
(* storage error rate p_S is non-zero".  Scheduling is what makes the cost payable: *)
(* the bit-flip circuit drops from 8 serial steps to 6 layers, and its idle count   *)
(* from 28 qubit-steps to 18.  Set "Idle" and it is charged.                        *)
(*                                                                              *)
(* Reusing the ancillas across rounds is fine and is sourced.  Book sec. 15.4      *)
(* re-examines the assumption that fresh qubits can be prepared mid-computation,    *)
(* and names measure-and-flip reset as the remedy rather than the problem: reuse    *)
(* is legitimate given non-destructive mid-circuit measurement and classical        *)
(* conditioning, both of which are assumed here.  Sec. 15.4.3 adds the one caveat   *)
(* that matters -- a reset ancilla is not truly fresh, and the residual should be   *)
(* carried as a preparation error rate -- which is exactly what the noise model's   *)
(* "Reset" rate is.                                                                *)
(* ============================================================================ *)

QECSyndromeCircuit::usage = "QECSyndromeCircuit[code] gives the syndrome-extraction circuit of a stabilizer code: one ancilla per generator, measured once.\nQECSyndromeCircuit[code, r] repeats the extraction for r rounds, resetting the ancillas between them.\ncirc[prop] gives a property; circ[\"Properties\"] lists them.";

QECSyndromeCircuit::rounds = "The number of rounds must be a positive integer; got `1`.";


(* ---- instructions ---- *)

(* An instruction is a plain list {op, qubits...}, deliberately not an expression
   with a head: the frame propagator walks millions of these and a Switch on a
   string part is the cheapest dispatch available.

     {"R", q}          reset q to |0>
     {"H"|"S"|"V"|"Vdg", q}
     {"CNOT", c, t}
     {"CZ", c, t}
     {"M", q}          measure q in Z and append the outcome to the record
     {"MH", q}         measure q in Z as a herald: post-select, do not decode
*)

$circuitOneQubitOps = {"H", "S", "Sdg", "V", "Vdg", "X", "Y", "Z"};

QECDetectorModel::nonclifford = "Instruction `2` is a `1` gate, which takes a Pauli error to something that is not a Pauli; the Pauli frame cannot follow it.";

(* CZ is here because a fault-tolerant Pauli measurement needs controlled-P from the
   ancilla to the data (book sec. 12.1.2), and conjugating the data letter to Z with the
   rotations above turns every controlled-P into a controlled-Z.  Note the direction is
   the opposite of the bare-ancilla circuit, where the ancilla is the target. *)
$circuitTwoQubitOps = {"CNOT", "CZ", "SWAP"};

(* "M" feeds the decoder.  "MH" is a herald: a verification outcome that post-selects
   the shot rather than contributing a syndrome bit -- the check measurements of a cat
   state (sec. 12.1.3) are heralds, and a nonzero one means "discard and start over".
   They are separated because they answer different questions and are consumed by
   different machinery, and because the price of post-selection is a correction factor
   of its own (sec. 14.5.2). *)
$circuitMeasureOps = {"M", "MH"};

(* The rotation that sends a generator's letter on a data qubit to Z, and the one
   that undoes it.  V has order four, so V^-1 = V^3; the two are separate ops here
   because the noise model counts instructions, and a rotation is one location
   whatever the hardware needs to realise it. *)
basisGate[{1, 0}] := "H"
basisGate[{1, 1}] := "V"
basisGate[_] := None

unbasisGate[{1, 0}] := "H"
unbasisGate[{1, 1}] := "Vdg"
unbasisGate[_] := None

letterAt[v_List, n_Integer, q_Integer] := {v[[q]], v[[n + q]]}

rotation[f_, v_List, n_Integer, support_List] :=
    Table[With[{g = f[letterAt[v, n, q]]}, If[g === None, Nothing, {g, q}]], {q, support}]

(* One generator, one ancilla, one round.  The CNOTs follow the given order of the
   support, qubit order when none is given. *)
generatorInstructions[v_List, n_Integer, ancilla_Integer] :=
    generatorInstructions[v, n, ancilla, Select[Range[n], letterAt[v, n, #] =!= {0, 0} &]]

generatorInstructions[v_List, n_Integer, ancilla_Integer, support_List] := Join[
    {{"R", ancilla}},
    rotation[basisGate, v, n, support],
    Table[{"CNOT", q, ancilla}, {q, support}],
    rotation[unbasisGate, v, n, support],
    {{"M", ancilla}}
]

codeCircuitInstructions[a_Association, rounds_Integer] := qecMemoKey[codeCircuitInstructions[a, rounds]] = With[
    {oneRound = Catenate @ MapThread[
        generatorInstructions[#1, a["Qubits"], a["Qubits"] + #3, #2] &,
        {a["CheckMatrix"], codeCheckOrder[a], Range[codeStabilizerCount[a]]}
    ]},
    Catenate[ConstantArray[oneRound, rounds]]
]


(* ---- construction ---- *)

QECSyndromeCircuit[QECCode[a_Association]] := QECSyndromeCircuit[QECCode[a], 1]

QECSyndromeCircuit[QECCode[a_Association], rounds_Integer ? Positive] := QECSyndromeCircuit[<|
    "Instructions" -> codeCircuitInstructions[a, rounds],
    "DataQubits" -> a["Qubits"],
    "Ancillas" -> codeStabilizerCount[a],
    "Rounds" -> rounds,
    "Code" -> a
|>]

QECSyndromeCircuit[QECCode[_Association], rounds_] := qecMessageFailure[QECSyndromeCircuit::rounds, rounds]


(* ---- accessors ---- *)

circuitData[QECSyndromeCircuit[a_Association]] := a
circuitInstructions[a_Association] := a["Instructions"]
circuitQubitCount[a_Association] := a["DataQubits"] + a["Ancillas"]

(* The record is filled in emission order: round 1 generator 1, round 1 generator 2,
   ... so measurement index (r-1) m + j is generator j of round r. *)
circuitMeasurementLabels[a_Association] := Tuples[{Range[a["Rounds"]], Range[a["Ancillas"]]}]


(* ---- the frame propagator ---- *)

(* The whole point of the circuit being Clifford and the noise being Pauli: a
   fault does not have to be simulated as a state, it can be carried as a Pauli
   *frame* and pushed through the gates by conjugation, which over GF(2) is a few
   XORs.  The noiseless run produces a fixed outcome record; a frame's only effect
   is to flip a subset of those outcomes and to leave a residual Pauli on the data.
   That is exactly Stim's model.  Phases never enter: the frame's contribution to an
   outcome is whether it anticommutes with the measured Z, which is the X bit.

     H     x <-> z
     S     z ^= x           (Z-rotation: X -> Y)
     V     x ^= z           (X-rotation: Y -> Z);  V^-1 acts the same on the
                            symplectic part, since V^2 is the Pauli X
     CNOT  x_t ^= x_c, z_c ^= z_t
     R     x, z := 0        (the ancilla is re-prepared, so its frame is discarded)
     CZ    z_t ^= x_c, z_c ^= x_t
     M     record x         (an X on the qubit flips the readout)
     MH    herald x         (same, but into the herald list)
     X, Y, Z               nothing: a Pauli conjugates a Pauli to itself up to sign.
                            Still emitted, since a gate the noise model cannot see is
                            a fault location silently lost.
     T, Tdg                refused: a Pauli pushed through T is not a Pauli.

   Faults are given as {instructionIndex, qubit, {x, z}} and are applied *after*
   the instruction at that index; index 0 means before the circuit starts, which
   is where a code-capacity error on the data lands.  Readout noise is a fault on the
   ancilla placed just before its "M".

   BACKWARDS, ONCE PER CIRCUIT.  Every output -- each record bit, each herald, each
   bit of the final frame -- is a linear function of the frame, so instead of pushing
   every fault forward through the circuit, the circuit is read once from the end,
   applying the transpose of each gate.  What it gives, at every position and for
   every qubit, is a pair of integers whose bits are the outputs an X or a Z there
   would flip.  A fault is then a lookup and a fault set the XOR of its lookups, at
   no cost in the length of the circuit.  This is how Stim analyses faults too.  The
   table is memoised per circuit, which is what makes a loop of single faults over the
   same gadget (the malignant counts, the Steane residuals) cheap. *)

frameZero[nq_Integer] := {ConstantArray[0, nq], ConstantArray[0, nq]}

(* A gate read backwards.  {cx, cz}: for every qubit, the outputs an X (cx) or a Z (cz)
   just after the gate would flip; this gives the same just before it.  It is the
   transpose of the gate's action on the frame in the table above. *)
backGate[{cx_, cz_}, {"R", q_}] := {ReplacePart[cx, q -> 0], ReplacePart[cz, q -> 0]}
backGate[{cx_, cz_}, {"H", q_}] := {ReplacePart[cx, q -> cz[[q]]], ReplacePart[cz, q -> cx[[q]]]}
backGate[{cx_, cz_}, {"S" | "Sdg", q_}] := {ReplacePart[cx, q -> BitXor[cx[[q]], cz[[q]]]], cz}
backGate[{cx_, cz_}, {"V" | "Vdg", q_}] := {cx, ReplacePart[cz, q -> BitXor[cz[[q]], cx[[q]]]]}
backGate[{cx_, cz_}, {"CNOT", c_, t_}] := {ReplacePart[cx, c -> BitXor[cx[[c]], cx[[t]]]], ReplacePart[cz, t -> BitXor[cz[[t]], cz[[c]]]]}
backGate[{cx_, cz_}, {"CZ", c_, t_}] := {ReplacePart[cx, {c -> BitXor[cx[[c]], cz[[t]]], t -> BitXor[cx[[t]], cz[[c]]]}], cz}
backGate[{cx_, cz_}, {"SWAP", a_, b_}] := With[{p = swapPermutation[Length[cx], {{a, b}}]}, {cx[[p]], cz[[p]]}]
(* a readout adds its own output bit to the X column of its qubit *)
backGate[{cx_, cz_}, {"M" | "MH", q_, bit_}] := {ReplacePart[cx, q -> BitXor[cx[[q]], 2^bit]], cz}
backGate[f_, _] := f

(* The columns at every position, 0 (before the circuit) to the end.  The outputs are
   numbered as bits: the records first, then the heralds, then the final frame's x and
   z bits, which is what the columns start from at the end of the circuit. *)
frameSensitivities[instr_List, nq_Integer] := qecMemoKey[frameSensitivities[instr, nq]] = With[
    {r = Count[instr, {"M", _}], h = Count[instr, {"MH", _}]},
    {numbered = MapThread[
        Replace[#1, {{"M", q_} :> {"M", q, #2 - 1}, {"MH", q_} :> {"MH", q, r + #3 - 1}}] &,
        {instr, Accumulate[Boole[MatchQ[#, {"M", _}]] & /@ instr], Accumulate[Boole[MatchQ[#, {"MH", _}]] & /@ instr]}
    ]},
    <|
        "Records" -> r,
        "Heralds" -> h,
        "Columns" -> Reverse @ FoldList[backGate, 2^(r + h + {Range[0, nq - 1], Range[nq, 2 nq - 1]}), Reverse[numbered]]
    |>
]

(* The outputs one fault {index, qubit, {x, z}, ...} flips.  A fault placed after the
   end of the circuit (a caller propagating a prefix of a longer one) flips nothing. *)
faultColumn[s_Association, f_List] /; First[f] < Length[s["Columns"]] := With[{c = s["Columns"][[First[f] + 1]]},
    BitXor[f[[3, 1]] c[[1, f[[2]]]], f[[3, 2]] c[[2, f[[2]]]]]
]

faultColumn[_Association, _List] := 0

(* Flipped outputs, one integer per fault set, as 0/1 rows split into the parts. *)
frameBitRows[effects_List, s_Association, nq_Integer] := With[
    {rows = Reverse /@ IntegerDigits[effects, 2, s["Records"] + s["Heralds"] + 2 nq], r = s["Records"], h = s["Heralds"]},
    <|
        "Record" -> rows[[All, 1 ;; r]],
        "Heralds" -> rows[[All, r + 1 ;; r + h]],
        "Frame" -> {rows[[All, r + h + 1 ;; r + h + nq]], rows[[All, r + h + nq + 1 ;;]]}
    |>
]

(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
framePropagateBatch[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := framePropagateBatch[instructionTuples[instr], rest]

(* Every fault set at once: one row per set of the record, heralds and frame. *)
framePropagateBatch[instr_List, nq_Integer, faultSets_List] := With[
    {t = FirstPosition[instr, {"T" | "Tdg", _}, None, {1}]},
    If[ t =!= None,
        qecMessageFailure[QECDetectorModel::nonclifford, instr[[First[t], 1]], First[t]],
        With[{s = frameSensitivities[instr, nq]},
            frameBitRows[(BitXor @@ Prepend[faultColumn[s, #] & /@ #, 0]) & /@ faultSets, s, nq]
        ]
    ]
]

(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
framePropagate[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := framePropagate[instructionTuples[instr], rest]

(* One fault set: the first row of the batch. *)
framePropagate[instr_List, nq_Integer, faults_List] := Replace[framePropagateBatch[instr, nq, {faults}],
    run_Association :> <|
        "Record" -> First[run["Record"]],
        "Heralds" -> First[run["Heralds"]],
        "Frame" -> {First[run["Frame"][[1]]], First[run["Frame"][[2]]]}
    |>
]


(* ---- the schedule ---- *)

(* The instruction list is flat and sequential, but the *circuit* is not: two
   instructions on disjoint qubits happen in the same time step.  This groups the
   instructions into parallel layers by ASAP list scheduling -- each instruction goes
   into the earliest layer in which none of its qubits is already busy -- which
   preserves the per-qubit order and never puts two instructions on one qubit into
   the same layer.

   The schedule is *derived*, not stored.  The instruction list stays canonical, so
   every consumer that does not care about time -- framePropagate, the Stim writer,
   the tests -- is untouched.  What it is for is idle noise: a qubit that no
   instruction in a layer touches is waiting, and waiting is a fault location in its
   own right.  Book sec. 10.1.1, Definition 10.1 lists preparation, gate, *wait* and
   measurement; sec. 15.5.2 is explicit that an ill-defined time step is to be
   *defined* (by the longest gate) and its padding charged as storage error, not
   dropped.

   Scheduling also shortens the circuit, which is the point of sec. 15.5.1: serial
   extraction is the arrangement with the *most* idling, so charging zero for it is
   optimistic in exactly the direction this gadget is already weakest.

   Layers are lists of instruction indices in emission order, and the layers
   themselves are in time order. *)

(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
circuitSchedule[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := circuitSchedule[instructionTuples[instr], rest]

circuitSchedule[instr_List, nq_Integer] := Values[KeySort[PositionIndex[circuitInstructionLayers[instr, nq]]]]

(* The qubits no instruction of a layer touches. *)
(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
circuitIdleQubits[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := circuitIdleQubits[instructionTuples[instr], rest]

circuitIdleQubits[instr_List, nq_Integer, layer_List] :=
    Complement[Range[nq], Union @@ (Rest[instr[[#]]] & /@ layer)]

(* Which layer each instruction landed in, as a flat list indexed by instruction. *)
(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
circuitInstructionLayers[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := circuitInstructionLayers[instructionTuples[instr], rest]

(* The state is {the first free layer of every qubit, the layer of the last
   instruction}: an instruction goes into the first layer where all its qubits are
   free, and frees them from the next. *)
circuitInstructionLayers[instr_List, nq_Integer] := Rest[Last /@ FoldList[
    With[{layer = Max[First[#1][[Rest[#2]]]]}, {ReplacePart[First[#1], Thread[Rest[#2] -> layer + 1]], layer}] &,
    {ConstantArray[1, nq], 0},
    instr
]]

(* Where an idle fault goes.

   The subtlety, and it is easy to get wrong: the instruction list is NOT ordered by
   layer.  ASAP scheduling puts {R, n+1} and {R, n+2} in the same first layer, so
   layer 1 holds instructions 1 and 5 while layer 2 holds instruction 2 -- in
   emission order, instruction 5 comes *after* instruction 2.  "The last instruction
   of the layer" is therefore not a point in time, and anchoring an idle fault there
   would drop it in an arbitrary place.

   What is well defined is per qubit.  framePropagate walks the flat list, so for a
   fault on qubit q the only thing that matters is which instructions touching q run
   after it.  A qubit idle in layer L has, by definition, no instruction in that
   layer, so the fault belongs after the last instruction touching q in an earlier
   layer -- and at index 0, before the circuit, when none has run yet.

   Several layers can therefore share an anchor: a data qubit touched once, in layer
   2, is idle in layers 3, 4, 5 and 6 and all four anchor at that one instruction.
   That is correct rather than a collapse -- they are four independent chances to
   decohere during a wait that the propagator sees as a single gap, so they stay four
   separate locations with one shared insertion point. *)
(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
circuitIdleAnchor[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := circuitIdleAnchor[instructionTuples[instr], rest]

circuitIdleAnchor[instr_List, layerOf_List, q_Integer, L_Integer] := With[
    {earlier = Select[
        Range[Length[instr]],
        MemberQ[Rest[instr[[#]]], q] && layerOf[[#]] < L &
    ]},
    If[earlier === {}, 0, Last[earlier]]
]

(* Every idle (layer, qubit) of the circuit, as {anchor, layer, qubit}.

   This is the single source of truth for idling, and it is shared deliberately: the
   detector model turns each slot into a mechanism, and the Stim writer turns each
   slot into a DEPOLARIZE1 at the same anchor.  If the two computed their own the
   exported circuit could drift from the model it is supposed to cross-check, which
   would break the one thing the bridge is for. *)
(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
circuitIdleSlots[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := circuitIdleSlots[instructionTuples[instr], rest]

circuitIdleSlots[instr_List, nq_Integer] := With[
    {layers = circuitSchedule[instr, nq], layerOf = circuitInstructionLayers[instr, nq]},
    Catenate @ Table[
        {circuitIdleAnchor[instr, layerOf, q, L], L, q},
        {L, Length[layers]}, {q, circuitIdleQubits[instr, nq, layers[[L]]]}
    ]
]


(* ---- handing the circuit to the engine ---- *)

(* Only for validation: the engine simulates states, so this is how we check that
   the emitted circuit really measures the generators we think it does.  "R" has no
   unitary form and is dropped -- validation runs a single round from ancillas
   already in |0>.  "M" is not a gate either and is handled by the caller. *)
(* either spelling of an instruction list; see instructionTuples (Gadget.wl) *)
instructionEngineGates[instr : {___, _Rule | _Wolfram`QuantumFramework`QuantumMeasurementOperator, ___}, rest___] := instructionEngineGates[instructionTuples[instr], rest]

instructionEngineGates[instr_List] := Catenate[
    Replace[instr, {
        {"R", _} -> {},
        {"M", _} -> {},
        {"MH", _} -> {},
        {"Vdg", q_} :> {"V" -> q, "V" -> q, "V" -> q},
        {"Sdg", q_} :> {"S" -> q, "S" -> q, "S" -> q},
        {op_, q_} :> {op -> q},
        {"CNOT", c_, t_} :> {"CNOT" -> {c, t}},
        {"CZ", c_, t_} :> {"CZ" -> {c, t}},
        {"SWAP", a_, b_} :> {"SWAP" -> {a, b}}
    }, {1}]
]


(* The inverse, with an offset: an engine gate list -- which is what the encoder of
   Encoder.wl produces -- read back as instructions on a block starting at offset+1.
   The two directions live together so a gate added to one is missing from the other
   loudly rather than silently.  Vdg is not produced here: the engine's own
   vocabulary has no inverse-V, and three V are what it would be anyway. *)
engineGateInstructions[gates_List, offset_Integer] := Replace[gates, {
    (op_String -> q_Integer) :> {op, q + offset},
    (op_String -> {a_Integer, b_Integer}) :> {op, a + offset, b + offset}
}, {1}]


(* ---- properties ---- *)

$circuitProperties = {
    "Instructions", "DataQubits", "Ancillas", "Qubits", "Rounds", "Code",
    "MeasurementCount", "MeasurementLabels", "Depth", "InstructionCount",
    "GateCounts", "QuantumCircuitOperator", "Diagram", "SyndromeMeasurement", "Properties"
};

QECSyndromeCircuit[_Association]["Properties"] := $circuitProperties

QECSyndromeCircuit[a_Association]["Instructions"] := instructionRules[a["Instructions"]]
QECSyndromeCircuit[a_Association]["DataQubits"] := a["DataQubits"]
QECSyndromeCircuit[a_Association]["Ancillas"] := a["Ancillas"]
QECSyndromeCircuit[a_Association]["Qubits"] := circuitQubitCount[a]
QECSyndromeCircuit[a_Association]["Rounds"] := a["Rounds"]
QECSyndromeCircuit[a_Association]["Code"] := QECCode[a["Code"]]
QECSyndromeCircuit[a_Association]["MeasurementCount"] := a["Rounds"] a["Ancillas"]
QECSyndromeCircuit[a_Association]["MeasurementLabels"] := circuitMeasurementLabels[a]
(* Depth is the number of TIME STEPS, from the ASAP schedule -- not the number of
   instructions, which is what this returned before and is a different quantity
   entirely (it was the gate count under the wrong name).  The schedule is what
   idle noise is charged against, so the two must agree on what a step is. *)
QECSyndromeCircuit[a_Association]["Depth"] :=
    gadgetDepth[a["Instructions"], circuitQubitCount[a]]
QECSyndromeCircuit[a_Association]["InstructionCount"] := Length[a["Instructions"]]
QECSyndromeCircuit[a_Association]["QuantumCircuitOperator"] :=
    gadgetCircuitOperator[a["Instructions"]]
QECSyndromeCircuit[a_Association]["Diagram"] := gadgetDiagram[a["Instructions"]]
QECSyndromeCircuit[a_Association]["GateCounts"] := gadgetGateCounts[a["Instructions"]]
(* What the circuit implements, stated as the instrument it implements: one projector
   per syndrome on the data qubits.  The circuit is one way to realize it; the code
   owns the object (Operational.wl), so this only delegates. *)
QECSyndromeCircuit[a_Association]["SyndromeMeasurement"] := QECCode[a["Code"]]["SyndromeMeasurement"]



(* ---- formatting ---- *)

QECSyndromeCircuit /: MakeBoxes[obj : QECSyndromeCircuit[a_Association] /; KeyExistsQ[a, "Instructions"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECSyndromeCircuit,
        obj,
        BarChart[Values[gadgetGateCounts[a["Instructions"]]],
            ChartLabels -> Keys[gadgetGateCounts[a["Instructions"]]],
            ImageSize -> {Automatic, 34}, Axes -> False, ChartStyle -> RGBColor[0.15, 0.5, 0.65]],
        {
            BoxForm`SummaryItem[{"Data qubits: ", a["DataQubits"]}],
            BoxForm`SummaryItem[{"Ancillas: ", a["Ancillas"]}],
            BoxForm`SummaryItem[{"Rounds: ", a["Rounds"]}]
        },
        {
            BoxForm`SummaryItem[{"Instructions: ", Length[a["Instructions"]]}],
            BoxForm`SummaryItem[{"Measurements: ", a["Rounds"] a["Ancillas"]}],
            BoxForm`SummaryItem[{"Gate counts: ", gadgetGateCounts[a["Instructions"]]}]
        },
        form,
        "Interpretable" -> False
    ]
