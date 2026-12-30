(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[codeCircuitInstructions]
PackageScope[generatorInstructions]
PackageScope[framePropagate]
PackageScope[framePropagateBatch]
PackageScope[frameSensitivities]
PackageScope[circuitSchedule]
PackageScope[circuitIdleQubits]
PackageScope[circuitInstructionLayers]
PackageScope[circuitGaps]
PackageScope[gapWaits]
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


(* THE SYNDROME-EXTRACTION CIRCUIT, with one bare ancilla for each check (Got26 sec. 12.1.1, fig.
   12.1a).  To measure a generator, rotate each qubit of its support so that its letter becomes
   Z, apply CNOT from each of them to the ancilla, rotate back, and measure the ancilla in Z:

       X -> H  (H X H = Z),    Y -> V  (V Y V^-1 = Z, V = sqrt(X)),    Z -> nothing

   The data qubits are 1..n and the ancilla of generator j is n + j, reset and used again in
   every round (sec. 15.4; what a reset leaves behind is the "Reset" rate).

   NOT FAULT TOLERANT.  The ancilla is the target of the CNOTs.  An X on it reaches no data qubit
   and flips one outcome.  A Z or a Y on it passes to every data qubit that the ladder has still
   to touch: in the check XZZXI of the 5-qubit code it leaves IZZXI, IIZXI or IIIXI, and these
   parts of the generator do not fire its own check in that round.  Before the first CNOT it
   leaves the whole generator, which is harmless.  So one fault can cause several data errors,
   and the failure rate of a distance-three code can be of order p and not p^2.  Surface codes
   are often used with this extraction all the same (sec. 12.5.1).  The remedies are verified cat
   states (Cat.wl, Measurement.wl) and Steane error correction (ErrorCorrection.wl).

   WAITING.  The checks are extracted one after the other, but instructions on disjoint qubits
   share a time step (circuitSchedule), and a qubit that waits is a fault location (Def 10.1).
   The "Idle" rate is zero unless it is given, which is optimistic (sec. 15.5). *)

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
    generatorInstructions[v, n, ancilla, rowSupport[v]]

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


(* ---- the frame propagator ---- *)

(* FAULTS AS PAULI FRAMES.  The circuit is Clifford and the noise is Pauli, so a fault is carried
   through the gates by conjugation.  It flips some of the outcomes and leaves a Pauli on the
   data:

     a gate  the table of Gate.wl, without the signs
     R    the frame of the qubit is discarded
     M    record x: an X on the qubit flips the readout
     MH   herald x: the same, but into the herald list

   A Pauli gate changes no frame but stays in the list, since it is a fault location.  A gate
   that takes a Pauli to something else, such as T, is refused.

   A fault is {instructionIndex, qubit, {x, z}} and is applied after the instruction at that
   index; index 0 is before the circuit.  A readout error is an X on the ancilla just before its
   "M".

   BACKWARDS, ONCE FOR EACH CIRCUIT.  Every record bit, herald and bit of the final frame is
   linear in the frame.  So the circuit is read once from the end with the transpose of each
   gate, which gives for every place and qubit two integers, whose bits are the outputs that an X
   or a Z there flips.  A fault is then a lookup, and a set of faults the XOR of its lookups. *)

acceptEitherSpelling[framePropagate, framePropagateBatch, circuitSchedule, circuitIdleQubits,
    circuitInstructionLayers, circuitGaps, circuitIdleSlots, instructionEngineGates]

(* One instruction read backwards.  The 2 nq columns say, for every qubit, which outputs an X
   (the first nq) or a Z (the others) just after the instruction would flip; the result says
   the same just before it. *)
backStep[columns_, {"R", q_}] := ReplacePart[columns, {q -> 0, q + Length[columns] / 2 -> 0}]
(* a readout adds its own output bit to the X column of its qubit *)
backStep[columns_, {"M" | "MH", q_, bit_}] := ReplacePart[columns, q -> BitXor[columns[[q]], 2^bit]]
backStep[columns_, gate_] := carryBits[columns, gate, "Parities"]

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
        "Columns" -> Reverse @ FoldList[backStep, 2^(r + h + Range[0, 2 nq - 1]), Reverse[numbered]]
    |>
]

(* The outputs one fault {index, qubit, {x, z}, ...} flips.  A fault placed after the
   end of the circuit (a caller propagating a prefix of a longer one) flips nothing. *)
faultColumn[s_Association, f_List] /; First[f] < Length[s["Columns"]] := With[{c = s["Columns"][[First[f] + 1]]},
    BitXor[f[[3, 1]] c[[f[[2]]]], f[[3, 2]] c[[f[[2]] + Length[c] / 2]]]
]

faultColumn[_Association, _List] := 0

(* Flipped outputs, one integer per fault set, as 0/1 rows split into the parts. *)
frameBitRows[effects_List, s_Association, nq_Integer] := With[
    {rows = integersToBitRows[effects, s["Records"] + s["Heralds"] + 2 nq], r = s["Records"], h = s["Heralds"]},
    <|
        "Record" -> rows[[All, 1 ;; r]],
        "Heralds" -> rows[[All, r + 1 ;; r + h]],
        "Frame" -> {rows[[All, r + h + 1 ;; r + h + nq]], rows[[All, r + h + nq + 1 ;;]]}
    |>
]

(* Every fault set at once: one row per set of the record, heralds and frame. *)
framePropagateBatch[instr_List, nq_Integer, faultSets_List] := With[
    {t = FirstPosition[instr, {_ ? (! cliffordGateQ[#] && ! MemberQ[{"R", "M", "MH"}, #] &), __}, None, {1}]},
    If[ t =!= None,
        qecMessageFailure[QECDetectorModel::nonclifford, instr[[First[t], 1]], First[t]],
        With[{s = frameSensitivities[instr, nq]},
            frameBitRows[(BitXor @@ Prepend[faultColumn[s, #] & /@ #, 0]) & /@ faultSets, s, nq]
        ]
    ]
]

(* One fault set: the first row of the batch. *)
framePropagate[instr_List, nq_Integer, faults_List] := Replace[framePropagateBatch[instr, nq, {faults}],
    run_Association :> <|
        "Record" -> First[run["Record"]],
        "Heralds" -> First[run["Heralds"]],
        "Frame" -> {First[run["Frame"][[1]]], First[run["Frame"][[2]]]}
    |>
]


(* ---- the schedule ---- *)

(* TIME STEPS.  Each instruction goes into the earliest layer in which none of its qubits is
   busy.  This keeps the order on every qubit.  The layers are lists of instruction indices, in
   time order.  They are calculated from the instruction list and used for the noise of waiting
   qubits. *)

circuitSchedule[instr_List, nq_Integer, after_Association : <||>] := Values[KeySort[PositionIndex[circuitInstructionLayers[instr, nq, after]]]]

(* The qubits no instruction of a layer touches. *)
circuitIdleQubits[instr_List, nq_Integer, layer_List] :=
    Complement[Range[nq], Union @@ (Rest[instr[[#]]] & /@ layer)]

(* Which layer each instruction landed in, as a flat list indexed by instruction. *)
(* The state is {the first free layer of every qubit, the layer of the last
   instruction}: an instruction goes into the first layer where all its qubits are
   free, and frees them from the next.  "after" gives, for an instruction that acts on
   measured outcomes, the earlier instructions that produce them: it cannot come before
   the layer following the last of those. *)
circuitInstructionLayers[instr_List, nq_Integer, after_Association : <||>] := Last @ Fold[
    Function[{state, i}, With[{qs = Rest[instr[[i]]]},
        {layer = Max[state[[1, qs]], 1 + state[[2, Lookup[after, i, {}]]]]},
        {ReplacePart[state[[1]], Thread[qs -> layer + 1]], Append[state[[2]], layer]}]],
    {ConstantArray[1, nq], {}},
    Range[Length[instr]]
]

(* WHERE AN IDLE FAULT GOES.  The instruction list is not ordered by layer, so "after the layer"
   is not a place in it.  For a fault on qubit q only the instructions on q that come after it
   matter.  A fault on a qubit that waits in layer L is therefore put after the last instruction
   on q in an earlier layer, or at index 0 if there is none.  Several waits can have the same
   place and remain separate locations.

   The waits are read off the gaps: for each qubit, the stretches between one instruction on it
   and the next, as {qubit, {layer, instruction}, {layer, instruction}}.  The first gap starts at
   layer 0 and the last ends one layer past the circuit, both with instruction 0. *)
circuitGaps[instr_List, nq_Integer, after_Association : <||>] := With[
    {layerOf = circuitInstructionLayers[instr, nq, after]},
    {touches = GroupBy[
        Catenate @ MapThread[Function[{g, layer, i}, {#, layer, i} & /@ Rest[g]], {instr, layerOf, Range[Length[instr]]}],
        First -> Rest]},
    Catenate @ Table[
        {q, #1, #2} & @@@ Partition[Join[{{0, 0}}, Lookup[touches, q, {}], {{Max[layerOf, 0] + 1, 0}}], 2, 1],
        {q, Join[Keys[touches], Complement[Range[nq], Keys[touches]]]}
    ]
]

(* The waits of one gap, one for each layer strictly inside it, as {anchor, layer, qubit}. *)
gapWaits[q_Integer, {layer_, anchor_}, {next_, _}] := Table[{anchor, L, q}, {L, layer + 1, next - 1}]

(* Every idle (layer, qubit) of the circuit, as {anchor, layer, qubit}.

   This is the single source of truth for idling, and it is shared deliberately: the
   detector model turns each slot into a mechanism, and the Stim writer turns each
   slot into a DEPOLARIZE1 at the same anchor.  If the two computed their own the
   exported circuit could drift from the model it is supposed to cross-check, which
   would break the one thing the bridge is for. *)
circuitIdleSlots[instr_List, nq_Integer] :=
    SortBy[Catenate[gapWaits @@@ circuitGaps[instr, nq]], {#[[2]], #[[3]]} &]


(* ---- handing the circuit to the engine ---- *)

(* Only for validation: the engine simulates states, so this is how we check that
   the emitted circuit really measures the generators we think it does.  "R" has no
   unitary form and is dropped -- validation runs a single round from ancillas
   already in |0>.  "M" is not a gate either and is handled by the caller. *)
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
