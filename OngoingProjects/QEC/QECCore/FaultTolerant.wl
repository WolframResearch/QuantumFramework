(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[buildFaultTolerantCircuit]

PackageScope[ftGateWord]
PackageScope[ftGateInstructions]
PackageScope[ftTwoQubitInstructions]
PackageScope[ftMeasurement]
PackageScope[ftCorrection]
PackageScope[ftReadoutSupport]
PackageScope[ftAssemble]
PackageScope[ftLocations]
PackageScope[$ftGadgetKinds]


(* ============================================================================ *)
(* FT(C): the ideal fault-tolerant simulation of a circuit (Got26 Def 10.6).    *)
(*                                                                              *)
(* Everything before this file is a gadget.  Def 10.5 says what a fault-tolerant *)
(* protocol is -- a code plus gadgets for preparation, measurement, a universal  *)
(* gate set, storage and error correction -- and Def 10.6 says how to spend      *)
(* them: take each location of C, replace it with the corresponding gadget,      *)
(* replace each qubit of C with a BLOCK of the code, and after every             *)
(* preparation, gate or storage gadget put an error correction gadget on each    *)
(* block involved.  Not after measurement gadgets: their output is classical,    *)
(* and classical circuits are assumed not to fail.                              *)
(*                                                                              *)
(* This file is that substitution, and almost nothing else.  The gadgets are     *)
(* already built and already checked; what is new is the bookkeeping, which is   *)
(* where a hand-assembled circuit goes wrong.                                    *)
(*                                                                              *)
(* THE GADGET IS CHOSEN BY WHAT IT DOES, NOT BY ITS NAME.  This is the one       *)
(* place where phase E pays for itself.  The gadget for a logical S on the       *)
(* 7-qubit code is the transversal S^dagger, because the transversal S performs  *)
(* the logical S^dagger (sec. 11.3, eq. 11.22): Y^7 = -Ybar.  So the assembler   *)
(* never emits "the transversal version of the gate it was asked for" -- it asks *)
(* the code which word has the requested LOGICAL action, and emits               *)
(* that.  A protocol assembled by name would silently compute the conjugate      *)
(* circuit.                                                                      *)
(*                                                                              *)
(* WAITS ARE LOCATIONS, so storage gadgets are real even though they emit no     *)
(* instructions: the book's storage gadget "can always be implemented by just    *)
(* putting a wait location for all physical qubits in the code", and this layer  *)
(* already treats idling that way -- circuitIdleSlots is the single source of    *)
(* truth for where a wait is, shared with the detector model and the Stim        *)
(* writer.  A live block idle in a layer therefore gets a storage gadget in the  *)
(* table and an error correction gadget after it, which is what makes the size   *)
(* overhead an honest number rather than a count of typed-out gates.             *)
(*                                                                              *)
(* THE THREE OVERHEADS are Def 10.6's own, so they are properties rather than    *)
(* something a caller recomputes: size (locations of FT(C) over locations of C), *)
(* qubits, and depth.                                                            *)
(*                                                                              *)
(* WHAT IS NOT HERE, stated rather than hidden:                                  *)
(*                                                                              *)
(*   - Clifford gates only.  Def 10.5 asks for a UNIVERSAL set; transversal      *)
(*     gates cannot give one (that is the point of ch. 13), so a circuit with a  *)
(*     T gate is refused rather than approximated.                               *)
(*   - The preparation gadget is the code's own encoder, which is not fault      *)
(*     tolerant.  Same open assumption the EC gadget already reports, inherited  *)
(*     rather than quietly dropped.                                              *)
(*   - Corrections stay in the Pauli frame (sec. 12.5.2).  No instruction here   *)
(*     is classically conditioned: for a Clifford circuit with Pauli errors,     *)
(*     tracking the correction is equivalent to applying it, and an applied      *)
(*     correction is one more location that can fail.                           *)
(*   - One logical qubit per block.  Def 10.4's own simplification, and what     *)
(*     makes "the gadget for logical g" a well-posed question.                   *)
(*                                                                              *)
(* References: Got26 Def 10.4 (gadget), Def 10.5 (protocol), Def 10.6 (FT(C)     *)
(* and the three overheads), fig. 10.2; sec. 11.3 (which word to emit);          *)
(* sec. 12.3 (the EC gadget); sec. 12.5.2 (the frame); sec. 14.5.3 (the numbers  *)
(* this is aimed at reproducing).                                                *)
(* ============================================================================ *)

QECCircuit::ftcss = "The fault-tolerant protocol assembled here uses Steane error correction, which needs a CSS code.";
QECCircuit::ftlogical = "This protocol encodes one logical qubit per block; the code given carries `1`.";
QECCircuit::ftlocation = "`1` is not a location this protocol has a gadget for. Locations are \"Reset\" -> j, \"Measurement\" -> j for a measurement of Z, a one-qubit Clifford g -> j, or a two-qubit gate g -> {j, l}.";
QECCircuit::oldform = "Gates are written as for QuantumCircuitOperator, gate -> qubits: `1`, not `2`.";
QECCircuit::ftgate = "The code has no transversal gadget for a logical `1`. Transversal gates are limited to the Clifford group, and to the Cliffords this code's symmetry admits; code[\"TransversalGate\", All] lists them.";
QECCircuit::ftqubit = "`1` is not a logical qubit of a circuit on `2`.";
QECCircuit::unprepared = "Logical qubit `1` is used before it is prepared. Start the circuit with \"Reset\" -> `1`.";
QECCircuit::measured = "Logical qubit `1` is used after it has been measured.";
QECCircuit::readout = "The code's logical Z is not a product of Z operators, so a transversal Z measurement does not read it.";


$ftGadgetKinds = {"Preparation", "Gate", "Storage", "Measurement", "ErrorCorrection"};


(* ---- locations, counted the way Def 10.1 counts them ---- *)

(* A location is an instruction OR a wait, and the waits come from the schedule
   rather than from the instruction list -- which is why this is not Length. *)
ftLocations[instr_List, nq_Integer] := gadgetLocations[instr, nq]

acceptEitherSpelling[ftLocations];


(* ---- the gadgets, one per kind of location ---- *)

(* Preparation of an encoded |0> on block b.  When it is verified the block itself is the
   kept copy, and the first n qubits of its own error-correction workspace -- idle at this
   point -- are the checker. *)
ftPreparation[a_Association, b_Integer, blocks_Integer, mode_String] := With[{n = a["Qubits"]},
    encodedZeroPreparation[a, mode, (b - 1) n, blocks n + (b - 1) ancillaWidth[a, mode]]
]

(* Measurement of the logical Z: measure every qubit of the block.  The logical bit
   is the parity of the outcomes over the support of Zbar, and the parities of the
   Z-type generators over the same outcomes are the X syndrome -- which is why a
   transversal measurement is already a fault-tolerant one and needs no gadget of
   its own. *)
ftMeasurement[a_Association, b_Integer] := blockGate["M", (b - 1) a["Qubits"], a["Qubits"]]

(* Where the logical bit lives inside those n outcomes. *)
ftReadoutSupport[a_Association] := zReadout[First[codeLogicalVectors[a]["Z"]], a["Qubits"]]

(* the qubits a logical Z acts on, when it is made of Z operators only *)
zReadout[z_List, n_Integer] /; Total[z[[1 ;; n]]] =!= 0 := qecMessageFailure[QECCircuit::readout]
zReadout[z_List, n_Integer] := Flatten @ Position[z[[n + 1 ;; 2 n]], 1]

(* The error correction gadget on block b, with that block's own ancilla workspace --
   one workspace per block, so that the ECs of one layer can run in parallel rather
   than queueing on a shared ancilla. *)
ftCorrection[a_Association, b_Integer, blocks_Integer, order_String, mode_String] := Catenate[
    steanePieces[a, blocks a["Qubits"] + (b - 1) ancillaWidth[a, mode], order, mode, (b - 1) a["Qubits"]][[All, 2]]
]

(* The gate gadget: the transversal word whose LOGICAL action is the gate asked
   for.  On the 7-qubit code the answer for "S" is the word "Sdg", and that is the
   whole reason this is a search rather than a lookup by name. *)
(* The named gates are searched first, so that the gadget for a logical S comes
   back as the single gate "Sdg" rather than as the word "SSS" that does the same
   thing with three times the locations.  The words are the fallback, and they are
   what makes the search exhaustive: they cover all 24 one-qubit Cliffords, named
   or not. *)
ftGateWord[a_Association, g_String] := qecMemoKey[ftGateWord[a, g]] = SelectFirst[
    Join[$transversalOneQubitGates, transversalCliffordWords[1]],
    transversalValidQ[a, #, 1] &&
        transversalName[transversalLogicalAction[a, #, 1], 1] === g &,
    Missing["NoGadget", g]
]

ftGateInstructions[a_Association, g_String, b_Integer] := Replace[
    ftGateWord[a, g],
    {_Missing -> $Failed, word_ :> transversalInstructions[word, a["Qubits"], {b}]}
]

ftTwoQubitInstructions[a_Association, g_String, c_Integer, t_Integer] /;
        transversalValidQ[a, g, 2] && transversalName[transversalLogicalAction[a, g, 2], 2] === g :=
    transversalInstructions[g, a["Qubits"], {c, t}]

ftTwoQubitInstructions[_Association, _String, _Integer, _Integer] := $Failed


(* ---- the assembly ---- *)

(* One pass over the SCHEDULE of C rather than over its instruction list: Def 10.6
   puts an error correction gadget between every adjacent pair of locations, and
   what "adjacent" means in a circuit with parallel gates is a layer.  A block that
   is live and untouched in a layer is waiting, which is a storage gadget, which
   also earns an EC.

   The measurement record is tracked while emitting, not recovered afterwards: the
   n outcomes of a measurement gadget sit in the middle of a record otherwise made
   of EC outcomes, and their positions are what a decoder needs. *)
ftAssemble[a_Association, circuit_List, blocks_Integer, order_String, mode_String] := Catch[
    With[
        {support = Replace[ftReadoutSupport[a], f_ ? FailureQ :> Throw[f, "FaultTolerantCircuit"]],
         ctx = <|"Code" -> a, "Circuit" -> circuit, "Blocks" -> blocks, "Order" -> order, "Mode" -> mode|>},
        ftCollect[a["Qubits"], support, ftEmissions[ctx]]
    ],
    "FaultTolerantCircuit"
]

(* Every gadget, in emission order: the layers are folded over with the status of
   each block ("Unprepared", "Live", "Measured") as the only state, and each gadget
   is sown as it is emitted. *)
ftEmissions[ctx_Association] := Catenate @ Last @ Reap[
    Fold[ftLayer[ctx, #1, #2] &, ConstantArray["Unprepared", ctx["Blocks"]], circuitSchedule[ctx["Circuit"], ctx["Blocks"]]]
]

(* One layer: its locations in order, then a storage gadget for every live block
   nobody touched, then an error correction on every live block.  Returns the
   status after the layer.

   Storage gadgets: a live block nobody touched this layer is waiting, and a wait
   is a location.  It emits nothing -- the idle slots of the assembled circuit are
   where its faults live -- but it is a gadget, and it earns an error correction
   gadget like any other.  The error corrections come after preparation, gate and
   storage gadgets, never after a measurement. *)
ftLayer[ctx_Association, status_List, layer_List] := With[
    {after = Fold[ftStep[ctx, #1, ctx["Circuit"][[#2]]] &, status, layer],
     touched = Catenate[Rest /@ ctx["Circuit"][[layer]]],
     n = ctx["Code"]["Qubits"]},
    {live = Select[Range[ctx["Blocks"]], after[[#]] === "Live" &]},
    Scan[Sow[ftEmission["Storage", {"Wait", #}, {#}, {}]] &, Complement[live, touched]];
    Scan[
        Sow[ftEmission["ErrorCorrection", {"EC", #}, {#},
            ftCorrection[ctx["Code"], #, ctx["Blocks"], ctx["Order"], ctx["Mode"]],
            piecesHeraldChecks[steanePieces[ctx["Code"], n, ctx["Order"], ctx["Mode"]]]]] &,
        live
    ];
    after
]

(* One location of the circuit: its gadget is sown, the new status is returned, and a
   location that cannot be built throws the refusal out of the whole assembly. *)
ftStep[ctx_Association, status_List, step : {op_, qs___}] := With[
    {a = ctx["Code"], blocks = ctx["Blocks"], bs = {qs}},
    Which[
        ! AllTrue[bs, 1 <= # <= blocks &],
            ftRefuse[qecMessageFailure[QECCircuit::ftqubit, First[Select[bs, ! (1 <= # <= blocks) &]], blocks]],
        ! DuplicateFreeQ[bs],
            ftRefuse[qecMessageFailure[QECCircuit::blocks, op, Length[bs], bs]],
        (* a preparation or a measurement is of one block *)
        MatchQ[op, "R" | "M"] && Length[bs] > 1,
            ftRefuse[qecMessageFailure[QECCircuit::ftlocation, instructionRule[step]]],
        op === "R",
            Sow[ftEmission["Preparation", step, bs, ftPreparation[a, First[bs], blocks, ctx["Mode"]],
                preparationChecks[a, ctx["Mode"]]]];
            ReplacePart[status, First[bs] -> "Live"],
        MemberQ[status[[bs]], "Unprepared"],
            ftRefuse[qecMessageFailure[QECCircuit::unprepared, First[Select[bs, status[[#]] === "Unprepared" &]]]],
        MemberQ[status[[bs]], "Measured"],
            ftRefuse[qecMessageFailure[QECCircuit::measured, First[Select[bs, status[[#]] === "Measured" &]]]],
        op === "M",
            Sow[ftEmission["Measurement", step, bs, ftMeasurement[a, First[bs]]]];
            ReplacePart[status, First[bs] -> "Measured"],
        Length[bs] === 1,
            Sow[ftEmission["Gate", step, bs, ftGadget[ftGateInstructions[a, op, First[bs]], op]]];
            status,
        Length[bs] === 2,
            Sow[ftEmission["Gate", step, bs, ftGadget[ftTwoQubitInstructions[a, op, bs[[1]], bs[[2]]], op]]];
            status,
        True,
            ftRefuse[qecMessageFailure[QECCircuit::ftlocation, First[instructionRules[{step}]]]]
    ]
]

ftRefuse[failure_] := Throw[failure, "FaultTolerantCircuit"]

ftGadget[f_ ? FailureQ, op_] := ftRefuse[qecMessageFailure[QECCircuit::ftgate, op]]
ftGadget[instr_List, _] := instr

ftEmission[kind_String, location_, bs_List, instr_List, checks_List : {}] :=
    <|"Gadget" -> kind, "Location" -> location, "Blocks" -> bs, "Instructions" -> instr, "Checks" -> checks|>

(* The measurement record is tracked from the gadgets, not recovered from the
   instructions: the n outcomes of a measurement gadget sit in the middle of a
   record otherwise made of EC outcomes, and their positions are what a decoder
   needs.  Likewise the herald checks of a verified gadget are positions among ITS
   heralds; shifted by the heralds emitted before it they become positions in the
   whole record of heralds. *)
ftCollect[n_Integer, support_List, ems_List] := With[
    {instrs = Lookup[ems, "Instructions", {}]},
    {recordsAfter = Accumulate[Count[#, {"M", _}] & /@ instrs]},
    <|
        "Instructions" -> Catenate[instrs],
        "Gadgets" -> (<|"Gadget" -> #["Gadget"], "Location" -> #["Location"], "Blocks" -> #["Blocks"],
            "Instructions" -> Length[#["Instructions"]]|> & /@ ems),
        (* one entry per measurement, in order: a block can be prepared and measured again *)
        "Readouts" -> MapThread[
            If[#1["Gadget"] === "Measurement", First[#1["Blocks"]] -> #2 - n + support, Nothing] &,
            {ems, recordsAfter}
        ],
        "Measurements" -> Last[recordsAfter, 0],
        "HeraldChecks" -> joinHeraldChecks[{#["Instructions"], #["Checks"]} & /@ ems]
    |>
]


(* ---- construction ---- *)

Options[buildFaultTolerantCircuit] = {"Order" -> "BitFlipFirst", "Ancilla" -> "Encoder"};

(* The old spellings -- a tuple per instruction, or the layer's short names "R", "M",
   "Sdg" in a rule -- say how they are written now. *)
(* The record of QECCircuit[code, "FaultTolerant"[circuit]], or the refusal. *)
buildFaultTolerantCircuit[circuit_List, code_QECCode, opts : OptionsPattern[buildFaultTolerantCircuit]] /; AnyTrue[circuit, oldInstructionQ] := With[
    {first = First[Select[circuit, oldInstructionQ]]},
    With[{new = instructionRule[instructionTuple[first]]},
        Message[QECCircuit::oldform, new, first];
        Failure["InvalidArguments", <|"MessageTemplate" :> QECCircuit::oldform,
            "MessageParameters" -> {new, first}|>]
    ]
]

(* a measurement of anything but Z on one block *)
buildFaultTolerantCircuit[circuit_List, _QECCode, OptionsPattern[buildFaultTolerantCircuit]] /; AnyTrue[circuit, otherMeasurementQ] :=
    qecMessageFailure[QECCircuit::ftlocation, First[Select[circuit, otherMeasurementQ]]]

otherMeasurementQ[x_] := MatchQ[x, _Wolfram`QuantumFramework`QuantumMeasurementOperator] && ! zMeasurementQ[x]

buildFaultTolerantCircuit[gates_List, code_QECCode, opts : OptionsPattern[buildFaultTolerantCircuit]] /; AllTrue[gates, publicInstructionQ] :=
    faultTolerantCircuit[instructionTuples[gates], code, opts]


faultTolerantCircuit[circuit_List, code_QECCode, opts : OptionsPattern[buildFaultTolerantCircuit]] := With[
    {a = cssForm[First[code]], order = OptionValue["Order"], mode = OptionValue["Ancilla"],
     blocks = Max[Cases[circuit, {_String, qs__Integer} :> Max[{qs}]], 0]},
    Which[
        MissingQ[a], qecMessageFailure[QECCircuit::ftcss],
        codeLogicalQubits[a] =!= 1, qecMessageFailure[QECCircuit::ftlogical, codeLogicalQubits[a]],
        blocks === 0, qecMessageFailure[QECCircuit::ftlocation, instructionRules[circuit]],
        ! choiceQ[$ancillaModes, mode], qecMessageFailure[QECCircuit::ancilla, mode, $ancillaModes],
        ! choiceQ[{"BitFlipFirst", "PhaseFirst"}, order], qecMessageFailure[QECCircuit::order, order],
        True,
            Replace[ftAssemble[a, circuit, blocks, order, mode],
                assembled_Association :> <|
                    "Code" -> a,
                    "Circuit" -> circuit,
                    "Blocks" -> blocks,
                    "Order" -> order,
                    "Ancilla" -> mode,
                    (* data blocks first, then one EC workspace per block *)
                    "Qubits" -> blocks (a["Qubits"] + ancillaWidth[a, mode]),
                    assembled
                |>
            ]
    ]
]


(* ---- properties ---- *)

gadgetPropertyNames["FaultTolerant"] = {
    "Circuit", "Blocks", "LogicalQubits", "Locations", "CircuitLocations", "Readouts", "Gadgets",
    "GadgetCounts", "GadgetInstructions", "SizeOverhead", "QubitOverhead", "DepthOverhead", "Overheads",
    "OpenAssumptions", "Ancilla", "HeraldChecks"
};


gadgetProperty["FaultTolerant", a_Association, prop : ("Blocks" | "Readouts")] := a[prop]
gadgetProperty["FaultTolerant", a_Association, "Circuit"] := instructionRules[a["Circuit"]]

gadgetProperty["FaultTolerant", a_Association, "Ancilla"] := Lookup[a, "Ancilla", "Encoder"]
gadgetProperty["FaultTolerant", a_Association, "HeraldChecks"] := Lookup[a, "HeraldChecks", {}]
gadgetProperty["FaultTolerant", a_Association, "LogicalQubits"] := a["Blocks"]

gadgetProperty["FaultTolerant", a_Association, "Gadgets"] := Dataset[a["Gadgets"]]

(* The instructions of the gadgets of one kind, in order.  The table is in emission
   order and each row carries its own length, so the slices are cumulative sums --
   a gadget never has to be recognised by looking at its gates. *)
gadgetProperty["FaultTolerant", a_Association, "GadgetInstructions", kind_] := instructionRules @ Catenate @ Pick[
    TakeList[a["Instructions"], #["Instructions"] & /@ a["Gadgets"]],
    MemberQ[Flatten[{kind}], #["Gadget"]] & /@ a["Gadgets"]
]
gadgetProperty["FaultTolerant", a_Association, "GadgetCounts"] := Counts[#["Gadget"] & /@ a["Gadgets"]]

(* Locations, both sides, counted the same way: instructions plus waits. *)
gadgetProperty["FaultTolerant", a_Association, "Locations"] := ftLocations[a["Instructions"], a["Qubits"]]
gadgetProperty["FaultTolerant", a_Association, "CircuitLocations"] := ftLocations[a["Circuit"], a["Blocks"]]

gadgetProperty["FaultTolerant", a_Association, "SizeOverhead"] :=
    gadgetProperty["FaultTolerant", a, "Locations"] / gadgetProperty["FaultTolerant", a, "CircuitLocations"]

gadgetProperty["FaultTolerant", a_Association, "QubitOverhead"] := a["Qubits"] / a["Blocks"]

gadgetProperty["FaultTolerant", a_Association, "DepthOverhead"] :=
    gadgetDepth[a["Instructions"], a["Qubits"]] / Length[circuitSchedule[a["Circuit"], a["Blocks"]]]

gadgetProperty["FaultTolerant", a_Association, "Overheads"] := <|
    "Size" -> gadgetProperty["FaultTolerant", a, "SizeOverhead"],
    "Qubits" -> gadgetProperty["FaultTolerant", a, "QubitOverhead"],
    "Depth" -> gadgetProperty["FaultTolerant", a, "DepthOverhead"]
|>

gadgetProperty["FaultTolerant", a_Association, "OpenAssumptions"] /; Lookup[a, "Ancilla", "Encoder"] === "Verified" := {
    "Every encoded |0> -- the preparation gadgets and the ancillas of every error \
correction gadget -- is verified against a second copy and post-selected (Got26 \
fig. 13.3); a rejected preparation has to be repeated, and the acceptance is part \
of the cost.",
    "The gate gadgets are transversal, so the protocol is Clifford only. A universal \
set (Def 10.5) needs the constructions of chapter 13.",
    "Corrections are carried in the Pauli frame (sec. 12.5.2) rather than applied, so \
the emitted circuit has no classically conditioned instruction."
}

gadgetProperty["FaultTolerant", a_Association, "OpenAssumptions"] := {
    "Preparation of an encoded |0> uses the code's own encoder, which is not fault \
tolerant (Got26 Procedure 6.6); so do the ancillas of every error correction \
gadget. Fault-tolerant preparation is chapter 13 work.",
    "The gate gadgets are transversal, so the protocol is Clifford only. A universal \
set (Def 10.5) needs the constructions of chapter 13.",
    "Corrections are carried in the Pauli frame (sec. 12.5.2) rather than applied, so \
the emitted circuit has no classically conditioned instruction."
}
