(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[gadgetCircuitGates]
PackageScope[gadgetCircuitOperator]
PackageScope[gadgetDepth]
PackageScope[gadgetGateCounts]
PackageScope[gadgetMeasurements]
PackageScope[gadgetHeralds]
PackageScope[gadgetLocations]
PackageScope[gadgetProperty]
PackageScope[gadgetPropertyNames]
PackageScope[instructionRules]
PackageScope[instructionTuples]
PackageScope[instructionRule]
PackageScope[instructionTuple]
PackageScope[internalOp]
PackageScope[publicOp]
PackageScope[publicInstructionQ]
PackageScope[zMeasurementQ]
PackageScope[oldInstructionQ]


(* ============================================================================ *)
(* What every circuit-bearing object answers.                                   *)
(*                                                                              *)
(* Two heads carry an instruction list: the circuit QECCircuit and the          *)
(* transversal gate.  Depth, instruction count, gate counts, measurements and   *)
(* heralds are read off the list by the functions here, whatever built it.      *)
(*                                                                              *)
(* The rest is the bridge to the framework's own circuit object.                *)
(* An instruction list is flat and fast and nobody can look at it; a            *)
(* QuantumCircuitOperator draws, composes, and runs on a QuantumState.  The     *)
(* translation is one Replace, and what is interesting about it is what it must *)
(* NOT do:                                                                      *)
(*                                                                              *)
(*   - instructionEngineGates (Circuit.wl) DROPS "R" and "M".  That is correct  *)
(*     there -- it exists to validate the unitary part against the engine, and  *)
(*     neither is a gate -- and it would be a silent lie here.  A drawn circuit *)
(*     that has lost its resets and its measurements looks like a different     *)
(*     protocol.  The framework has "Reset" and "Measurement"; the engine gate  *)
(*     list does not, which is the whole reason the two translations differ.    *)
(*                                                                              *)
(*   - "Sdg" and "Vdg" go to the engine as three "S" / three "V", because the   *)
(*     engine's vocabulary has no inverse of either.  Drawn that way one        *)
(*     location becomes three boxes and the picture stops matching the          *)
(*     instruction list it came from -- and, since sec. 11.3, "which of S and   *)
(*     S-dagger is this" is a question this layer answers for a living.         *)
(*     QuantumOperator["S", {q}]["Dagger"] is one box, labelled, with the right *)
(*     matrix.                                                                  *)
(*                                                                              *)
(*   - "MH" is a measurement whose outcome rejects the shot rather than joining *)
(*     the record.  It draws as a measurement carrying that label, so a reader  *)
(*     can see at a glance which readouts are heralds.                          *)
(*                                                                              *)
(* The invariant this rests on, and the one the tests assert: ONE INSTRUCTION,  *)
(* ONE OPERATOR.  Any translation that drops, merges or expands an instruction  *)
(* breaks the correspondence between the picture and the thing the noise model, *)
(* the detector model and the Stim writer all read.                             *)
(*                                                                              *)
(* References: the framework's QuantumCircuitOperator; Got26 sec. 11.3 (why the *)
(* dagger has to be visible); the layer's own Circuit.wl for the schedule and   *)
(* the idle slots that make a location count.                                   *)
(* ============================================================================ *)


(* What a gadget circuit answers beyond the shared properties: gadgetProperty[kind,
   record, prop] gives one, and gadgetPropertyNames[kind] lists them.  Each gadget's file
   defines its own, and QECCircuit asks for them. *)



(* ---- the two spellings of an instruction ---- *)

(* Inside the layer an instruction is a flat tuple, {"CNOT", c, t}, which is what the
   frame propagator, the scheduler and every gadget builder pattern-match on.  At the
   public surface it is spelled exactly as QuantumCircuitOperator spells it, so that a
   list the layer hands out is a circuit the framework accepts as it is:

     {"R", q}        "Reset" -> q
     {"M", q}        "Measurement" -> q
     {"MH", q}       a computational QuantumMeasurementOperator on q labelled "Herald"
                     (a verification readout, kept apart from the record)
     {"Sdg", q}      SuperDagger["S"] -> q      (likewise "Vdg", "Tdg")
     {"CNOT", c, t}  "CNOT" -> {c, t}           (every other gate keeps its name)

   The two functions below are the only crossing between them, and both accept either
   spelling, so a caller never has to know which one it holds. *)
$publicOpNames = <|"R" -> "Reset", "M" -> "Measurement", "MH" -> "Herald"|>;
$internalOpNames = AssociationMap[Reverse, $publicOpNames];
$daggerOps = <|"Sdg" -> "S", "Vdg" -> "V", "Tdg" -> "T"|>;
$undaggerOps = AssociationMap[Reverse, $daggerOps];

publicOp[op_String] /; KeyExistsQ[$publicOpNames, op] := $publicOpNames[op]
publicOp[op_String] /; KeyExistsQ[$daggerOps, op] := SuperDagger[$daggerOps[op]]
publicOp[op_String] := op

(* built once per qubit: a measurement operator is not free to construct *)
heraldOperator[q_Integer] := qecMemoKey[heraldOperator[q]] =
    Wolfram`QuantumFramework`QuantumMeasurementOperator["Computational", {q}, "Label" -> "Herald"]

instructionRule[{"MH", q_Integer}] := heraldOperator[q]
instructionRule[{op_String, q_}] := publicOp[op] -> q
instructionRule[{op_String, qs__}] := publicOp[op] -> {qs}
instructionRule[r : ((_String | _SuperDagger) -> _)] := r
instructionRule[m_Wolfram`QuantumFramework`QuantumMeasurementOperator] := m

instructionRules[instr_List] := instructionRule /@ instr

internalOp[op_String] := Lookup[$internalOpNames, op, op]
internalOp[SuperDagger[g_String]] := Lookup[$undaggerOps, g, g <> "dg"]

instructionTuple[(op : (_String | _SuperDagger)) -> qs_List] := Prepend[qs, internalOp[op]]
instructionTuple[(op : (_String | _SuperDagger)) -> q_] := {internalOp[op], q}
instructionTuple[{q_Integer}] := {"M", q}
instructionTuple[m_Wolfram`QuantumFramework`QuantumMeasurementOperator] :=
    {If[m["Label"] === "Herald", "MH", "M"], First[m["InputOrder"]]}
instructionTuple[t : {_String, __}] := t

instructionTuples[instr_List] := instructionTuple /@ instr


(* What the public surface accepts, and the spellings it no longer does: the tuple,
   and the layer's own short names in a rule. *)
publicInstructionQ[x_] := MatchQ[x, ((_String | _SuperDagger) -> (_Integer | {__Integer})) | {_Integer}] || zMeasurementQ[x]

(* An instruction list has one kind of measurement, that of Z on one qubit.  A measurement
   operator is one when it acts on one qubit and its outcomes are |0><0| and |1><1|, in that
   order. *)
zMeasurementQ[m_Wolfram`QuantumFramework`QuantumMeasurementOperator] :=
    Length[m["InputOrder"]] === 1 && (Normal /@ m["POVMElements"]) == {{{1, 0}, {0, 0}}, {{0, 0}, {0, 1}}}
zMeasurementQ[_] := False
oldInstructionQ[x_] := MatchQ[x, {_String, __Integer} | (("R" | "M" | "MH" | "Sdg" | "Vdg" | "Tdg") -> _)]


(* ---- the counts, written once ---- *)

acceptEitherSpelling[gadgetDepth, gadgetGateCounts, gadgetMeasurements, gadgetHeralds,
    gadgetLocations, gadgetCircuitGates, gadgetCircuitOperator]


gadgetDepth[instr_List, nq_Integer, after_Association : <||>] := Length[circuitSchedule[instr, nq, after]]

(* keyed by the public names, the ones the instruction lists themselves use *)
gadgetGateCounts[instr_List] := KeyMap[publicOp, Counts[First /@ instr]]

gadgetMeasurements[instr_List] := Count[instr, {"M", _}]

gadgetHeralds[instr_List] := Count[instr, {"MH", _}]

(* A location is an instruction OR a wait (Got26 Def 10.1), and the waits come from
   the schedule rather than from the list -- which is why this is not Length. *)
gadgetLocations[instr_List, nq_Integer] := Length[instr] + Length[circuitIdleSlots[instr, nq]]


(* ---- the bridge to QuantumCircuitOperator ---- *)

gadgetCircuitGates[instr_List] := Replace[instr, {
    {"R", q_Integer} :> "Reset" -> q,
    {"M", q_Integer} :> "Measurement" -> q,
    {"MH", q_Integer} :> Wolfram`QuantumFramework`QuantumMeasurementOperator[
        "Computational", {q}, "Label" -> "MH"],
    {"Sdg", q_Integer} :> Wolfram`QuantumFramework`QuantumOperator["S", {q}]["Dagger"],
    {"Vdg", q_Integer} :> Wolfram`QuantumFramework`QuantumOperator["V", {q}]["Dagger"],
    {op_String, q_Integer} :> op -> q,
    {op_String, x_Integer, y_Integer} :> op -> {x, y}
}, {1}]

gadgetCircuitOperator[instr_List] :=
    Wolfram`QuantumFramework`QuantumCircuitOperator[gadgetCircuitGates[instr]]

(* on n qubits, the ones no instruction acts on included: each has an identity *)
gadgetCircuitOperator[instr_List, n_Integer] :=
    gadgetCircuitOperator[Join[instr, {"I", #} & /@ Complement[Range[n], Cases[instr, _Integer, {2}]]]]

