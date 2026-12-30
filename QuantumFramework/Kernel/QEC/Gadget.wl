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
PackageScope[heraldOperator]


(* WHAT EVERY OBJECT WITH A CIRCUIT ANSWERS: depth, instruction and gate counts, measurements,
   heralds, and the QuantumCircuitOperator that draws it and runs it on a state.

   Each instruction becomes exactly one operator, so that the drawing agrees with what the noise
   and the detector model read.  Resets and measurements are kept, unlike in
   instructionEngineGates (Circuit.wl), which gives only the unitary gates.  "Sdg" and "Vdg"
   become one box with a dagger and not three S or V.  "MH" is drawn as a measurement labelled as
   a herald. *)


(* What a gadget circuit answers beyond the shared properties: gadgetProperty[kind,
   record, prop] gives one, and gadgetPropertyNames[kind] lists them.  Each gadget's file
   defines its own, and QECCircuit asks for them. *)



(* ---- the two spellings of an instruction ---- *)

(* TWO SPELLINGS.  Inside the package an instruction is a tuple.  Outside it is written as
   QuantumCircuitOperator takes it:
      {"R", q}        "Reset" -> q
      {"M", q}        "Measurement" -> q
      {"MH", q}       a computational QuantumMeasurementOperator on q labelled "Herald"
      {"Sdg", q}      SuperDagger["S"] -> q      (likewise "Vdg", "Tdg")
      {"CNOT", c, t}  "CNOT" -> {c, t}           (every other gate keeps its name)
   The two functions below go from one to the other, and both accept either spelling. *)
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


(* What a user may write for an instruction, and the package's own spellings, which are refused: the
   tuple, and the short names in a rule. *)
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

