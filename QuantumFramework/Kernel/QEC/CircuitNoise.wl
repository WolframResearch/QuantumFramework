(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[noisyCircuit]
PackageScope[circuitWithNoise]
PackageScope[noiseLocations]
PackageScope[writtenChannel]
PackageScope[exactDigits]
PackageScope[noiselessCircuit]


(* NOISE IS A PART OF THE CIRCUIT.  An experiment is one list, in time order, of gates, resets,
   measurements and noise.  A noise element is

       {"Noise", label, qubits, channel}

   and stands for one random choice: one of the outcomes of the channel happens, or nothing.  An
   outcome is one Pauli on each of the qubits, and the outcomes exclude each other.  Choices with
   different labels are independent.  Elements with the same label are one choice that acts at
   several times: when its k-th outcome happens, each of these elements applies its k-th Pauli.

   A description of noise, as "Circuit"[p], is a rule that writes such elements into the list.
   The table of faults is made from the list by noiseLocations, and decisions, rates and random runs
   from that table; the writer of Stim's text goes through the list itself.  Only the random runs of
   one round of perfect checks, with the same noise on every qubit, are drawn from the description
   (Memory.wl).

   NOISE TAKES NO TIME.  The time steps, and with them the qubits that wait, are those of the
   circuit without noise, and the elements are put between its instructions afterwards.

   Noise sits at the locations of Got26 Def 10.1: preparation, gate, wait and measurement.  The
   book lets anything happen at a faulty location.  Here a one-qubit gate or a wait has X, Y or Z
   with rate/3 each, and a two-qubit gate one of the 15 Paulis with rate/15 each. *)


(* ---- channels ---- *)

(* {outcomes, probabilities} of a channel on a number of qubits.  A channel without a name is written
   as these two lists. *)
noiseOutcomes["BitFlip"[p_], 1] := {{{{1, 0}}}, {p}}
noiseOutcomes["Pauli"[pX_, pY_, pZ_], 1] := {List /@ $oneQubitPaulis, {pX, pY, pZ}}
noiseOutcomes["Depolarizing"[p_], 1] := {List /@ $oneQubitPaulis, ConstantArray[depolarizingWeight[p, 1], 3]}
noiseOutcomes["Depolarizing"[p_], 2] := {$twoQubitPaulis, ConstantArray[depolarizingWeight[p, 2], 15]}
noiseOutcomes[{outcomes_List, probabilities_List}, _] := {outcomes, probabilities}

(* a channel as a user writes it, without the outcomes that never happen *)
writtenChannel[channel : "Depolarizing"[_]] := channel
writtenChannel["BitFlip"[p_]] := <|"X" -> p|>
writtenChannel["Pauli"[rates__]] := DeleteCases[AssociationThread[{"X", "Y", "Z"}, {rates}], _ ? zeroRateQ]
writtenChannel[{outcomes_List, probabilities_List}] := DeleteCases[
    AssociationThread[StringJoin[Lookup[$letterOfPair, #]] & /@ outcomes, probabilities], _ ? zeroRateQ]
$letterOfPair := $letterOfPair = AssociationMap[Reverse, $pauliLetterXZ]


(* ---- rules that write noise into a circuit ---- *)

(* The list with each {place, element} put at its place.  Instruction i stands at 3 i, so there is
   a place on each side of it; elements at one place keep their order. *)
afterInstruction[i_] := 3 i + 1
beforeInstruction[i_] := 3 i - 1
insertNoise[instr_List, noise_List] := Join[instr, noise[[All, 2]]][[
    Ordering[Join[3 Range[Length[instr]], noise[[All, 1]]]]]]

(* A WRONG READING is an X just before the measurement: it flips the record and is wiped by the
   next reset. *)
wrongReading[i_Integer, qubit_Integer, rate_] := {beforeInstruction[i], {"Noise", {"Measurement", i}, {qubit}, "BitFlip"[rate]}}

(* What the i-th instruction brings with it, by its kind.  A wrong reset is an X after the reset. *)
instructionNoise[{op_, q_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitOneQubitOps, op] :=
    {afterInstruction[i], {"Noise", {"OneQubit", i}, {q}, "Depolarizing"[rates["OneQubit"]]}}
instructionNoise[{op_, c_, t_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitTwoQubitOps, op] :=
    {afterInstruction[i], {"Noise", {"TwoQubit", i}, {c, t}, "Depolarizing"[rates["TwoQubit"]]}}
instructionNoise[{op_, q_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitMeasureOps, op] := wrongReading[i, q, rates["Measurement"]]
instructionNoise[{"R", q_, ___}, i_Integer, rates_Association] :=
    {afterInstruction[i], {"Noise", {"Reset", i}, {q}, "BitFlip"[rates["Reset"]]}}
instructionNoise[_, _Integer, _Association] := Nothing

(* WAITING.  A qubit that no instruction of a time step touches is a location, placed by
   circuitIdleSlots.  Nothing is written for the rate zero.  A wait of an ancilla before its reset
   has no effect.  With one bare ancilla for each check, an X between its reset and its measurement
   is a wrong reading, and a Z there can reach the data through the CNOTs that follow. *)
waitingNoise[_List, _Integer, _ ? zeroRateQ] := {}
waitingNoise[instr_List, nq_Integer, rate_] := Function[{at, layer, qubit},
    {afterInstruction[at], {"Noise", {"Idle", layer, qubit}, {qubit}, "Depolarizing"[rate]}}] @@@ circuitIdleSlots[instr, nq]

(* A circuit with noise at every place, from the rate of each kind of place. *)
circuitWithNoise[instr_List, nq_Integer, rates_Association] := noiseEverywhere[instr, nq, rates]
noiseEverywhere[instr_List, nq_Integer, rates_Association] := insertNoise[instr,
    Join[MapIndexed[instructionNoise[#1, First[#2], rates] &, instr], waitingNoise[instr, nq, rates["Idle"]]]]

acceptEitherSpelling[circuitWithNoise];

(* THE CIRCUIT OF A MEMORY WITH ITS NOISE, from the extraction ex and the record of a noise
   description. *)
noisyCircuit[a_Association, noise_Association, rounds_Integer] := noisyCircuit[a, noise, rounds, codeExtraction[a, rounds, "BareAncilla"]]

noisyCircuit[_Association, noise_Association, _Integer, ex_Association] /; noiseLevel[noise] === "Circuit" :=
    noiseEverywhere[ex["Instructions"], ex["Qubits"], noiseCircuitRates[noise]]

(* The choices on the data in each round, {label, qubits, channel}.  The label gives the qubit or
   the qubits, and for a second choice on the same ones its number. *)
dataChoices[noise_Association, n_Integer] /; ! elementNoiseQ[noise] := With[{channel = "Pauli" @@ Rest[noise["Probabilities"]]},
    {{#}, {#}, channel} & /@ Range[n]]
dataChoices[noise_Association, _Integer] := With[{on = Lookup[noise["Elements"], "Qubits"]},
    MapThread[{If[#2 === 1, {#1}, {#1, #2}], Flatten[{#1}], #3} &, {
        Replace[on, {q_} :> q, {1}],
        MapIndexed[Count[Take[on, First[#2]], #1] &, on],
        pauliChannel /@ noise["Elements"]}]]
pauliChannel[choice_Association] := If[KeyExistsQ[choice, "Paulis"],
    {Lookup[$pauliLetterXZ, Characters[#]] & /@ choice["Paulis"], Rest[choice["Probabilities"]]},
    "Pauli" @@ Rest[choice["Probabilities"]]]

(* Phenomenological noise: the data qubits are hit just before each round, and each check result
   can be wrong, one independent flip for each check and round.  A check read through a cat state
   is the parity of several measurements, and flipping the first of them flips it; the
   measurements that verify the cat are never wrong at this level.  The blocks give the number of
   measurements behind each check of a round.  With perfect checks only the data is hit. *)
noisyCircuit[a_Association, noise_Association, rounds_Integer, ex_Association] := With[
    {instr = ex["Instructions"], choices = dataChoices[noise, a["Qubits"]], q = noiseMeasurementError[noise]},
    insertNoise[instr, Join[
        Flatten[Table[{afterInstruction[(r - 1) Length[instr] / rounds], {"Noise", {"Data", r, Splice[First[choice]]}, choice[[2]], Last[choice]}},
            {r, rounds}, {choice, choices}], 1],
        If[ zeroRateQ[q], {},
            wrongReading[#, instr[[#, 2]], q] & /@ First /@
                TakeList[Flatten[Position[instr, {"M", ___}, {1}, Heads -> False]], Join @@ ConstantArray[ex["BlockSizes"], rounds]]]
    ]]
]


(* ---- reading the list ---- *)

noiselessCircuit[circuit_List] := DeleteCases[circuit, {"Noise", ___}]

(* EVERY OUTCOME OF EVERY CHOICE, one row each,

       <|"Faults" -> {{index, qubit, {x, z}}, ...}, "Probability" -> p, "Location" -> label|>,

   where the fault happens after the instruction with this index in the circuit without noise, and
   0 is before it starts.  The rows with one label are one choice.

   The rows come in a fixed order, errors on the data, then those of the instructions, then
   waits, each by their numbers and then by their place in the list.  The order has no meaning for
   the probabilities; it settles which of two equally likely decisions is taken and which errors a
   given random seed draws. *)
noiseLocations[circuit_List] := With[
    {at = Flatten[Position[First /@ circuit, "Noise", {1}, Heads -> False]]},
    {channels = {Last[#], Length[#[[3]]]} & /@ circuit[[at]]},
    {keys = exactDigits /@ channels},
    {choices = GatherBy[Transpose[{at - Range[Length[at]], circuit[[at]], keys}], #[[2, 2]] &],
     (* the outcomes of each channel are written out once *)
     outcomes = Map[Apply[noiseOutcomes], AssociationThread[keys, channels]]},
    Catenate[choiceOutcomes[outcomes] /@ choices[[Ordering[rowOrder[#[[1, 2, 2]]] & /@ choices]]]]
]
(* An expression as its bytes, to serve as a key: SameQ, and with it the keys of an association, takes
   decimals that differ in the last binary digit as the same. *)
exactDigits[expr_] := BinarySerialize[expr]
rowOrder[{kind_, numbers___}] := {Lookup[<|"Data" -> 0, "Idle" -> 2|>, kind, 1], {numbers}}

(* The rows of one choice, from its elements as {index, element, key of its channel}.  A choice at several times has
   the faults of all its elements in each row. *)
choiceOutcomes[outcomes_][{{index_, {_, label_, qubits_, _}, key_}}] := With[{read = Lookup[outcomes, Key[key]]},
    MapThread[<|"Faults" -> #1, "Probability" -> #2, "Location" -> label|> &, {Thread[{index, qubits, #}] & /@ First[read], Last[read]}]]
choiceOutcomes[outcomes_][parts_List] := MapThread[
    Append[First[{##}], "Faults" -> Catenate[Lookup[{##}, "Faults"]]] &,
    choiceOutcomes[outcomes][{#}] & /@ parts
]
