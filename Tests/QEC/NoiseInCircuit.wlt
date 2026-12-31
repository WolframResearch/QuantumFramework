(* ::Package:: *)

(* ============================================================================
   Tests/NoiseInCircuit.wlt

   Noise as a part of the circuit: a noise element is one random choice, whose outcomes
   exclude each other, on one or several qubits and at one or several times.  The expected
   values are worked out by hand for the three-qubit bit-flip code, whose checks ZZI and IZZ
   read X1 as 10, X2 as 11, X3 as 01 and X1 X2 as 01.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

nicSym[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

nicCode = First[QECCode["BitFlipCode"]];
nicRounds[r_] := nicSym["codeExtraction"][nicCode, r, "BareAncilla"];

(* one round of perfect checks after the given noise, and two noisy rounds with noise placed by hand *)
nicModel[noise_List] := nicSym["experimentTable"][nicCode, Join[noise, nicRounds[1]["Instructions"]], nicRounds[1], 1, True];

nicX = {1, 0}; nicI = {0, 0};
nicFlip[k_, qubit_, p_] := {"Noise", {"Flip", k}, {qubit}, "BitFlip"[p]};
(* one choice: X on qubit 1, or X on qubit 2 *)
nicEither[p1_, p2_] := {"Noise", {"Either", 1}, {1, 2}, {{{nicX, nicI}, {nicI, nicX}}, {p1, p2}}};
(* one choice: X on both, or nothing *)
nicBoth[p_] := {"Noise", {"Both", 1}, {1, 2}, {{{nicX, nicX}}, {p}}};

(* results of the checks -> probability, from the exact joint law; the logical values are summed over *)
nicChecks[model_] := With[{law = nicSym["demJointLaw"][model, {}]},
    AssociationThread[Tuples[{0, 1}, model["Detectors"]], Expand[Total /@ Partition[Flatten[law], 2^model["Observables"]]]]];

(* the same from random runs *)
nicRuns[model_, count_] := N[KeySort[Counts[IntegerDigits[First[nicSym["drawnRuns"][model, count]], 2, 2]]] / count];


(* ONE CHOICE OR TWO.  One fair choice between X1 and X2, or two fair flips that are independent.  Each
   qubit alone is flipped with probability 1/2 in both.  Only two flips can give X1 X2, or no
   error, each with probability 1/4. *)
VerificationTest[
    {nicChecks[nicModel[{nicEither[1/2, 1/2]}]], nicChecks[nicModel[{nicFlip[1, 1, 1/2], nicFlip[2, 2, 1/2]}]]},
    {<|{0, 0} -> 0, {0, 1} -> 0, {1, 0} -> 1/2, {1, 1} -> 1/2|>,
     <|{0, 0} -> 1/4, {0, 1} -> 1/4, {1, 0} -> 1/4, {1, 1} -> 1/4|>},
    TestID -> "QEC-OneChoiceOrTwo-exact"
]

(* the same with symbols: X1 X2 has probability 0 or p1 p2 *)
VerificationTest[
    {nicChecks[nicModel[{nicEither[p1, p2]}]], nicChecks[nicModel[{nicFlip[1, 1, p1], nicFlip[2, 2, p2]}]]},
    {<|{0, 0} -> 1 - p1 - p2, {0, 1} -> 0, {1, 0} -> p1, {1, 1} -> p2|>,
     <|{0, 0} -> Expand[(1 - p1) (1 - p2)], {0, 1} -> p1 p2, {1, 0} -> Expand[p1 (1 - p2)], {1, 1} -> Expand[(1 - p1) p2]|>},
    TestID -> "QEC-OneChoiceOrTwo-symbolic"
]

(* in random runs: X1 X2 and no error never happen, or each in a quarter of the runs (five standard deviations are 0.008 and 0.007) *)
VerificationTest[
    BlockRandom[
        With[{one = nicRuns[nicModel[{nicEither[1/2, 1/2]}], 10^5], two = nicRuns[nicModel[{nicFlip[1, 1, 1/2], nicFlip[2, 2, 1/2]}], 10^5]},
            {Keys[one], AllTrue[Values[one], Abs[# - 1/2] < 0.008 &], Keys[two], AllTrue[Values[two], Abs[# - 1/4] < 0.007 &]}],
        RandomSeeding -> 1],
    {{{1, 0}, {1, 1}}, True, {{0, 0}, {0, 1}, {1, 0}, {1, 1}}, True},
    TestID -> "QEC-OneChoiceOrTwo-runs"
]

(* Undoing the lightest error takes X1 X2 for X3, which leaves XXX: wrong in a quarter of the cases
   for two flips, never for one choice.  The most probable decision is right in both, since
   X3 never happens. *)
VerificationTest[
    With[{lightest = nicSym["codeMinimumWeightDecoder"][nicCode, 1]},
        {nicSym["demExactFailure"][#, lightest], nicSym["demExactFailure"][#, nicSym["demMaximumLikelihoodTable"][#]]} & /@
            {nicModel[{nicEither[1/2, 1/2]}], nicModel[{nicFlip[1, 1, 1/2], nicFlip[2, 2, 1/2]}]}],
    {{0, 0}, {1/4, 0}},
    TestID -> "QEC-OneChoiceOrTwo-decision"
]

(* An error on two qubits is kept whole: matching undoes X1 X2 where it is more probable than X3, and X3
   where that is more probable. *)
VerificationTest[
    Function[{both, third}, With[{model = nicModel[{nicFlip[1, 1, 1/50], nicFlip[2, 2, 1/50], nicFlip[3, 3, third], nicBoth[both]}]},
        {table = nicSym["demMaximumLikelihoodTable"][model], matching = nicSym["decisionTable"][model, "Matching", Automatic]},
        {MemberQ[model["Errors"], {{1, nicX}, {2, nicX}}], nicSym["decoderLookup"][matching, Range[0, 3]] === KeySort[nicSym["decoderLookup"][table, Range[0, 3]]],
         (* {logical flip, correction} for the result 01, the second check *)
         nicSym["matchingDecodeIndices"][nicSym["demMatching"][model], {2}]}]] @@@
        {{1/10, 1/100}, {1/100, 1/10}},
    {{True, True, {0, {1, 1, 0, 0, 0, 0}}}, {True, True, {1, {0, 0, 1, 0, 0, 0}}}},
    TestID -> "QEC-NoiseInCircuit-two-qubit-error-and-matching"
]

(* ONE CHOICE AT TWO TIMES.  X1 before the first round and again before the second, with one
   probability p for both: the first check reads 1 and then 0, so it changes twice, and nothing is
   left at the end.  Two independent flips have four outcomes. *)
nicTwice[first_, second_] := With[{instr = nicRounds[2]["Instructions"]},
    nicSym["experimentTable"][nicCode, Join[{first}, Take[instr, Length[instr]/2], {second}, Drop[instr, Length[instr]/2]], nicRounds[2], 2, False]];
VerificationTest[
    DeleteCases[nicChecks[#], 0] & /@ {nicTwice[nicFlip[1, 1, p], nicFlip[1, 1, p]], nicTwice[nicFlip[1, 1, p], nicFlip[2, 1, p]]},
    {<|{0, 0, 0, 0, 0, 0} -> 1 - p, {1, 0, 1, 0, 0, 0} -> p|>,
     <|{0, 0, 0, 0, 0, 0} -> Expand[(1 - p)^2], {0, 0, 1, 0, 0, 0} -> Expand[p (1 - p)],
       {1, 0, 0, 0, 0, 0} -> Expand[p (1 - p)], {1, 0, 1, 0, 0, 0} -> p^2|>},
    TestID -> "QEC-NoiseInCircuit-one-choice-at-two-times"
]

(* NOISE TAKES NO TIME: without its noise the list is the circuit, and there is one wait for each
   qubit that no instruction of a time step touches. *)
VerificationTest[
    With[{ex = nicRounds[2]},
        {list = nicSym["noisyCircuit"][nicCode, nicSym["noiseRecord"]["Circuit"[<|"OneQubit" -> p, "TwoQubit" -> p, "Measurement" -> p, "Reset" -> p, "Idle" -> w|>]], 2]},
        {nicSym["noiselessCircuit"][list] === ex["Instructions"],
         Sort[Cases[list, {"Noise", {"Idle", layer_, qubit_}, _, _} :> {layer, qubit}]] === Sort[nicSym["circuitIdleSlots"][ex["Instructions"], ex["Qubits"]][[All, {2, 3}]]]}],
    {True, True},
    TestID -> "QEC-NoiseInCircuit-noise-takes-no-time"
]

(* THE SMALL CIRCUIT WITH ITS NOISE: bit flips before a round and wrong readings.  The wrong reading stands
   just before its measurement. *)
VerificationTest[
    nicSym["noisyCircuit"][nicCode, nicSym["noiseRecord"][{"BitFlip"[p], "MeasurementError" -> q}], 1],
    {{"Noise", {"Data", 1, 1}, {1}, "Pauli"[p, 0, 0]}, {"Noise", {"Data", 1, 2}, {2}, "Pauli"[p, 0, 0]}, {"Noise", {"Data", 1, 3}, {3}, "Pauli"[p, 0, 0]},
     {"R", 4}, {"CNOT", 1, 4}, {"CNOT", 2, 4}, {"Noise", {"Measurement", 4}, {4}, "BitFlip"[q]}, {"M", 4},
     {"R", 5}, {"CNOT", 2, 5}, {"CNOT", 3, 5}, {"Noise", {"Measurement", 8}, {5}, "BitFlip"[q]}, {"M", 5}},
    TestID -> "QEC-NoiseInCircuit-small-circuit"
]

(* a wrong reset stands just after its reset *)
VerificationTest[
    SequenceCases[nicSym["noisyCircuit"][nicCode, nicSym["noiseRecord"]["Circuit"[p]], 1], {{"R", q_}, {"Noise", {"Reset", _}, {q_}, c_}} :> {q, c}],
    {{4, "BitFlip"[p]}, {5, "BitFlip"[p]}},
    TestID -> "QEC-NoiseInCircuit-wrong-reset-after-reset"
]

(* Rates that differ in the last binary digit stay apart: one is the rate of the gates, the other of waiting.
   SetPrecision shows all digits, which SameQ does not. *)
VerificationTest[
    With[{rates = <|"OneQubit" -> 0.3, "TwoQubit" -> 0, "Measurement" -> 0, "Reset" -> 0, "Idle" -> 0.1 + 0.2|>},
        {list = nicSym["circuitWithNoise"][{{"H", 1}, {"H", 1}, {"CNOT", 1, 2}}, 2, rates]},
        {faults = nicSym["noiseLocations"][list]},
        Function[kind, SetPrecision[SelectFirst[faults, First[#["Location"]] === kind &]["Probability"], Infinity]] /@ {"OneQubit", "Idle"}],
    SetPrecision[{0.3 / 3, (0.1 + 0.2) / 3}, Infinity],
    TestID -> "QEC-NoiseInCircuit-rates-one-digit-apart"
]

(* a code without checks: the noise on the data still belongs to its round *)
VerificationTest[
    StringCount[StringSplit[nicSym["codeStimCircuit"][<|nicCode, "Qubits" -> 2, "CheckMatrix" -> {}, "Phases" -> {}|>, nicSym["noiseRecord"][{"Depolarizing"[3/100], "MeasurementError" -> 1/10}], 2, "Z"], "# ---"], "PAULI_CHANNEL_1"],
    {0, 0, 1, 1, 0, 0},
    TestID -> "QEC-NoiseInCircuit-data-noise-of-each-round"
]

(* The same in the text for Stim, with four gates H and two waits, and in the table for two places of
   the same kind; also for decimals with a stated precision. *)
VerificationTest[
    {Counts[Flatten[StringCases[nicSym["codeStimCircuit"][First[QECCode[{"XX"}]], nicSym["noiseRecord"]["Circuit"[
        <|"OneQubit" -> 0.3, "TwoQubit" -> 0, "Measurement" -> 0, "Reset" -> 0, "Idle" -> 0.1 + 0.2|>]], 1, "Z"], "DEPOLARIZE1(" ~~ rate : Except[")"] .. ~~ ")" :> rate]]],
     SetPrecision[Lookup[nicSym["noiseLocations"][{nicFlip[1, 1, 0.3], nicFlip[2, 2, 0.1 + 0.2]}], "Probability"], Infinity],
     Subtract @@ SetPrecision[Lookup[nicSym["noiseLocations"][{nicFlip[1, 1, SetPrecision[1/4 + 2^-22, 5]], nicFlip[2, 2, SetPrecision[1/4, 5]]}], "Probability"], 20] > 2^-23},
    {<|"0.3" -> 4, "0.30000000000000004" -> 2|>, SetPrecision[{0.3, 0.1 + 0.2}, Infinity], True},
    TestID -> "QEC-NoiseInCircuit-Stim-rates-one-digit-apart"
]

(* a wrong reading goes into the round of the measurement after it *)
VerificationTest[
    Symbol["Wolfram`QuantumFramework`QEC`Stim`PackagePrivate`circuitRounds"][{{"M", 1}, {"Noise", {"Measurement", 2}, {1}, "BitFlip"[nicP]}, {"M", 1}}, 2],
    {{{}, {{"M", 1}}}, {{}, {{"Noise", {"Measurement", 2}, {1}, "BitFlip"[nicP]}, {"M", 1}}}},
    TestID -> "QEC-NoiseInCircuit-wrong-reading-first-in-a-round"
]
