(* ::Package:: *)

(* ============================================================================
   Tests/NoiseByQubit.wlt

   Perfect checks as a circuit like the others, and noise stated qubit by qubit as
   {channel -> qubits, ...}.  The sums by hand are for the three-qubit bit-flip code: its
   checks tell an error e from all others except e X1X2X3, so the best decision fails with
   the smaller of the two probabilities.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

nbqSym[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

nbqCode = QECCode["BitFlipCode"];
nbqFive = QECCode["5QubitCode"];
nbqSteane = QECCode["SteaneCode"];

nbqSingle = {"BitFlip"[nbqP1] -> 1, "BitFlip"[nbqP2] -> 2, "BitFlip"[nbqP3] -> 3};
nbqJoint = Append[nbqSingle, <|"XX" -> nbqPc|> -> {1, 2}];
nbqAt = {nbqP1 -> 1/10, nbqP2 -> 1/7, nbqP3 -> 1/3, nbqPc -> 1/20};

(* the probability of the flips t, and the best failure rate, summed by hand *)
nbqFlips[t_] := Times @@ MapThread[If[#1 == 1, #2, 1 - #2] &, {t, {nbqP1, nbqP2, nbqP3}}];
nbqWithJoint[t_] := (1 - nbqPc) nbqFlips[t] + nbqPc nbqFlips[Mod[t + {1, 1, 0}, 2]];
nbqByHand[pr_, rules_] := Total[Min[pr[#], pr[1 - #]] & /@ {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}} /. rules];

(* a model without the description its noise was given by *)
nbqTable[model_] := KeyDrop[First[model], "Noise"];


(* ============================================================================
   Perfect checks as a circuit
   ============================================================================ *)

VerificationTest[
    With[{circ = QECCircuit[nbqCode, "BitFlip"[nbqP]]},
        {circ["Rounds"], circ["Detectors"], circ["Noise"], circ["LogicalErrorRate"] === QECLogicalErrorRate[nbqCode, "BitFlip"[nbqP]],
         Simplify[circ["LogicalErrorRate"] - (3 nbqP^2 - 2 nbqP^3), 0 < nbqP < 1/2]}],
    {1, 2, "BitFlip"[nbqP], True, 0},
    TestID -> "QEC-PerfectChecks-circuit-symbolic"
]

(* the same rate as without the circuit, for several codes, decisions and numbers of rounds *)
VerificationTest[
    Outer[
        Function[{code, decision, rounds}, With[{noise = "Depolarizing"[1/20]},
            QECCircuit[code, noise, rounds]["LogicalErrorRate", decision] === QECLogicalErrorRate[code, noise, "Decoder" -> decision, "Rounds" -> rounds]]],
        {nbqCode, nbqFive, nbqSteane}, {"MaximumLikelihood", {"Matching", "Approximate" -> True}, "MinimumWeight"}, {1, 2}, 1],
    ConstantArray[True, {3, 3, 2}],
    TestID -> "QEC-PerfectChecks-circuit-rates"
]

VerificationTest[
    With[{noise = "BitFlip"[1/10]}, {
        QECCircuit[nbqCode, noise]["LogicalErrorRate", "MinimumWeight"],
        QECCircuit[nbqCode, noise]["LogicalErrorRate", QECDecoder[nbqCode, noise]],
        QECCircuit[nbqCode, noise]["LogicalErrorRate", QECDecoder[QECCircuit[nbqCode, noise]["DetectorModel"]]]}],
    {7/250, 7/250, 7/250},
    TestID -> "QEC-PerfectChecks-circuit-decisions"
]

VerificationTest[
    {SeedRandom[5]; QECCircuit[nbqSteane, "Depolarizing"[1/20]]["LogicalErrorRate", 5000],
     SeedRandom[5]; QECLogicalErrorRate[nbqSteane, "Depolarizing"[1/20], 5000]},
    {_Real, _Real} ? (Equal @@ # &),
    SameTest -> MatchQ,
    TestID -> "QEC-PerfectChecks-circuit-runs"
]


(* ============================================================================
   Noise stated qubit by qubit: sums by hand
   ============================================================================ *)

VerificationTest[
    {QECLogicalErrorRate[nbqCode, nbqSingle /. nbqAt], QECLogicalErrorRate[nbqCode, nbqJoint /. nbqAt]},
    {3/35, 173/1400},
    TestID -> "QEC-NoiseByQubit-by-hand"
]

(* the formula with symbols, against the sum by hand at points on both sides of each choice *)
VerificationTest[
    With[{single = QECLogicalErrorRate[nbqCode, nbqSingle], joint = QECLogicalErrorRate[nbqCode, nbqJoint],
          points = Thread[{nbqP1, nbqP2, nbqP3, nbqPc} -> #] & /@ {{1/10, 1/7, 1/3, 1/20}, {3/5, 1/9, 1/4, 2/3}, {4/5, 6/7, 2/3, 1/8}, {1/2, 1/2, 1/2, 1/2}, {0, 1/3, 1, 1}}},
        {(single /. points) - (nbqByHand[nbqFlips, #] & /@ points), (joint /. points) - (nbqByHand[nbqWithJoint, #] & /@ points)}],
    ConstantArray[0, {2, 5}],
    TestID -> "QEC-NoiseByQubit-symbolic"
]

(* X1X2 looks like X3, so alone it is always undone *)
VerificationTest[
    QECLogicalErrorRate[nbqCode, {<|"XX" -> nbqP|> -> {1, 2}}],
    0,
    TestID -> "QEC-NoiseByQubit-joint-error-alone"
]

(* with one round the last reading, which is right, shows the error, whatever the first one said *)
VerificationTest[
    QECLogicalErrorRate[nbqCode, {nbqJoint /. nbqAt, "MeasurementError" -> 1/30}, "Rounds" -> 1],
    173/1400,
    TestID -> "QEC-NoiseByQubit-wrong-readings"
]

VerificationTest[
    With[{noise = nbqJoint /. nbqAt}, {
        QECLogicalErrorRate[nbqCode, noise, "Decoder" -> "Matching"], QECLogicalErrorRate[nbqCode, noise, "Decoder" -> "MinimumWeight"],
        QECLogicalErrorRate[nbqCode, noise, "Decoder" -> QECDecoder[nbqCode, noise]], QECDecoder[nbqCode, noise][{1, 0}]}],
    {173/1400, 173/1400, 173/1400, "XII"},
    TestID -> "QEC-NoiseByQubit-decisions"
]

VerificationTest[
    SeedRandom[11];
    Abs[QECLogicalErrorRate[nbqCode, nbqJoint /. nbqAt, 100000] - 173/1400] < 5 Sqrt[(173/1400) (1 - 173/1400) / 100000],
    True,
    TestID -> "QEC-NoiseByQubit-runs"
]

(* two choices on one qubit are independent; the errors of one choice exclude each other *)
VerificationTest[
    {Expand[QECDetectorModel[nbqCode, {"BitFlip"[nbqP] -> 1, "BitFlip"[nbqQ] -> 1}]["DetectorRates"]],
     Expand[QECDetectorModel[nbqCode, {<|"XI" -> nbqP, "IX" -> nbqQ|> -> {1, 2}}]["DetectorRates"]]},
    {{nbqP + nbqQ - 2 nbqP nbqQ, 0}, {nbqP + nbqQ, nbqQ}},
    TestID -> "QEC-NoiseByQubit-independent-and-exclusive"
]


(* ============================================================================
   The same noise written in two ways
   ============================================================================ *)

VerificationTest[
    {nbqTable[QECDetectorModel[nbqCode, {"BitFlip"[nbqP] -> {1, 2, 3}}]] === nbqTable[QECDetectorModel[nbqCode, "BitFlip"[nbqP]]],
     nbqTable[QECDetectorModel[nbqSteane, {"Depolarizing"[nbqP] -> {7, 2, 4}, "Depolarizing"[nbqP] -> {1, 3}, "Depolarizing"[nbqP] -> {5, 6}}]] === nbqTable[QECDetectorModel[nbqSteane, "Depolarizing"[nbqP]]],
     nbqTable[QECDetectorModel[nbqFive, {{"Depolarizing"[nbqP] -> Range[5]}, "MeasurementError" -> nbqQ}, 2]] === nbqTable[QECDetectorModel[nbqFive, {"Depolarizing"[nbqP], "MeasurementError" -> nbqQ}, 2]]},
    {True, True, True},
    TestID -> "QEC-NoiseByQubit-same-table-as-the-rule"
]

VerificationTest[
    {Simplify[QECLogicalErrorRate[nbqCode, {"BitFlip"[nbqP] -> {1, 2, 3}}] - QECLogicalErrorRate[nbqCode, "BitFlip"[nbqP]]],
     QECLogicalErrorRate[nbqFive, {"Depolarizing"[1/20] -> Range[5]}] - QECLogicalErrorRate[nbqFive, "Depolarizing"[1/20]],
     nbqSym["demJointLaw"][First[QECDetectorModel[nbqFive, {"Depolarizing"[1/20] -> Range[5]}]], {}] - nbqSym["demJointLaw"][First[QECDetectorModel[nbqFive, "Depolarizing"[1/20]]], {}] // Flatten // Union,
     Table[QECDecoder[nbqFive, {"Depolarizing"[1/20] -> Range[5]}][s] === QECDecoder[nbqFive, "Depolarizing"[1/20]][s], {s, Tuples[{0, 1}, 4]}] // Union,
     QECLogicalErrorRate[nbqCode, "BitFlip"[nbqP], "Decoder" -> QECDecoder[nbqCode, {"BitFlip"[nbqP] -> {1, 2, 3}}]] === QECLogicalErrorRate[nbqCode, "BitFlip"[nbqP]]},
    {0, 0, {0}, {True}, True},
    TestID -> "QEC-NoiseByQubit-same-rate-law-and-decisions-as-the-rule"
]

(* what a circuit says about its noise is read back as the same noise *)
VerificationTest[
    With[{circ = QECCircuit[nbqCode, {nbqJoint, "MeasurementError" -> nbqQ}, 2]}, {circ["Noise"][[1, {1, 4}]], QECCircuit[nbqCode, circ["Noise"], 2] === circ}],
    {{"BitFlip"[nbqP1] -> 1, <|"II" -> 1 - nbqPc, "XX" -> nbqPc|> -> {1, 2}}, True},
    TestID -> "QEC-NoiseByQubit-description"
]


(* ============================================================================
   Stim: errors that exclude each other are a chain, each with its probability given that
   none before it happened
   ============================================================================ *)

VerificationTest[
    Select[StringSplit[QECCircuit[nbqCode, {{"BitFlip"[1/4] -> {1, 3}, <|"XX" -> 1/5, "ZY" -> 1/4, "XI" -> 0|> -> {1, 2}}, "MeasurementError" -> 1/8}, 1]["Stim"], "\n"], StringContainsQ["CHANNEL" | "ERROR"]],
    {"PAULI_CHANNEL_1(0.25, 0., 0.) 0 2", "CORRELATED_ERROR(0.2) X0 X1", "ELSE_CORRELATED_ERROR(0.3125) Z0 Y1"},
    TestID -> "QEC-NoiseByQubit-stim"
]


(* ============================================================================
   What is refused, and the two meanings of depolarizing noise
   ============================================================================ *)

(* p/3 for each error in a description, p/4 in the channel of the same name *)
VerificationTest[
    {QECDetectorModel[nbqSteane, {"Depolarizing"[nbqP] -> 1}]["Probabilities"], QECDetectorModel[nbqSteane, {QuantumChannel["Depolarizing"[nbqP]] -> 1}]["Probabilities"]},
    {{nbqP/3, nbqP/3, nbqP/3}, {nbqP/4, nbqP/4, nbqP/4}},
    TestID -> "QEC-NoiseByQubit-depolarizing-conventions"
]

VerificationTest[
    FailureQ /@ {QECCircuit[nbqCode, "Circuit"[<|"TwoQubit" -> QuantumChannel["BitFlip"[nbqP]]|>]], QECCircuit[nbqCode, "Circuit"[<|"TwoQubit" -> <|"X" -> nbqP|>|>]]},
    {True, True},
    {QECCode::notrate, QECCode::notrate},
    TestID -> "QEC-NoiseByQubit-a-channel-is-not-a-rate"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[nbqCode, {QuantumChannel["AmplitudeDamping"[1/3]] -> 1}]],
    True,
    {QECCode::notpauli},
    TestID -> "QEC-NoiseByQubit-refuses-damping"
]

VerificationTest[
    FailureQ /@ {QECLogicalErrorRate[nbqCode, {"BitFlip"[nbqP] -> 4}], QECCircuit[nbqCode, {"BitFlip"[nbqP] -> {1, 1}}], QECCircuit[nbqCode, {<|"XX" -> nbqP|> -> 1}], QECCircuit[nbqCode, {"Circuit"[nbqP] -> 1}]},
    {True, True, True, True},
    {QECCode::elementrange, QECCode::elementqubits, QECCode::elementletters, QECCode::elementnoise},
    TestID -> "QEC-NoiseByQubit-refuses-wrong-qubits"
]

(* four choices are not the four probabilities of one channel; impossible rates are refused, also later *)
VerificationTest[
    {QECDetectorModel[nbqSteane, {"BitFlip"[1/5] -> 1, "BitFlip"[1/6] -> 2, "BitFlip"[1/7] -> 3, "BitFlip"[1/8] -> 4}]["Probabilities"],
     FailureQ[QECCircuit[nbqCode, {<|"XX" -> 2/3, "ZZ" -> 1/2|> -> {1, 2}}]], FailureQ[QECCircuit[nbqCode, nbqJoint] /. nbqPc -> 2]},
    {{1/5, 1/6, 1/7, 1/8}, True, True},
    {QECCode::rates, QECCode::rates},
    TestID -> "QEC-NoiseByQubit-rates"
]

VerificationTest[
    FailureQ /@ {nbqCode["Pseudothreshold", {"BitFlip"[nbqP] -> 1}], QECThreshold["Surface"[{3, 5}], {"BitFlip"[nbqP] -> 1}]},
    {True, True},
    {QECCode::elementwise, QECCode::elementwise},
    TestID -> "QEC-NoiseByQubit-refuses-formulas-for-equal-noise"
]

VerificationTest[
    FailureQ[nbqCode["ErrorProbability", {"BitFlip"[nbqP] -> 1}, "XII"]],
    True,
    {QECCode::elementwise},
    TestID -> "QEC-NoiseByQubit-refuses-the-formula-for-one-error"
]

(* rates of two qubits that differ in the last binary digit stay apart, in the table and in the text for Stim *)
VerificationTest[
    With[{circuit = QECCircuit[nbqCode, {"BitFlip"[0.3] -> 1, "BitFlip"[0.1 + 0.2] -> 2}]},
        {SetPrecision[circuit["DetectorModel"]["Probabilities"], Infinity] === SetPrecision[{0.3, 0.1 + 0.2}, Infinity],
         StringCount[circuit["Stim"], "PAULI_CHANNEL_1"]}],
    {True, 2},
    TestID -> "QEC-NoiseByQubit-rates-one-digit-apart"
]

(* ONE ELEMENT WITHOUT THE LIST means the same as a list of one, in every function *)
VerificationTest[
    With[{one = "BitFlip"[nbqP] -> Range[3], pair = <|"XX" -> 1/20|> -> {1, 2}},
        {QECLogicalErrorRate[nbqCode, #] === QECLogicalErrorRate[nbqCode, {#}],
         QECLogicalErrorRate[nbqCode, #, "Rounds" -> 2] === QECLogicalErrorRate[nbqCode, {#}, "Rounds" -> 2],
         QECCircuit[nbqCode, #] === QECCircuit[nbqCode, {#}],
         QECCircuit[nbqCode, #, 2, "Basis" -> "Z"] === QECCircuit[nbqCode, {#}, 2, "Basis" -> "Z"],
         QECDetectorModel[nbqCode, #] === QECDetectorModel[nbqCode, {#}],
         QECDecoder[nbqCode, #]["Table"] === QECDecoder[nbqCode, {#}]["Table"],
         nbqCode["LogicalErrorRate", #] === nbqCode["LogicalErrorRate", {#}],
         nbqCode["Stim", # /. nbqP -> 1/10] === nbqCode["Stim", {# /. nbqP -> 1/10}]} & /@ {one, pair}],
    ConstantArray[True, {2, 8}],
    TestID -> "QEC-NoiseByQubit-one-element-without-a-list"
]

VerificationTest[
    {QECLogicalErrorRate[nbqCode, "BitFlip"[1/9] -> Range[3]], QECLogicalErrorRate[nbqCode, <|"XX" -> 1/20|> -> {1, 2}], QECLogicalErrorRate[nbqCode, QuantumChannel["BitFlip"[1/9]] -> 1]},
    (* with X1 X2 as the only possible error, the result 01 says that it happened *)
    {25/729, 0, 0},
    TestID -> "QEC-NoiseByQubit-one-element-values"
]

(* an option is not taken for noise *)
VerificationTest[
    QECDecoder[nbqCode, "Method" -> "MinimumWeight"]["Method"],
    "MinimumWeight",
    TestID -> "QEC-NoiseByQubit-an-option-is-not-noise"
]


(* ============================================================================
   Decimals, impossible letters, and decoders made from a table
   ============================================================================ *)

(* a joint error that never happens leaves the text for Stim as it is; two errors that exhaust the
   probability leave nothing for a third *)
VerificationTest[
    {QECCircuit[nbqCode, {"BitFlip"[1/10] -> 3, <|"XX" -> 0|> -> {1, 2}}]["Stim"] === QECCircuit[nbqCode, {"BitFlip"[1/10] -> 3}]["Stim"],
     StringCases[QECCircuit[nbqCode, {<|"XX" -> 0.5, "YY" -> 0.5, "ZZ" -> 1.*^-17|> -> {1, 2}}]["Stim"], "CORRELATED_ERROR(" ~~ x : Except[")"] .. ~~ ")" :> ToExpression[x]]},
    {True, {0.5, 1, 1}},
    SameTest -> Equal,
    TestID -> "QEC-NoiseByQubit-stim-of-joint-errors-at-the-ends"
]

(* decimals that add up to one only to their rounding, for errors on two qubits as for errors on one *)
VerificationTest[
    {Count[Table[QECLogicalErrorRate[nbqCode, {<|"XX" -> Sin[x]^2, "ZZ" -> Cos[x]^2|> -> {1, 2}}], {x, 0.05, 1.5, 0.05}], _ ? FailureQ],
     Abs[QECLogicalErrorRate[nbqCode, {<|"X" -> 0.33, "Y" -> 0.56, "Z" -> 0.11|> -> {1, 2, 3}}, 20000] - QECLogicalErrorRate[nbqCode, <|"X" -> 0.33, "Y" -> 0.56, "Z" -> 0.11|>]] < 0.02,
     NumericQ[QECLogicalErrorRate[nbqCode, <|"X" -> 0.33, "Y" -> 0.56, "Z" -> 0.11|>, 1000, "Rounds" -> 2]]},
    {0, True, True},
    TestID -> "QEC-NoiseByQubit-decimals-that-fill-the-probability"
]

(* decimals are read as the fractions they are written as *)
VerificationTest[
    nbqSym["exactNoise"][nbqSym["noiseRecord"][{<|"XX" -> 0.1, "YY" -> 0.2|> -> {1, 2}, "BitFlip"[0.3] -> 3}]]["Elements"][[All, "Probabilities"]],
    {{7/10, 1/10, 1/5}, {7/10, 3/10, 0, 0}},
    TestID -> "QEC-NoiseByQubit-decimals-as-fractions"
]

VerificationTest[
    FailureQ /@ {QECLogicalErrorRate[nbqCode, {<|"XA" -> 1/9|> -> {1, 2}}], QECDecoder[nbqCode, {<|"xx" -> 1/9|> -> {1, 2}}]},
    {True, True},
    {QECCode::elementletters, QECCode::elementletters},
    TestID -> "QEC-NoiseByQubit-refuses-letters-that-are-none"
]

VerificationTest[
    FailureQ /@ {QECLogicalErrorRate[nbqCode, "BitFlip"["Depolarizing"[1/10]]], QECLogicalErrorRate[nbqCode, {"BitFlip"[1/10], "MeasurementError" -> "BitFlip"[1/10]}]},
    {True, True},
    {QECCode::notrate, QECCode::notrate},
    TestID -> "QEC-NoiseByQubit-a-name-is-not-a-rate"
]

(* the letters follow the qubits as they are listed: Z on qubit 3 and X on qubit 1 *)
VerificationTest[
    {QECDetectorModel[nbqCode, {<|"ZX" -> nbqP|> -> {3, 1}}]["DetectorMatrix"], QECDetectorModel[nbqCode, {<|"XZ" -> nbqP|> -> {1, 3}}]["DetectorMatrix"],
     QECDetectorModel[nbqCode, {<|"XZ" -> nbqP|> -> {3, 1}}]["DetectorMatrix"]},
    With[{effect = Function[e, {nbqCode["Syndrome", e]}]}, {effect["XIZ"], effect["XIZ"], effect["ZIX"]}],
    TestID -> "QEC-NoiseByQubit-letters-in-the-order-given"
]

(* the noise acts in every round, with wrong check results and without *)
VerificationTest[
    Values[KeyTake[Counts[QECDetectorModel[nbqCode, #, 3]["Locations"][[All, 1 ;; 2]]], {{"Data", 1}, {"Data", 2}, {"Data", 3}}]] & /@
        {nbqSingle, {nbqSingle, "MeasurementError" -> nbqQ}},
    {{3, 3, 3}, {3, 3, 3}},
    TestID -> "QEC-NoiseByQubit-acts-in-every-round"
]

(* a named reference rate is the largest rate of any element *)
VerificationTest[
    nbqSym["noiseProbeRules"][nbqSym["noiseRecord"][{"BitFlip"[nbqP] -> 1, "Depolarizing"[2 nbqP] -> {2, 3}}], 1/100],
    {nbqP -> 1/200},
    TestID -> "QEC-NoiseByQubit-reference-rate"
]

VerificationTest[
    FailureQ[QECDetectorModel[nbqCode, nbqSingle, 1, "Basis" -> "Z", "Results" -> "ReadoutChecks"]],
    True,
    {QECLogicalErrorRate::perfectchecks},
    TestID -> "QEC-PerfectChecks-circuit-uses-all-checks"
]

(* A DECODER MADE FROM A TABLE decides the same in the table, the circuit and the rate of the code: from all rounds
   if its table has them, and round by round if its table has one. *)
VerificationTest[
    Union @ Flatten @ Table[
        With[{noise = "Depolarizing"[1/20]}, {table = QECDetectorModel[code, noise, 2, "Basis" -> basis],
            decoder = QECDecoder[QECDetectorModel[code, noise, rounds, "Basis" -> basis], "Method" -> method]},
            {report = table["LogicalErrorRate", decoder, All], short = QECLogicalErrorRate[code, noise, All, "Rounds" -> 2, "Basis" -> basis, "Decoder" -> decoder]},
            NumericQ[report["Rate"]] && report["Rate"] === short["Rate"] && report["Decision"] === short["Decision"] &&
                NumericQ[QECLogicalErrorRate[code, noise, 100, "Rounds" -> 2, "Basis" -> basis, "Decoder" -> decoder]]],
        {code, {nbqCode, nbqFive}}, {basis, {All, "Z"}}, {rounds, {1, 2}}, {method, {Automatic, {"Matching", "Approximate" -> True}}}],
    {True},
    TestID -> "QEC-PerfectChecks-a-decoder-from-a-table-is-the-same-everywhere"
]

VerificationTest[
    With[{symbolic = QECDetectorModel[nbqCode, "BitFlip"[nbqP], 2]},
        QECLogicalErrorRate[nbqCode, "BitFlip"[nbqP], "Rounds" -> 2, "Decoder" -> QECDecoder[symbolic]] === symbolic["LogicalErrorRate"]],
    True,
    TestID -> "QEC-PerfectChecks-a-symbolic-decoder-of-all-rounds"
]

(* with wrong check results, matching for one readout is scored alike by the table and by the code *)
VerificationTest[
    With[{noise = {"Depolarizing"[1/20], "MeasurementError" -> 1/50}}, {table = QECDetectorModel[nbqCode, noise, 2, "Basis" -> "Z"]},
        {decoder = QECDecoder[table, "Method" -> "Matching"]},
        {NumericQ[#], # === QECLogicalErrorRate[nbqCode, noise, "Rounds" -> 2, "Basis" -> "Z", "Decoder" -> decoder]} & @ table["LogicalErrorRate", decoder]],
    {True, True},
    TestID -> "QEC-Matching-a-decoder-from-a-table-for-one-readout"
]

VerificationTest[
    With[{table = QECDetectorModel[nbqCode, "BitFlip"[1/10]]},
        {QECDecoder[table, "Method" -> "MinimumWeight"]["Table"], table["LogicalErrorRate", QECDecoder[table, "Method" -> "MinimumWeight"]]}],
    {<|{0, 0} -> {0, 0}, {0, 1} -> {0, 1}, {1, 0} -> {0, 0}, {1, 1} -> {0, 0}|>, 7/250},
    TestID -> "QEC-PerfectChecks-the-lightest-error-from-a-table"
]

(* the same code with other generators *)
VerificationTest[
    QECLogicalErrorRate[nbqCode, {"BitFlip"[nbqP] -> {1, 2, 3}}, "Decoder" -> QECDecoder[QECCode[{"ZZI", "ZIZ"}], {"BitFlip"[nbqP] -> {1, 2, 3}}]] ===
        QECLogicalErrorRate[nbqCode, "BitFlip"[nbqP]],
    True,
    TestID -> "QEC-NoiseByQubit-a-decoder-with-other-generators"
]

(* MATCHING FOR ONE READOUT reads the checks of one type, also when a joint error fires both: Z on qubit 3 is the only
   error that changes the readout of X, and its result says that it happened, whatever the other checks give. *)
VerificationTest[
    With[{noise = <|"XXZ" -> 1/8|> -> {5, 2, 3}, matching = {"Matching", "Approximate" -> True}},
        {QECDetectorModel[nbqSteane, noise, #, "Basis" -> "X"]["LogicalErrorRate", matching],
         QECLogicalErrorRate[nbqSteane, noise, "Rounds" -> #, "Basis" -> "X", "Decoder" -> matching],
         With[{table = QECDetectorModel[nbqSteane, noise, #, "Basis" -> "X"]}, table["LogicalErrorRate", QECDecoder[table, "Method" -> matching]]],
         QECDetectorModel[nbqSteane, {{noise}, "MeasurementError" -> 1/50}, 1, "Basis" -> "X"]["LogicalErrorRate", matching] ===
            QECLogicalErrorRate[nbqSteane, {{noise}, "MeasurementError" -> 1/50}, "Rounds" -> 1, "Basis" -> "X", "Decoder" -> matching]} & /@ {1, 2}],
    {{0, 0, 0, True}, {0, 0, 0, True}},
    TestID -> "QEC-Matching-one-readout-with-a-joint-error-on-both-types"
]

(* perfect checks give the same results however they are measured, so a decoder made for one way decides for the other *)
VerificationTest[
    With[{ways = {"BareAncilla", "Transversal"}, noise = "BitFlip"[1/10]},
        Union @ Flatten @ Outer[Function[{made, used, rounds}, With[{decoder = QECDecoder[QECDetectorModel[nbqCode, noise, rounds, "Extraction" -> made]]},
            {QECCircuit[nbqCode, noise, 2, "Extraction" -> used]["LogicalErrorRate", decoder],
             QECLogicalErrorRate[nbqCode, noise, "Rounds" -> 2, "Extraction" -> used, "Decoder" -> decoder]}]], ways, ways, {1, 2}]],
    {1701/31250},
    TestID -> "QEC-PerfectChecks-the-way-of-measuring-makes-no-difference"
]

(* a bare name before the arrow is noise at its default rate, not an option *)
VerificationTest[
    {QECDecoder[nbqCode, {"BitFlip" -> 1}]["Method"], QECDecoder[nbqCode, {"BitFlip" -> 1}, "Method" -> "Matching"]["Method"],
     nbqCode["Stim", {"BitFlip" -> 1}] === QECCircuit[nbqCode, "BitFlip"[1/100] -> 1]["Stim"]},
    {"MaximumLikelihood", "Matching", True},
    TestID -> "QEC-NoiseByQubit-a-bare-name-is-noise"
]

(* what is meant as noise and is wrong is refused, in every function *)
VerificationTest[
    FailureQ[#[nbqCode, <|"XX" -> 1/9|>]] & /@ {QECLogicalErrorRate, QECDetectorModel, QECCircuit, QECDecoder, #1["Pseudothreshold", ##2] &},
    ConstantArray[True, 5],
    {QECCode::noisespec, QECCode::noisespec, QECCode::noisespec, General::stop},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-letters-without-qubits"
]

VerificationTest[
    FailureQ[#[nbqCode, {"BitFlip"[1/9] -> 1, "Bitflip" -> 2}]] & /@ {QECLogicalErrorRate, QECDetectorModel, QECCircuit, QECDecoder, #1["Pseudothreshold", ##2] &},
    ConstantArray[True, 5],
    {QECCode::noisename, QECCode::noisename, QECCode::noisename, General::stop},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-a-wrong-name"
]

VerificationTest[
    FailureQ[#[nbqCode, {<|nbqXX -> 1/9|> -> {1, 2}}]] & /@ {QECLogicalErrorRate, QECDetectorModel, QECCircuit, QECDecoder, #1["Pseudothreshold", ##2] &},
    ConstantArray[True, 5],
    {QECCode::noisespec, QECCode::noisespec, QECCode::noisespec, General::stop},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-letters-that-are-symbols"
]

VerificationTest[
    FailureQ[#[nbqCode, {QuantumOperator["X"] -> 1}]] & /@ {QECLogicalErrorRate, QECDetectorModel, QECCircuit, QECDecoder, #1["Pseudothreshold", ##2] &},
    ConstantArray[True, 5],
    {QECCode::noisespec, QECCode::noisespec, QECCode::noisespec, General::stop},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-an-operator"
]

VerificationTest[
    {QECLogicalErrorRate[nbqCode, {{9/10, 1/10, 0, 0} -> {1, 2, 3}}], QECLogicalErrorRate[nbqCode, {9/10, 1/10, 0, 0}]},
    {7/250, 7/250},
    TestID -> "QEC-NoiseByQubit-the-four-probabilities"
]

(* the probability given for no error has to be what the others leave *)
VerificationTest[
    {QECLogicalErrorRate[nbqCode, {<|"II" -> 2/3, "XX" -> 1/3|> -> {1, 2}}], FailureQ[QECLogicalErrorRate[nbqCode, {<|"II" -> 1/2, "XX" -> 1/3|> -> {1, 2}}]]},
    {0, True},
    {QECCode::rates},
    TestID -> "QEC-NoiseByQubit-the-probability-of-no-error"
]

(* decimals that reach one only to their rounding after a value is put in *)
VerificationTest[
    NumericQ[(QECCircuit[nbqCode, {<|"XX" -> 0.63 nbqP, "ZZ" -> 0.37 nbqP|> -> {1, 2}}] /. nbqP -> 1)["LogicalErrorRate"]],
    True,
    TestID -> "QEC-NoiseByQubit-decimals-after-a-value-is-put-in"
]

VerificationTest[
    QECDetectorModel[nbqCode, "BitFlip"[1/10], 1, "Results" -> "ReadoutChecks"]["LogicalErrorRate"],
    7/250,
    TestID -> "QEC-PerfectChecks-allowed-results-without-one-readout"
]

(* AN ERROR THAT NO CHECK SEES and that is more probable than not is taken as present.  A phase flip of probability s
   on one qubit of the bit-flip code flips the readout of X: the best decision fails with Min[s, 1 - s]. *)
VerificationTest[
    Union @ Flatten @ Outer[
        Function[{s, method, basis}, With[{noise = "PhaseFlip"[s] -> 1}, {table = QECDetectorModel[nbqCode, noise, 1, "Basis" -> basis]},
            # - Min[s, 1 - s] & /@ {QECLogicalErrorRate[nbqCode, noise, "Basis" -> basis, "Decoder" -> method], table["LogicalErrorRate", method],
                table["LogicalErrorRate", QECDecoder[table, "Method" -> method]],
                QECDetectorModel[nbqCode, {{noise}, "MeasurementError" -> 1/50}, 1, "Basis" -> basis]["LogicalErrorRate", method]}]],
        {1/10, 2/5, 3/5, 9/10}, {"Matching", {"Matching", "Approximate" -> True}}, {All, "X"}, 1],
    {0},
    TestID -> "QEC-Matching-an-unseen-error-more-probable-than-not"
]

(* three of them: an odd number of phase flips of probability 3/5 has probability (1 + 1/125)/2 = 63/125 *)
VerificationTest[
    With[{approximate = {"Matching", "Approximate" -> True}},
        {QECLogicalErrorRate[nbqCode, "PhaseFlip"[3/5], "Basis" -> "X", "Decoder" -> approximate], QECCircuit[nbqCode, "PhaseFlip"[3/5], 1, "Basis" -> "X"]["LogicalErrorRate", approximate]}],
    {62/125, 62/125},
    TestID -> "QEC-Matching-three-unseen-errors"
]

(* checks on four qubits can be measured with verified ancillas, but perfect ones reject no run *)
VerificationTest[
    With[{code = QECCode[{"XXXX", "ZZZZ"}], noise = "Depolarizing"[1/20]},
        {circuit = QECCircuit[code, noise, 1, "Extraction" -> "Transversal"], decoder = QECDecoder[QECDetectorModel[code, noise, 1]]},
        {circuit["DetectorModel"]["Heralds"], Lookup[circuit["LogicalErrorRate", All]["Decision"], "Kept"],
         circuit["LogicalErrorRate", decoder], QECLogicalErrorRate[code, noise, "Extraction" -> "Transversal", "Decoder" -> decoder], QECLogicalErrorRate[code, noise]}],
    {0, All, 2567/18000, 2567/18000, 2567/18000},
    TestID -> "QEC-PerfectChecks-no-run-is-rejected"
]

VerificationTest[
    FailureQ[#[nbqCode, {nbqBitFlip -> 1}]] & /@ {QECLogicalErrorRate, QECDetectorModel, #1["Pseudothreshold", ##2] &, QECDecoder},
    ConstantArray[True, 4],
    {QECCode::noisespec, QECCode::noisespec, QECCode::noisespec, General::stop, QECDecoder::optx},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-a-name-without-quotes"
]

VerificationTest[
    FailureQ[#[nbqCode, <|nbqX -> 1/9|>]] & /@ {QECLogicalErrorRate, QECDetectorModel, QECDecoder},
    ConstantArray[True, 3],
    {QECCode::noisespec, QECCode::noisespec, QECCode::noisespec, General::stop},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-letters-without-quotes"
]

VerificationTest[
    FailureQ[#[nbqCode, {"BitFlip"[1/9] -> 1, "BitFlip"[1/9]}]] & /@ {QECLogicalErrorRate, QECDetectorModel, QECDecoder},
    ConstantArray[True, 3],
    {QECCode::noisespec, QECCode::noisespec, QECCode::noisespec, General::stop},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-a-channel-without-qubits"
]

VerificationTest[
    FailureQ[#[nbqCode, "MeasurementError" -> 1/9]] & /@ {QECLogicalErrorRate, QECDetectorModel, QECDecoder},
    ConstantArray[True, 3],
    {QECCode::elementnoise, QECCode::elementnoise, QECCode::elementnoise, General::stop},
    TestID -> "QEC-NoiseByQubit-refuses-everywhere-wrong-results-alone"
]

(* a table of corrections, options in a list and a function still make a decoder *)
VerificationTest[
    {QECDecoder[nbqCode, <|{0, 0} -> "III", {1, 0} -> "XII"|>]["Decode", {1, 0}], QECDecoder[nbqCode, {"DecoderReach" -> 1}]["Method"], QECDecoder[nbqCode, Function["III"]]["Method"]},
    {"XII", "MinimumWeight", "Function"},
    TestID -> "QEC-Decoder-what-a-decoder-is-made-from"
]
