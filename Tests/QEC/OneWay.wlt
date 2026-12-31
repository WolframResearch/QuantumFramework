(* ::Package:: *)

(* ============================================================================
   Tests/OneWay.wlt

   The four functions in one line: a code, a circuit with its noise, a decision, a failure rate.
   The joint probabilities of all results and logical flips are compared with a sum over every set
   of faults that uses nothing of the package, with symbols for the rates.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

owSym[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

owCode = QECCode["BitFlipCode"];
owNoisy[p_, q_] := {"BitFlip"[p], "MeasurementError" -> q};

(* THE SUM BY HAND.  A Pauli is a list of x bits and a list of z bits.  elements are lists of Pauli -> probability,
   the outcomes of one choice, with no error for the rest; each of them acts once in every round.  After them
   every check is read, wrong with probability q, and after the last round once more without error. *)
owBits[word_String] := Transpose[Characters[word] /. {"I" -> {0, 0}, "X" -> {1, 0}, "Y" -> {1, 1}, "Z" -> {0, 1}}];
owOdd[{x_, z_}, {u_, v_}] := Mod[x . v + z . u, 2];
owDirect[checks_List, logicals_List, elements_List, q_, rounds_Integer] := Module[{none = 0 owBits[First[checks]], outcomes, errors, readings, one},
    outcomes = Append[MapAt[owBits, List @@@ #, {All, 1}], {none, 1 - Total[Values[#]]}] & /@ elements;
    errors = {Mod[Total[#[[All, 1]]], 2], Times @@ #[[All, 2]]} & /@ Tuples[outcomes];
    readings = {#, Times @@ (# /. {1 -> q, 0 -> 1 - q})} & /@ Tuples[If[q === 0, {0}, {0, 1}], rounds Length[checks]];
    one = Function[{run, reading}, With[
        {left = Mod[Accumulate[run[[All, 1]]], 2]},
        {true = Outer[owOdd, left, owBits /@ checks, 1]},
        {read = Mod[true + Partition[reading[[1]], Length[checks]], 2]},
        {seen = If[q === 0, read, Append[read, Last[true]]]},
        {Join[First[seen], Flatten[Mod[Differences[seen], 2]]], owOdd[Last[left], owBits[#]] & /@ logicals} -> reading[[2]] Times @@ run[[All, 2]]]];
    DeleteCases[Merge[Flatten[Outer[one, Tuples[errors, rounds], readings, 1]], Expand @* Total], 0]
];
owSame[a_Association, b_Association] := Sort[Keys[a]] === Sort[Keys[b]] && AllTrue[Keys[a], Expand[a[#] - b[#]] === 0 &];
owFlips[p_] := {{"XII" -> p}, {"IXI" -> p}, {"IIX" -> p}};
owChecks = {"ZZI", "IZZ"}; owLogicals = {"XXX", "IIZ"};

(* the failure rate of the decision that is best for the law assumed, when law is true: the first of equal ones *)
owDecided[law_, assumed_] := With[{rule = Association[#[[1, 1, 1]] -> First[SortBy[#, {- Last[#] &, #[[1, 2]] &}]][[1, 2]] & /@ GatherBy[Normal[assumed], #[[1, 1]] &]]},
    Total[KeyValueMap[If[Lookup[rule, Key[#1[[1]]]] === #1[[2]], 0, #2] &, law]]];


(* ============================================================================
   The joint probabilities
   ============================================================================ *)

(* The example of the page on the foundations: no result changes with probability 1 - 3 p + 3 p^2, and the best
   decision below 1/2 fails with 3 p^2 - 2 p^3. *)
VerificationTest[
    With[{joint = QECCircuit[owCode, "BitFlip"[p]]["JointProbabilities"]},
        {Expand[Total[KeySelect[joint, #[[1]] === {0, 0} &]]], Expand[Total[KeySelect[joint, #[[2]] =!= {0, If[MemberQ[{{0, 0}, {1, 0}, {1, 1}}, #[[1]]], 0, 1]} &]]],
         owSame[joint, owDirect[owChecks, owLogicals, owFlips[p], 0, 1]]}],
    {1 - 3 p + 3 p^2, 3 p^2 - 2 p^3, True},
    TestID -> "QEC-OneWay-Joint-ExampleOfTheLaws"
];

VerificationTest[
    With[{joint = QECCircuit[owCode, owNoisy[p, q], #]["JointProbabilities"]},
        {owSame[joint, owDirect[owChecks, owLogicals, owFlips[p], q, #]], Expand[Total[joint]]}] & /@ {1, 2},
    {{True, 1}, {True, 1}},
    TestID -> "QEC-OneWay-Joint-WrongReadings"
];

VerificationTest[
    With[{joint = QECCircuit[owCode, {{"BitFlip"[p] -> 1, <|"XX" -> j|> -> {2, 3}}, "MeasurementError" -> q}, 2]["JointProbabilities"]},
        {owSame[joint, owDirect[owChecks, owLogicals, {{"XII" -> p}, {"IXX" -> j}}, q, 2]], Expand[Total[joint]]}],
    {True, 1},
    TestID -> "QEC-OneWay-Joint-JointError"
];

(* letters that change both logical values, and perfect checks over two rounds *)
VerificationTest[
    With[{joint = QECCircuit[QECCode[{"ZZ"}], {<|"XZ" -> p, "YY" -> j|> -> {1, 2}, "Depolarizing"[p] -> 2}, 2]["JointProbabilities"],
          logicals = QECCode[{"ZZ"}]["LogicalOperators"]},
        {owSame[joint, owDirect[{"ZZ"}, StringDelete[Flatten[{logicals["X"], logicals["Z"]}], "+"], {{"XZ" -> p, "YY" -> j}, {"IX" -> p/3, "IY" -> p/3, "IZ" -> p/3}}, 0, 2]], Expand[Total[joint]]}],
    {True, 1},
    TestID -> "QEC-OneWay-Joint-Letters"
];

(* one readout: the flips of that readout only, whose probabilities are sums over the other one *)
VerificationTest[
    With[{all = QECCircuit[owCode, {"Depolarizing"[p], "MeasurementError" -> q}, 1]["JointProbabilities"],
          one = QECCircuit[owCode, {"Depolarizing"[p], "MeasurementError" -> q}, 1, "Basis" -> "Z"]["JointProbabilities"]},
        owSame[one, Merge[KeyValueMap[{#1[[1]], Rest[#1[[2]]]} -> #2 &, all], Expand @* Total]]],
    True,
    TestID -> "QEC-OneWay-Joint-OneReadout"
];

(* THE BEST RATE FOLLOWS FROM THEM: for each list of results all flips but the most probable ones fail.  With checks
   that reject a run the same holds for the runs that are kept. *)
VerificationTest[
    Function[circuit, With[
        {joint = KeySelect[circuit["JointProbabilities"], Length[#] === 2 || Total[#[[3]]] === 0 &], report = QECLogicalErrorRate[circuit, All]},
        {report["Acceptance"] == Total[joint], report["Failure"] == Total[Total[#] - Max[#] & /@ GatherBy[Normal[joint], #[[1, 1]] &][[All, All, 2]]],
         report["Rate"] == report["Failure"] / report["Acceptance"]}]] /@
        {QECCircuit[owCode, owNoisy[1/10, 1/20], 2], QECCircuit[QECCode["5QubitCode"], "Depolarizing"[1/7]], QECCircuit[QECCode[{"XXXX", "ZZZZ"}], "Circuit"[1/50], 1, "Extraction" -> "Transversal"]},
    ConstantArray[True, {3, 3}],
    TestID -> "QEC-OneWay-Joint-BestRate"
];

(* rejected runs are listed, and their probability is that of all runs without the kept ones *)
VerificationTest[
    With[{circuit = QECCircuit[QECCode[{"XXXX", "ZZZZ"}], "Circuit"[p], 1, "Extraction" -> "Transversal"]}, {joint = circuit["JointProbabilities"]},
        {Union[Length /@ Keys[joint]], Expand[Total[joint]], Expand[Total[KeySelect[joint, Total[Last[#]] === 0 &]] - circuit["DetectorModel"]["Acceptance"]]}],
    {{3}, 1, 0},
    TestID -> "QEC-OneWay-Joint-RejectedRuns"
];

VerificationTest[
    Block[{$QECLimits = <|"Results" -> 2^6|>}, FailureQ[QECCircuit[owCode, owNoisy[1/10, 1/20], 2]["JointProbabilities"]]],
    True,
    {QECDetectorModel::joint},
    TestID -> "QEC-OneWay-Joint-SizeLimit"
];


(* ============================================================================
   The circuit
   ============================================================================ *)

VerificationTest[
    {QECCircuit[owCode, owNoisy[p, q], 1]["NoisyInstructions"], DeleteCases[QECCircuit[owCode, owNoisy[p, q], 1]["NoisyInstructions"], {"Noise", __}] === QECCircuit[owCode, owNoisy[p, q], 1]["Instructions"]},
    {{{"Noise", {"Data", 1, 1}, {1}, <|"X" -> p|>}, {"Noise", {"Data", 1, 2}, {2}, <|"X" -> p|>}, {"Noise", {"Data", 1, 3}, {3}, <|"X" -> p|>},
      "Reset" -> 4, "CNOT" -> {1, 4}, "CNOT" -> {2, 4}, {"Noise", {"Measurement", 4}, {4}, <|"X" -> q|>}, "Measurement" -> 4,
      "Reset" -> 5, "CNOT" -> {2, 5}, "CNOT" -> {3, 5}, {"Noise", {"Measurement", 8}, {5}, <|"X" -> q|>}, "Measurement" -> 5}, True},
    TestID -> "QEC-OneWay-Circuit-NoiseInTheList"
];

(* the short form states the same circuit: the same report for every readout, result list and decision *)
VerificationTest[
    With[{surface = QECCode["Surface"[3]], noise = {<|"X" -> 1/20, "Y" -> 1/30, "Z" -> 1/50|>, "MeasurementError" -> 1/40}},
        AllTrue[Tuples[{{"X", "Z"}, {"AllChecks", "ReadoutChecks"}, {Automatic, "Matching"}}],
            Apply[Function[{basis, results, decision},
                QECLogicalErrorRate[surface, noise, All, "Basis" -> basis, "Results" -> results, "Decoder" -> decision, "Rounds" -> 1] ===
                    QECLogicalErrorRate[QECCircuit[surface, noise, 1, "Basis" -> basis, "Results" -> results], decision, All]]]]],
    True,
    TestID -> "QEC-OneWay-ShortForm-SameReport"
];

(* with a number of runs too, whatever stands before it *)
VerificationTest[
    With[{circuit = QECCircuit[owCode, "BitFlip"[1/10], 2]}, Function[decision, Function[f, BlockRandom[SeedRandom[7]; f[]]] /@
        {QECLogicalErrorRate[owCode, "BitFlip"[1/10], 500, All, "Rounds" -> 2, "Decoder" -> decision] &, QECLogicalErrorRate[circuit, decision, 500, All] &}] /@ {Automatic, "MinimumWeight", "Matching", QECDecoder[owCode]}],
    {{r1_, r1_}, {r2_, r2_}, {r3_, r3_}, {r4_, r4_}},
    SameTest -> MatchQ,
    TestID -> "QEC-OneWay-ShortForm-SameRuns"
];

VerificationTest[
    With[{report = QECLogicalErrorRate[QECCircuit[QECCode[{"XXXX", "ZZZZ"}], "Circuit"[1/50], 1, "Extraction" -> "Transversal"], 2000, All]},
        {report["Rate"] == report["Failure"] / report["Acceptance"], report["Accepted"] / report["Shots"] == report["Acceptance"]}],
    {True, True},
    TestID -> "QEC-OneWay-Report-SampledRejectedRuns"
];


(* ============================================================================
   The decoder
   ============================================================================ *)

(* made at one rate, used at another: against the sum by hand; its own rates stay apart *)
VerificationTest[
    With[{true = QECCircuit[owCode, owNoisy[1/10, 1/20], 2], made = QECDecoder[QECCircuit[owCode, owNoisy[1/100, 1/5], 2]]},
        {laws = owDirect[owChecks, owLogicals, owFlips[#1], #2, 2] & @@@ {{1/10, 1/20}, {1/100, 1/5}}},
        {QECLogicalErrorRate[true, made] === owDecided @@ laws, QECLogicalErrorRate[true, made], QECLogicalErrorRate[true],
         made["Noise"], QECLogicalErrorRate[true, made, All]["Decision"]["Rates"], QECLogicalErrorRate[true, All]["Decision"]["Rates"]}],
    {True, 2673/31250, 477/6250, noise_, noise_, "Physical"},
    SameTest -> MatchQ,
    TestID -> "QEC-OneWay-Decoder-OtherRates"
];

VerificationTest[
    QECDecoder[QECCircuit[owCode, owNoisy[1/10, 1/20], 2], ##] === QECDecoder[QECCircuit[owCode, owNoisy[1/10, 1/20], 2]["DetectorModel"], ##] & @@@ {{}, {"Method" -> "Matching"}},
    {True, True},
    TestID -> "QEC-OneWay-Decoder-FromTheCircuit"
];

(* a circuit read from Stim: the rate that the decoder was made with *)
VerificationTest[
    With[{text = "R 0\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nX_ERROR(0.1) 0\nM 0\nOBSERVABLE_INCLUDE(0) rec[-1]"},
        {made = QECDecoder[QECCircuit[text, 0.1 -> 1/5]]},
        {made["Noise"], QECLogicalErrorRate[QECCircuit[text, 0.1 -> 1/10], made, All]["Decision"]["Rates"]}],
    {1/10 -> 1/5, 1/10 -> 1/5},
    TestID -> "QEC-OneWay-Decoder-RateOfStimCircuit"
];

VerificationTest[
    QECLogicalErrorRate[QECCircuit[owCode, owNoisy[1/10, 1/20], 2], QECDecoder[QECCircuit[owCode, owNoisy[1/10, 1/20], 3]]]["MessageParameters"],
    {"the number of rounds"},
    {QECDetectorModel::othermodel},
    TestID -> "QEC-OneWay-Decoder-OtherRounds"
];
VerificationTest[
    QECLogicalErrorRate[QECCircuit[owCode, "Depolarizing"[1/10]], QECDecoder[QECCircuit[owCode, "Depolarizing"[1/10], "Basis" -> "Z"]]]["MessageParameters"],
    {"the readout that is scored"},
    {QECDecoder::detector},
    TestID -> "QEC-OneWay-Decoder-OtherReadout"
];


(* ============================================================================
   A function of one's own
   ============================================================================ *)

(* a function that copies a decision has its rate: the best one, matching, and one that sometimes gives no answer *)
VerificationTest[
    Function[circuit, Function[decision, With[{made = QECDecoder[circuit, "Method" -> decision]},
        QECLogicalErrorRate[circuit, QECDecoder[circuit, made["Decode", #] &]] === QECLogicalErrorRate[circuit, made]]] /@ {"MaximumLikelihood", "Matching"}] /@
        {QECCircuit[owCode, owNoisy[1/10, 1/20], 2], QECCircuit[owCode, "BitFlip"[1/10]], QECCircuit[owCode, "BitFlip"[1/3], 2], QECCircuit[QECCode["Surface"[3]], "Depolarizing"[1/10], "Basis" -> "Z"]},
    ConstantArray[True, {4, 2}],
    TestID -> "QEC-OneWay-Function-CopiesADecision"
];

VerificationTest[
    With[{circuit = QECCircuit[owCode, owNoisy[1/10, 1/20], 1]}, {joint = circuit["JointProbabilities"]},
        Function[none, QECLogicalErrorRate[circuit, QECDecoder[circuit, If[Total[#] === 0, {0, 0}, none] &]]] /@ {Missing[], Missing["UndecodableSyndrome"]} ==
            ConstantArray[1 - joint[{{0, 0, 0, 0}, {0, 0}}], 2]],
    True,
    TestID -> "QEC-OneWay-Function-NoAnswerFails"
];

(* made from a code it gives a Pauli, made from a circuit the logical flips *)
VerificationTest[
    With[{pauli = Replace[{{0, 0} -> "III", {1, 0} -> "XII", {1, 1} -> "IXI", {0, 1} -> "IIX"}], flips = Replace[{{0, 1} -> {0, 1}, _ -> {0, 0}}], circuit = QECCircuit[owCode, "BitFlip"[p]]},
        {QECLogicalErrorRate[owCode, "BitFlip"[p], "Decoder" -> QECDecoder[owCode, pauli]], QECLogicalErrorRate[circuit, QECDecoder[circuit, flips]]}],
    {3 p^2 - 2 p^3, 3 p^2 - 2 p^3},
    TestID -> "QEC-OneWay-Function-TwoMeanings"
];

VerificationTest[
    With[{circuit = QECCircuit[owCode, owNoisy[1/10, 1/20], 1]}, FailureQ[QECLogicalErrorRate[circuit, QECDecoder[circuit, "XII" &]]]],
    True,
    {QECDecoder::badflips},
    TestID -> "QEC-OneWay-Function-WrongAnswer"
];

(* with random runs the function is asked about the results that were drawn, so many results are no obstacle *)
VerificationTest[
    With[{circuit = QECCircuit[QECCode["Repetition"[5]], owNoisy[1/1000, 1/1000], 8]}, {asked = CreateDataStructure["Counter", 0]},
        {rate = QECLogicalErrorRate[circuit, QECDecoder[circuit, (asked["Increment"]; {0, 0}) &], 200]}, {0 <= rate <= 1, 0 < asked["Get"] <= 200}],
    {True, True},
    TestID -> "QEC-OneWay-Function-OnlyDrawnResults"
];

VerificationTest[
    FailureQ[QECDecoder[QECCircuit["CatState"[4]]]],
    True,
    {QECDecoder::nomodel},
    TestID -> "QEC-OneWay-Decoder-CircuitWithoutNoise"
];


(* ============================================================================
   Rounds corrected one by one
   ============================================================================ *)

(* every qubit with its own rate, so that there are too many different factors to number *)
VerificationTest[
    With[{code = QECCode["Repetition"[6]], choice = Association[Table[StringJoin[ReplacePart[ConstantArray["I", 6], k -> "X"]] -> 2^-(1 + k), {k, 6}]] -> Range[6]},
        QECLogicalErrorRate[code, choice, "Decoder" -> "MinimumWeight", "Rounds" -> #] & /@ {1, 2, 3}],
    {0, 0, 0},
    TestID -> "QEC-OneWay-Rounds-ManyRates"
];

(* the sum of the errors of several rounds, against the convolution written out *)
VerificationTest[
    With[{e = {1 - a - b - c, a, b, c}, add = Function[{u, v}, Table[Sum[u[[k + 1]] v[[BitXor[k, m] + 1]], {k, 0, 3}], {m, 0, 3}]]},
        Expand[owSym["cyclesFailure"][e, #] - (1 - First[Nest[add[#1, e] &, e, # - 1]])] & /@ {1, 2, 3}],
    {0, 0, 0},
    TestID -> "QEC-OneWay-Rounds-SumOfErrors"
];
(* twenty bits of logical errors need a list of 2^20 numbers, not a square of them *)
VerificationTest[
    owSym["cyclesFailure"][SparseArray[1 -> 1, 2^20] // Normal, 3],
    0,
    TestID -> "QEC-OneWay-Rounds-ManyLogicalQubits"
];


(* ============================================================================
   After the second check from outside
   ============================================================================ *)

(* THE DECODER OF A CIRCUIT AS A FUNCTION.  What a decoder made from a circuit answers to the results of all
   rounds, taken as a function of one's own, has to give the rate of the decoder itself. *)
owAsFunction[code_, noise_, rounds_, method_, basis_] := With[{circuit = QECCircuit[code, noise, rounds, "Basis" -> basis]},
    {decoder = QECDecoder[circuit, "Method" -> method]},
    QECLogicalErrorRate[circuit, QECDecoder[circuit, Function[results, decoder[results]]]] - QECLogicalErrorRate[circuit, decoder]]

VerificationTest[
    Flatten[Table[owAsFunction[code, noise, rounds, method, basis],
        {code, {QECCode["BitFlipCode"], QECCode["5QubitCode"], QECCode[{"XXXX", "ZZZZ"}]}},
        {noise, {"Depolarizing"[1/10], {"BitFlip"[1/7] -> 1, <|"XY" -> 1/9|> -> {2, 3}}}}, {rounds, {1, 2}},
        {method, {Automatic, "MinimumWeight", {"Matching", "Approximate" -> True}}}, {basis, {All, "X", "Z"}}]] // {Union[#], Length[#]} &,
    {{0}, 108},
    TestID -> "QEC-OneWay-a-decoder-of-a-circuit-is-its-function"
]

VerificationTest[
    With[{c = QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/10], 2]}, {decoder = QECDecoder[c, "Method" -> "MinimumWeight"]},
        {decoder[{0, 1, 0, 0}], decoder[{0, 1, 0, 1}], decoder[{1, 0, 0, 1}], Length[decoder["Table"]], QECDecoder[QECCode["BitFlipCode"]][{0, 1}]}],
    {{0, 1}, {0, 0}, {0, 1}, 16, "IIX"},
    TestID -> "QEC-OneWay-the-lightest-error-of-a-circuit-answers-in-flips"
]

(* a decision that never answers fails in every run, for any number of rounds *)
VerificationTest[
    With[{b = QECCode["BitFlipCode"], never = Function[Missing[]]}, {one = QECCircuit[b, "BitFlip"[p]]},
        Join[Table[QECLogicalErrorRate[QECCircuit[b, "BitFlip"[p], r], QECDecoder[one, never]], {r, 3}],
            Table[QECLogicalErrorRate[b, "BitFlip"[p], "Rounds" -> r, "Decoder" -> QECDecoder[b, never]], {r, 3}],
            {QECLogicalErrorRate[QECCircuit[b, "BitFlip"[p], 2], QECDecoder[QECCircuit[b, "BitFlip"[p], 2], never]]}]],
    {1, 1, 1, 1, 1, 1, 1},
    TestID -> "QEC-OneWay-no-answer-in-any-round-fails"
]

(* THE NAMED RATE is the largest physical rate, also where the rates fall as the symbol grows: the table is
   the one made where the larger of the two is 2/5, at p = 3/5. *)
VerificationTest[
    With[{c = QECCircuit[QECCode[{"ZZ"}], {"BitFlip"[1 - p] -> 1, "BitFlip"[(1 - p)/2] -> 2}]},
        {QECLogicalErrorRate[c, {"MaximumLikelihood", 2/5}] - QECLogicalErrorRate[c, QECDecoder[c /. p -> 3/5]] // Expand,
         QECLogicalErrorRate[c, {"MaximumLikelihood", 2/5}] /. p -> 3/5,
         QECLogicalErrorRate[c /. p -> 3/5]}],
    {0, 1/5, 1/5},
    TestID -> "QEC-OneWay-the-named-rate-is-the-largest"
]

VerificationTest[
    owSym["rateProbeRules"][#, {p}, 1/1000] & /@ {{p, p/2}, {1 - p, (1 - p)/2}, {p, 3/1000 - 2 p}, {p, 1/2 - p}, {Exp[-p], Exp[-2 p]}, {p, 1/20}},
    {{p -> 1/1000}, {p -> 999/1000}, {p -> 1/1000}, Missing["NotReached"], {p -> Log[1000]}, {p -> 1/1000}},
    SameTest -> (FullSimplify[#1 == #2] &),
    TestID -> "QEC-OneWay-where-the-largest-rate-reaches-a-number"
]

(* the option that leaves no check out changes nothing: all checks of this code are of one type *)
VerificationTest[
    With[{code = QECCode["BitFlipCode"], noise = {"BitFlip"[1/10], "MeasurementError" -> 1/20}},
        {QECLogicalErrorRate[code, noise, "Rounds" -> 1, "Basis" -> "Z",
            "Decoder" -> QECDecoder[QECDetectorModel[code, noise, 1, "Basis" -> "Z", "Results" -> "ReadoutChecks"], "Method" -> "Matching"]],
         QECLogicalErrorRate[code, noise, "Rounds" -> 1, "Basis" -> "Z", "Decoder" -> "Matching"]}],
    {7/250, 7/250},
    TestID -> "QEC-OneWay-an-option-without-effect-is-no-difference"
]

(* the graph of matching keeps the numbers of the detectors, also beside checks that reject runs *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode[{"XXXX", "ZZZZ"}], {"BitFlip"[1/10], "MeasurementError" -> 1/20}, 1, "Basis" -> "Z", "Extraction" -> "Transversal"]},
        With[{graph = QECDecoder[m, "Method" -> "Matching"]["Graph"]}, {VertexList[graph], Sort[Sort /@ List @@@ EdgeList[graph]]}]],
    {Range[7], {{2, 4}, {2, 7}}},
    TestID -> "QEC-OneWay-graph-beside-heralds"
]

(* approximate matching leaves out the parities that reject runs, so its boundary comes right after the detectors *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode[{"XXXX", "ZZZZ"}], {"BitFlip"[1/10], "MeasurementError" -> 1/20}, 1, "Basis" -> "Z", "Extraction" -> "Transversal"]},
        With[{graph = QECDecoder[m, "Method" -> {"Matching", "Approximate" -> True}]["Graph"]}, {VertexList[graph], Sort[Sort /@ List @@@ EdgeList[graph]]}]],
    {Range[5], {{2, 4}, {2, 5}}},
    TestID -> "QEC-OneWay-graph-of-approximate-matching"
]

(* THE LIGHTEST ERROR MADE FROM A CIRCUIT decides for that experiment only, like every decoder of a circuit;
   made for one round it corrects any number of them one by one.  Made from a code it decides for any readout.  Two rounds fail with 2 f (1 - f), f = 7/250. *)
VerificationTest[
    With[{c = Function[{s, r}, QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/10], r, "Basis" -> s]]},
        With[{d = Function[{s, r}, QECDecoder[c[s, r], "Method" -> "MinimumWeight"]]},
            {FailureQ[QECLogicalErrorRate[c["Z", 1], d["X", 1]]], FailureQ[QECLogicalErrorRate[c["Z", 1], d["Z", 2]]], FailureQ[QECLogicalErrorRate[c["Z", 3], d["Z", 2]]],
             FailureQ[QECLogicalErrorRate[QECCode["5QubitCode"], "BitFlip"[1/10], "Decoder" -> d[All, 1]]],
             QECLogicalErrorRate[c["Z", 1], d["Z", 1]], QECLogicalErrorRate[c["Z", 2], d["Z", 2]], QECLogicalErrorRate[c["Z", 2], d["Z", 1]], QECLogicalErrorRate[c["Z", 2], QECDecoder[c["Z", 1]]], QECLogicalErrorRate[c["Z", 2], QECDecoder[QECCode["BitFlipCode"]]],
             QECLogicalErrorRate[QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/5], 1, "Basis" -> "Z"], d["Z", 1]]}]],
    {True, True, True, True, 7/250, 1701/31250, 1701/31250, 1701/31250, 1701/31250, 13/125},
    {QECDecoder::detector, QECDecoder::detector, QECDecoder::detector, General::stop},
    TestID -> "QEC-OneWay-the-lightest-error-of-another-circuit"
]

(* THE NAMED RATE IS EXACT, and it is reached where all probabilities are probabilities.  First: at p = 2/5
   the larger rate is above 3/5 by 4/10^23.  Second: (2 p - 1)^2 is 1/4 at p = 1/4 and at p = 3/4, but at the first the other rate is negative. *)
VerificationTest[
    With[{g = QECCircuit[QECCode[{"ZZ"}], {"BitFlip"[#1] -> 1, "BitFlip"[#2] -> 2}] &},
        {QECLogicalErrorRate[g[1 - p, 3/5 + (4/5 - p)/10^22], {"MaximumLikelihood", 3/5}] /. p -> 4/5,
         QECLogicalErrorRate[g[(2 p - 1)^2, p - 1/2], {"MaximumLikelihood", 1/4}] /. p -> 3/4}],
    {1/5, 1/4},
    TestID -> "QEC-OneWay-the-named-rate-is-exact"
]

(* the logical channel accepts the decoders that the failure rate accepts *)
VerificationTest[
    With[{b = QECCode["BitFlipCode"], n = "BitFlip"[1/10]}, {ask = b["LogicalPauliProbabilities", n, "Decoder" -> QECDecoder[QECDetectorModel[b, n, #1, "Basis" -> #2], "Method" -> "MinimumWeight"]] &},
        {FailureQ[ask[2, All]], FailureQ[ask[1, "X"]], ask[1, All]}],
    {True, True, <|"I" -> 243/250, "X" -> 7/250, "Y" -> 0, "Z" -> 0|>},
    {QECDecoder::detector, QECDecoder::detector},
    TestID -> "QEC-OneWay-the-logical-channel-asks-for-the-same-experiment"
]

(* a circuit read from Stim shows its noise in the same list *)
VerificationTest[
    QECCircuit["R 0\nX_ERROR(0.1) 0\nM 0\nOBSERVABLE_INCLUDE(0) rec[-1]", 0.1 -> #]["NoisyInstructions"] & /@ {1/5, p},
    {"Reset" -> 1, {"Noise", {"X_ERROR", 1}, {1}, <|"X" -> #|>}, "Measurement" -> 1} & /@ {1/5, p},
    TestID -> "QEC-OneWay-the-noise-of-a-stim-circuit"
]

(* No function is called under a name that is private to another file.  The three that are left are names of arguments. *)
VerificationTest[
    With[{names = GroupBy[Names["Wolfram`QuantumFramework`QEC`*`*"], Last[StringSplit[#, "`"]] &],
        rulesQ = ToExpression[#, InputForm, Function[f, DownValues[f] =!= {}, HoldAll]] &},
        {twice = Select[names, Length[#] > 1 &]},
        Keys[Select[twice, AnyTrue[rulesQ] @ # && ! AllTrue[rulesQ] @ # &]]],
    {"detectorLines", "factor", "num"},
    TestID -> "QEC-OneWay-no-function-lost-between-files"
]
