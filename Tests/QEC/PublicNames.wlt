(* ::Package:: *)

(* ============================================================================
   Tests/QEC/PublicNames.wlt

   The public names, and what took the place of the names that are no longer public: the pseudothreshold is a
   property of a code, the level in the Clifford hierarchy a property of a QuantumOperator, the limits are
   one association, and obj["ValidQ"] tells whether an object is valid.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

pnSym[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];
pnClear[] := pnSym["QECClearCache"][];
pnClear[];


VerificationTest[
    Sort[Last[StringSplit[#, "`"]] & /@ Names["Wolfram`QuantumFramework`QEC`*"]],
    Sort[{"QECBosonicCode", "QECCircuit", "QECCode", "QECDecoder", "QECDetectorModel", "QECLogicalErrorRate", "QECThreshold", "$QECLimits"}],
    TestID -> "QEC-Names-eight-public-names"
]

(* each has a usage text, and none of these or of the messages speaks of a name that is gone *)
VerificationTest[
    With[{texts = Select[Flatten[{#::usage, Last /@ Messages[#]} & /@ {QECBosonicCode, QECCircuit, QECCode, QECDecoder, QECDetectorModel, QECLogicalErrorRate, QECThreshold}], StringQ]},
        {AllTrue[{QECBosonicCode::usage, QECCircuit::usage, QECCode::usage, QECDecoder::usage, QECDetectorModel::usage, QECLogicalErrorRate::usage, QECThreshold::usage, $QECLimits::usage}, StringQ],
         Select[Append[texts, $QECLimits::usage], StringContainsQ[#, "QECPseudothreshold" | "QECCliffordHierarchyLevel" | "QECCodeNames" | "QECNoiseNames" | "QECClearCache" | "DetectorLimit" | "EnumerationLimit" | "RunLimit" | "SymbolicLimit" | "GroupLimit" | "QubitLimit"] &]}],
    {True, {}},
    TestID -> "QEC-Names-no-text-names-what-is-gone"
]

(* the usage texts name every code, family and kind of noise *)
VerificationTest[
    {Select[pnSym["$QECCodeNames"], ! StringContainsQ[QECCode::usage, "\"" <> # <> "\""] &],
     Select[Append[pnSym["$QECNoiseNames"], "MeasurementError"], ! StringContainsQ[QECCircuit::usage, "\"" <> # <> "\""] &],
     Select[Keys[$QECLimits], ! StringContainsQ[$QECLimits::usage, "\"" <> # <> "\""] &]},
    {{}, {}, {}},
    TestID -> "QEC-Names-in-the-usage-texts"
]

(* The two meanings of p: "Depolarizing"[p] as noise has X, Y and Z with p/3, the channel of the framework with p/4. *)
VerificationTest[
    With[{code = QECCode["5QubitCode"]},
        {Simplify[QECLogicalErrorRate[code, QuantumChannel["Depolarizing"[p]]] - (QECLogicalErrorRate[code, "Depolarizing"[p]] /. p -> 3 p/4), 0 <= p <= 1],
         AllTrue[{QECCircuit::usage, QECLogicalErrorRate::usage}, StringContainsQ[#, "p/3"] && StringContainsQ[#, "p/4"] &]}],
    {0, True},
    TestID -> "QEC-Names-two-meanings-of-p"
]


(* ---- valid objects ---- *)

VerificationTest[
    {QECCode["SteaneCode"], QECCircuit["CatState"[4]], QECDecoder[QECCode["BitFlipCode"]], QECDetectorModel[QECCode["BitFlipCode"], "BitFlip"[1/10]],
     QECCode[<|"Qubits" -> 3|>], QECCircuit[3], QECDecoder[<||>], QECDetectorModel[<||>]} // Map[#["ValidQ"] &],
    {True, True, True, True, False, False, False, False},
    TestID -> "QEC-Names-valid-objects"
]


(* ---- the pseudothreshold ---- *)

(* The majority vote of three fails with 3 p^2 - 2 p^3, which is p at p = 1/2.  The report says with what it compares. *)
VerificationTest[
    With[{code = QECCode["BitFlipCode"]}, {ps = code["Pseudothreshold", "BitFlip"[p], All]},
        {code["Pseudothreshold", "BitFlip"[p]], ps["Value"], ps["Reference"], ps["ReferenceKind"], Simplify[ps["LogicalErrorRate"], 0 < p < 1/2], MemberQ[code["Properties"], "Pseudothreshold"]}],
    {1/2, 1/2, p, "UnencodedErrorProbability", (3 - 2 p) p^2, True},
    TestID -> "QEC-Names-pseudothreshold"
]

(* With k logical qubits the unprotected ones are k, and all of them have to be right. *)
VerificationTest[
    Expand[QECCode[{"XXXX", "ZZZZ"}]["Pseudothreshold", "Depolarizing"[p], All]["Reference"] - (1 - (1 - p)^2)],
    0,
    TestID -> "QEC-Names-pseudothreshold-of-several-qubits"
]

(* another decision *)
VerificationTest[
    With[{code = QECCode["5QubitCode"]}, {ps = code["Pseudothreshold", "Depolarizing"[p], All, "Decoder" -> "MinimumWeight"]},
        {ps["Decoder"], Expand[ps["LogicalErrorRate"] - QECLogicalErrorRate[code, "Depolarizing"[p], "Decoder" -> "MinimumWeight"]],
         PossibleZeroQ[(ps["LogicalErrorRate"] - ps["Reference"]) /. p -> ps["Value"]]}],
    {"MinimumWeight", 0, True},
    TestID -> "QEC-Names-pseudothreshold-of-a-named-decision"
]

VerificationTest[
    MatchQ[QECCode["BitFlipCode"]["Pseudothreshold"], _QECCode["Pseudothreshold"]],
    True,
    {QECCode::propargs},
    TestID -> "QEC-Names-pseudothreshold-needs-noise"
]


(* ---- the level in the Clifford hierarchy ---- *)

(* diag(1, e^(i Pi/2^k)) is in level k + 1, and so is every gate that Clifford gates make of it: the same
   rotation about x and about y.  Exact entries are decided without a warning. *)
VerificationTest[
    Table[QuantumOperator[name[Pi/2^k]]["CliffordHierarchyLevel", "MaxLevel" -> 6], {name, {"RX", "RY", "RZ"}}, {k, 0, 5}],
    ConstantArray[{1, 2, 3, 4, 5, 6}, 3],
    TestID -> "QEC-Names-level-of-exact-rotations"
]

VerificationTest[
    {QuantumOperator["RX"[Pi/32]]["CliffordHierarchyLevel"], QuantumOperator["RX"[Pi/3]]["CliffordHierarchyLevel"], QuantumOperator["RY"[1/10]]["CliffordHierarchyLevel"],
     (QuantumOperator["H"] @ QuantumOperator["RZ"[Pi/16]] @ QuantumOperator["H"])["CliffordHierarchyLevel", "MaxLevel" -> 5]},
    {Missing["AboveLevel", 4], Missing["AboveLevel", 4], Missing["AboveLevel", 4], 5},
    TestID -> "QEC-Names-level-of-other-rotations"
]

(* the same with decimal numbers of 50 digits and with machine numbers *)
VerificationTest[
    Table[QuantumOperator[N[QuantumOperator["RX"[Pi/2^k]]["MatrixRepresentation"], digits]]["CliffordHierarchyLevel", "MaxLevel" -> 5], {digits, {50, MachinePrecision}}, {k, 0, 4}],
    ConstantArray[{1, 2, 3, 4, 5}, 2],
    TestID -> "QEC-Names-level-from-decimal-numbers"
]

VerificationTest[
    {FailureQ[QuantumOperator[{{1, 1}, {0, 1}}]["CliffordHierarchyLevel"]], MemberQ[QuantumOperator["Properties"], "CliffordHierarchyLevel"]},
    {True, True},
    {QuantumOperator::cliffordlevel, QuantumOperator::failprop},
    TestID -> "QEC-Names-level-needs-a-unitary"
]


(* ---- the limits ---- *)

VerificationTest[
    $QECLimits,
    <|"ErrorList" -> 4^10, "Results" -> 2^24, "SampledRun" -> 2^16, "SymbolicTerms" -> 2^24, "StabilizerGroup" -> 2^20, "DenseQubits" -> 10|>,
    TestID -> "QEC-Names-limits"
]

(* one limit is changed, the others keep their values *)
VerificationTest[
    {Block[{$QECLimits = <|"DenseQubits" -> 3|>}, pnSym["qecLimit"] /@ {"DenseQubits", "Results"}], pnSym["qecLimit"]["DenseQubits"]},
    {{3, 2^24}, 10},
    TestID -> "QEC-Names-one-limit-changed"
]

(* A STORED ANSWER IS NEVER GIVEN UNDER A LIMIT IT WAS NOT CALCULATED FOR: asked under the default limits, then
   under a small one, then under the default ones again; and the other way round. *)
pnTwice[ask_, small_] := Join[
    pnClear[]; {ask[], Block[{$QECLimits = small}, ask[]], ask[]},
    pnClear[]; {Block[{$QECLimits = small}, ask[]], ask[]}]
pnGiven[answer_] := ! MatchQ[answer, _Failure | _Missing | $Failed]
SetAttributes[pnStored, HoldAll]; (* the names of the messages are not to be replaced by their texts *)
pnStored[name_, small_, messages_, ask_] := VerificationTest[pnTwice[pnGiven[ask[]] &, small], {True, False, True, False, True}, messages,
    TestID -> "QEC-Names-stored-answers-keep-to-the-limits-" <> name]
pnFive = QECCode["5QubitCode"];
pnModel = QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/200], 1];

pnStored["corrections", <|"ErrorList" -> 4|>, {QECLogicalErrorRate::mlneedsall, QECLogicalErrorRate::mlneedsall}, pnFive["Decoder", "Depolarizing"[1/10]] &]
pnStored["rate", <|"Results" -> 2^3|>, {QECLogicalErrorRate::detbig, QECLogicalErrorRate::detbig}, pnModel["LogicalErrorRate"] &]
pnStored["best-classes", <|"Results" -> 2^3|>, {QECLogicalErrorRate::detbig, QECLogicalErrorRate::detbig}, pnSym["demMaximumLikelihoodData"][First[pnModel], Automatic] &]
pnStored["random-runs", <|"SampledRun" -> 2^6|>, {QECLogicalErrorRate::carried, QECLogicalErrorRate::carried}, QECLogicalErrorRate[pnFive, "Circuit"[1/200], 10, "Rounds" -> 5] &]
pnStored["cat-states", <|"Results" -> 1|>, {}, pnSym["catFaultTolerantQ"][4, {{2, 3}}, 1, 1] &]
pnStored["weights", <|"StabilizerGroup" -> 8|>, {QECCode::groupbig, QECCode::groupbig}, QECCode["SteaneCode"]["WeightEnumerator"] &]
pnStored["matrices", <|"DenseQubits" -> 5|>, {QECCode::dense, QECCode::dense}, QECCode["SteaneCode"]["Encoder"] &]

(* the message names the limit the way it is changed *)
VerificationTest[
    Block[{$QECLimits = <|"ErrorList" -> 4|>}, QECDecoder[QECCode["5QubitCode"], "Depolarizing"[1/10]]["MessageParameters"]],
    {4^5, "$QECLimits[\"ErrorList\"]", 4},
    {QECLogicalErrorRate::mlneedsall},
    TestID -> "QEC-Names-message-names-the-limit"
]


(* ============================================================================
   Limits that are read at the moment of the question, and what a report says
   ============================================================================ *)

(* a decoder that was made under a larger limit *)
VerificationTest[
    With[{decoder = QECDecoder[QECCode["BitFlipCode"], "BitFlip"[1/10]], symbolic = QECDecoder[QECCode["BitFlipCode"], "BitFlip"[p]]},
        Block[{$QECLimits = <|"ErrorList" -> 4|>}, First /@ {decoder["Table"], symbolic["Decode", {0, 1}]}]],
    {"mlneedsall", "mlneedsall"},
    {QECLogicalErrorRate::mlneedsall, QECLogicalErrorRate::mlneedsall},
    TestID -> "QEC-Names-limit-for-a-decoder-that-exists"
]

VerificationTest[
    With[{code = QECCode["BitFlipCode"]}, {decoder = QECDecoder[code, "BitFlip"[1/10]]},
        Block[{$QECLimits = <|"Results" -> 8|>}, First /@ {decoder["Table"], code["Decoder", "BitFlip"[1/10]]}]],
    {"carried", "carried"},
    {QECLogicalErrorRate::carried, QECLogicalErrorRate::carried},
    TestID -> "QEC-Names-refused-table-is-the-refusal"
]

(* three results are allowed: four sets of results are more *)
VerificationTest[
    With[{circuit = QECCircuit[QECCode["BitFlipCode"], "BitFlip"[p]]}, {decoders = {QECDecoder[circuit, {0, 0} &], QECDecoder[circuit, "Method" -> "MinimumWeight"]}},
        {#["Table"] & /@ decoders, Block[{$QECLimits = <|"Results" -> 3|>}, #["Table"] & /@ decoders]}],
    {{<|{0, 0} -> {0, 0}, {0, 1} -> {0, 0}, {1, 0} -> {0, 0}, {1, 1} -> {0, 0}|>, <|{0, 0} -> {0, 0}, {0, 1} -> {0, 1}, {1, 0} -> {0, 0}, {1, 1} -> {0, 0}|>},
     {Missing["TooLarge", 4], Missing["TooLarge", 4]}},
    TestID -> "QEC-Names-limit-for-tables"
]

VerificationTest[
    With[{circuit = QECCircuit[QECCode["BitFlipCode"], "BitFlip"[p]]},
        #["MessageParameters"] & /@ {Block[{$QECLimits = <|"Results" -> 2|>}, circuit["JointProbabilities"]], Block[{$QECLimits = <|"SymbolicTerms" -> 2|>}, circuit["JointProbabilities"]]}],
    {{80, "$QECLimits[\"Results\"]", 2}, {80, "$QECLimits[\"SymbolicTerms\"]", 2}},
    {QECDetectorModel::joint, QECDetectorModel::joint},
    TestID -> "QEC-Names-limits-for-joint-probabilities"
]

(* a table of faults that does not say of which noise it is: with other probabilities, the decision takes
   the heavier error, and is wrong unless at least two qubits flip: 1 - 3 p^2 (1 - p) - p^3 = 243/250 at p = 1/10 *)
VerificationTest[
    With[{table = QECDetectorModel[KeyDrop[First[QECCircuit[QECCode["BitFlipCode"], "BitFlip"[#]]["DetectorModel"]], "Noise"]] &, circuit = QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/10]]},
        {#["Rate"], #["Decision"]["Rates"]} & @ QECLogicalErrorRate[circuit, QECDecoder[table[#]], All] & /@ {9/10, 1/10}],
    {{243/250, "Decoder"}, {7/250, "Physical"}},
    TestID -> "QEC-Names-report-of-a-table-without-its-noise"
]

(* the same probabilities on another qubit are other rates *)
VerificationTest[
    With[{circuit = QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/10] -> #] &},
        {#["Rate"], #["Decision"]["Rates"]} & @ QECLogicalErrorRate[circuit[3], QECDecoder[QECDetectorModel[KeyDrop[First[circuit[#]["DetectorModel"]], "Noise"]]], All] & /@ {1, 3}],
    {{1/10, "Decoder"}, {0, "Physical"}},
    TestID -> "QEC-Names-report-of-a-table-for-another-qubit"
]

VerificationTest[
    With[{code = QECCode["BitFlipCode"]}, {decoder = QECDecoder[QECCircuit[code, "BitFlip"[p]]]},
        Block[{$QECLimits = <|"Results" -> 2|>}, {QECDecoder[code]["Table"], First[decoder[{0, 1}]]}]],
    {Missing["TooLarge", 4], "mlneedsall"},
    {QECLogicalErrorRate::mlneedsall},
    TestID -> "QEC-Names-limit-for-one-answer-with-symbols"
]

(* the usage texts: every name that is said to need no parameters, and those that need them *)
VerificationTest[
    Head[QECCode[#]] & /@ {"Repetition", "PhaseRepetition", "DistanceTwo", "Hamming", "Surface", "Toric"},
    ConstantArray[QECCode, 6],
    TestID -> "QEC-Names-families-with-a-default-size"
]

(* the size of the experiment, 2^5 numbers, is allowed, that of the table with all checks and both readouts is not *)
VerificationTest[
    With[{code = QECCode["Repetition"[4]], larger = QECCode["Repetition"[6]], noise = "BitFlip"[1/10]}, {made = QECDecoder[code, noise], other = QECDecoder[larger, noise]},
        Block[{$QECLimits = <|"Results" -> 16|>}, {QECLogicalErrorRate[code, noise, "Basis" -> "Z", "Decoder" -> made], other["Table"], larger["Decoder", noise]}]],
    {7/250, Missing["TooLarge", 32], Missing["TooLarge", 32]},
    TestID -> "QEC-Names-limit-between-a-rate-and-its-table"
]

VerificationTest[
    With[{code = QECCode["BitFlipCode"]}, Block[{$QECLimits = <|"Results" -> 2|>}, {code["Decoder"], code["Decoder", 1]}]],
    {Missing["TooLarge", 4], Missing["TooLarge", 4]},
    TestID -> "QEC-Names-limit-for-the-table-of-a-code"
]


(* ============================================================================
   Tables of faults with other probabilities than those of their noise
   ============================================================================ *)

pnTable[noise_, rates_] := QECDetectorModel[Append[First[QECDetectorModel[QECCode["BitFlipCode"], noise]], "Probabilities" -> rates]]

(* The probabilities of the table count, in the exact rate and in random runs.  One qubit that flips for certain is corrected;
   if two do, the correction is wrong. *)
VerificationTest[
    With[{table = pnTable["BitFlip"[1/10], #]}, {table["LogicalErrorRate", "MinimumWeight"], table["LogicalErrorRate", "MinimumWeight", 100]}] & /@ {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}},
    {{0, 0.}, {0, 0.}, {1, 1.}},
    SameTest -> Equal,
    TestID -> "QEC-Names-random-runs-of-a-table"
]

(* without its noise a table is checked by its rows: two exclusive outcomes of 3/5 each are impossible, of 1/2 each are not *)
VerificationTest[
    With[{table = QECDetectorModel[KeyDrop[First[QECDetectorModel[QECCode["BitFlipCode"], <|"XXX" -> p, "ZII" -> p|> -> {1, 2, 3}]], "Noise"]]},
        {(table /. p -> 3/5)["MessageParameters"], (table /. p -> 1/2)["ValidQ"], (table /. p -> 0.5)["ValidQ"], table["ValidQ"]}],
    {{6/5}, True, True, True},
    {QECCircuit::rate},
    TestID -> "QEC-Names-an-impossible-table"
]


(* ============================================================================
   Tables of faults that are stated, as those that were measured
   ============================================================================ *)

pnStated = <|"DetectorMatrix" -> {{1, 0}, {1, 1}, {0, 1}}, "ObservableMatrix" -> {{1}, {1}, {1}}, "Probabilities" -> {1/10, 1/7, 1/3}|>;

(* three qubits that flip with these probabilities: two or three flips are decided wrongly, which is 3/35 *)
VerificationTest[
    With[{table = QECDetectorModel[pnStated]},
        {table["LogicalErrorRate"], table["LogicalErrorRate", QECDecoder[table]], Total[table["JointProbabilities"]], table["JointProbabilities"][{{0, 0}, {1}}]}],
    {3/35, 3/35, 1, 1/210},
    TestID -> "QEC-Names-a-stated-table"
]

VerificationTest[
    Simplify[QECDetectorModel[Append[pnStated, "Probabilities" -> {p, p, p}]]["LogicalErrorRate"], 0 < p < 1/2],
    (3 - 2 p) p^2,
    TestID -> "QEC-Names-a-stated-table-with-symbols"
]

(* faults 2 and 3 exclude each other: they are never both there.  The probabilities by hand:
   nothing 9/10 11/21, fault 2 alone 9/10 1/7, fault 3 alone 9/10 1/3, fault 1 alone 1/10 11/21, 1 and 2 1/70, 1 and 3 1/30 *)
VerificationTest[
    With[{table = QECDetectorModel[Append[pnStated, "Locations" -> {"a", "b", "b"}]]},
        {KeySort[DeleteCases[table["JointProbabilities"], 0]], table["LogicalErrorRate"]}],
    {KeySort[<|{{0, 0}, {0}} -> 33/70, {{1, 1}, {1}} -> 9/70, {{0, 1}, {1}} -> 3/10, {{1, 0}, {1}} -> 11/210, {{0, 1}, {0}} -> 1/70, {{1, 1}, {0}} -> 1/30|>], 1/70 + 1/30},
    TestID -> "QEC-Names-a-stated-table-with-faults-that-exclude-each-other"
]

(* the table of a circuit, stated again, decides as the circuit does; stated with other probabilities, it decides otherwise *)
VerificationTest[
    Function[circuit, With[{own = First[circuit["DetectorModel"]]},
        {stated = QECDetectorModel[KeyTake[own, {"DetectorMatrix", "ObservableMatrix", "Probabilities", "Locations"}]]},
        QECLogicalErrorRate[circuit, QECDecoder[stated]] === circuit["LogicalErrorRate"] === stated["LogicalErrorRate", QECDecoder[circuit]]]] /@ {
            QECCircuit[QECCode["BitFlipCode"], {"BitFlip"[1/10], "MeasurementError" -> 1/20}, 2], QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/10], 2],
            QECCircuit[QECCode["SteaneCode"], "Depolarizing"[1/10], 1, "Basis" -> "Z"], QECCircuit[QECCode["BitFlipCode"], "Circuit"[1/100], 1]},
    {True, True, True, True},
    TestID -> "QEC-Names-a-stated-table-decides-for-a-circuit"
]

(* first qubit rarely, second often: the result of a flip of the first qubit alone is taken for flips of the other two *)
VerificationTest[
    With[{circuit = QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/10]]}, {own = First[circuit["DetectorModel"]]},
        {report = QECLogicalErrorRate[circuit, QECDecoder[QECDetectorModel[
            <|KeyTake[own, {"DetectorMatrix", "ObservableMatrix"}], "Probabilities" -> {1/100, 2/5, 2/5}|>]], All]},
        {report["Rate"], report["Decision"]["Rates"]}],
    (* wrong for the first qubit alone, 81/1000, instead of the second and third together, 9/1000 *)
    {28/1000 + 81/1000 - 9/1000, "Decoder"},
    TestID -> "QEC-Names-a-decision-from-a-measured-table"
]

(* what is not a table is refused *)
VerificationTest[
    First /@ {QECDetectorModel[KeyDrop[pnStated, "Probabilities"]], QECDetectorModel[Append[pnStated, "ObservableMatrix" -> {{1}, {1}}]]},
    {"entries", "entries"},
    {QECDetectorModel::entries, QECDetectorModel::entries},
    TestID -> "QEC-Names-not-a-table-1"
]

VerificationTest[
    First /@ {QECDetectorModel[Append[pnStated, "DetectorMatrix" -> {{2, 0}, {1, 1}, {0, 1}}]], QECDetectorModel[Append[pnStated, "Location" -> {1, 1, 2}]]},
    {"entries", "entries"},
    {QECDetectorModel::entries, QECDetectorModel::entries},
    TestID -> "QEC-Names-not-a-table-2"
]

VerificationTest[
    {QECDetectorModel[Append[pnStated, "Probabilities" -> {3/2, 0, 0}]]["MessageParameters"],
     QECDetectorModel[Join[pnStated, <|"Probabilities" -> {1/2, 2/3, 0}, "Locations" -> {1, 1, 2}|>]]["MessageParameters"],
     QECDetectorModel[Join[pnStated, <|"Probabilities" -> {1/2, 2/3, 0}|>]]["ValidQ"]},
    {{3/2}, {7/6}, True},
    {QECCircuit::rate, QECCircuit::rate},
    TestID -> "QEC-Names-not-a-table-3"
]

VerificationTest[
    First[QECLogicalErrorRate[QECCircuit[QECCode["BitFlipCode"], "BitFlip"[1/10]], QECDecoder[QECDetectorModel[Append[pnStated, "DetectorMatrix" -> {{1}, {1}, {0}}]]]]],
    "detector",
    {QECDecoder::detector},
    TestID -> "QEC-Names-a-stated-table-with-other-results"
]


(* ============================================================================
   A table whose probabilities are not those of the noise that it names
   ============================================================================ *)

pnRounds = QECDetectorModel[Append[First[QECDetectorModel[QECCode["BitFlipCode"], "BitFlip"[1/10], 2]], "Probabilities" -> {1/3, 1/4, 1/5, 1/6, 1/7, 1/8}]];

(* two rounds, each corrected by itself: two or three flips of a round are decided wrongly,
   and the run fails if exactly one of its rounds does *)
VerificationTest[
    With[{fails = Function[r, Total[Function[s, If[Total[s] >= 2, Times @@ MapThread[If[#1 == 1, #2, 1 - #2] &, {s, r}], 0]] /@ Tuples[{0, 1}, 3]]]},
        {a = fails[{1/3, 1/4, 1/5}], b = fails[{1/6, 1/7, 1/8}]},
        {pnRounds["LogicalErrorRate"], pnRounds["LogicalErrorRate", QECDecoder[pnRounds, "Method" -> "Matching"]]} - a (1 - b) - b (1 - a)],
    {0, 0},
    TestID -> "QEC-Names-rounds-of-a-changed-table"
]

(* to correct its rounds one by one, the rates of one round would be needed *)
VerificationTest[
    First /@ {pnRounds["LogicalErrorRate", "MinimumWeight"], pnRounds["LogicalErrorRate", "Matching", 100]},
    {"ownrates", "ownrates"},
    {QECDetectorModel::ownrates, QECDetectorModel::ownrates},
    TestID -> "QEC-Names-rounds-of-a-changed-table-one-by-one"
]

(* with rates put in for symbols, also zero, the noise is still that of the table: qubit 1 never flips, qubits 2 and 3 with 1/10,
   both together, 1/100 for each round, are decided wrongly, and the run fails if exactly one of its two rounds does *)
VerificationTest[
    With[{table = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[p] -> 1, "BitFlip"[q] -> {2, 3}}, 2] /. {p -> 0, q -> 1/10}},
        {table["LogicalErrorRate", "MinimumWeight"], pnRounds["Noise"]}],
    {2 1/100 99/100, Missing["NotApplicable"]},
    TestID -> "QEC-Names-the-noise-of-a-table"
]

VerificationTest[
    With[{changed = pnTable["BitFlip"[1/10], {9/10, 9/10, 9/10}], table = QECDetectorModel[QECCode["BitFlipCode"], "BitFlip"[1/10]]},
        {#["Rate"], #["Decision"]["Rates"]} & /@ {table["LogicalErrorRate", QECDecoder[changed], All], table["LogicalErrorRate", QECDecoder[table], All]}],
    {{243/250, "Decoder"}, {7/250, "BitFlip"[1/10]}},
    TestID -> "QEC-Names-report-of-a-decision-from-a-changed-table"
]

VerificationTest[
    With[{table = First[QECDetectorModel[QECCode["BitFlipCode"], "Depolarizing"[1/10]]]},
        QECDetectorModel[Append[table, "Probabilities" -> ConstantArray[2/5, 9]]]["MessageParameters"]],
    {6/5},
    {QECCircuit::rate},
    TestID -> "QEC-Names-an-impossible-table-with-a-noise"
]

(* wrong input is refused with the reason *)
VerificationTest[
    First /@ {QECCode["5QubitCode"]["Decode", "XIIII"], QECCode["5QubitCode"]["RandomError", "BitFlip"[p]]},
    {"badsyn", "symbolicnoise"},
    {QECCode::badsyn, QECCode::symbolicnoise},
    TestID -> "QEC-Names-wrong-input"
]
