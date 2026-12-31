(* ::Package:: *)

(* ============================================================================
   Tests/QEC/FaultTable.wlt

   A table of faults as it stands decides everything that is calculated from it.  What a table says about the noise it
   was made from stays in it only as long as that noise gives exactly this table.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

ftSym[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];
ftSym["QECClearCache"][];

ftFlip = QECCode["BitFlipCode"];
ftOwn[rate_, rounds_ : 1] := First[QECDetectorModel[ftFlip, "BitFlip"[rate], rounds]];
ftWith[table_, entries___] := QECDetectorModel[Append[table, {entries}]];
(* one fault that no result shows and that flips the logical value *)
ftOne[rates_, more___] := QECDetectorModel[<|"DetectorMatrix" -> ({0} & /@ rates), "ObservableMatrix" -> PadRight[{{1}}, {Length[rates], 1}], "Probabilities" -> rates, more|>];

(* The best decision by a plain sum: every choice of one outcome or none at each location, its results and logical flips
   added up, and for each result the likeliest flip kept. *)
ftPlain[a_] := With[{places = GatherBy[Range[Length[a["Probabilities"]]], a["Locations"][[#]] &]},
    {runs = Function[choice, With[{rows = DeleteCases[choice, 0]},
            {Mod[Total[Append[a["DetectorMatrix"][[rows]], ConstantArray[0, a["Detectors"]]]], 2], Mod[Total[Append[a["ObservableMatrix"][[rows]], ConstantArray[0, a["Observables"]]]], 2],
             Times @@ MapThread[If[#1 === 0, 1 - Total[a["Probabilities"][[#2]]], a["Probabilities"][[#1]]] &, {choice, places}]}]] /@ Tuples[Prepend[#, 0] & /@ places]},
    1 - Total[Max[Values[GroupBy[#, #[[2]] & -> Last, Total]]] & /@ Values[GroupBy[runs, First]]]]


(* ---- the noise is that of the table, or it is dropped ---- *)

(* three flips with probability p: wrong if two or three flip, 28/1000 at 1/10.  At 1/1000 these are the probabilities
   that the noise gives. *)
VerificationTest[
    With[{table = ftWith[ftOwn[#], "Probabilities" -> {p, p, p}]},
        {table["Noise"], table["LogicalErrorRate"] /. p -> 1/10, (table /. p -> 1/10)["LogicalErrorRate"], Total[Values[(table /. p -> 1/10)["JointProbabilities"]]]}] & /@ {1/1000, 0.001, 1/50},
    ConstantArray[{Missing["NotApplicable"], 7/250, 7/250, 1}, 3],
    TestID -> "QEC-Table-symbols-in-place-of-numbers"
]

(* 1/1000 is where p, 1000 p^2 and p^2 + 999/1000000 are the same *)
VerificationTest[
    With[{table = ftWith[ftOwn[p], "Probabilities" -> {p, 1000 p^2, p^2 + 999/1000000}] /. p -> 1/50}, {table["LogicalErrorRate"], table["Noise"]}],
    {ftPlain[Append[ftOwn[1/10], "Probabilities" -> {1/50, 2/5, 1399/1000000}]], Missing["NotApplicable"]},
    TestID -> "QEC-Table-equal-at-one-value-only"
]

(* two rounds with other probabilities, by the plain sum *)
VerificationTest[
    With[{table = ftWith[ftOwn[0.001, 2], "Probabilities" -> {p, p, p, p, p, p}] /. p -> 1/10}, {table["LogicalErrorRate"], ftPlain[First[table]]}],
    {2 7/250 243/250, 2 7/250 243/250},
    TestID -> "QEC-Table-symbols-in-place-of-numbers-two-rounds"
]

(* no fault flips the logical value: exact, by random runs, and with the fewest errors, which corrects nothing when all three flip *)
VerificationTest[
    With[{table = ftWith[ftOwn[1], "ObservableMatrix" -> ConstantArray[0, {3, 2}]]}, {table["LogicalErrorRate"], table["LogicalErrorRate", 100], table["LogicalErrorRate", "MinimumWeight", 100]}],
    {0, 0., 0.},
    SameTest -> Equal,
    TestID -> "QEC-Table-other-logical-flips"
]

(* Every entry of a table changed in turn.  The noise is gone, and the rate is that of the plain sum. *)
ftChanges[a_] := Join[
    Flatten[Table[ReplacePart[a, {key, i, j} -> 1 - a[key][[i, j]]], {key, {"DetectorMatrix", "ObservableMatrix"}}, {i, Length[a["Probabilities"]]}, {j, Length[a[key][[1]]]}], 2],
    Table[ReplacePart[a, {"Probabilities", i} -> 1/7], {i, Length[a["Probabilities"]]}],
    Table[ReplacePart[a, {"Locations", i} -> {"another", 1}], {i, Length[a["Probabilities"]]}]];
VerificationTest[
    Function[a, With[{tables = QECDetectorModel /@ ftChanges[a]},
        {Length[tables], Union[#["Noise"] & /@ tables], AllTrue[tables, #["LogicalErrorRate"] === ftPlain[First[#]] &]}]] /@
        {ftOwn[1/10], First[QECDetectorModel[QECCode["PhaseFlipCode"], "Depolarizing"[1/10], 1]], First[QECDetectorModel[ftFlip, {"BitFlip"[1/10], "MeasurementError" -> 1/20}, 2]]},
    {{18, {Missing["NotApplicable"]}, True}, {54, {Missing["NotApplicable"]}, True}, {100, {Missing["NotApplicable"]}, True}},
    TestID -> "QEC-Table-every-entry-changed"
]

(* a table that the package made is still that of its noise: with symbols, numbers and decimals, all at once or one after the other *)
VerificationTest[
    With[{c = QECCode["SteaneCode"], places = {"Circuit"[#], {"Depolarizing"[#], "MeasurementError" -> 2 # /3}, <|"X" -> #, "Y" -> #^2, "Z" -> # / 3|>, {"Depolarizing"[#] -> {1, 2}, <|"XX" -> #, "ZI" -> #/7|> -> {3, 4}}} &},
        Table[With[{symbolic = QECDetectorModel[c, noise, 2]},
            {KeyExistsQ[First[QECDetectorModel[First[symbolic]]], "Noise"], AllTrue[{1/7, 0.0013, 1/3., 0.1`30, 1.*^-9, 0}, With[{table = symbolic /. p -> #}, KeyExistsQ[First[table], "Noise"] && KeyExistsQ[First[QECDetectorModel[First[table]]], "Noise"]] &]}], {noise, places[p]}]],
    ConstantArray[{True, True}, 4],
    TestID -> "QEC-Table-own-noise-is-recognised"
]

(* the same with one probability off by one part in a million *)
VerificationTest[
    With[{a = First[QECDetectorModel[QECCode["SteaneCode"], "Circuit"[0.001], 2]]}, KeyExistsQ[First[QECDetectorModel[MapAt[(1 + 10^-6) # &, a, {"Probabilities", 5}]]], "Noise"]],
    False,
    TestID -> "QEC-Table-one-rate-slightly-off"
]

(* the noise written into another table of the same size says nothing about it *)
VerificationTest[
    With[{table = ftWith[ftOwn[1/10], "Noise" -> ftOwn[2/5]["Noise"]]}, {table["Noise"], table["LogicalErrorRate"], table["LogicalErrorRate", "MinimumWeight"]}],
    {Missing["NotApplicable"], 7/250, 7/250},
    TestID -> "QEC-Table-noise-of-another-table"
]

(* measured numbers in a table made with a symbol: the rates are numbers, also if a
   fault without effect keeps the symbol *)
VerificationTest[
    With[{a = First[QECDetectorModel[ftFlip, "Circuit"[p], 1]]}, {table = QECDetectorModel[Append[a, "Probabilities" -> (a["Probabilities"] /. p -> 1/50)]]},
        {table["Noise"], table["LogicalErrorRate"] === QECDetectorModel[ftFlip, "Circuit"[1/50], 1]["LogicalErrorRate"], (table /. p -> 1/50)["ValidQ"], NumberQ[table["LogicalErrorRate", 10]]}],
    {Missing["NotApplicable"], True, True, True},
    TestID -> "QEC-Table-measured-numbers-for-a-symbol"
]


(* ---- a decision by a table that was changed ---- *)

(* a decoder whose table was changed decides by that table: 9/10 for every qubit takes the heavier error *)
VerificationTest[
    With[{decoder = QECDecoder[QECDetectorModel[ftFlip, "BitFlip"[1/10]]]}, {changed = QECDecoder[MapAt[Append[#, "Probabilities" -> {9/10, 9/10, 9/10}] &, First[decoder], Key["Model"]]]},
        {KeyExistsQ[First[changed]["Model"], "Noise"], QECLogicalErrorRate[ftFlip, "BitFlip"[1/10], "Decoder" -> changed]}],
    {False, 243/250},
    TestID -> "QEC-Table-of-a-decoder-changed"
]

(* perfect checks stay perfect when the probabilities change: the fewest errors are found as before *)
VerificationTest[
    With[{table = ftWith[ftOwn[1/10], "Probabilities" -> {1/3, 1/4, 1/5}]}, {table["LogicalErrorRate", "MinimumWeight"], table["LogicalErrorRate", QECDecoder[table, "Method" -> "MinimumWeight"]]}],
    {1/12 + 1/15 + 1/20 - 2/60, 1/12 + 1/15 + 1/20 - 2/60},
    TestID -> "QEC-Table-fewest-errors-with-other-probabilities"
]


(* ---- the physical error rate ---- *)

(* {2 p} at a physical rate of 3/10 is p = 3/20: no flip is the likelier, and the decision fails with 2 p *)
VerificationTest[
    With[{table = ftOne[{2 p}]}, Append[table["LogicalErrorRate", {"MaximumLikelihood", #}] & /@ {3/10, 1/10, 7/10, 0.3}, QECDecoder[table /. p -> 3/20]["Table"]]],
    {2 p, 2 p, 1 - 2 p, 2 p, <|{0} -> {0}, {1} -> {0}|>},
    TestID -> "QEC-Table-physical-rate-of-a-stated-table"
]

(* outcomes of one location add up, also the one without effect: 3 p in all, so 9/10 is p = 3/10, below 1/2; and 6/10 is p = 1/5 *)
VerificationTest[
    With[{table = ftOne[{p, 2 p}, "Locations" -> {1, 1}], alone = ftOne[{p}]}, {table["LogicalErrorRate", {"MaximumLikelihood", 9/10}], table["LogicalErrorRate", {"MaximumLikelihood", 6/10}], alone["LogicalErrorRate", {"MaximumLikelihood", 9/10}]}],
    {p, p, 1 - p},
    TestID -> "QEC-Table-physical-rate-with-a-fault-without-effect"
]

(* the same decision from the noise, from its table, and from its table without the noise *)
VerificationTest[
    Function[{noise, rounds}, With[{table = QECDetectorModel[ftFlip, noise, rounds]},
        SameQ @@ Table[Expand[x["LogicalErrorRate", {"MaximumLikelihood", 3/100}]], {x, {QECCircuit[ftFlip, noise, rounds], table, QECDetectorModel[KeyDrop[First[table], "Noise"]]}}]]] @@@
        {{"BitFlip"[2 p], 1}, {{"BitFlip"[p], "MeasurementError" -> p/2}, 2}, {{"Depolarizing"[p^2], "MeasurementError" -> p}, 2}},
    {True, True, True},
    TestID -> "QEC-Table-physical-rate-by-every-way"
]


(* ---- impossible probabilities ---- *)

VerificationTest[
    First /@ {ftOne[{1 + 10^-11}], ftOne[{1. + 10^-11}]},
    {"rate", "rate"},
    {QECCircuit::rate, QECCircuit::rate},
    TestID -> "QEC-Table-slightly-more-than-one"
]

VerificationTest[
    First[ftOne[{-10^-11}]],
    "rate",
    {QECCircuit::rate},
    TestID -> "QEC-Table-slightly-less-than-zero"
]

VerificationTest[
    {#["ValidQ"], #["LogicalErrorRate"]} & /@ {ftOne[{1}], ftOne[{1.}], ftOne[{0.1, 0.2, 0.7}, "Locations" -> {1, 1, 1}], ftOne[ConstantArray[1/49., 49], "Locations" -> ConstantArray[1, 49]]},
    {{True, 0}, {True, 0.}, {True, 0.1}, {True, 1/49.}},
    SameTest -> (And @@ Thread[Abs[N[Last /@ #1] - N[Last /@ #2]] < 10^-15] && First /@ #1 === First /@ #2 &),
    TestID -> "QEC-Table-one-up-to-rounding"
]

(* two outcomes of one location with probability p each, of which one has no effect: possible at 1/2, not at 3/5 *)
VerificationTest[
    With[{table = ftOne[{p, p}, "Locations" -> {1, 1}]}, {(table /. p -> 1/2)["LogicalErrorRate"], (table /. p -> 0.5)["ValidQ"], (table /. p -> 3/5)["MessageParameters"]}],
    {1/2, True, {6/5}},
    {QECCircuit::rate},
    TestID -> "QEC-Table-impossible-with-a-fault-without-effect"
]

(* the same for the noise of a code of which only the readout of Z is asked *)
VerificationTest[
    With[{table = QECDetectorModel[KeyDrop[First[QECDetectorModel[ftFlip, <|"X" -> p, "Z" -> p|>, 1, "Basis" -> "Z"]], "Noise"]]}, {table["Faults"], (table /. p -> 1/2)["ValidQ"], (table /. p -> 3/5)["MessageParameters"]}],
    {3, True, {6/5}},
    {QECCircuit::rate},
    TestID -> "QEC-Table-impossible-in-one-readout"
]

VerificationTest[
    First /@ {ftOne[{p}, "WithoutEffect" -> 3], ftOne[{p}, "WithoutEffect" -> <|"Locations" -> {1}, "Probabilities" -> {}|>]},
    {"entries", "entries"},
    {QECDetectorModel::entries, QECDetectorModel::entries},
    TestID -> "QEC-Table-faults-without-effect-malformed"
]


(* ---- circuits in the text format of Stim ---- *)

ftText = "R 0 1\nX_ERROR(0.1) 0 1\nM 0 1\nDETECTOR rec[-1] rec[-2]\nOBSERVABLE_INCLUDE(0) rec[-1]\n";

(* two flips p: the result shows one, not which; so the rate is p (1 - p) + p^2 = p up to 1/2 *)
VerificationTest[
    With[{table = QECCircuit[ftText, 0.1 -> p]["DetectorModel"]}, {changed = QECDetectorModel[Append[First[table], "Probabilities" -> {p, 1/10}]]},
        {table["LogicalErrorRate"] /. p -> 1/10, KeyExistsQ[First[changed], "Rate"], changed["LogicalErrorRate"] /. p -> 1/50, ftPlain[Append[First[changed], "Probabilities" -> {1/50, 1/10}]]}],
    {1/10, False, 1/50, 1/50},
    TestID -> "QEC-Table-of-a-text-changed"
]


(* ---- circuits whose gates were changed ---- *)

VerificationTest[
    With[{a = First[QECCircuit[ftFlip, "Circuit"[1/50], 2]]}, First /@ {QECCircuit[MapAt[Most, a, Key["Instructions"]]], QECCircuit[Append[a, "Rounds" -> 3]]}],
    {"gates", "gates"},
    {QECCircuit::gates, QECCircuit::gates},
    TestID -> "QEC-Table-circuit-with-other-gates"
]

VerificationTest[
    With[{b = First[QECCircuit[ftText, 0.1 -> p]]}, First[QECCircuit[Append[b, "Source" -> StringReplace[ftText, "DETECTOR rec[-1] rec[-2]" -> "DETECTOR rec[-1]"]]]]],
    "gates",
    {QECCircuit::gates},
    TestID -> "QEC-Table-text-with-other-checks"
]

VerificationTest[
    With[{a = First[QECCircuit[ftFlip, "Circuit"[1/50], 2]], b = First[QECCircuit[ftText, 0.1 -> p]]}, {QECCircuit[a]["LogicalErrorRate"] === QECDetectorModel[ftFlip, "Circuit"[1/50], 2]["LogicalErrorRate"], (QECCircuit[b] /. p -> 1/10)["LogicalErrorRate"], First[QECCircuit[Append[a, "Rounds" -> 0]]]}],
    {True, 1/10, "rounds"},
    {QECCircuit::rounds},
    TestID -> "QEC-Table-circuit-as-it-was-made"
]

(* N leaves the objects as they are *)
VerificationTest[
    N[#] === # & /@ {ftFlip, QECCircuit[ftFlip, "BitFlip"[1/10], 2], QECDetectorModel[ftFlip, "BitFlip"[1/10]], QECDecoder[QECDetectorModel[ftFlip, "BitFlip"[1/10]]]},
    {True, True, True, True},
    TestID -> "QEC-Table-N-of-an-object"
]

(* a number of random runs that is none, in every form *)
VerificationTest[
    With[{c = QECCircuit[ftFlip, {"BitFlip"[1/10], "MeasurementError" -> 1/7}, 2]},
        FailureQ /@ {QECLogicalErrorRate[ftFlip, "BitFlip"[1/10], 0], QECLogicalErrorRate[c, -5]}],
    {True, True},
    {QECLogicalErrorRate::runs, QECLogicalErrorRate::runs},
    TestID -> "QEC-Table-number-of-runs-short-form-and-circuit"
]
VerificationTest[
    With[{t = QECDetectorModel[ftFlip, "BitFlip"[1/10]]}, FailureQ /@ {t["LogicalErrorRate", 5/2], t["LogicalErrorRate", "Matching", 0, All]}],
    {True, True},
    {QECLogicalErrorRate::runs, QECLogicalErrorRate::runs},
    TestID -> "QEC-Table-number-of-runs-table"
]

(* PROBABILITIES THAT NO VALUES OF THE SYMBOLS MAKE POSSIBLE *)
VerificationTest[
    Head[QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}, {0}}, "ObservableMatrix" -> {{1}, {1}, {0}}, "Probabilities" -> #, "Locations" -> {1, 1, 1}|>]] & /@
        {{3/4, 3/4, p}, {3/4 + p, 3/4 - p, q}},
    {Failure, Failure},
    {QECCircuit::rate, QECCircuit::rate},
    TestID -> "QEC-Table-impossible-for-every-value"
]
VerificationTest[
    Head[QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}, {0}}, "ObservableMatrix" -> {{1}, {1}, {0}}, "Probabilities" -> #, "Locations" -> {1, 1, 1}|>]] & /@
        {{1/2, 1/2 + 10^-11, p}, {Exp[-1/10], Exp[-1/10], p}},
    {Failure, Failure},
    {QECCircuit::rate, QECCircuit::rate},
    TestID -> "QEC-Table-impossible-by-little-or-with-irrational-numbers"
]
VerificationTest[
    Head[QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}, {0}}, "ObservableMatrix" -> {{1}, {1}, {0}}, "Probabilities" -> #, "Locations" -> {1, 1, 1}|>]] & /@
        {{1/2, 1/2, p}, {0.1, 0.9, p}, {3/4 + p, 1/2, q}, {p, q, 1 - p - q}, {p^2, 1 - p, q}, {Exp[-p], 1/2, 1/3}, {Exp[-1/10], 1 - Exp[-1/10], p}},
    ConstantArray[QECDetectorModel, 7],
    TestID -> "QEC-Table-possible-for-some-value"
]
VerificationTest[
    {FailureQ[QECDetectorModel[ftFlip, <|"X" -> 3/4, "Y" -> 3/4, "Z" -> p|>, 1, "Basis" -> "Z"]], FailureQ[QECLogicalErrorRate[ftFlip, {"BitFlip"[p], "MeasurementError" -> 2 + p}]]},
    {True, True},
    {QECCode::impossible, QECCode::impossible},
    TestID -> "QEC-Noise-impossible-for-every-value"
]

(* a symbol that only faults without effect have stays, and counts for the physical rate: 2 p + q = 9/10 with p = q *)
VerificationTest[
    With[{a = First[QECDetectorModel[ftFlip, <|"X" -> p, "Z" -> q|>, 1, "Basis" -> "Z"]]}, {table = QECDetectorModel[ReplacePart[a, {"Probabilities", 1} -> 2 p]]},
        {table["LogicalErrorRate", {"MaximumLikelihood", 9/10}] /. p -> 3/10, FailureQ[table /. {p -> 1/4, q -> 3/4}]}],
    {129/500, True},
    {QECCircuit::rate},
    TestID -> "QEC-Table-symbol-without-effect-stays"
]

(* places with different labels are independent, whatever the labels look like: 2 (1/3) (2/3) *)
VerificationTest[
    QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}}, "ObservableMatrix" -> {{1}, {1}}, "Probabilities" -> {1/3, 1/3}, "Locations" -> #|>]["LogicalErrorRate"] & /@
        {{1, {"Row", 1}}, {1, 2}, {{"Row", 1}, {"Row", 1}}, {1, 1}, {{}, 1}},
    {4/9, 4/9, 1/3, 1/3, 4/9},
    TestID -> "QEC-Table-different-labels-stay-different"
]

(* what a table says of its experiment has to agree with its columns *)
VerificationTest[
    With[{a = First[QECDetectorModel[ftFlip, {"BitFlip"[1/10], "MeasurementError" -> 1/10}, 2]]}, FailureQ[QECDetectorModel[Append[a, #]]] & /@ {"Checks" -> 1, "Rounds" -> 3}],
    {True, True},
    {QECDetectorModel::entries, QECDetectorModel::entries},
    TestID -> "QEC-Table-checks-and-rounds-that-do-not-fit"
]
VerificationTest[
    With[{a = First[QECDetectorModel[ftFlip, "BitFlip"[1]]]}, FailureQ[QECDetectorModel[#]] & /@ {Append[a, "Checks" -> 1], Append[a, "PerfectChecks" -> False]}],
    {True, True},
    {QECDetectorModel::entries, QECDetectorModel::entries},
    TestID -> "QEC-Table-readings-that-do-not-fit"
]
VerificationTest[
    With[{rows = <|"DetectorMatrix" -> {{1}, {1}}, "ObservableMatrix" -> {{0}, {1}}, "Probabilities" -> {1/5, 1/7}|>}, FailureQ[QECDetectorModel[Append[rows, #]]] & /@ {"PerfectChecks" -> True, "Code" -> First[ftFlip]}],
    {True, True},
    {QECDetectorModel::entries, QECDetectorModel::entries},
    TestID -> "QEC-Table-an-experiment-without-its-code-or-checks"
]

(* errors on the qubits belong to the noise they came from: without it they are dropped, and the rows decide *)
VerificationTest[
    With[{table = QECDetectorModel[<|"DetectorMatrix" -> {{1}, {1}}, "ObservableMatrix" -> {{0}, {1}}, "Probabilities" -> {1/5, 1/7}, "Errors" -> {}|>]},
        {KeyExistsQ[First[table], "Errors"], table["LogicalErrorRate", "Matching"]}],
    {False, 1/7},
    TestID -> "QEC-Table-errors-without-their-noise"
]
VerificationTest[
    With[{d = QECDecoder[QECDetectorModel[ftFlip, "BitFlip"[1]]]}, FailureQ[QECDecoder[MapAt[KeyDrop[Append[#, "Checks" -> 1], {"Noise", "Errors"}] &, First[d], Key["Model"]]]]],
    True,
    {QECDetectorModel::entries},
    TestID -> "QEC-Table-of-a-decoder-that-does-not-fit"
]

(* p^2 cancels in the sum of a place, sqrt 2 p and p - 1 cannot both fit, and 2 + p^2 is above 1 for every p *)
VerificationTest[
    {Head[QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}, {0}}, "ObservableMatrix" -> {{1}, {1}, {0}}, "Probabilities" -> {3/4 + p^2, 3/4 - p^2, q}, "Locations" -> {1, 1, 1}|>]],
        Head[QECDetectorModel[ftFlip, <|"X" -> Sqrt[2] p / 10^40, "Y" -> p / 10^40 - 1|>]],
        QECCircuit["R 0 1\nX_ERROR(0.1) 0 1\nM 0 1\nDETECTOR rec[-1] rec[-2]\nOBSERVABLE_INCLUDE(0) rec[-1]\n", 0.1 -> 2 + p^2]["DetectorModel"]},
    {Failure, Failure, Missing["NotAvailable", "DetectorModel"]},
    {QECCircuit::rate, QECCode::impossible, QECCircuit::rate},
    TestID -> "QEC-Table-impossible-though-not-linear"
]

(* labels are names: 1 and 1. differ, and a symbol in a label is not a rate *)
VerificationTest[
    {With[{table = QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}}, "ObservableMatrix" -> {{1}, {0}}, "Probabilities" -> {0.6, 1.}, "Locations" -> {1, 1.}|>]},
        {Round[table["LogicalErrorRate"], 1/1000], QECDecoder[table]["Decode", {0}]}],
     With[{table = QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}}, "ObservableMatrix" -> {{1}, {1}}, "Probabilities" -> {p, q}, "Locations" -> {p, q}|>]},
        (table /. {p -> 1/3, q -> 1/3})["LogicalErrorRate"]]},
    {{2/5, {1}}, 4/9},
    TestID -> "QEC-Table-labels-are-names"
]

(* the probabilities of a noise count, not the name beside them *)
VerificationTest[
    With[{noise = QECDetectorModel[ReplacePart[First[QECDetectorModel[ftFlip, "BitFlip"[1/10]]], {"Noise", "Parameters"} -> {1}]]["Noise"]},
        {noise, QECLogicalErrorRate[ftFlip, noise]}],
    {<|"I" -> 9/10, "X" -> 1/10, "Y" -> 0, "Z" -> 0|>, 7/250},
    TestID -> "QEC-Noise-name-that-does-not-fit"
]
VerificationTest[
    With[{circuit = First[QECCircuit[ftFlip, {"BitFlip"[1/10], "MeasurementError" -> 1/7}, 1]]}, FailureQ[QECCircuit[ReplacePart[circuit, {"Noise", "Level"} -> #]]] & /@ {"CodeCapacity", "Circuit"}],
    {True, True},
    {QECCode::noiserecord, QECCode::noiserecord},
    TestID -> "QEC-Noise-that-contradicts-itself"
]

(* a table without rows has the numbers of columns that it states *)
VerificationTest[
    With[{a = First[QECDetectorModel[ftFlip, "BitFlip"[0]]]}, {QECDetectorModel[a]["LogicalErrorRate"], FailureQ[QECDetectorModel[Append[a, "Checks" -> 1]]]}],
    {0, True},
    {QECDetectorModel::entries},
    TestID -> "QEC-Table-without-rows-that-does-not-fit"
]

(* a circuit or a decoder whose entries were changed by hand and do not belong together *)
VerificationTest[
    With[{circuit = First[QECCircuit[ftFlip, "BitFlip"[1/10], 1]]}, FailureQ[QECCircuit[#]] & /@ {KeyDrop[circuit, "Noise"], Append[circuit, "Noise" -> "BitFlip"[1/3]]}],
    {True, True},
    {QECCircuit::entries, QECCircuit::entries},
    TestID -> "QEC-Circuit-that-is-not-complete"
]
VerificationTest[
    With[{decoder = First[QECDecoder[ftFlip, "BitFlip"[1/10]]], noise = First[QECCircuit[ftFlip, "Circuit"[1/50], 1]]["Noise"]},
        FailureQ[QECDecoder[Append[decoder, #]]] & /@ {"Noise" -> noise, "Method" -> "MinimumWeight"}],
    {True, True},
    {QECDecoder::record, QECDecoder::record},
    TestID -> "QEC-Decoder-that-contradicts-itself"
]
VerificationTest[
    With[{decoder = First[QECDecoder[QECCircuit[ftFlip, "BitFlip"[1/10], 1]]]}, FailureQ[QECDecoder[Append[decoder, "Code" -> First[QECCode["PhaseFlipCode"]]]]]],
    True,
    {QECDecoder::record},
    TestID -> "QEC-Decoder-with-the-code-of-another"
]

(* a table read from a circuit, without its counts: they follow from its rows *)
VerificationTest[
    With[{table = QECCircuit["R 0 1\nX_ERROR(0.1) 0 1\nM 0 1\nDETECTOR rec[-1] rec[-2]\nOBSERVABLE_INCLUDE(0) rec[-1]\n", 0.1 -> 1/7]["DetectorModel"]},
        {table["LogicalErrorRate"], QECDetectorModel[KeyDrop[First[table], "Detectors"]]["LogicalErrorRate"], QECDetectorModel[KeyDrop[First[table], "Observables"]]["LogicalErrorRate"]}],
    {1/7, 1/7, 1/7},
    TestID -> "QEC-Table-from-Stim-without-its-counts"
]

(* the probabilities in a table are numbers, not products still to be worked out *)
VerificationTest[
    First[QECDetectorModel[ftFlip, "Circuit"[0.3], 1]] /. _Real -> 1 /. 1/15 -> "not worked out" // FreeQ["not worked out"],
    True,
    TestID -> "QEC-Table-holds-numbers"
]

(* a rate in a fidelity F keeps its digits where the noise vanishes, at F = 1 *)
VerificationTest[
    With[{exact = Function[q, Sum[Binomial[7, j] q^j (1 - q)^(7 - j), {j, 4, 7}]], code = QECCode["Repetition"[7]]},
        {Abs[(QECLogicalErrorRate[code, "BitFlip"[1 - ftF]] /. ftF -> 0.9999) / exact[1/10000] - 1] < 10^-9,
         Abs[(QECLogicalErrorRate[code, "BitFlip"[0.5 (1 - ftF)]] /. ftF -> 0.9999) / exact[1/20000] - 1] < 10^-9,
         Abs[(QECLogicalErrorRate[code, "BitFlip"[100. (1 - ftF)^2]] /. ftF -> 99/100) / exact[1/100] - 1] < 10^-9}],
    {True, True, True},
    TestID -> "QEC-Rate-in-a-fidelity-keeps-its-digits"
]
VerificationTest[
    Expand[QECLogicalErrorRate[ftFlip, "BitFlip"[1 - ftF], "Decoder" -> "MinimumWeight"] - (1 - 3 ftF^2 + 2 ftF^3)],
    0,
    TestID -> "QEC-Rate-in-a-fidelity-is-the-same-polynomial"
]

(* noise that is largest at p = 1/2, where the curves touch; and noise whose largest value lies below their crossing *)
VerificationTest[
    {ftFlip["Pseudothreshold", "BitFlip"[2 ftP (1 - ftP)]], QECThreshold["Repetition"[{3, 5}], "BitFlip"[2 ftP (1 - ftP)]], QECThreshold["Repetition"[{3, 5}], "BitFlip"[2. ftP (1 - ftP)]],
     ftFlip["Pseudothreshold", "BitFlip"[ftP (1 - ftP)]], QECThreshold["Repetition"[{3, 5}], "BitFlip"[ftP (1 - ftP)]]},
    {1/2, 1/2, 0.5, Missing["NoCrossing"], Missing["NoCrossing"]},
    TestID -> "QEC-Curves-that-touch-at-the-largest-noise"
]

(* what cannot be a probability of anything *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[ftFlip, "BitFlip"[#]]] & /@ {Missing["NotMeasured"], True},
    {True, True},
    {QECCode::notrate, QECCode::notrate},
    TestID -> "QEC-Rate-that-is-no-number"
]
VerificationTest[
    FailureQ[QECLogicalErrorRate[ftFlip, {"BitFlip"[#] -> 1}]] & /@ {ftP + I, 2 + 10.^15 ftP^2},
    {True, True},
    {QECCode::impossible, QECCode::impossible},
    TestID -> "QEC-Rate-never-real-or-above-one"
]
VerificationTest[
    FailureQ[QECDetectorModel[<|"DetectorMatrix" -> {{1}}, "ObservableMatrix" -> {{1}}, "Probabilities" -> {None}|>]],
    True,
    {QECDetectorModel::entries},
    TestID -> "QEC-Table-with-a-probability-that-is-no-number"
]
VerificationTest[
    MatchQ[QECDetectorModel[ftFlip, "BitFlip"[(2 + Exp[I ftP] + Exp[-I ftP])/8]], _QECDetectorModel],
    True,
    TestID -> "QEC-Rate-with-complex-exponentials"
]

(* a decision table with two answers for the same results *)
VerificationTest[
    With[{table = QECDetectorModel[<|"DetectorMatrix" -> {{0}}, "ObservableMatrix" -> {{1}}, "Probabilities" -> {1/10}|>]},
        {FailureQ[table["LogicalErrorRate", <|0 -> 0, {0} -> {1}|>]], FailureQ[table["LogicalErrorRate", <|{0} -> {1}, 0 -> 0|>]], table["LogicalErrorRate", <|0 -> 0, {0} -> {0}|>]}],
    {True, True, 1/10},
    {QECDetectorModel::twice, QECDetectorModel::twice},
    TestID -> "QEC-Decision-table-with-two-answers"
]

(* matching chooses the more probable errors also where all rates are close to 1/2 *)
VerificationTest[
    QECDecoder[ftFlip, {"BitFlip"[1/2] -> {1, 3}, "BitFlip"[1/2 - #] -> 2}, "Method" -> "Matching"][{1, 1}] & /@ {10^-6, 10^-13},
    {"XIX", "XIX"},
    TestID -> "QEC-Matching-near-one-half"
]

(* the channel of a noise whose name does not give its probabilities *)
VerificationTest[
    With[{noise = Append[First[QECCircuit[ftFlip, "BitFlip"[1/10]]]["Noise"], "Name" -> "PhaseFlip"]},
        {QECLogicalErrorRate[ftFlip, noise], QECLogicalErrorRate[ftFlip, ftFlip["QuantumChannel", noise]]}],
    {7/250, 7/250},
    TestID -> "QEC-Channel-of-a-noise-with-a-wrong-name"
]

(* the same decision table given to the rate and to a decoder *)
VerificationTest[
    With[{table = QECDetectorModel[<|"DetectorMatrix" -> {{0}}, "ObservableMatrix" -> {{1}}, "Probabilities" -> {1/10}|>]},
        {table["LogicalErrorRate", #], table["LogicalErrorRate", QECDecoder[table, #]]} & /@ {<|0 -> {0}, 1 -> {0}|>, <|{0} -> 1|>, <|0 -> 0, 1 -> 1|>, <|{0} -> {0}|>}],
    {{1/10, 1/10}, {9/10, 9/10}, {1/10, 1/10}, {1/10, 1/10}},
    TestID -> "QEC-Decision-table-and-its-decoder"
]
VerificationTest[
    With[{table = QECDetectorModel[<|"DetectorMatrix" -> {{0}}, "ObservableMatrix" -> {{1}}, "Probabilities" -> {1/10}|>]}, FailureQ[QECDecoder[table, #]] & /@ {<|0 -> 0, {0} -> {1}|>, <|{0, 1} -> {1}|>}],
    {True, True},
    {QECDetectorModel::twice, QECDetectorModel::table},
    TestID -> "QEC-Decoder-from-a-wrong-table"
]

(* Polynomials in one symbol: p^2 - p + 13/10 is at least 21/20 and p - p^2 - 3/10 at most -1/20.  The third one lies
   between 0 and 1 for p between 0 and 1, and the last one only at p = 1. *)
VerificationTest[
    FailureQ[QECCircuit[ftFlip, "BitFlip"[#], 1]] & /@ {p^2 - p + 13/10, p - p^2 - 3/10, p^2 - p + 1/4, 1 + (p - 1)^2},
    {True, True, False, False},
    {QECCode::impossible, QECCode::impossible},
    TestID -> "QEC-Table-impossible-polynomials"
]

(* a decoder or a circuit without one of its entries; the empty ones are only not valid *)
VerificationTest[
    With[{a = First[QECDecoder[ftFlip, "BitFlip"[1/10]]]}, FailureQ[QECDecoder[KeyDrop[a, #]]] & /@ {"Code", "Method"}],
    {True, True},
    {QECDecoder::record, QECDecoder::record},
    TestID -> "QEC-Decoder-without-an-entry"
]
VerificationTest[
    With[{memory = First[QECCircuit[ftFlip, "BitFlip"[1/10], 1]]}, FailureQ[QECCircuit[KeyDrop[memory, #]]] & /@ {"Kind", "Qubits"}],
    {True, True},
    {QECCircuit::entries, QECCircuit::entries},
    TestID -> "QEC-Circuit-without-an-entry"
]
VerificationTest[
    With[{cat = First[QECCircuit["CatState"[4]]]}, FailureQ[QECCircuit[KeyDrop[cat, #]]] & /@ {"Instructions", "Qubits"}],
    {True, True},
    {QECCircuit::entries, QECCircuit::entries},
    TestID -> "QEC-Circuit-for-a-single-step-without-an-entry"
]

VerificationTest[
    QECDetectorModel[<|"DetectorMatrix" -> {{1}, {0}}, "ObservableMatrix" -> {{1}, {1}}, "Probabilities" -> {{1/10}, {1/5}}|>],
    _Failure,
    {QECDetectorModel::entries},
    SameTest -> MatchQ,
    TestID -> "QEC-Table-probabilities-as-a-column"
]

(* The curves of repetition codes under bit flips meet where the flip probability is 1/2, however it is written: inside
   the range, where the noise is largest, and at the end of the range. *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5}], "BitFlip"[#]], QECCode["Repetition"[3]]["Pseudothreshold", "BitFlip"[#]]} & /@
        {p, 1 - Sqrt[1 - p], 2 p (1 - p), Sin[p]^2/2, (1 - Sqrt[1 - 4 p])/2, p/2},
    {{1/2, 1/2}, {3/4, 3/4}, {1/2, 1/2}, {Pi/2, Pi/2}, {1/4, 1/4}, {1, 1}},
    TestID -> "QEC-Threshold-however-the-rate-is-written"
]
(* an X and a Z error with probability p each: the readout in Z sees X only, 3 p^2 - 2 p^3 against p, up to p = 1/2 *)
VerificationTest[
    QECCode["Repetition"[3]]["Pseudothreshold", <|"X" -> p, "Z" -> p|>, "Basis" -> "Z"],
    1/2,
    TestID -> "QEC-Pseudothreshold-at-the-end-of-the-range"
]
(* (1 - Exp[-p])/2 comes close to 1/2 but does not reach it *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5}], "BitFlip"[(1 - Exp[-p])/2]], QECCode["Repetition"[3]]["Pseudothreshold", "BitFlip"[(1 - Exp[-p])/2]]},
    {Missing["NoCrossing"], Missing["NoCrossing"]},
    TestID -> "QEC-Threshold-not-reached"
]

(* The fault with p has no effect, the other one shows in the result.  So no run fails, whatever rate is named. *)
VerificationTest[
    With[{table = QECDetectorModel[<|"DetectorMatrix" -> {{0}, {1}}, "ObservableMatrix" -> {{0}, {1}}, "Probabilities" -> {p, 1/10}|>]},
        {table["LogicalErrorRate"], table["LogicalErrorRate", {"MaximumLikelihood", 1/10}], table["LogicalErrorRate", 100]}],
    {0, 0, 0.},
    SameTest -> Equal,
    TestID -> "QEC-Table-symbol-without-effect"
]

(* A real rate that is written with I.  At p = 3/10 it is Cos[3/20]^2/2, and 3 q^2 - 2 q^3 of it is 0.48325396767... *)
VerificationTest[
    With[{noise = "BitFlip"[(2 + Exp[I p] + Exp[-I p])/8], right = 3 (Cos[3/20]^2/2)^2 - 2 (Cos[3/20]^2/2)^3},
        {QECLogicalErrorRate[ftFlip, "BitFlip"[0.1 + 0. I]] - 0.028,
         (QECCircuit[ftFlip, noise, 1] /. p -> 0.3)["LogicalErrorRate"] - right, (QECDetectorModel[ftFlip, noise] /. p -> 0.3)["LogicalErrorRate"] - right,
         (QECCircuit[ftFlip, noise, 1] /. p -> 3/10)["LogicalErrorRate"] - right}],
    {0, 0, 0, 0},
    SameTest -> (Max[Abs[N[#1 - #2]]] < 10^-14 &),
    TestID -> "QEC-Rate-with-zero-imaginary-part"
]
VerificationTest[
    {FailureQ[QECLogicalErrorRate[ftFlip, "BitFlip"[0.1 + 0.001 I]]], (QECDecoder[ftFlip, "BitFlip"[(2 + Exp[I p] + Exp[-I p])/8]] /. p -> 0.3)[{1, 1}]},
    {True, "IXI"},
    {QECCode::rates},
    TestID -> "QEC-Rate-with-an-imaginary-part"
]

(* 1 - x - q is 0 at x = 1/10 and q = 9/10, and -2.8 10^-17 in decimals: in a table, for wrong readings and in a circuit *)
VerificationTest[
    With[{at = {x -> 0.1, q -> 0.9}, table = QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}}, "ObservableMatrix" -> {{1}, {0}}, "Probabilities" -> {x, 1 - x - q}, "Locations" -> {1, 1}|>]},
        {(table /. at)["LogicalErrorRate"], (QECCircuit[ftFlip, {"BitFlip"[1/10], "MeasurementError" -> 1 - x - q}, 1] /. at)["LogicalErrorRate"],
         (QECCircuit[ftFlip, "Circuit"[1 - x - q], 1] /. at)["LogicalErrorRate"]}],
    {0.1, 0.028, 0},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-15 &),
    TestID -> "QEC-Rate-zero-up-to-rounding"
]
VerificationTest[
    FailureQ /@ {QECLogicalErrorRate[ftFlip, {"BitFlip"[1/10], "MeasurementError" -> -1.*^-13}],
        QECDetectorModel[<|"DetectorMatrix" -> {{0}}, "ObservableMatrix" -> {{1}}, "Probabilities" -> {-1.*^-13}|>]},
    {True, True},
    {QECCode::readout, QECCircuit::rate},
    TestID -> "QEC-Rate-negative-by-more-than-rounding"
]

(* at p = 4/5 this is ArcCos[4/5]^2 - 1/10, about 0.314 *)
VerificationTest[
    Abs[N[(QECCircuit[ftFlip, "BitFlip"[-1/10 - ArcCosh[p]^2], 1] /. p -> 4/5)["Noise"][[1]], 30] - N[ArcCos[4/5]^2 - 1/10, 30]] < 10^-20,
    True,
    TestID -> "QEC-Rate-square-of-an-imaginary-number"
]

VerificationTest[
    With[{a = First[QECDetectorModel[ftFlip, "BitFlip"[1/10]]]},
        With[{table = QECDetectorModel[Append[a, # -> SparseArray[a[#]]]]}, {table["LogicalErrorRate"], table["Noise"]}] & /@ {"DetectorMatrix", "ObservableMatrix", "Probabilities"}],
    ConstantArray[{7/250, "BitFlip"[1/10]}, 3],
    TestID -> "QEC-Table-with-sparse-entries"
]

(* two fidelities close to 1: the formula at decimal numbers against the same at exact ones *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[ftFlip, {"BitFlip"[1 - F], "MeasurementError" -> 1 - G}, "Rounds" -> 2]},
        AllTrue[{10^-2, 10^-5, 10^-7}, Abs[(rate /. {F -> N[1 - #], G -> N[1 - #]}) / N[rate /. {F -> 1 - #, G -> 1 - #}] - 1] < 10^-6 &]],
    True,
    TestID -> "QEC-Rate-near-two-fidelities-of-one"
]

(* rates that have no value where their symbol is zero *)
VerificationTest[
    Simplify[(QECLogicalErrorRate[ftFlip, "BitFlip"[#]] - (3 #^2 - 2 #^3)) /. {n -> 5, T -> 1/2, p -> 1/20}] & /@ {1/n, Exp[-1/T]/2, 1/(1 + Exp[1/T]), -p Log[p]},
    {0, 0, 0, 0},
    TestID -> "QEC-Rate-without-a-value-at-zero"
]

(* the flip probability is 1/2 at these rates; the last one reaches 1/2 at its end p = 1 *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5}], "BitFlip"[p^(3/2)]], QECCode["Repetition"[3]]["Pseudothreshold", "BitFlip"[p^(7/3)]], QECThreshold["Repetition"[{3, 5}], "BitFlip"[(p - p Log[p])/2]]},
    {2^(-2/3), 2^(-3/7), 1},
    TestID -> "QEC-Threshold-for-roots-and-logarithms"
]

(* a = Exp[-2] on qubits 1 and 2, b = 1/20 on the others.  The weights Log[(1 - q)/q] are 1.86 and 2.94, 12.54 in all, so
   the errors of more than half of it are b b b, b b with an a, and b with a a. *)
VerificationTest[
    With[{a = Exp[-2], b = 1/20, five = QECCode["Repetition"[5]]},
        QECLogicalErrorRate[five, {"BitFlip"[a] -> {1, 2}, "BitFlip"[b] -> {3, 4, 5}}, "Decoder" -> "Matching"] -
            (b^3 + 3 b^2 (1 - b) (1 - (1 - a)^2) + 3 b (1 - b)^2 a^2)],
    0,
    SameTest -> (PossibleZeroQ[#1 - #2] &),
    TestID -> "QEC-Matching-with-irrational-rates"
]
(* the same results are answered alike when each rate is replaced by a fraction that agrees with it to 30 digits; with two
   equal rates many explanations are equally light *)
VerificationTest[
    With[{fraction = Function[x, Rationalize[N[x, 40], 10^-30]]},
        Function[{q, m, rounds}, With[{table = QECDecoder[QECDetectorModel[ftFlip, {"BitFlip"[#1], "MeasurementError" -> #2}, rounds, "Basis" -> "Z"], "Method" -> "Matching"]["Table"] &},
            table[q, m] === table[fraction[q], fraction[m]]]] @@@
            {{Exp[-3], 1/20, 1}, {Exp[-5], 1/200, 2}, {(1 - Exp[-1/50])/2, 1/100, 2}, {1 - Sqrt[299/3]/10, 1 - Sqrt[299/3]/10, 2}, {1 - Sqrt[19/5]/2, 1 - Sqrt[19/5]/2, 3}}],
    {True, True, True, True, True},
    TestID -> "QEC-Matching-irrational-rates-and-fractions"
]
VerificationTest[
    QECLogicalErrorRate[ftFlip, {"BitFlip"[Exp[-300]] -> {1, 2}, "Depolarizing"[1/100] -> 3}, "Decoder" -> "Matching"] > 0,
    True,
    TestID -> "QEC-Matching-with-a-tiny-rate"
]

(* q = (1 - Exp[-t])/2 at a small t: 3 q^2 - 2 q^3, and without a symbol two rates 1 - Sqrt[1 - 10^-7] beside a decimal *)
VerificationTest[
    With[{q = (1 - Exp[-10^-8])/2, r = 1 - Sqrt[1 - 10^-7], s = 10^-7},
        {(QECCircuit[ftFlip, "BitFlip"[(1 - Exp[-t])/2], 1] /. t -> 1.*^-8)["LogicalErrorRate"] / N[3 q^2 - 2 q^3, 30],
         QECLogicalErrorRate[ftFlip, {"BitFlip"[r] -> {1, 2}, "BitFlip"[1.*^-7] -> 3}] / N[r^2 + 2 r (1 - r) s, 30]}],
    {1, 1},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-13 &),
    TestID -> "QEC-Rate-small-from-irrational-numbers"
]

(* rates that vanish at two values of the fidelity, or that are given by their distance from 1/4 *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[ftFlip, "BitFlip"[(1 - F) (2 - F)/2]], q = 10^-5 (1 + 10^-5)/2},
        Abs[(rate /. F -> 1 - 1.*^-5) / (3 q^2 - 2 q^3) - 1] < 10^-9],
    True,
    TestID -> "QEC-Rate-near-the-smaller-of-two-zeros"
]
VerificationTest[
    {Simplify[Refine[QECLogicalErrorRate[ftFlip, "BitFlip"[1/4 + d]], -1/4 < d < 1/4] - (3 (1/4 + d)^2 - 2 (1/4 + d)^3)],
     Simplify[Refine[QECLogicalErrorRate[ftFlip, "BitFlip"[(1 - F)/4]], 0 < F < 1] - (3 ((1 - F)/4)^2 - 2 ((1 - F)/4)^3)]},
    {0, 0},
    TestID -> "QEC-Rate-from-one-quarter"
]

(* 2 Cos[Pi/3]/10 = 1/10, written with roots of -1 *)
VerificationTest[
    With[{q = (-1)^(1/3)/10 + (-1)^(-1/3)/10},
        {QECLogicalErrorRate[ftFlip, "BitFlip"[q]], QECCircuit[ftFlip, "BitFlip"[q], 1]["LogicalErrorRate"], QECLogicalErrorRate[ftFlip, "BitFlip"[Exp[I Pi/3]/10 + Exp[-I Pi/3]/10]]}],
    {7/250, 7/250, 7/250},
    TestID -> "QEC-Rate-with-roots-of-minus-one"
]

(* the rate put for the number of a Stim text: -2.8 10^-17 is 0 *)
VerificationTest[
    With[{text = "X_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]"},
        {First[QECCircuit[text, 0.1 -> 0.3 - 0.1 - 0.2]]["Rate"], First[QECCircuit[text, 0.1 -> 0.3 + 1.*^-17 I]]["Rate"],
         FailureQ[QECCircuit[text, 0.1 -> -1.*^-11]]}],
    {0 | 0., 0.3, True},
    {QECCircuit::rate},
    SameTest -> MatchQ,
    TestID -> "QEC-Stim-rate-zero-up-to-rounding"
]

(* rates that vanish nowhere: a decimal put into the formula gives the majority vote's 35 q^4 (1 - q)^3 + ... *)
VerificationTest[
    With[{majority = Function[q, Sum[Binomial[7, j] q^j (1 - q)^(7 - j), {j, 4, 7}]], code = QECCode["Repetition"[7]]},
        Function[{rate, at}, With[{decimal = First[at] -> N[Last[at]]},
            Abs[(QECLogicalErrorRate[code, "BitFlip"[rate]] /. decimal) / majority[Rationalize[rate, 0] /. at] - 1] < 10^-11]] @@@
            {{100. (1 - p)^2 + .001, p -> 99/100}, {100 (1 - p)^2 + 1/1000, p -> 99/100}, {(1 - F)^2 + 10^-4, F -> 999/1000},
             {1.001 - F^2, F -> 999/1000}, {1/1000 + 2 p (1 - p), p -> 999/1000}}],
    {True, True, True, True, True},
    TestID -> "QEC-Rate-from-noise-that-never-vanishes"
]
(* the same with a second symbol, for a circuit, and beside a fidelity *)
VerificationTest[
    With[{q = 1/1000 + (1 - F)^2, at = F -> 999/1000, two = Function[{a, b}, a^2 (1 - b) + 2 a (1 - a) b]},
        {Abs[(QECLogicalErrorRate[ftFlip, {"BitFlip"[q] -> {1, 2}, "BitFlip"[r] -> 3}, "Decoder" -> "MinimumWeight"] /. {F -> .999, r -> .002}) /
            (q^2 (1 - r) + 2 q (1 - q) r + q^2 r /. {at, r -> 1/500}) - 1] < 10^-11,
         Abs[(QECCircuit[ftFlip, "BitFlip"[q], 1]["LogicalErrorRate"] /. F -> .999) / (3 q^2 - 2 q^3 /. at) - 1] < 10^-11,
         Abs[(QECLogicalErrorRate[ftFlip, {"BitFlip"[1 - F] -> {1, 2}, "BitFlip"[(1 - Exp[-t])/2] -> 3}, "Decoder" -> "MinimumWeight"] /. {F -> .99999, t -> .00002}) /
            N[two[1 - F, (1 - Exp[-t])/2] + (1 - F)^2 (1 - Exp[-t])/2 /. {F -> 99999/100000, t -> 1/50000}, 30] - 1] < 10^-6}],
    {True, True, True},
    TestID -> "QEC-Rate-from-noise-that-never-vanishes-beside-other-symbols"
]
