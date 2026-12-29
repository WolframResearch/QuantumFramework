(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Posterior.wlt

   The most probable class of a sampled run where the table of all records is too large.
   For one record r the class probabilities

       w(r, c) / Sum_c w(r, c)

   are found by finishing one parity after the other, and the decision is the largest one.
   They are compared with a sum over all fault patterns made in this file, with the closed
   form for the repetition code, and with the full table where it exists.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

postScope = "Wolfram`QuantumFramework`QEC`PackageScope`";
{postPlan, postClasses, postObserved, postRule, postLookup, postTable, postDraw} = Symbol[postScope <> #] & /@
    {"posteriorPlan", "classPosterior", "observedValues", "demRunDecision", "decoderLookup", "demMaximumLikelihoodTable", "drawnRuns"};

{postFive, postSteane, postSurface} = QECCode /@ {"5QubitCode", "SteaneCode", "Surface"[3]};
postRep[n_] := QECCode["Repetition"[n]];

(* the class probabilities of the given records, from whole or machine numbers *)
postFound[dem_, records_, arithmetic_ : "Exact"] := With[{plan = postPlan[First[dem], {}, arithmetic]},
    postClasses[plan, postObserved[plan, records], Length[records]]]

(* The same from all fault patterns: one outcome, or none, at every location; a pattern counts
   where no herald fires.  A record that cannot occur has zeros. *)
postCounted[dem_] := Module[{a = First[dem], none, places, law, nd, no},
    {nd, no} = {a["Detectors"], a["Observables"]};
    none = {0, 0, 0};
    places = Function[rows, Prepend[
        Transpose[{Transpose[{FromDigits[#, 2] & /@ a["DetectorMatrix"][[rows]], FromDigits[#, 2] & /@ a["ObservableMatrix"][[rows]],
            If[Lookup[a, "Heralds", 0] > 0, FromDigits[#, 2] & /@ a["HeraldMatrix"][[rows]], 0 rows]}], a["Probabilities"][[rows]]}],
        {none, 1 - Total[a["Probabilities"][[rows]]]}]] /@ Values[PositionIndex[a["Locations"]]];
    law = Fold[Function[{sum, place}, Merge[Function[outcome, KeyMap[BitXor[#, outcome[[1]]] &, outcome[[2]] sum]] /@ place, Total]], <|none -> 1|>, places];
    Function[r, With[{w = Lookup[law, Table[{r, c, 0}, {c, 0, 2^no - 1}], 0]}, If[Total[w] === 0, w, w / Total[w]]]] /@ Range[0, 2^nd - 1]
]


(* ============================================================================
   The class probabilities of one run
   ============================================================================ *)

(* noisy readout, noisy gates, checks whose runs can be rejected, and one readout *)
postSmall = {
    QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[1/20], "MeasurementError" -> 1/30}, 2],
    QECDetectorModel[QECCode[{"ZX"}], "Circuit"[1/20], 2],
    QECDetectorModel[postFive, "Circuit"[1/50], 1],
    QECDetectorModel[postFive, "Circuit"[1/30], 1, "Extraction" -> "Transversal"],
    QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/40], 2, "Basis" -> "Z", "Results" -> "ReadoutChecks"]};

VerificationTest[
    {#["Heralds"] & /@ postSmall[[{3, 4}]] /. _Missing -> 0, postFound[#, Range[0, 2^#["Detectors"] - 1]] === postCounted[#] & /@ postSmall},
    {{0, 4}, {True, True, True, True, True}},
    TestID -> "QEC-Posterior-every-record-equals-the-sum-over-all-fault-patterns"
]

(* The records are independent of each other: asked in any order, or alone, the answers are the same. *)
VerificationTest[
    With[{dem = postSmall[[3]]}, {records = {200, 3, 0, 3, 77}},
        postFound[dem, records] === Join @@ (postFound[dem, {#}] & /@ records)],
    True,
    TestID -> "QEC-Posterior-records-are-independent"
]

(* RARE RUNS.  With gate errors of 10^-30 some records have probabilities near 10^-90 or less.
   Decimal arithmetic still gives every digit but the last few. *)
VerificationTest[
    With[{dem = QECDetectorModel[postFive, "Circuit"[10^-30], 1], all = Range[0, 255]},
        Max[Abs[postFound[dem, all, "Real"] - N[postFound[dem, all]]] / (N[postFound[dem, all]] /. 0. -> 1.)] < 10^-12],
    True,
    TestID -> "QEC-Posterior-rare-records-keep-their-digits"
]

(* REPETITION CODE with perfect readout.  A record says which qubits were flipped up to flipping
   all of them, so with w and n - w flips the two classes have probabilities in the ratio
   ((1 - p)/p)^(n - 2 w). *)
VerificationTest[
    With[{n = 31, p = 1/10, flipped = {{}, {4}, {1, 31}, Range[2, 16, 2], Range[15]}},
        {model = Symbol[postScope <> "codeDetectorModel"][First[postRep[n]], Symbol[postScope <> "noiseRecord"]["BitFlip"[p]], 1]},
        {x = Function[qubits, FirstPosition[model["Locations"], #][[1]] & /@ (DeleteDuplicates[model["Locations"]][[qubits]])]},
        {records = FromDigits[Mod[Total[model["DetectorMatrix"][[x[#]]]] + ConstantArray[0, n - 1], 2], 2] & /@ flipped},
        (DeleteCases[Sort[#], 0] & /@ postFound[{model}, records]) ===
            (With[{odds = ((1 - p)/p)^(n - 2 Length[#])}, {1/(1 + odds), odds/(1 + odds)}] & /@ flipped)],
    True,
    TestID -> "QEC-Posterior-repetition-code-closed-form"
]


(* ============================================================================
   The decision for sampled runs
   ============================================================================ *)

(* The same runs, once with the table of all records and once run by run: the same failures and
   the same number of rejected runs.  A low limit makes the table too large. *)
postBothWays[low_, code_, noise_, options___] := Function[limit,
    Block[{$QECExactDetectorLimit = limit}, SeedRandom[11]; QECLogicalErrorRate[code, noise, 3000, All, options]]] /@ {2^24, low}

VerificationTest[
    SameQ @@@ {
        postBothWays[2^13, postFive, "Circuit"[1/50], "Rounds" -> 2],
        postBothWays[2^18, postFive, "Circuit"[1/50], "Rounds" -> 2, "Extraction" -> "Transversal"],
        postBothWays[2^18, postSteane, "Circuit"[1/50], "Rounds" -> 2],
        postBothWays[2^13, postSurface, "Circuit"[1/50], "Rounds" -> 3, "Basis" -> "X", "Results" -> "ReadoutChecks"]},
    {True, True, True, True},
    TestID -> "QEC-Posterior-run-by-run-equals-the-table"
]

(* TIES.  At rate 1/2 all classes are equally probable, and records that no fault pattern gives
   have probability zero.  Both take the lowest class, as in the table. *)
VerificationTest[
    Table[With[{a = First[QECDetectorModel[code, noise, 2]]}, {all = Range[0, 2^a["Detectors"] - 1]},
        Lookup[postLookup[postRule[a, Automatic], all], all] === Lookup[postLookup[postTable[a], all], all]],
        {code, {QECCode["BitFlipCode"], QECCode[{"ZX"}]}},
        {noise, {{"BitFlip"[1/2], "MeasurementError" -> 1/2}, "Circuit"[<|"Measurement" -> 1/10|>], "Circuit"[1/20], "Circuit"[0.05]}}],
    ConstantArray[True, {2, 4}],
    TestID -> "QEC-Posterior-ties-take-the-lowest-class"
]

(* THE DISTANCE-3 SURFACE CODE over three noisy rounds has 2^34 records and classes.  On the same
   runs the most probable class fails less often than matching, and the rate is that of the
   default decision. *)
VerificationTest[
    With[{rates = (SeedRandom[7]; QECLogicalErrorRate[postSurface, "Circuit"[1/200], 5000, All, "Decoder" -> #]) & /@ {Automatic, {"Matching", "Approximate" -> True}}},
        {rates[[1, "Rate"]] < rates[[2, "Rate"]], 0.02 < rates[[1, "Rate"]] < 0.045, rates[[1, "Decision", "Rule"]]}],
    {True, True, "MostProbableClass"},
    TestID -> "QEC-Posterior-surface-code-over-three-rounds"
]

(* Perfect checks: the distance-5 surface code, and a repetition code, where the most probable
   class is the majority and the rate is known. *)
VerificationTest[
    SeedRandom[5];
    With[{rate = QECLogicalErrorRate[postRep[31], "BitFlip"[3/10], 40000], exact = 1. CDF[BinomialDistribution[31, 7/10], 15],
          surface = (SeedRandom[5]; QECLogicalErrorRate[QECCode["Surface"[5]], "Depolarizing"[1/20], 20000, "Decoder" -> #]) & /@ {Automatic, {"Matching", "Approximate" -> True}}},
        {Abs[rate - exact] < 5 Sqrt[exact / 40000], surface[[1]] < surface[[2]]}],
    {True, True},
    TestID -> "QEC-Posterior-perfect-checks"
]

(* A decoder of a symbolic model with a number put in answers single records and scores sampled
   runs; the table of all its answers is too large. *)
VerificationTest[
    With[{d = QECDecoder[QECDetectorModel[postFive, "Circuit"[p], 5]] /. p -> 1/1000},
        {d["ReferenceRates"], d[ConstantArray[0, 24]], Length[d[UnitVector[24, 3]]],
         0.09 < (SeedRandom[2]; QECLogicalErrorRate[postFive, "Circuit"[1/200], 3000, "Rounds" -> 5, "Decoder" -> d]) < 0.15,
         FailureQ[d["Table"]]}],
    {{}, {0, 0}, 2, True, True},
    {QECLogicalErrorRate::detbig},
    TestID -> "QEC-Posterior-decoder-object"
]


(* ============================================================================
   Classes that machine numbers cannot tell apart
   ============================================================================ *)

(* One location for each row {location, bits, probability}; the bits are detectors, then one class. *)
postModel[rows_, detectors_] := With[{bits = IntegerDigits[rows[[All, 2]], 2, detectors + 1]},
    <|"DetectorMatrix" -> bits[[All, ;; detectors]], "ObservableMatrix" -> bits[[All, {detectors + 1}]], "HeraldMatrix" -> ConstantArray[{}, Length[rows]],
      "Probabilities" -> rows[[All, 3]], "Locations" -> rows[[All, 1]], "Detectors" -> detectors, "Observables" -> 1, "Heralds" -> 0|>]
postAsk[a_, records_] := Lookup[postLookup[postRule[a, Automatic], records], records]

(* TOO SMALL FOR THE MACHINE.  A repetition code of n qubits whose only fired check is number j:
   either qubits 1 to j were flipped or the n - j others.  The smaller set is more probable, even
   where both probabilities are below the smallest machine number. *)
VerificationTest[
    With[{decide = Function[{n, p, places}, With[{d = QECDecoder[QECDetectorModel[postRep[n], {"BitFlip"[p], "MeasurementError" -> p}, 1]]},
            Last[d[Join[UnitVector[n - 1, #], ConstantArray[0, n - 1]]]] & /@ places]]},
        {decide[301, 1/1000, {5, 120, 150, 151, 296}], decide[71, 10^-10, {5, 33, 35, 36, 60}]}],
    {{0, 0, 0, 1, 1}, {0, 0, 0, 1, 1}},
    TestID -> "QEC-Posterior-numbers-too-small-for-the-machine"
]

(* CLOSE, BUT NOT TIED.  The two classes of the record have probabilities in the ratio
   (1/2 + e)^2 to (1/2 - e)^2, and are tied at e = 0 alone. *)
VerificationTest[
    Function[e, First[postAsk[postModel[{{1, 3, 1/2 + e}, {1, 2, 1/2 - e}}, 1], {1}]]] /@ {10^-14, 10^-16, 10^-80, 10^-200, 0, -10^-16},
    {1, 1, 1, 1, 0, 0},
    TestID -> "QEC-Posterior-close-classes-are-compared-exactly"
]

(* Probabilities near 10^-300, where a machine number is taken as 0: 9/10 + 9/10 against 12/10. *)
VerificationTest[
    With[{a = postModel[{{1, 2, 9/10 10^-300}, {2, 2, 9/10 10^-300}, {3, 3, 12/10 10^-300}}, 1]},
        {postAsk[a, {0, 1}], Lookup[postLookup[postTable[a, Automatic], {0, 1}], {0, 1}]}],
    {{0, 0}, {0, 0}},
    TestID -> "QEC-Posterior-the-smallest-weights"
]

(* Two irrational outcomes that exhaust a location: Sin^2 + Cos^2 = 1, with no message. *)
VerificationTest[
    postAsk[postModel[{{1, 3, Sin[1/10]^2}, {1, 2, Cos[1/10]^2}}, 1], {0, 1}],
    {0, 0},
    TestID -> "QEC-Posterior-irrational-outcomes-that-sum-to-one"
]

(* Irrational outcomes that leave almost nothing: in record 0 nothing happens with 3 e, against e. *)
VerificationTest[
    Function[e, With[{a = postModel[{{1, 2, Sin[1/10]^2}, {1, 3, Cos[1/10]^2 - 4 e}, {1, 1, e}}, 1]},
        {postAsk[a, {0, 1}], Lookup[postLookup[postTable[a, Automatic], {0, 1}], {0, 1}]}]] /@ {10^-20, 10^-80, 10^-280},
    ConstantArray[{0, 1}, {3, 2}],
    TestID -> "QEC-Posterior-irrational-outcomes-that-nearly-cancel"
]

(* An irrational rate is compared to ninety digits. *)
VerificationTest[
    Function[e, First[postAsk[postModel[{{1, 3, 1/Sqrt[5] + e}, {1, 2, 1/Sqrt[5]}}, 1], {1}]]] /@ {10^-40, 0, -10^-40},
    {1, 0, 0},
    TestID -> "QEC-Posterior-irrational-rates"
]

(* The same faults written in another order are tied in both orders. *)
VerificationTest[
    With[{rows = Join[Table[{k, 3, 1/1000}, {k, 300}], Table[{300 + k, 2, 1/1000}, {k, 300}]]},
        postAsk[postModel[#, 1], {0, 1}] & /@ {rows, Reverse[rows]}],
    {{0, 0}, {0, 0}},
    TestID -> "QEC-Posterior-many-equal-locations"
]

VerificationTest[
    postLookup[postRule[postModel[Table[{k, 2^k, 1/10}, {k, #}], #], Automatic], {}] & /@ {1, 2, 4},
    {<||>, <||>, <||>},
    TestID -> "QEC-Posterior-no-records"
]


(* ============================================================================
   Too large
   ============================================================================ *)

(* The numbers carried at once are bounded, and so is each matrix; nothing else is used instead. *)
VerificationTest[
    {FailureQ[Block[{$QECRunLimit = 2^6}, QECLogicalErrorRate[postFive, "Circuit"[1/200], 10, "Rounds" -> 5]]],
     FailureQ[Block[{$QECExactDetectorLimit = 2^5}, QECDecoder[QECDetectorModel[postFive, "Circuit"[1/200], 5]]]],
     NumericQ[QECLogicalErrorRate[postFive, "Circuit"[1/200], 10, "Rounds" -> 5]]},
    {True, True, True},
    {QECLogicalErrorRate::carried, QECLogicalErrorRate::carried},
    TestID -> "QEC-Posterior-limits"
]

(* A limit that is lowered later holds for what was asked before, too. *)
VerificationTest[
    With[{ask = Function[NumericQ[QECLogicalErrorRate[postFive, "Circuit"[1/200], 10, "Rounds" -> 5]]]},
        {ask[], Block[{$QECRunLimit = 2^6}, ask[]], Block[{$QECExactDetectorLimit = 2^5}, ask[]], ask[]}],
    {True, False, False, True},
    {QECLogicalErrorRate::carried, QECLogicalErrorRate::carried},
    TestID -> "QEC-Posterior-lowered-limits"
]

VerificationTest[
    With[{dem = QECDetectorModel[postFive, "Circuit"[1/200], 1]},
        {NumericQ[dem["LogicalErrorRate"]], FailureQ[Block[{$QECExactDetectorLimit = 2^5}, dem["LogicalErrorRate"]]]}],
    {True, True},
    {QECLogicalErrorRate::detbig},
    TestID -> "QEC-Posterior-lowered-limit-of-an-exact-rate"
]

(* Whether there is a decision at all comes before the size. *)
VerificationTest[
    First /@ {QECLogicalErrorRate[postSurface, "Circuit"[1/200], "Decoder" -> "MinimumWeight"],
        QECLogicalErrorRate[postSurface, "Circuit"[1/200], "Decoder" -> QECDecoder[postSurface]],
        QECLogicalErrorRate[postSurface, "Circuit"[1/200]]},
    {"lightest", "level", "detbig"},
    {QECLogicalErrorRate::lightest, QECDecoder::level, QECLogicalErrorRate::detbig},
    TestID -> "QEC-Posterior-the-kind-of-decision-before-the-size"
]

(* An exact rate sums over all records, so it keeps its own limit. *)
VerificationTest[
    FailureQ /@ {QECLogicalErrorRate[postFive, "Circuit"[1/200], "Rounds" -> 5], QECDetectorModel[postFive, "Circuit"[1/200], 5]["LogicalErrorRate"]},
    {True, True},
    {QECLogicalErrorRate::detbig, QECLogicalErrorRate::detbig},
    TestID -> "QEC-Posterior-exact-rate-keeps-its-limit"
]
