(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Decision.wlt

   The decision that turns results into a correction, and the failure rate that belongs
   to it.  A decision d names one class of errors for each record r of results.  With
   w(r, c) the probability of the record r and the class c,

       P_fail(d) = 1 - Sum_r w(r, d(r)) ,

   so no decision fails less often than the most probable class for every record, which is
   the default:

       P_fail = 1 - Sum_r Max_c w(r, c) .

   Every expected result is a sum over all errors made in this file from the generators and
   the logical operators, or, for noisy gates, a number or a series that comes from a sum
   over all fault patterns made outside the package.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

{decBitFlip, decFive, decSteane, decSurface} = QECCode /@ {"BitFlipCode", "5QubitCode", "SteaneCode", "Surface"[3]};
decSmall = QECCode /@ {{"YZY", "XIX"}, {"XYI", "ZXY"}, {"XXXX", "ZZZZ"}};
decBiased = <|"X" -> 2/27, "Y" -> 1/3, "Z" -> 7/27|>;

(* the x bits and the z bits of a Pauli string *)
decBits[s_] := With[{c = Characters[StringDelete[s, "-"]]}, {Boole[MemberQ[{"X", "Y"}, #] & /@ c], Boole[MemberQ[{"Y", "Z"}, #] & /@ c]}];

(* w(r, c), records by classes: the class of an error is how it commutes with the logical
   operators, which is all that a correction has to undo *)
decWeights[c_, {x_, y_, z_}] := With[
    {n = c["Qubits"], checks = decBits /@ c["Generators"], logicals = decBits /@ Join[c["LogicalX"], c["LogicalZ"]]},
    {errors = Tuples[{0, 1}, {2, n}]},
    {probability = Times @@@ Map[{{1 - x - y - z, z}, {x, y}}[[Sequence @@ (# + 1)]] &, Transpose /@ errors, {2}],
     labels = Mod[Outer[#1[[1]] . #2[[2]] + #1[[2]] . #2[[1]] &, errors, Join[checks, logicals], 1], 2]},
    Partition[Lookup[GroupBy[Transpose[{labels, probability}], First -> Last, Total], Tuples[{0, 1}, Length[checks] + Length[logicals]], 0], 2^Length[logicals]]
];
decBest[weights_] := 1 - Total[Max /@ weights];

decNear[digits_][x_, y_] := VectorQ[Flatten[{x, y}], NumericQ] && Max[Abs[Flatten[{x}] / Flatten[{y}] - 1]] < 10^-digits;


(* ============================================================================
   Perfect checks
   ============================================================================ *)

VerificationTest[
    Table[QECLogicalErrorRate[c, decBiased], {c, decSmall}],
    Table[decBest[decWeights[c, {2/27, 1/3, 7/27}]], {c, decSmall}],
    TestID -> "QEC-Decision-perfect-checks-biased-noise"
]

(* A number put into the formula for a symbol, and the number put in first, on both sides
   of the rate 3/4 at which the noise leaves nothing to decide. *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[decFive, "Depolarizing"[p]], w = decWeights[decFive, {p, p, p} / 3], values = {1/100, 1/2, 3/4, 4/5, 9/10}},
        {(rate /. p -> # & /@ values) - (decBest[w /. p -> #] & /@ values),
         (QECLogicalErrorRate[decFive, "Depolarizing"[#]] & /@ values) - (decBest[w /. p -> #] & /@ values)}],
    ConstantArray[0, {2, 5}],
    TestID -> "QEC-Decision-symbol-is-the-best-table-at-each-rate"
]

VerificationTest[
    QECLogicalErrorRate[QECCode["Repetition"[#]], "BitFlip"[p]] & /@ {3, 5},
    Piecewise[{{#, p <= 1/2}}, Expand[1 - #]] & /@ Expand[Table[Sum[Binomial[n, k] p^k (1 - p)^(n - k), {k, (n + 1)/2, n}], {n, {3, 5}}]],
    SameTest -> (Simplify[#1 - #2, 0 <= p <= 1] === {0, 0} &),
    TestID -> "QEC-Decision-majority-below-one-half-minority-above"
]

(* two rates that are independent symbols *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[decBitFlip, <|"X" -> a, "Z" -> b|>], w = decWeights[decBitFlip, {a, 0, b}]},
        ((rate - decBest[w]) /. {a -> #1, b -> #2}) & @@@ {{1/10, 1/20}, {1/3, 1/2}, {4/5, 1/10}, {1/10, 4/5}}],
    {0, 0, 0, 0},
    TestID -> "QEC-Decision-two-symbols"
]

(* a rate that is a function of a symbol, and a decimal one *)
VerificationTest[
    {QECLogicalErrorRate[decBitFlip, "BitFlip"[Sin[t]^2]] /. t -> # & /@ {Pi/6, Pi/3},
     Abs[(QECLogicalErrorRate[decBitFlip, "BitFlip"[0.5 p]] /. p -> 1/5) - 7/250] < 10^-15},
    {{5/32, 5/32}, True},
    TestID -> "QEC-Decision-function-of-a-symbol-and-decimals"
]

(* Two cycles: the syndromes of both decide together, and the two classes add up. *)
VerificationTest[
    QECLogicalErrorRate[#, decBiased, "Rounds" -> 2] & /@ Most[decSmall],
    With[{w = decWeights[#, {2/27, 1/3, 7/27}]}, {k = Length[First[w]]},
        1 - Sum[Max[Table[Sum[r[[1 + i]] s[[1 + BitXor[i, c]]], {i, 0, k - 1}], {c, 0, k - 1}]], {r, w}, {s, w}]] & /@ Most[decSmall],
    TestID -> "QEC-Decision-two-cycles-decided-together"
]


(* ============================================================================
   Noisy checks and gates
   ============================================================================ *)

(* Three bits flip, two readings are wrong, then two perfect readings: the perfect ones tell
   everything the noisy ones could. *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[decBitFlip, {"BitFlip"[p], "MeasurementError" -> q}, "Rounds" -> 1]},
        rate /. {{p -> 1/20, q -> 1/50}, {p -> 1/10, q -> 2/5}, {p -> 3/4, q -> 1/10}, {p -> 3/4, q -> 0}}],
    3 #^2 - 2 #^3 & /@ {1/20, 1/10, 1/4, 1/4},
    TestID -> "QEC-Decision-readings-after-the-flips-do-no-harm"
]

VerificationTest[
    QECLogicalErrorRate[##, "Rounds" -> 1] & @@@ {{decBitFlip, "Circuit"[1/100]}, {decFive, "Circuit"[1/1000]}, {decSteane, "Circuit"[1/1000]}, {decSurface, "Circuit"[1/1000]}},
    {0.021064926701037037037`20, 0.0029252019675991462875`20, 0.0014843028161131464161`20, 0.00027201275338632640780`20},
    SameTest -> decNear[17],
    TestID -> "QEC-Decision-noisy-gates"
]

VerificationTest[
    Lookup[QECLogicalErrorRate[decFive, "Circuit"[1/1000], All, "Rounds" -> 1, "Extraction" -> "Transversal"], {"Rate", "Acceptance"}],
    {0.00072145371585088860330`18, 0.9797115213492601`15},
    SameTest -> decNear[13],
    TestID -> "QEC-Decision-failure-among-the-kept-runs"
]

VerificationTest[
    With[{noise = "Circuit"[<|"TwoQubit" -> #1, "Measurement" -> #2|>] &},
        (QECLogicalErrorRate[decFive, noise[a, b], "Rounds" -> 1] /. {a -> 1/100, b -> 1/50}) - QECLogicalErrorRate[decFive, noise[1/100, 1/50], "Rounds" -> 1]],
    0,
    TestID -> "QEC-Decision-noisy-gates-two-symbols"
]

(* Two symbols in a fixed ratio, next to zero noise: the Steane code corrects one error of
   any kind, so the rate starts with p^2.  With X at p and Z at 2p on 7 qubits, the pairs
   that fail are the 21 pairs of qubits with an X on both or a Z on both: 21 (1 + 4) p^2. *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[QECCode["SteaneCode"], <|"X" -> a, "Z" -> b|>] /. {a -> p, b -> 2 p}},
        Normal[Series[Refine[rate, 0 < p < 10^-6], {p, 0, 2}]]],
    105 p^2,
    TestID -> "QEC-Decision-two-symbols-expanded-near-zero-noise"
]

(* The rate next to zero noise is a polynomial, also where the decision changes at so many
   rates that the rest is left as a sum of minima. *)
VerificationTest[
    Function[name, With[{rate = QECLogicalErrorRate[QECCode[name], "Circuit"[p], "Rounds" -> 1]},
        Table[SeriesCoefficient[Refine[rate, 0 < p < 10^-6], {p, 0, k}], {k, 3}]]] /@ {"BitFlipCode", "Repetition"[5], "5QubitCode"},
    {{32/15, -608/225, 2048/1125}, {64/15, -3584/225, 40576/1125}, {8/3, 59377/225, -3657736/675}},
    TestID -> "QEC-Decision-small-rates-of-noisy-gates"
]

VerificationTest[
    With[{rate = QECLogicalErrorRate[decFive, "Circuit"[p], "Rounds" -> 1]},
        (rate /. p -> #) - QECLogicalErrorRate[decFive, "Circuit"[#], "Rounds" -> 1] & /@ {1/10000, 1/1000, 1/50, 9/10}],
    {0, 0, 0, 0},
    TestID -> "QEC-Decision-noisy-gates-number-before-or-after"
]

(* No other decision fails less often. *)
VerificationTest[
    Table[With[{others = QECLogicalErrorRate[c, noise[p], "Rounds" -> 1, "Decoder" -> #] & /@ {{"MaximumLikelihood", 1/10}, {"MaximumLikelihood", 1/1000}}},
            QECLogicalErrorRate[c, noise[#], "Rounds" -> 1] <= Min[others /. p -> #] & /@ {1/1000, 1/20}],
        {c, {decBitFlip, decFive}}, {noise, {"Circuit", {"Depolarizing"[#], "MeasurementError" -> 2 #} &}}],
    ConstantArray[True, {2, 2, 2}],
    TestID -> "QEC-Decision-never-worse-than-another-one"
]

(* For one experiment, the decoder object made for its noise model is the default decision. *)
VerificationTest[
    With[{noise = "Circuit"[1/50]}, {d = QECDecoder[decFive, noise, "Rounds" -> 1]},
        {d["Method"], QECLogicalErrorRate[decFive, noise, "Rounds" -> 1, "Decoder" -> d] - QECLogicalErrorRate[decFive, noise, "Rounds" -> 1]}],
    {"MaximumLikelihood", 0},
    TestID -> "QEC-Decision-decoder-object-is-the-default"
]


(* ============================================================================
   Where encoding or a larger code stops helping
   ============================================================================ *)

(* Up to 1/2 the encoded bit fails less often than the bare one, and the larger code less
   often than the smaller one; at 1/2 the curves touch and do not cross. *)
VerificationTest[
    {With[{ps = QECPseudothreshold[decBitFlip, "BitFlip"[p], All]}, {ps["Value"], ps["CrossingDirections"]}],
     With[{th = QECThreshold["Repetition"[{3, 5}], "BitFlip"[p], All]}, {th["Value"], Values[th["Crossings"]]}]},
    {{1/2, {"Tangency"}}, {1/2, {Missing["NoCrossing"]}}},
    TestID -> "QEC-Decision-curves-that-touch"
]

(* Only readings go wrong, so the encoded bit never fails. *)
VerificationTest[
    With[{ps = QECPseudothreshold[decBitFlip, "Circuit"[<|"Measurement" -> p|>], All, "Rounds" -> 1]}, {ps["LogicalErrorRate"], ps["Value"]}],
    {0, Missing["NoCrossing"]},
    TestID -> "QEC-Decision-a-rate-that-is-zero"
]


(* ============================================================================
   Too large: the package stops and does not take another decision
   ============================================================================ *)

VerificationTest[
    FailureQ[QECLogicalErrorRate[QECCode["DistanceTwo"[24]], "Depolarizing"[1/20], 1000]],
    True,
    {QECLogicalErrorRate::carried},
    TestID -> "QEC-Decision-stop-perfect-checks"
]

VerificationTest[
    FailureQ /@ {QECLogicalErrorRate[decSurface, "Circuit"[1/500], "Rounds" -> 3], QECThreshold["Surface"[{3, 5}], "Circuit"[p], "Shots" -> 100]},
    {True, True},
    {QECLogicalErrorRate::detbig, QECLogicalErrorRate::carried},
    TestID -> "QEC-Decision-stop-noisy-gates"
]

VerificationTest[
    FailureQ[QECPseudothreshold[decFive, "Circuit"[p], "Rounds" -> 1]],
    True,
    {QECPseudothreshold::ranges},
    TestID -> "QEC-Decision-stop-too-many-ranges"
]

(* three rates that are independent symbols: the formula would have millions of terms *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[decSurface, "Circuit"[<|"TwoQubit" -> a, "Measurement" -> b, "Idle" -> c|>], "Rounds" -> 1, "Basis" -> "Z"]],
    True,
    {QECLogicalErrorRate::symbolbig},
    TimeConstraint -> 20,
    TestID -> "QEC-Decision-stop-too-many-terms"
]

(* The probability of keeping a run depends on no decision, and is given where the best
   decision is too large. *)
VerificationTest[
    With[{report = QECLogicalErrorRate[decFive, "Circuit"[p], All, "Rounds" -> 1, "Extraction" -> "Transversal"]},
        {FailureQ[report["Rate"]], decNear[13][report["Acceptance"] /. p -> 1/1000, 0.9797115213492601`15]}],
    {True, True},
    {QECLogicalErrorRate::symbolbig},
    TestID -> "QEC-Decision-acceptance-without-a-decision"
]


(* ============================================================================
   Every failure rate says to which decision it belongs
   ============================================================================ *)

VerificationTest[
    #["Decision"] & /@ {
        QECLogicalErrorRate[decFive, "Depolarizing"[p], All],
        QECLogicalErrorRate[decBitFlip, "Circuit"[1/100], 100, All, "Rounds" -> 1],
        QECLogicalErrorRate[decFive, "Circuit"[1/1000], All, "Rounds" -> 1, "Extraction" -> "Transversal"],
        QECLogicalErrorRate[decBitFlip, "BitFlip"[p], All, "Decoder" -> {"MaximumLikelihood", 1/1000}],
        QECLogicalErrorRate[decBitFlip, "BitFlip"[1/10], All, "Decoder" -> "MinimumWeight"],
        QECLogicalErrorRate[decSurface, "Circuit"[1/100], All, "Rounds" -> 1, "Basis" -> "Z", "Decoder" -> "Matching"]},
    AssociationThread[{"Results", "Rule", "Tie", "Rates", "Kept"}, #] & /@ {
        {"AllChecks", "MostProbableClass", "LowestClass", "Physical", All},
        {"AllChecks", "MostProbableClass", "LowestClass", "Physical", All},
        {"AllChecks", "MostProbableClass", "LowestClass", "Physical", "NoHeraldFired"},
        {"AllChecks", "MostProbableClass", "LowestClass", {p -> 1/1000}, All},
        {"AllChecks", "LightestError", "FirstQubits", None, All},
        {"ReadoutChecks", "Matching", "Unspecified", "Physical", All}},
    TestID -> "QEC-Decision-statement"
]

(* Two cycles of perfect checks: with the results of both cycles together the rate is lower
   than with a table that corrects each cycle by itself, and the statements differ.  The
   checks YZY and XIX have errors whose most probable class changes with the other cycle. *)
decPair = QECCode[{"YZY", "XIX"}];
decBiased = <|"X" -> 10/43, "Y" -> 24/43, "Z" -> 2/43|>;
VerificationTest[
    With[{table = QECDecoder[decPair, decBiased]},
        {#["Rate"], #["Decision"]["Results"], #["Decision"]["Rule"]} & /@ {
            QECLogicalErrorRate[decPair, decBiased, All, "Rounds" -> 2],
            QECLogicalErrorRate[decPair, decBiased, All, "Rounds" -> 2, "Decoder" -> table],
            QECLogicalErrorRate[decPair, decBiased, All, "Basis" -> "Z"],
            QECLogicalErrorRate[decPair, decBiased, All, "Basis" -> "Z", "Decoder" -> table]}],
    {{4181903068/6321363049, "AllChecks", "MostProbableClass"},
     {4238442128/6321363049, "AllChecksOfOneCycle", "MostProbableClass"},
     {9/43, "AllChecks", "MostProbableReadout"},
     {18104/79507, "AllChecks", "MostProbableClass"}},
    TestID -> "QEC-Decision-statement-tells-cycles-and-readouts-apart"
]

(* ONE READOUT WITH NOISY CHECKS.  One round in which every gate, reset and reading fails with
   1/100, then a perfect round.  The decision uses all checks, also on a code that is not CSS.
   Kept to the checks that see the errors which change the readout, it fails more often. *)
VerificationTest[
    MapThread[decNear[12], {
        Flatten[Table[QECLogicalErrorRate[c, "Circuit"[1/100], "Rounds" -> 1, "Basis" -> b], {c, {decSteane, decFive}}, {b, {"X", "Z"}}]],
        {0.02587871590360789, 0.02830853356428272, 0.03368408846920771, 0.030820153139960994}}],
    {True, True, True, True},
    TestID -> "QEC-Decision-one-readout-uses-all-checks"
]

VerificationTest[
    With[{r = QECLogicalErrorRate[decSteane, "Circuit"[1/100], All, "Rounds" -> 1, "Basis" -> "Z", "Results" -> "ReadoutChecks"]},
        {decNear[12][r["Rate"], 0.03735942900699305], r["Decision"]["Results"], r["Decision"]["Rule"]}],
    {True, "ReadoutChecks", "MostProbableReadout"},
    TestID -> "QEC-Decision-one-readout-from-its-own-checks"
]

(* A wrong readout is a wrong class, and a wrong class makes one of the two readouts wrong.  So
   the best failure rate of the class lies between the larger of the two and their sum. *)
VerificationTest[
    With[{all = QECLogicalErrorRate[decFive, "Circuit"[1/50], "Rounds" -> 1],
          one = QECLogicalErrorRate[decFive, "Circuit"[1/50], "Rounds" -> 1, "Basis" -> #] & /@ {"X", "Z"}},
        Max[one] <= all <= Total[one]],
    True,
    TestID -> "QEC-Decision-class-between-the-readouts-and-their-sum"
]

(* With perfect readings the noisy experiment is the one with perfect checks. *)
VerificationTest[
    Table[QECLogicalErrorRate[decFive, {"Depolarizing"[1/10], "MeasurementError" -> 0}, "Rounds" -> 1, "Basis" -> b] ===
        QECLogicalErrorRate[decFive, "Depolarizing"[1/10], "Basis" -> b], {b, {"X", "Z"}}],
    {True, True},
    TestID -> "QEC-Decision-one-readout-with-perfect-readings"
]

(* Matching pairs the results of X checks and of Z checks apart, so for one readout the other
   checks change nothing and are left out. *)
VerificationTest[
    With[{r = QECLogicalErrorRate[decSurface, "Circuit"[1/100], All, "Rounds" -> 2, "Basis" -> "Z", "Decoder" -> "Matching", "Results" -> #] & /@ {"AllChecks", "ReadoutChecks"}},
        {SameQ @@ r, r[[1]]["Decision"]["Results"],
         QECDetectorModel[decSurface, "Circuit"[1/100], 1, "Basis" -> "Z"]["LogicalErrorRate", "Matching"] ===
            QECLogicalErrorRate[decSurface, "Circuit"[1/100], "Rounds" -> 1, "Basis" -> "Z", "Decoder" -> "Matching"]}],
    {True, "ReadoutChecks", True},
    TestID -> "QEC-Decision-matching-one-readout"
]

(* What cannot be asked, and what is too large. *)
VerificationTest[
    FailureQ /@ {
        QECLogicalErrorRate[decSteane, "Circuit"[1/100], "Rounds" -> 1, "Basis" -> "Z", "Results" -> "ZChecks"],
        QECLogicalErrorRate[decFive, "Circuit"[1/100], "Rounds" -> 1, "Basis" -> "Z", "Results" -> "ReadoutChecks"],
        QECLogicalErrorRate[decSteane, "Depolarizing"[1/100], "Basis" -> "Z", "Results" -> "ReadoutChecks"],
        QECLogicalErrorRate[decSurface, "Circuit"[1/100], "Rounds" -> 2, "Basis" -> "Z"]},
    {True, True, True, True},
    {QECCircuit::results, QECCircuit::basiscss, QECLogicalErrorRate::perfectchecks, QECLogicalErrorRate::detbig},
    TestID -> "QEC-Decision-one-readout-refusals"
]

(* A decoder made from a code turns one syndrome into a correction.  With noisy checks there is
   a syndrome after every round and it does not say how to use them, so it is refused, however it
   was made; one made for the experiment is used. *)
VerificationTest[
    With[{noise = {<|"X" -> 1/10, "Y" -> 1/100, "Z" -> 1/50|>, "MeasurementError" -> 1/50}},
        Append[
            FailureQ[QECLogicalErrorRate[decPair, noise, All, "Rounds" -> 1, "Decoder" -> #]] & /@
                {QECDecoder[decPair], QECDecoder[decPair, Function[s, "II"]]},
            QECLogicalErrorRate[decPair, noise, "Rounds" -> 1, "Decoder" -> QECDecoder[decPair, noise, "Rounds" -> 1]] ===
                QECLogicalErrorRate[decPair, noise, "Rounds" -> 1]]],
    {True, True, True},
    {QECDecoder::level, QECDecoder::level},
    TestID -> "QEC-Decision-decoder-of-a-code-refused-with-noisy-checks"
]

(* A table that is kept corrects each cycle by itself.  Eight cycles of the five-qubit code:
   with the class probabilities of one cycle, the classes of eight add up mod 2. *)
VerificationTest[
    With[{q = QECLogicalErrorRate[decFive, "Depolarizing"[1/100]], kept = {"MaximumLikelihood", 1/1000}},
        (QECLogicalErrorRate[decFive, "Depolarizing"[p], "Rounds" -> 8, "Decoder" -> kept] /. p -> 1/100) - 3/4 (1 - (1 - 4 q/3)^8)],
    0,
    TestID -> "QEC-Decision-kept-table-corrects-each-cycle"
]

(* Rates given as a higher power of the symbol, next to zero noise: p^2 in place of p. *)
VerificationTest[
    Normal[Series[Refine[QECLogicalErrorRate[decFive, "Circuit"[p^2], "Rounds" -> 1], 0 < p < 10^-6], {p, 0, 4}]],
    8/3 p^2 + 59377/225 p^4,
    TimeConstraint -> 60,
    TestID -> "QEC-Decision-rate-squared-near-zero-noise"
]

(* A refusal names the symbol that was given, not one of the calculation. *)
VerificationTest[
    QECLogicalErrorRate[decFive, "Circuit"[p^2], "Rounds" -> 1, "Extraction" -> "Transversal"][[2, "MessageParameters", 1]],
    Row[{p}, ", "],
    {QECLogicalErrorRate::symbolbig},
    TestID -> "QEC-Decision-refusal-names-the-given-symbol"
]

(* A refusal keeps its own reason. *)
VerificationTest[
    QECPseudothreshold[decFive, "Circuit"[p], "Rounds" -> 1, "Extraction" -> "Transversal"][[1]],
    "symbolbig",
    {QECLogicalErrorRate::symbolbig},
    TestID -> "QEC-Decision-pseudothreshold-refused-for-size"
]

(* Repetition codes touch where the flip rate is 1/2, also for decimal coefficients. *)
VerificationTest[
    Chop[{QECThreshold["Repetition"[{3, 5}], "BitFlip"[0.3 p]], QECThreshold["Repetition"[{3, 5}], "BitFlip"[0.7 p]],
        QECThreshold["Repetition"[{5, 7}], "BitFlip"[0.1 p]], QECPseudothreshold[QECCode["Repetition"[7]], "BitFlip"[0.1 p]]} - {5/3, 5/7, 5, 5}, 10^-12],
    {0, 0, 0, 0},
    TestID -> "QEC-Decision-threshold-with-decimal-coefficients"
]

(* Rates with no fixed ratio that are no polynomials with rational coefficients. *)
VerificationTest[
    First /@ {QECThreshold["Repetition"[{3, 5}], <|"X" -> p/Pi, "Z" -> p^2/2|>], QECPseudothreshold[decBitFlip, <|"X" -> p/Pi, "Z" -> p^2/2|>]},
    {"ranges", "ranges"},
    {QECThreshold::ranges, QECPseudothreshold::ranges},
    TimeConstraint -> 20,
    TestID -> "QEC-Decision-no-ranges-is-said"
]

(* The Steane and the distance-3 surface code with unequal X, Y and Z: at the value the two
   failure rates, calculated for numbers on both sides, change places. *)
VerificationTest[
    With[{codes = {QECCode["SteaneCode"], decSurface}, noise = <|"X" -> #, "Y" -> #/2, "Z" -> #/3|> &},
        {v = N[QECThreshold[codes, noise[p]]]},
        Order @@ (Function[c, QECLogicalErrorRate[c, noise[#]]] /@ codes) & /@ Rationalize[{v - 1/1000, v + 1/1000}, 10^-6]],
    {-1, 1},
    TestID -> "QEC-Decision-threshold-with-unequal-rates"
]
