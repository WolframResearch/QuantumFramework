(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Threshold.wlt

   The threshold of a code family as the crossing of its curves (Got26 sec.
   17.3.5), QECThreshold.

   What each value is checked against.
   - Exact: the repetition code under bit flips.  Its rates are binomial tails,
     and r5 - r3 = 3 p^2 (p - 1)^2 (2 p - 1), so every pair crosses at exactly
     1/2 and nowhere else in (0, 1).
   - Sampled, same family: the estimator has to find 1/2 again from samples,
     within its own error bar.
   - Sampled, against the literature: the repetition code with measurement
     errors at the same rate is the toric code at code capacity in disguise
     (Dennis, Kitaev, Landahl, Preskill 2002), whose matching threshold is
     10.3 %; the surface code under bit flips has the same one.  Small sizes
     sit a little below it, which is the finite-size drift the object reports.
   - The detector model is built once with p symbolic and substituted at each
     point; that has to give the same samples, shot for shot, as building it at
     each point.

   Everything runs on bare Wolfram, seeded.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";
qecCodeDetectorModel = Symbol[qecScope <> "codeDetectorModel"];
qecDecisionReport = Symbol[qecScope <> "decisionReport"];

bitFlip = "BitFlip"[qecP];
phenomenological = {"BitFlip"[qecP], "MeasurementError" -> qecP};

exactRepetition = QECThreshold["Repetition"[{3, 5, 7}], bitFlip, All];


(* ============================================================================
   Exact
   ============================================================================ *)

VerificationTest[
    {exactRepetition["Value"], exactRepetition["Crossings"], exactRepetition["Method"], exactRepetition["Decoder"]},
    {1/2, <|{3, 5} -> Missing["NoCrossing"], {5, 7} -> Missing["NoCrossing"]|>, "Exact", "MaximumLikelihood"},
    TestID -> "QEC-Threshold-repetition-codes-touch-at-one-half-exactly"
]

VerificationTest[
    Simplify[exactRepetition["Rates"][5] - QECLogicalErrorRate[QECCode["Repetition"[5]], bitFlip]],
    0,
    TestID -> "QEC-Threshold-exact-curves-are-the-rates"
]

(* Codes given directly are put in order of size. *)
VerificationTest[
    With[{th = QECThreshold[{QECCode["Repetition"[5]], QECCode["Repetition"[3]]}, bitFlip, All]},
        {th["Sizes"], th["Value"], th["Family"]}
    ],
    {{3, 5}, 1/2, None},
    TestID -> "QEC-Threshold-codes-given-directly"
]


(* ============================================================================
   Sampled
   ============================================================================ *)

VerificationTest[
    BlockRandom[SeedRandom[3];
        With[{th = QECThreshold["Repetition"[{3, 5, 7}], bitFlip, All, "Shots" -> 20000, "Decoder" -> "MinimumWeight", "DecoderReach" -> 3, "Range" -> {0.3, 0.7}]},
            {th["Method"], Abs[th["Value"] - 1/2] < 0.03, #1 < 1/2 < #2 & @@ th["Evidence"][{5, 7}]["Between"], th["Evidence"][{5, 7}]["Between"] === MinMax[th["Evidence"][{5, 7}]["Between"]]}
        ]
    ],
    {"Sampled", True, True, True},
    TestID -> "QEC-Threshold-sampled-estimator-finds-the-exact-crossing"
]

(* The repetition code with measurement errors at the rate of the data errors: the
   matching threshold of the random-bond Ising model, 10.3 %. *)
VerificationTest[
    BlockRandom[SeedRandom[4];
        With[{th = QECThreshold["Repetition"[{3, 5}], phenomenological, All, "Shots" -> 4000, "Decoder" -> "Matching", "Points" -> 5]},
            {th["Level"], th["Rounds"], th["Decoder"], 0.08 < th["Value"] < 0.13}
        ]
    ],
    {"Phenomenological", {3, 5}, "Matching", True},
    TestID -> "QEC-Threshold-repetition-with-measurement-errors-near-ten-percent"
]

VerificationTest[
    BlockRandom[SeedRandom[1];
        With[{th = QECThreshold["Surface"[{3, 5}], bitFlip, All, "Shots" -> 5000, "Decoder" -> "Matching"]},
            {th["Decoder"], 0.06 < th["Value"] < 0.12}
        ]
    ],
    {"Matching", True},
    TestID -> "QEC-Threshold-surface-code-under-bit-flips"
]

(* A range entirely below the threshold: the larger code wins everywhere, and the
   object says so instead of inventing a crossing. *)
VerificationTest[
    BlockRandom[SeedRandom[2];
        With[{th = QECThreshold["Surface"[{3, 5}], bitFlip, All, "Shots" -> 4000, "Decoder" -> "Matching", "Range" -> {0.01, 0.04}, "Points" -> 4]},
            {th["Value"], AnyTrue[th["Caveats"], StringContainsQ[#, "above the range"] &]}
        ]
    ],
    {Missing["AboveRange"], True},
    TestID -> "QEC-Threshold-reports-a-threshold-above-the-range"
]

(* Building the model once with p symbolic and substituting gives the very samples
   that building it at the point gives. *)
VerificationTest[
    With[{r5 = QECCode["Repetition"[5]], noise = qecNoise[{"BitFlip"[1/20], "MeasurementError" -> 1/20}]},
        {BlockRandom[SeedRandom[5]; QECLogicalErrorRate[r5, noise, 3000, "Rounds" -> 5, "Decoder" -> "Matching"]],
         BlockRandom[SeedRandom[5];
            qecDecisionReport[qecCodeDetectorModel[First[r5], qecNoise[phenomenological], 5, "BareAncilla"] /. qecP -> 1/20,
                "Matching", 3000, Automatic]["Rate"]]}
    ] // Apply[Equal],
    True,
    TestID -> "QEC-Threshold-symbolic-model-substituted-equals-model-built-at-the-point"
]


(* ============================================================================
   The object
   ============================================================================ *)

VerificationTest[
    {exactRepetition["Parameter"], exactRepetition["Level"], Head[exactRepetition["Noise"]],
     Head /@ exactRepetition["Codes"], Length[exactRepetition["Caveats"]] >= 3, Head[exactRepetition["Plot"]]},
    {qecP, "CodeCapacity", "BitFlip", {QECCode, QECCode, QECCode}, True, Legended},
    TestID -> "QEC-Threshold-carries-its-context"
]

VerificationTest[
    StringContainsQ[First[exactRepetition["Caveats"]], "not a fault-tolerance threshold"],
    True,
    TestID -> "QEC-Threshold-code-capacity-is-not-fault-tolerance"
]


(* ============================================================================
   Refusals
   ============================================================================ *)

VerificationTest[
    FailureQ[QECThreshold["Repetition"[{3}], bitFlip]],
    True,
    {QECThreshold::codes},
    TestID -> "QEC-Threshold-needs-two-codes"
]

VerificationTest[
    FailureQ[QECThreshold["Repetition"[{3, 5}], {"BitFlip"[qecP], "MeasurementError" -> qecQ}]],
    True,
    {QECThreshold::params},
    TestID -> "QEC-Threshold-needs-one-symbolic-rate"
]

VerificationTest[
    FailureQ[QECThreshold["Steane"[{3, 5}], bitFlip]],
    True,
    {QECThreshold::family},
    TestID -> "QEC-Threshold-unknown-family"
]

VerificationTest[
    FailureQ[QECThreshold["Surface"[{3, 5}], bitFlip, "Shots" -> 1000, "Range" -> {0.2, 0.1}]],
    True,
    {QECThreshold::range},
    TestID -> "QEC-Threshold-refuses-a-bad-range"
]


VerificationTest[
    FailureQ[QECThreshold[{"Surface", {3, 5}}, bitFlip]],
    True,
    {QECThreshold::oldform},
    TestID -> "QEC-Threshold-old-member-form-refused"
]


(* ---- every sampled point is a physical channel ----

   "BitFlip"[2 p] stops being a probability above p = 1/2.  A sweep over
   0.25 to 0.75 would draw shots from a negative identity probability; it is refused
   before any shot is drawn. *)
VerificationTest[
    BlockRandom[SeedRandom[321];
        FailureQ[QECThreshold["Repetition"[{3, 5}], "BitFlip"[2 qecP], "Decoder" -> "MaximumLikelihood",
            "Shots" -> 1000, "Range" -> {1/4, 3/4}, "Points" -> 5]]],
    True,
    {QECThreshold::grid},
    TestID -> "QEC-12-unphysical-grid-refused"
]

(* How the decoder was calibrated is part of the answer.  The exact route fixes the
   likelihood decoder once, at its reference point, and scores that rule at every
   p; the sampled route builds it again at every grid point.  The two can disagree
   where the decoder's choice depends on p, so each result says which it used. *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], All]["DecoderCalibration"],
     QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], All, "Decoder" -> {"MaximumLikelihood", 1/1000}]["DecoderCalibration"],
     BlockRandom[SeedRandom[1];
        QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], All, "Shots" -> 200, "Range" -> {1/10, 2/5}, "Points" -> 3]["DecoderCalibration"]]},
    {"Pointwise", "FixedAtReference", "Pointwise"},
    TestID -> "QEC-12-threshold-reports-decoder-calibration"
]


(* The exact route follows the noise up from zero too: noise that vanishes inside its
   range, not at its low end, has no threshold to report. *)
VerificationTest[
    MissingQ[QECThreshold["Repetition"[{3, 5}], "BitFlip"[(qecP - 2)^2]]],
    True,
    {QECThreshold::zeronoise},
    TestID -> "QEC-12-exact-threshold-needs-zero-noise-at-low-end"
]

(* A periodic rate whose range has no closed-form low end is reported as unresolved. *)
VerificationTest[
    MatchQ[QECThreshold["Repetition"[{3, 5}], "BitFlip"[Sin[qecP]]], Missing["UnresolvedDomain", _]],
    True,
    {QECThreshold::domain},
    TestID -> "QEC-12-exact-threshold-unresolved-range"
]

(* A periodic rate that starts at zero noise is followed up to its first maximum:
   repetition codes cross at the physical rate 1/2, which "BitFlip"[Sin[p]^2]
   reaches at p = Pi/4. *)
VerificationTest[
    QECThreshold["Repetition"[{3, 5}], "BitFlip"[Sin[qecP]^2]],
    Pi/4,
    TestID -> "QEC-12-exact-threshold-periodic-rate"
]

VerificationTest[
    QECThreshold["Repetition"[{3, 5}], "BitFlip"[2 qecP^3 - 9/5 qecP^2 + 12/25 qecP]],
    Missing["NonMonotoneNoise", 1/5],
    {QECThreshold::nonmonotone},
    TestID -> "QEC-12-exact-threshold-noise-that-rises-again-refused"
]

(* The exact route records the rates its decoder was fixed at. *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], All]["DecoderReference"],
     QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], All, "Decoder" -> {"MaximumLikelihood", 1/5}]["DecoderReference"]},
    {None, {qecP -> 1/5}},
    TestID -> "QEC-12-threshold-records-decoder-reference"
]

(* A sweep whose decoder would pass the table limit returns the refusal itself. *)
VerificationTest[
    Block[{$QECLimits = <|"Results" -> 4|>},
        BlockRandom[SeedRandom[1]; QECThreshold["Repetition"[{3, 5}], "Circuit"[qecP], All,
            "Decoder" -> "MaximumLikelihood", "Shots" -> 200, "Points" -> 3, "Range" -> {1/100, 1/10}]]] // Head,
    Failure,
    {QECLogicalErrorRate::carried},
    TestID -> "QEC-14-threshold-sweep-returns-the-refusal"
]


(* A threshold is a number, the reason why there is none, or a refusal; with All it is the report that
   carries the same value. *)
VerificationTest[
    {
        QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP]],
        MatchQ[BlockRandom[SeedRandom[3]; QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], "Shots" -> 4000, "Decoder" -> "MinimumWeight", "DecoderReach" -> 2, "Range" -> {1/5, 7/10}]], v_Real /; Abs[v - 1/2] < 0.05],
        QECThreshold["Repetition"[{3, 5}], "Depolarizing"[qecP]],
        QECCode["Repetition"[3]]["Pseudothreshold", "PhaseFlip"[qecP]],
        QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], All]["Value"],
        QECCode["SteaneCode"]["Pseudothreshold", "Depolarizing"[qecP], All]["Value"] === QECCode["SteaneCode"]["Pseudothreshold", "Depolarizing"[qecP]],
        QECThreshold[QECCode["SteaneCode"], All]["Value"] === QECThreshold[QECCode["SteaneCode"]],
        NumericQ[QECThreshold[QECCode["SteaneCode"]]]
    },
    {1/2, True, Missing["NoLowNoiseAdvantage"], Missing["EncodingDoesNotHelp"], 1/2, True, True, True},
    TestID -> "QEC-Threshold-value-or-report"
]

VerificationTest[
    {FailureQ[QECThreshold["Repetition"[{3}], "BitFlip"[qecP]]], FailureQ[QECThreshold["Repetition"[{3}], "BitFlip"[qecP], All]]},
    {True, True},
    {QECThreshold::codes, QECThreshold::codes},
    TestID -> "QEC-Threshold-refusal-is-a-failure-with-and-without-the-report"
]

(* The rounds are those of the sizes whether the codes are named or given: 3 and 5 for repetition
   codes, whose distance is 1 because of one phase flip.  The same random
   numbers then give the same curves. *)
VerificationTest[
    With[{noise = {"BitFlip"[p], "MeasurementError" -> p}, named = "Repetition"[{3, 5}]},
        {given = QECCode["Repetition"[#]] & /@ {3, 5}},
        {of = Function[codes, BlockRandom[SeedRandom[3]; QECThreshold[codes, noise, All, "Decoder" -> "Matching", "Range" -> {1/20, 1/5}, "Shots" -> 2000]]]},
        {of[named]["Rounds"], of[given]["Rounds"], of[named]["Rates"] === of[given]["Rates"],
         BlockRandom[SeedRandom[3]; QECThreshold[given, noise, All, "Decoder" -> "Matching", "Range" -> {1/20, 1/5}, "Shots" -> 2000, "Rounds" -> 2]["Rounds"]]}],
    {{3, 5}, {3, 5}, True, {2, 2}},
    TestID -> "QEC-Threshold-rounds-of-codes-by-name-or-given"
]

(* The distances against one type of error: 3 and 1 for the bit-flip code, 3 and 3 for the Steane
   and the Shor code, 1 and 3 for the phase-flip code; the smaller one is the distance. *)
VerificationTest[
    With[{of = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`codeTypeDistances"]},
        {of[First[QECCode[#]]], Min[of[First[QECCode[#]]]] === QECCode[#]["Distance"]} & /@ {"BitFlipCode", "PhaseFlipCode", "SteaneCode", "ShorCode", "Surface"[3], "Surface"[5], "Toric"[3], "Repetition"[41]}],
    {{{3, 1}, True}, {{1, 3}, True}, {{3, 3}, True}, {{3, 3}, True}, {{3, 3}, True}, {{5, 5}, True}, {{3, 3}, True}, {{41, 1}, True}},
    TestID -> "QEC-Threshold-distances-against-one-type"
]


(* ============================================================================
   The two rates between which the order changes
   ============================================================================ *)

(* Differences in standard errors at the rates 1, 2, ...: from one rate alone, 3 or more; from neighbours together,
   (1.5 + 2 + 2)/Sqrt[3] = 3.2, which holds for one of the three at least, so the lowest of them counts below a crossing
   and the highest above it. *)
VerificationTest[
    With[{curves = MapThread[{#1, Around[0.1, 0.001/Sqrt[2]], Around[0.1 + 0.001 #2, 0.001/Sqrt[2]]} &, {Range[Length[#]], #}] &},
        Lookup[Last[Symbol["Wolfram`QuantumFramework`QEC`PackageScope`sampledCrossing"][curves[#], {}]], "Between"] & /@
            {{-5, -4, -1, 1, 4, 5}, {-5, -1.5, -2, -2, 4}, {-4, 2, 1.5, 2, 5}, {-4, -5, -6}, {-1, 1, 0}}],
    {{2, 5}, {2, 5}, {1, 4}, Missing["NotApplicable"], Missing["NotApplicable"]},
    TestID -> "QEC-Threshold-rates-between-which-the-order-changes"
]

(* Repetition codes under bit flips meet where the rate is 1/2: (1 - Sqrt[1 - p])^2 = 1/2 at p = Sqrt[2] - 1/2, and
   Sin[p]^2 at p = Pi/4 *)
VerificationTest[
    FullSimplify[QECThreshold["Repetition"[{3, 5}], "BitFlip"[#]] & /@ {(1 - Sqrt[1 - p])^2, Sin[p]^2, p^2} - {Sqrt[2] - 1/2, Pi/4, 1/Sqrt[2]}],
    {0, 0, 0},
    TestID -> "QEC-Threshold-at-an-irrational-rate"
]

(* rates written with complex amplitudes: Abs[1 - Sqrt[1 - 4 p]]^2/4 = p from p = 1/4 on, and Abs[1 - Exp[I p]]^2/4 = Sin[p/2]^2 *)
VerificationTest[
    QECThreshold["Repetition"[{3, 5}], "BitFlip"[#]] & /@
        {Abs[1 - Sqrt[1 - 4 p]]^2/4, Abs[1 - Exp[I p]]^2/4, Abs[Sin[p]]^2, (1 - Re[Exp[I p]])/2, 0.25 Abs[1 - Exp[I p]]^2},
    {1/2, Pi/2, Pi/4, Pi/2, N[Pi/2]},
    SameTest -> (Simplify[Most[#1] - Most[#2]] === {0, 0, 0, 0} && Abs[Last[#1] - Last[#2]] < 10^-12 &),
    TestID -> "QEC-Threshold-from-complex-amplitudes"
]

(* Noise that falls back to zero at a kink and then grows past its first maximum, |p - p^2| past p = 1, is not
   followed up from zero in one direction, so no crossing is reported.  With 3/4 - |p - 3/4| the crossing comes before the kink. *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5}], "BitFlip"[#]], QECCode["Repetition"[3]]["Pseudothreshold", "BitFlip"[#]]} & /@ {Abs[p - p^2], 3/4 - Abs[p - 3/4]},
    {{Missing["NonMonotoneNoise", 1/2], Missing["NonMonotoneNoise", 1/2]}, {1/2, 1/2}},
    {QECThreshold::nonmonotone, QECCode::pseudononmonotone},
    TestID -> "QEC-Threshold-of-noise-with-a-kink"
]
