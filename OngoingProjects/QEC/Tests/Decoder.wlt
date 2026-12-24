(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Decoder.wlt

   Step 4 of the redesign: one return type for the rate, the post-selected report
   on the detector model, and the decoder as an object.

   The load-bearing tests compare DECISIONS, not rates.  QECDecoder's built-ins
   delegate to the engine functions that already decoded, and a refactor that
   changed a single entry of a table could still leave a rate within tolerance.
   The one that matters most is QEC-Decoder-detector-model-keeps-the-herald-filter:
   the lightest-set rule must not offer rows a verification check rejects, which
   is what moved the verified-cat exponent from 1.73 to 1.965.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

(* The row functions and helpers that the public QECPauli and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliString = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";

qecDemTable = Symbol[qecScope <> "demDecoderTable"];

bitFlip = QECCode["BitFlipCode"];
five = QECCode["5QubitCode"];
steane = QECCode["SteaneCode"];
dep = QECNoiseModel["Depolarizing"[qecP]];
circuit = QECNoiseModel["Circuit"[1/1000]];

bitFlipDem = QECDetectorModel[bitFlip, circuit, 1];
fiveTransversal = QECDetectorModel[five, circuit, 1, "Extraction" -> "Transversal"];


(* ============================================================================
   One return type
   ============================================================================ *)

VerificationTest[
    {Head[QECLogicalErrorRate[steane, QECNoiseModel["Depolarizing"[1/10]]]],
     Head[QECLogicalErrorRate[bitFlip, circuit, "Rounds" -> 1]]},
    {Rational, Rational},
    TestID -> "QEC-Decoder-rate-is-a-number-at-every-level"
]

VerificationTest[
    Keys[QECLogicalErrorRate[steane, dep, All, "Decoder" -> #]] & /@ {"MinimumWeight", "MaximumLikelihood"},
    {{"Rate", "Acceptance", "Failure"}, {"Rate", "Acceptance", "Failure", "NearTies"}},
    TestID -> "QEC-Decoder-report-has-the-same-keys-without-heralds"
]

VerificationTest[
    With[{r = QECLogicalErrorRate[steane, dep, All]},
        {Simplify[r["Rate"] - QECLogicalErrorRate[steane, dep]], r["Acceptance"], Simplify[r["Failure"] - r["Rate"]]}
    ],
    {0, 1, 0},
    TestID -> "QEC-Decoder-report-without-heralds-is-the-rate"
]

VerificationTest[
    Keys[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[1/10]], 1000, All]],
    {"Rate", "Acceptance", "Accepted", "Shots"},
    TestID -> "QEC-Decoder-sampled-report-keys"
]


(* ============================================================================
   The report on the detector model
   ============================================================================ *)

VerificationTest[
    bitFlipDem["LogicalErrorRate"] === QECLogicalErrorRate[bitFlip, circuit, "Rounds" -> 1],
    True,
    TestID -> "QEC-Decoder-detector-model-rate-is-the-rate"
]

VerificationTest[
    {bitFlipDem["Acceptance"], bitFlipDem["Failure"] === bitFlipDem["LogicalErrorRate"]},
    {1, True},
    TestID -> "QEC-Decoder-detector-model-without-heralds-accepts-everything"
]

VerificationTest[
    MemberQ[bitFlipDem["Properties"], #] & /@ {"LogicalErrorRate", "Acceptance", "Failure"},
    {True, True, True},
    TestID -> "QEC-Decoder-detector-model-lists-its-report"
]

VerificationTest[
    With[{r = bitFlipDem["LogicalErrorRate", 2000, All]},
        {Keys[r], r["Acceptance"], 0 <= r["Rate"] < 0.05}
    ],
    {{"Rate", "Acceptance", "Accepted", "Shots"}, 1., True},
    TestID -> "QEC-Decoder-detector-model-samples"
]

VerificationTest[
    FailureQ[QECDetectorModel[bitFlip, QECNoiseModel["Circuit"[qecP]], 1]["LogicalErrorRate", 100]],
    True,
    {QECLogicalErrorRate::symbolicshots},
    TestID -> "QEC-Decoder-detector-model-refuses-symbolic-shots"
]


(* ============================================================================
   The three built-ins, decision for decision
   ============================================================================ *)

VerificationTest[
    With[{d = QECDecoder[steane]},
        {d["Method"], d["Reach"], d["Table"] === (qecPauliString /@ steane["Decoder"])}
    ],
    {"MinimumWeight", 1, True},
    TestID -> "QEC-Decoder-minimum-weight-is-the-code's-table"
]

VerificationTest[
    With[{noise = QECNoiseModel["Depolarizing"[1/10]]},
        Values[QECDecoder[five, noise]["Table"]] === Values[five["Decoder", noise]]
    ],
    True,
    TestID -> "QEC-Decoder-maximum-likelihood-is-the-coset-map"
]

VerificationTest[
    Table[QECDecoder[steane]["Decode", s] === steane["Decode", s], {s, Tuples[{0, 1}, 6][[;; 12]]}],
    ConstantArray[True, 12],
    TestID -> "QEC-Decoder-decode-agrees-with-the-code"
]

(* THE herald test.  The object's table is the engine's filtered table, and the
   filter is doing something: the same model with its heralds ignored (every row
   offered as an explanation) decodes differently. *)
VerificationTest[
    Module[{d = QECDecoder[fiveTransversal], raw, unfiltered},
        raw = qecDemTable[First[fiveTransversal], d["Reach"]];
        unfiltered = qecDemTable[Append[First[fiveTransversal], "HeraldMatrix" -> 0 fiveTransversal["HeraldMatrix"]], d["Reach"]];
        {fiveTransversal["Heralds"] > 0,
         KeyMap[FromDigits[#, 2] &, FromDigits[#, 2] & /@ d["Table"]] === raw,
         raw =!= unfiltered}
    ],
    {True, True, True},
    TestID -> "QEC-Decoder-detector-model-keeps-the-herald-filter"
]

VerificationTest[
    QECDecoder[five, circuit, "Rounds" -> 1, "Extraction" -> "Transversal"]["Method"],
    "DetectorModel",
    TestID -> "QEC-Decoder-circuit-noise-gives-the-detector-model-decoder"
]


(* ============================================================================
   The rate accepts the object, and the seam
   ============================================================================ *)

VerificationTest[
    {Simplify[QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[steane, dep]] - QECLogicalErrorRate[steane, dep]],
     Simplify[QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[steane]] -
         QECLogicalErrorRate[steane, dep, "Decoder" -> "MinimumWeight"]]},
    {0, 0},
    TestID -> "QEC-Decoder-rate-scores-a-built-in-object"
]

(* A decoder the layer knows nothing about -- here a function reading the table,
   standing in for PyMatching -- is scored by the same machinery. *)
VerificationTest[
    With[{f = QECDecoder[steane, Function[s, Lookup[steane["Decoder"], Key[s], Missing[]]]]},
        {f["Method"], Simplify[QECLogicalErrorRate[steane, dep, "Decoder" -> f] -
            QECLogicalErrorRate[steane, dep, "Decoder" -> "MinimumWeight"]]}
    ],
    {"Function", 0},
    TestID -> "QEC-Decoder-a-function-plugs-in"
]

(* The trivial decoder corrects nothing, so its bit-flip rate is the probability that
   anything happened on the logical class: every odd number of flips reaches it. *)
VerificationTest[
    Simplify[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[qecP]],
        "Decoder" -> QECDecoder[bitFlip, Function[s, If[s === {0, 0}, "III", Missing[]]]]]],
    Simplify[1 - (1 - qecP)^3],
    TestID -> "QEC-Decoder-undecoded-syndromes-count-as-failures"
]

VerificationTest[
    FailureQ[QECDecoder[steane, Function[s, "XX"]]["Decode", {1, 0, 0, 0, 0, 0}]],
    True,
    {QECDecoder::badcorr},
    TestID -> "QEC-Decoder-a-function-must-return-a-Pauli-of-the-right-size"
]

(* QEC-04.  A callback correction must have the syndrome it was asked about.  The
   identity returned for syndrome {0, 1} leaves that syndrome in place, so the state
   is outside the code space and the outcome has no logical class; it used to be
   scored as a success.  Direct decoding, the table, the exact and the sampled rate
   all refuse it, each with one message. *)
qecWrongDecoder = QECDecoder[bitFlip, Function[s, "III"]];

VerificationTest[
    {qecWrongDecoder[{0, 1}]["MessageParameters"], qecWrongDecoder[{0, 0}]},
    {{"III", {0, 1}, {0, 0}}, "III"},
    {QECDecoder::wrongsyn},
    TestID -> "QEC-Decoder-wrong-syndrome-correction-refused-on-decode"
]

VerificationTest[
    {FailureQ[qecWrongDecoder["Table"]], FailureQ[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[qecP]], "Decoder" -> qecWrongDecoder]]},
    {True, True},
    {QECDecoder::wrongsyn, QECDecoder::wrongsyn},
    TestID -> "QEC-Decoder-wrong-syndrome-correction-refused-by-exact-rate"
]

(* refused before any sample is drawn: the random state is untouched *)
VerificationTest[
    {FailureQ[SeedRandom[7]; QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[1/10]], 2000, "Decoder" -> qecWrongDecoder]],
     RandomReal[] === (SeedRandom[7]; RandomReal[])},
    {True, True},
    {QECDecoder::wrongsyn},
    TestID -> "QEC-Decoder-wrong-syndrome-correction-refused-before-sampling"
]

(* A valid correction in the wrong logical class is still a valid answer, scored as a
   logical failure: XXI for syndrome {0, 1} has the right syndrome but differs from
   the lightest correction IIX by the logical XXX. *)
VerificationTest[
    With[{dec = QECDecoder[bitFlip, Function[s, Lookup[<|{0, 0} -> "III", {1, 0} -> "XII", {1, 1} -> "IXI", {0, 1} -> "XXI"|>, Key[s]]]]},
        {dec[{0, 1}], Expand[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[qecP]], "Decoder" -> dec]]}
    ],
    {"XXI", Expand[1 - (1 - qecP)^3 - 2 qecP (1 - qecP)^2 - qecP^2 (1 - qecP)]},
    TestID -> "QEC-Decoder-valid-syndrome-wrong-class-is-a-logical-failure"
]

(* the deliberate Missing stays an unanswered syndrome, counted as failure, exactly *)
VerificationTest[
    Expand[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[qecP]],
        "Decoder" -> QECDecoder[bitFlip, Function[s, If[s === {0, 0}, "III", Missing[]]]]]],
    3 qecP - 3 qecP^2 + qecP^3,
    TestID -> "QEC-Decoder-partial-callback-polynomial-is-exact"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[five]]],
    True,
    {QECDecoder::othercode},
    TestID -> "QEC-Decoder-refuses-another-code's-decoder"
]

VerificationTest[
    FailureQ[QECDecoder[steane]["Decode", {0, 1}]],
    True,
    {QECDecoder::badsyn},
    TestID -> "QEC-Decoder-refuses-a-wrong-length-syndrome"
]


(* ============================================================================
   What a decoder object means
   ============================================================================ *)

(* A likelihood decoder asked of a detector model is a likelihood decoder: as an
   object it scores the same as the name. *)
VerificationTest[
    With[{ml = QECDecoder[bitFlipDem, "Method" -> "MaximumLikelihood"]},
        {ml["Method"],
         QECLogicalErrorRate[bitFlip, circuit, "Rounds" -> 1, "Decoder" -> ml] ==
            QECLogicalErrorRate[bitFlip, circuit, "Rounds" -> 1, "Decoder" -> "MaximumLikelihood"]}],
    {"MaximumLikelihood", True},
    TestID -> "QEC-11-likelihood-object-scores-as-its-name"
]

(* A method or a decoder that does not exist is refused, not replaced. *)
VerificationTest[
    {FailureQ[QECDecoder[bitFlip, QECNoiseModel["BitFlip"[qecP]], "Method" -> "NoSuchMethod"]],
     FailureQ[QECDecoder[bitFlipDem, "Method" -> "NoSuchMethod"]]},
    {True, True},
    {QECDecoder::method, QECDecoder::method},
    TestID -> "QEC-11-unknown-method-refused"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[qecP]], "Decoder" -> "NoSuchDecoder"]],
    True,
    {QECLogicalErrorRate::decoder},
    TestID -> "QEC-11-unknown-decoder-refused-at-code-capacity"
]

(* Minimum weight asked of a code and noise is minimum weight. *)
VerificationTest[
    QECDecoder[bitFlip, QECNoiseModel["BitFlip"[qecP]], "Method" -> "MinimumWeight"]["Method"],
    "MinimumWeight",
    TestID -> "QEC-11-minimum-weight-method-kept"
]

(* A decoder built from one detector model keeps its rule.  It scores an
   experiment with the same code, rounds, extraction and basis at other rates
   exactly as its frozen table would, and it refuses an experiment of another
   shape rather than being rebuilt for it. *)
VerificationTest[
    With[{dec = QECDecoder[QECDetectorModel[bitFlip, circuit, 1], "DecoderReach" -> 2],
            other = QECNoiseModel["Circuit"[<|"TwoQubit" -> 1/100, "Measurement" -> 1/1000|>]]},
        QECLogicalErrorRate[bitFlip, other, "Rounds" -> 1, "Decoder" -> dec] ==
            QECDetectorModel[bitFlip, other, 1]["LogicalErrorRate", dec["Table"]]],
    True,
    TestID -> "QEC-11-frozen-decoder-scores-other-rates"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[bitFlip, circuit, "Rounds" -> 1,
        "Decoder" -> QECDecoder[QECDetectorModel[QECCode["Surface"[3]], circuit, 1], "Method" -> "Matching"]]],
    True,
    {QECDetectorModel::othermodel},
    TestID -> "QEC-11-matching-decoder-of-another-experiment-refused"
]

(* At code capacity the basis chooses the logical readout that is scored.  Phase
   flips on the bit-flip code never change its Z readout, and change its X readout
   whenever an odd number of qubits flips. *)
VerificationTest[
    Expand[QECLogicalErrorRate[bitFlip, QECNoiseModel["PhaseFlip"[qecP]], "Basis" -> #] & /@ {All, "X", "Z"}],
    {3 qecP - 6 qecP^2 + 4 qecP^3, 3 qecP - 6 qecP^2 + 4 qecP^3, 0},
    TestID -> "QEC-11-code-capacity-basis-phase-flips"
]

VerificationTest[
    Expand[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[qecP]], "Basis" -> #] & /@ {All, "X", "Z"}],
    {3 qecP^2 - 2 qecP^3, 0, 3 qecP^2 - 2 qecP^3},
    TestID -> "QEC-11-code-capacity-basis-bit-flips"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[bitFlip, QECNoiseModel["PhaseFlip"[qecP]], "Basis" -> "nonsense"]],
    True,
    {QECDetectorModel::basis},
    TestID -> "QEC-11-code-capacity-unknown-basis-refused"
]

(* A likelihood decoder with a reference point is fixed there.  Read at bit-flip
   probability 4/5 it bets on the complement of the majority, and its rate as a
   function of p is 1 - 3 p^2 + 2 p^3; at p = 4/5 that is 13/125, the rate of the
   decoder recalibrated at that point. *)
VerificationTest[
    {Expand[QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[qecP]], "Decoder" -> {"MaximumLikelihood", 4/5}]],
     QECLogicalErrorRate[bitFlip, QECNoiseModel["BitFlip"[4/5]], "Decoder" -> "MaximumLikelihood"]},
    {1 - 3 qecP^2 + 2 qecP^3, 13/125},
    TestID -> "QEC-11-code-capacity-reference-point-honoured"
]


(* Without noise only the minimum-weight decoder can be built; any other method is
   refused rather than replaced by it. *)
VerificationTest[
    {FailureQ[QECDecoder[QECCode["BitFlipCode"], "Method" -> "Bogus"]],
     FailureQ[QECDecoder[QECCode["BitFlipCode"], "Method" -> "Matching"]],
     QECDecoder[QECCode["BitFlipCode"], "Method" -> "MinimumWeight"]["Method"]},
    {True, True, "MinimumWeight"},
    {QECDecoder::method, QECDecoder::neednoise},
    TestID -> "QEC-11-method-without-noise-refused"
]

(* A reference rate fixes the decoder of noise written in a symbolic rate; numeric
   noise has no rate to set, so the request is refused rather than ignored. *)
VerificationTest[
    {FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], QECNoiseModel["BitFlip"[1/10]], "Decoder" -> {"MaximumLikelihood", 4/5}]],
     QECLogicalErrorRate[QECCode["BitFlipCode"], QECNoiseModel["BitFlip"[1/10]], "Decoder" -> {"MaximumLikelihood", Automatic}]},
    {True, 7/250},
    {QECLogicalErrorRate::decoderref},
    TestID -> "QEC-11-reference-rate-needs-symbolic-noise"
]

(* A likelihood decoder object is refused when its table would pass the limit, and
   never hands back an unevaluated lookup. *)
VerificationTest[
    Block[{$QECExactDetectorLimit = 4},
        FailureQ[QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], QECNoiseModel["Circuit"[1/1000]], 1], "Method" -> "MaximumLikelihood"]]],
    True,
    {QECLogicalErrorRate::detbig},
    TestID -> "QEC-14-likelihood-decoder-object-refused-past-limit"
]

(* A minimum-weight decoder of another code is refused in a noisy experiment. *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], QECNoiseModel["Circuit"[1/100]], "Rounds" -> 1,
        "Decoder" -> QECDecoder[QECCode["Surface"[3]]]]],
    True,
    {QECDecoder::othercode},
    TestID -> "QEC-11-foreign-minimum-weight-decoder-refused"
]

(* The Steane code built as the CSS code of the Hamming matrix is the same stabilizer
   group with other generators.  Its minimum-weight and maximum-likelihood decoders
   score the Steane code exactly as the Steane code's own; a decoding function reads
   its own generators' syndromes and is refused. *)
qecSteaneAsCSS = QECCode["CSS"[Symbol["Wolfram`QuantumFramework`QEC`PackageScope`classicalHammingMatrix"][3]]];

VerificationTest[
    {qecSteaneAsCSS == steane, qecSteaneAsCSS[[1]] === steane[[1]]},
    {True, False},
    TestID -> "QEC-11-equal-code-other-generators"
]

VerificationTest[
    QECLogicalErrorRate[steane, QECNoiseModel["Circuit"[1/100]], "Rounds" -> 1, "Decoder" -> QECDecoder[qecSteaneAsCSS]] ===
        QECLogicalErrorRate[steane, QECNoiseModel["Circuit"[1/100]], "Rounds" -> 1, "Decoder" -> QECDecoder[steane]],
    True,
    TestID -> "QEC-11-equal-code-minimum-weight-decoder-accepted-circuit"
]

VerificationTest[
    {Expand[QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[qecSteaneAsCSS]] - QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[steane]]],
     Expand[QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[qecSteaneAsCSS, dep]] - QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[steane, dep]]]},
    {0, 0},
    TestID -> "QEC-11-equal-code-decoders-accepted-capacity"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[steane, dep, "Decoder" -> QECDecoder[qecSteaneAsCSS, Function[s, "IIIIIII"]]]],
    True,
    {QECDecoder::othergens},
    TestID -> "QEC-11-equal-code-decoding-function-refused"
]

(* A decoder is chosen at a rate a channel can have.  Any other reference is refused, for
   data noise and for circuit noise, and by the threshold built on the same rates. *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], QECNoiseModel["BitFlip"[qecP]], "Decoder" -> {"MaximumLikelihood", #}]] & /@ {2, {qecP -> 3}},
    {True, True},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-Decoder-impossible-reference-refused"
]

VerificationTest[
    {FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], QECNoiseModel["Circuit"[qecP]], "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 0}]],
     FailureQ[QECThreshold["Repetition"[{3, 5}], QECNoiseModel["BitFlip"[qecP]], "Decoder" -> {"MaximumLikelihood", 2}]]},
    {True, True},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-Decoder-impossible-reference-refused-by-circuit-and-threshold"
]

(* On either side of 1/2 the bit-flip code's best correction changes, and it changes there
   exactly: the failure rate is the smaller of the two codings' however close to 1/2. *)
VerificationTest[
    QECLogicalErrorRate[QECCode["BitFlipCode"], QECNoiseModel["BitFlip"[#]]] - Min[3 #^2 - 2 #^3, 1 - 3 #^2 + 2 #^3] & /@
        {1/2 + 10^-20, 1/2 - 10^-20, 1/2, 1/10},
    {0, 0, 0, 0},
    TestID -> "QEC-Decoder-maximum-likelihood-exact-next-to-one-half"
]

(* At a reference p > 1 every outcome of circuit noise can still have a rate below 1, but
   the outcomes of one location cannot add up to more than 1. *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode["BitFlipCode"], QECNoiseModel["Circuit"[qecP]], 1]},
        FailureQ[m["LogicalErrorRate", {"MaximumLikelihood", qecP -> #}]] & /@ {2, 5/4, 1/1000}],
    {True, True, False},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-Decoder-impossible-location-total-refused"
]

(* A reference rate of 0.5 is 1/2, where the two corrections tie exactly and the first is
   taken: by enumeration, and from the detector model of a circuit. *)
VerificationTest[
    With[{circuit = "R 0 1\nX_ERROR(0.1) 0\nM 0 1\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-2]"},
        Function[f, SameQ @@ f /@ {1/2, 0.5}] /@ {
            Function[r, QECLogicalErrorRate[QECCode["BitFlipCode"], QECNoiseModel["BitFlip"[7 qecP/10]], "Decoder" -> {"MaximumLikelihood", r}]],
            Function[r, QECCircuit[circuit, 1/10 -> 5 qecP/12]["DetectorModel"]["LogicalErrorRate", {"MaximumLikelihood", r}]],
            Function[r, QECCircuit[circuit, 1/10 -> qecP^2]["DetectorModel"]["LogicalErrorRate", {"MaximumLikelihood", r}, All]]
        }],
    {True, True, True},
    TestID -> "QEC-Decoder-decimal-reference-is-a-fraction"
]
