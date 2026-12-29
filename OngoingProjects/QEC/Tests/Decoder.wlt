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

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

(* The row functions and helpers that Pauli strings and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliString = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";


bitFlip = QECCode["BitFlipCode"];
five = QECCode["5QubitCode"];
steane = QECCode["SteaneCode"];
dep = "Depolarizing"[qecP];
circuit = "Circuit"[1/1000];

bitFlipDem = QECDetectorModel[bitFlip, circuit, 1];
fiveTransversal = QECDetectorModel[five, circuit, 1, "Extraction" -> "Transversal"];


(* ============================================================================
   One return type
   ============================================================================ *)

VerificationTest[
    {Head[QECLogicalErrorRate[steane, "Depolarizing"[1/10]]],
     Head[QECLogicalErrorRate[bitFlip, circuit, "Rounds" -> 1]]},
    {Rational, Rational},
    TestID -> "QEC-Decoder-rate-is-a-number-at-every-level"
]

VerificationTest[
    Keys[QECLogicalErrorRate[steane, dep, All, "Decoder" -> #]] & /@ {"MinimumWeight", "MaximumLikelihood"},
    {{"Rate", "Acceptance", "Failure", "Decision"}, {"Rate", "Acceptance", "Failure", "NearTies", "Decision"}},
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
    Keys[QECLogicalErrorRate[bitFlip, "BitFlip"[1/10], 1000, All]],
    {"Rate", "Acceptance", "Accepted", "Shots", "Decision"},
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
    {{"Rate", "Acceptance", "Accepted", "Shots", "Decision"}, 1., True},
    TestID -> "QEC-Decoder-detector-model-samples"
]

VerificationTest[
    FailureQ[QECDetectorModel[bitFlip, "Circuit"[qecP], 1]["LogicalErrorRate", 100]],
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
    With[{noise = qecNoise["Depolarizing"[1/10]]},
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

(* THE herald test.  The table is made from the runs that are kept: the same model with its
   heralds ignored decodes some patterns differently. *)
VerificationTest[
    With[{table = QECDecoder[QECDetectorModel[#]]["Table"] &, a = First[fiveTransversal]},
        {fiveTransversal["Heralds"] > 0, table[a] =!= table[Join[a, <|"HeraldMatrix" -> (ConstantArray[{}, Length[#]] &[a["Probabilities"]]), "Heralds" -> 0|>]]}
    ],
    {True, True},
    TestID -> "QEC-Decoder-detector-model-keeps-the-herald-filter"
]

VerificationTest[
    QECDecoder[five, circuit, "Rounds" -> 1, "Extraction" -> "Transversal"]["Method"],
    "MaximumLikelihood",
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
    Simplify[QECLogicalErrorRate[bitFlip, "BitFlip"[qecP],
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
    {FailureQ[qecWrongDecoder["Table"]], FailureQ[QECLogicalErrorRate[bitFlip, "BitFlip"[qecP], "Decoder" -> qecWrongDecoder]]},
    {True, True},
    {QECDecoder::wrongsyn, QECDecoder::wrongsyn},
    TestID -> "QEC-Decoder-wrong-syndrome-correction-refused-by-exact-rate"
]

(* refused before any sample is drawn: the random state is untouched *)
VerificationTest[
    {FailureQ[SeedRandom[7]; QECLogicalErrorRate[bitFlip, "BitFlip"[1/10], 2000, "Decoder" -> qecWrongDecoder]],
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
        {dec[{0, 1}], Expand[QECLogicalErrorRate[bitFlip, "BitFlip"[qecP], "Decoder" -> dec]]}
    ],
    {"XXI", Expand[1 - (1 - qecP)^3 - 2 qecP (1 - qecP)^2 - qecP^2 (1 - qecP)]},
    TestID -> "QEC-Decoder-valid-syndrome-wrong-class-is-a-logical-failure"
]

(* the deliberate Missing stays an unanswered syndrome, counted as failure, exactly *)
VerificationTest[
    Expand[QECLogicalErrorRate[bitFlip, "BitFlip"[qecP],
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
    {FailureQ[QECDecoder[bitFlip, "BitFlip"[qecP], "Method" -> "NoSuchMethod"]],
     FailureQ[QECDecoder[bitFlipDem, "Method" -> "NoSuchMethod"]]},
    {True, True},
    {QECDecoder::method, QECDecoder::method},
    TestID -> "QEC-11-unknown-method-refused"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[bitFlip, "BitFlip"[qecP], "Decoder" -> "NoSuchDecoder"]],
    True,
    {QECLogicalErrorRate::decoder},
    TestID -> "QEC-11-unknown-decoder-refused-at-code-capacity"
]

(* Minimum weight asked of a code and noise is minimum weight. *)
VerificationTest[
    QECDecoder[bitFlip, "BitFlip"[qecP], "Method" -> "MinimumWeight"]["Method"],
    "MinimumWeight",
    TestID -> "QEC-11-minimum-weight-method-kept"
]

(* A decoder built from one detector model keeps its rule.  It scores an
   experiment with the same code, rounds, extraction and basis at other rates
   exactly as its frozen table would, and it refuses an experiment of another
   shape rather than being rebuilt for it. *)
VerificationTest[
    With[{dec = QECDecoder[QECDetectorModel[bitFlip, circuit, 1]],
            other = qecNoise["Circuit"[<|"TwoQubit" -> 1/100, "Measurement" -> 1/1000|>]]},
        QECLogicalErrorRate[bitFlip, other, "Rounds" -> 1, "Decoder" -> dec] ==
            QECDetectorModel[bitFlip, other, 1]["LogicalErrorRate", dec["Table"]]],
    True,
    TestID -> "QEC-11-frozen-decoder-scores-other-rates"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[bitFlip, circuit, "Rounds" -> 1,
        "Decoder" -> QECDecoder[QECDetectorModel[QECCode["Surface"[3]], circuit, 1], "Method" -> {"Matching", "Approximate" -> True}]]],
    True,
    {QECDetectorModel::othermodel},
    TestID -> "QEC-11-matching-decoder-of-another-experiment-refused"
]

(* At code capacity the basis chooses the logical readout that is scored.  Phase
   flips on the bit-flip code never change its Z readout, and change its X readout
   whenever an odd number of qubits flips. *)
VerificationTest[
    Expand[Refine[QECLogicalErrorRate[bitFlip, "PhaseFlip"[qecP], "Basis" -> #] & /@ {All, "X", "Z"}, 0 < qecP < 1/2]],
    {3 qecP - 6 qecP^2 + 4 qecP^3, 3 qecP - 6 qecP^2 + 4 qecP^3, 0},
    TestID -> "QEC-11-code-capacity-basis-phase-flips"
]

VerificationTest[
    Expand[Refine[QECLogicalErrorRate[bitFlip, "BitFlip"[qecP], "Basis" -> #] & /@ {All, "X", "Z"}, 0 < qecP < 1/2]],
    {3 qecP^2 - 2 qecP^3, 0, 3 qecP^2 - 2 qecP^3},
    TestID -> "QEC-11-code-capacity-basis-bit-flips"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[bitFlip, "PhaseFlip"[qecP], "Basis" -> "nonsense"]],
    True,
    {QECCircuit::basis},
    TestID -> "QEC-11-code-capacity-unknown-basis-refused"
]

(* A likelihood decoder with a reference point is fixed there.  Read at bit-flip
   probability 4/5 it bets on the complement of the majority, and its rate as a
   function of p is 1 - 3 p^2 + 2 p^3; at p = 4/5 that is 13/125, the rate of the
   decoder recalibrated at that point. *)
VerificationTest[
    {Expand[QECLogicalErrorRate[bitFlip, "BitFlip"[qecP], "Decoder" -> {"MaximumLikelihood", 4/5}]],
     QECLogicalErrorRate[bitFlip, "BitFlip"[4/5], "Decoder" -> "MaximumLikelihood"]},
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
    {FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[1/10], "Decoder" -> {"MaximumLikelihood", 4/5}]],
     QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[1/10], "Decoder" -> {"MaximumLikelihood", Automatic}]},
    {True, 7/250},
    {QECLogicalErrorRate::decoderref},
    TestID -> "QEC-11-reference-rate-needs-symbolic-noise"
]

(* A likelihood decoder object is refused when both its table and the calculation for one
   record would pass the limit, and never hands back an unevaluated lookup. *)
VerificationTest[
    Block[{$QECExactDetectorLimit = 4},
        FailureQ[QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/1000], 1], "Method" -> "MaximumLikelihood"]]],
    True,
    {QECLogicalErrorRate::carried},
    TestID -> "QEC-14-likelihood-decoder-object-refused-past-limit"
]

(* A minimum-weight decoder of another code is refused. *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], "Depolarizing"[1/100],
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
    QECLogicalErrorRate[steane, "Depolarizing"[1/100], "Rounds" -> 2, "Decoder" -> QECDecoder[qecSteaneAsCSS]] ===
        QECLogicalErrorRate[steane, "Depolarizing"[1/100], "Rounds" -> 2, "Decoder" -> QECDecoder[steane]],
    True,
    TestID -> "QEC-11-equal-code-minimum-weight-decoder-accepted-cycles"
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
    FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[qecP], "Decoder" -> {"MaximumLikelihood", #}]] & /@ {2, {qecP -> 3}},
    {True, True},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-Decoder-impossible-reference-refused"
]

VerificationTest[
    {FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[qecP], "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 0}]],
     FailureQ[QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP], "Decoder" -> {"MaximumLikelihood", 2}]]},
    {True, True},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-Decoder-impossible-reference-refused-by-circuit-and-threshold"
]

(* On either side of 1/2 the bit-flip code's best correction changes, and it changes there
   exactly: the failure rate is the smaller of the two codings' however close to 1/2. *)
VerificationTest[
    QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[#]] - Min[3 #^2 - 2 #^3, 1 - 3 #^2 + 2 #^3] & /@
        {1/2 + 10^-20, 1/2 - 10^-20, 1/2, 1/10},
    {0, 0, 0, 0},
    TestID -> "QEC-Decoder-maximum-likelihood-exact-next-to-one-half"
]

(* At a reference p > 1 every outcome of circuit noise can still have a rate below 1, but
   the outcomes of one location cannot add up to more than 1. *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[qecP], 1]},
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
            Function[r, QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[7 qecP/10], "Decoder" -> {"MaximumLikelihood", r}]],
            Function[r, QECCircuit[circuit, 1/10 -> 5 qecP/12]["DetectorModel"]["LogicalErrorRate", {"MaximumLikelihood", r}]],
            Function[r, QECCircuit[circuit, 1/10 -> qecP^2]["DetectorModel"]["LogicalErrorRate", {"MaximumLikelihood", r}, All]]
        }],
    {True, True, True},
    TestID -> "QEC-Decoder-decimal-reference-is-a-fraction"
]


(* ============================================================================
   A decoder for noise with symbols
   ============================================================================ *)

(* Three bits that flip with probability p.  The likelier of the two explanations of a syndrome is the
   single flip up to p = 1/2 and the double flip above it. *)
VerificationTest[
    With[{d = QECDecoder[QECCode["BitFlipCode"], "BitFlip"[qecP]]}, {d[{1, 0}], d["Decode", {1, 1}], d["Table"][{0, 0}], d["ReferenceRates"]}],
    {Piecewise[{{"XII", qecP <= 1/2}}, "IXX"], Piecewise[{{"IXI", qecP <= 1/2}}, "XIX"], Piecewise[{{"III", qecP <= 1/2}}, "XXX"], {}},
    TestID -> "QEC-Decoder-one-correction-for-each-range-of-the-rate"
]

(* A number put in before, into the decoder, or into its answers gives the same corrections; at the
   ends 0 and 1 this is so for the decoder itself, since some records cannot occur there. *)
symbolicAnswers[make_, values_] := With[{d = make[qecP]}, {table = Values[d["Table"]]},
    Table[With[{numeric = Values[make[v]["Table"]]},
        {Values[(d /. qecP -> v)["Table"]] === numeric, v == 0 || v == 1 || (# /. qecP -> v & /@ table) === numeric}], {v, values}]];

VerificationTest[
    {symbolicAnswers[QECDecoder[QECCode["5QubitCode"], "Depolarizing"[#]] &, {0, 1/1000, 1/3, 1/2, 3/4, 9/10, 1}],
     symbolicAnswers[QECDecoder[QECCode["SteaneCode"], <|"X" -> #/10, "Z" -> #|>] &, {0, 1/1000, 1/3, 1/2, 9/10}],
     symbolicAnswers[QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[#], 1]] &, {0, 1/1000, 1/3, 3/4, 1}]},
    {ConstantArray[True, {7, 2}], ConstantArray[True, {5, 2}], ConstantArray[True, {5, 2}]},
    TestID -> "QEC-Decoder-a-number-before-or-after"
]

VerificationTest[
    With[{c = QECCode["SteaneCode"], names = {"X", "Y", "Z"}, vars = {qecX, qecY, qecZ}},
        {table = Values[QECDecoder[c, AssociationThread[names, vars]]["Table"]]},
        Table[(# /. Thread[vars -> v] & /@ table) === Values[QECDecoder[c, AssociationThread[names, v]]["Table"]],
            {v, {{1/50, 1/70, 1/90}, {1/5, 1/7, 1/3}, {1/10, 1/10, 1/10}, {1/100, 1/3, 1/100}}}]],
    {True, True, True, True},
    TestID -> "QEC-Decoder-three-symbols"
]

(* One record is answered as the table answers it. *)
VerificationTest[
    With[{d = QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[qecP], 1]]}, {table = d["Table"]},
        AllTrue[Keys[table], d[#] === table[#] &]],
    True,
    TestID -> "QEC-Decoder-one-record-as-in-the-table"
]

(* Its failure rate and logical channel are those of the best decision. *)
VerificationTest[
    With[{c = QECCode["5QubitCode"], n = "Depolarizing"[qecP]}, {d = QECDecoder[c, n]},
        {QECLogicalErrorRate[c, n, "Decoder" -> d] === QECLogicalErrorRate[c, n],
         c["LogicalPauliProbabilities", n, "Decoder" -> d] === c["LogicalPauliProbabilities", n],
         QECLogicalErrorRate[c, "Depolarizing"[1/9], "Decoder" -> (d /. qecP -> 1/9)] === QECLogicalErrorRate[c, "Depolarizing"[1/9]]}],
    {True, True, True},
    TestID -> "QEC-Decoder-symbolic-decoder-has-the-best-rate"
]

(* It has one correction for each range, so it is not scored where one table is needed. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"]}, {d = QECDecoder[c, "BitFlip"[qecP]]},
        First /@ {QECLogicalErrorRate[c, "BitFlip"[1/10], "Decoder" -> d], QECLogicalErrorRate[c, "BitFlip"[1/10], 1000, "Decoder" -> d]}],
    {"symbolic", "symbolic"},
    {QECDecoder::symbolic, QECDecoder::symbolic},
    TestID -> "QEC-Decoder-symbolic-decoder-needs-numbers-elsewhere"
]

VerificationTest[
    First[QECDecoder[QECDetectorModel[QECCode["5QubitCode"], "Circuit"[qecP], 6]][ConstantArray[0, 28]]],
    "symbolbig",
    {QECLogicalErrorRate::symbolbig},
    TestID -> "QEC-Decoder-a-symbolic-record-past-the-limit"
]

(* The size of one record's answer is bounded as that of the table is. *)
VerificationTest[
    First[QECDecoder[QECDetectorModel[QECCode["5QubitCode"],
        "Circuit"[<|"OneQubit" -> qecA, "TwoQubit" -> qecB, "Measurement" -> qecC, "Reset" -> qecD, "Idle" -> qecE|>], 1]][{1, 0, 0, 1, 0, 0, 0, 0}]],
    "symbolbig",
    {QECLogicalErrorRate::symbolbig},
    TimeConstraint -> 20,
    TestID -> "QEC-Decoder-one-record-with-five-symbols"
]

(* The same noise written in another way is the same experiment. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"]},
        {QECLogicalErrorRate[c, <|"X" -> qecP, "Z" -> 1/10|>, "Decoder" -> (QECDecoder[c, <|"X" -> qecP, "Z" -> qecQ|>] /. qecQ -> 1/10)] ===
            QECLogicalErrorRate[c, <|"X" -> qecP, "Z" -> 1/10|>],
         QECLogicalErrorRate[c, <|"I" -> 1 - qecP, "X" -> qecP|>, "Decoder" -> QECDecoder[c, "BitFlip"[qecP]]] === QECLogicalErrorRate[c, "BitFlip"[qecP]]}],
    {True, True},
    TestID -> "QEC-Decoder-the-same-noise-written-differently"
]

(* With 0.01 beside 49/50 nothing happens as often as the X error, so the classes 1 and 3 tie and the
   lower one is taken, whether the number is put in before or after. *)
VerificationTest[
    With[{c = QECCode[{"ZX"}]}, {noise = {<|"X" -> 0.01, "Y" -> #|>, <|"X" -> 0.02, "Y" -> # - 1/50|>} &},
        {QECDecoder[c, #][{1}] & /@ noise[49/50], (QECDecoder[c, #] /. qecP -> 49/50)[{1}] & /@ noise[qecP], QECDecoder[c, #][{1}] /. qecP -> 49/50 & /@ noise[qecP],
         Round[Lookup[c["LogicalPauliProbabilities", First[noise[49/50]]], {"X", "Y"}], 10^-10]}],
    {{"XI", "XI"}, {"XI", "XI"}, {"XI", "XI"}, {1/10000, 99/10000}},
    TestID -> "QEC-Decoder-a-tie-between-decimal-rates"
]

(* The report on the progress of a calculation does not interrupt its steps: these root searches ended in
   a memory failure when it did. *)
VerificationTest[
    With[{scope = "Wolfram`QuantumFramework`QEC`PackageScope`", private = "Wolfram`QuantumFramework`QEC`Transform`PackagePrivate`"},
        {a = First[QECDetectorModel[QECCode["SteaneCode"], "Circuit"[qecP], 1]]},
        {rows = DeleteDuplicates[Symbol[private <> "classProbabilities"][a, All]][[;; 250]]},
        {classes = Symbol[scope <> "progressMap"][Symbol[private <> "classOf"][qecP, {qecP, 1 - qecP}], rows, "Comparing the classes of each record"]},
        MapThread[Function[{class, row}, (class /. qecP -> 1/50) === First[Ordering[row /. qecP -> 1/50, -1]] - 1], {classes, rows}] // Tally],
    {{True, 250}},
    TestID -> "QEC-Decoder-the-progress-report-does-not-disturb"
]

(* Bit flips and phase flips have the same list of probabilities and are different experiments. *)
VerificationTest[
    With[{c = QECCode["5QubitCode"]},
        {d = QECDecoder[c, {"BitFlip"[qecP], "MeasurementError" -> qecQ}, "Rounds" -> 1],
         rate = QECLogicalErrorRate[c, {#1, "MeasurementError" -> #2}, "Rounds" -> 1, "Decoder" -> #3] &},
        {First[rate["PhaseFlip"[qecP], qecQ, d]],
         (rate["BitFlip"[qecP], qecQ, d] /. {qecP -> 1/100, qecQ -> 1/50}) === rate["BitFlip"[1/100], 1/50, Automatic]}],
    {"symbolic", True},
    {QECDecoder::symbolic},
    TestID -> "QEC-Decoder-other-noise-with-the-same-probabilities"
]

VerificationTest[
    With[{c = QECCode["BitFlipCode"]},
        {First[QECLogicalErrorRate[c, "Circuit"[<|"TwoQubit" -> qecP|>], "Rounds" -> 1, "Decoder" -> QECDecoder[c, "Circuit"[qecP], "Rounds" -> 1]]]}],
    {"symbolic"},
    {QECDecoder::symbolic},
    TestID -> "QEC-Decoder-other-noise-with-fewer-faults"
]

VerificationTest[
    With[{c = QECCode["BitFlipCode"]},
        QECLogicalErrorRate[c, "BitFlip"[1 - 1/(1 + qecP)], "Decoder" -> QECDecoder[c, "BitFlip"[qecP/(1 + qecP)]]] /. qecP -> 1/9],
    QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[1/10]],
    TestID -> "QEC-Decoder-the-same-fraction-written-differently"
]

(* 0.7 beside a symbol leaves 0.3 - p, so at p = 3/20 the classes 0 and 1 tie. *)
VerificationTest[
    With[{c = QECCode[{"ZX"}]}, {tie = Function[{noise, v}, {QECDecoder[c, noise /. qecP -> v][{0}], (QECDecoder[c, noise] /. qecP -> v)[{0}], QECDecoder[c, noise][{0}] /. qecP -> v}]},
        {tie[<|"X" -> qecP, "Z" -> #|>, (1 - Rationalize[#])/2] & /@ {0.7, 0.94, 0.98}, tie[<|"X" -> qecP, "Y" -> 0.1, "Z" -> 0.7|>, 1/10]}],
    {{{"II", "II", "II"}, {"II", "II", "II"}, {"II", "II", "II"}}, {"II", "II", "II"}},
    TestID -> "QEC-Decoder-a-tie-between-a-decimal-and-a-symbol"
]

(* Codes with many logical qubits: a record has 256 classes with 136 different probabilities, and the largest
   one is found without comparing all pairs.  At p = 15/16 all classes are equally probable, and the lowest counts. *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode[{"XXXXXX", "ZZZZZZ"}], "Circuit"[qecP], 1], rates = {1/1000, 1/20, 1/3, 15/16}},
        {t = QECDecoder[m]["Table"]},
        (Values[t] /. qecP -> #) === Values[QECDecoder[m /. qecP -> #]["Table"]] & /@ rates],
    {True, True, True, True},
    TimeConstraint -> 60,
    TestID -> "QEC-Decoder-a-table-with-four-logical-qubits"
]

(* One record of a code with eight logical qubits: one pass over the records and not one array for each of 65536 classes. *)
VerificationTest[
    With[{m = QECDetectorModel[QECCode[{"XXXXXXXXXX", "ZZZZZZZZZZ"}], {"BitFlip"[qecP], "MeasurementError" -> qecP}, 1]},
        {record = QECDecoder[m][{1, 0, 0, 0}]},
        {(record /. qecP -> 1/100) === QECDecoder[m /. qecP -> 1/100][{1, 0, 0, 0}], MaxMemoryUsed[QECDecoder[m][{0, 1, 0, 0}]] < 10^9}],
    {True, True},
    TimeConstraint -> 60,
    TestID -> "QEC-Decoder-one-record-with-eight-logical-qubits"
]

(* The largest of several polynomials, also where two only touch, against its value at many points. *)
VerificationTest[
    BlockRandom[SeedRandom[4]; With[
        {private = "Wolfram`QuantumFramework`QEC`Transform`PackagePrivate`"},
        {classOf = Symbol[private <> "classOf"][qecP, {qecP, 1 - qecP}], points = Range[0, 60] / 60},
        AllTrue[Range[20], Function[k, With[
            {row = Join[{1/2}, Table[Expand[RandomInteger[{-3, 3}, 4] . qecP^Range[0, 3] / 2], 6], Table[Expand[1/2 - j (qecP - j/12)^2 (qecP - 1/2)^2], {j, 6}]] + 5},
            {class = classOf[row]},
            AllTrue[points, Function[v, With[{values = row /. qecP -> v}, (class /. qecP -> v) === First[FirstPosition[values, Max[values]]] - 1]]]]]]]],
    True,
    TestID -> "QEC-Decoder-the-largest-of-many-polynomials"
]

(* The rounding of a product of decimals does not break a tie: 0.1 0.1 is read as 1/100. *)
VerificationTest[
    With[{c = QECCode[{"ZX"}]}, {noise = <|"X" -> 0.1 #, "Z" -> #^2|> &},
        {QECDecoder[c, noise[1/10]][{1}], (QECDecoder[c, noise[qecP]] /. qecP -> 1/10)[{1}], QECDecoder[c, noise[qecP]][{1}] /. qecP -> 1/10}],
    {"IZ", "IZ", "IZ"},
    TestID -> "QEC-Decoder-a-tie-with-a-decimal-factor"
]

(* One syndrome of a code with five logical qubits, whose 1024 classes have 1006 different probabilities,
   is answered without the table of the other syndromes. *)
VerificationTest[
    With[{c = QECCode[{"YZYIZYXIYZ", "XXXIXZZZYZ", "IYXZYIXZZZ", "XYIYIZZYYI", "IYIYIYXIIY"}], noise = <|"X" -> #/2, "Y" -> #/7, "Z" -> #/10|> &},
        {answer = QECDecoder[c, noise[qecP]][{1, 0, 0, 0, 0}]},
        (answer /. qecP -> #) === QECDecoder[c, noise[#]][{1, 0, 0, 0, 0}] & /@ {1/100, 3/5, 1}],
    {True, True, True},
    TimeConstraint -> 100,
    TestID -> "QEC-Decoder-one-syndrome-with-five-logical-qubits"
]
