(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Matching.wlt

   The native minimum-weight perfect matching decoder (Got26 sec. 17.2),
   QECDecoder[..., "Method" -> "Matching"] and "Decoder" -> "Matching".

   What each group is checked against.
   - The matcher itself: on codes small enough to decode by every other means,
     matching must give the rate those give -- the binomial tail on the
     repetition code, the maximum-likelihood polynomial on the surface code
     under bit flips -- and every one of the 256 syndromes of the d = 3 surface
     code must come back as a correction with that syndrome.
   - The graph it builds from a detector model: on a CSS code a fault is split
     into its X part and its Z part, so no edge joins an X-check detector to a
     Z-check detector; and the decoder on that graph reproduces PyMatching on
     the same circuit (StimCrossCheck, November 2026: Z-bar fails in 0.443 % of
     shots of the d = 3 surface code at circuit level 1/500, three rounds).
   - What it refuses: a code where one single-qubit error trips three checks is
     a hypergraph, and the refusal is the same at every noise level.
   - That it scales: past d = 3, where nothing in the layer could decode before,
     the bit-flip rates of d = 3 and d = 5 cross.

   Everything here runs on bare Wolfram; the PyMatching number is pinned, not
   recomputed.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";
qecDemMatching = Symbol[qecScope <> "demMatching"];
qecDemRowKeys = Symbol[qecScope <> "demRowKeys"];
qecDemGroups = Symbol[qecScope <> "demGroups"];
qecDecoderLookup = Symbol[qecScope <> "decoderLookup"];
qecMatchingLookup = Symbol[qecScope <> "matchingLookup"];
qecPauliVector = Symbol[qecScope <> "pauliVector"];
qecPauliString = Symbol[qecScope <> "pauliString"];

rep5 = QECCode["Repetition"[5]];
surface3 = QECCode["Surface"[3]];
bitFlip = "BitFlip"[qecP];
circuit500 = "Circuit"[1/500];

(* a Y on the surface code fires more than two checks, which matching can only approximate *)
qecApproximate = {"Matching", "Approximate" -> True};
surfaceDecoder = QECDecoder[surface3, "Depolarizing"[1/100], "Method" -> qecApproximate];
surfaceModel = QECDetectorModel[surface3, circuit500, 3];

(* Sample a detector model the way the sampled rate does, decode with matching,
   and give the failure rate of each observable bit separately: bit 0 is the Zbar
   product (flipped by X errors, what a memory-Z experiment reads), bit 1 the Xbar
   one. *)
perObservableFailure[dem_QECDetectorModel, count_Integer] := Module[
    {a = First[dem], d, o, h, dKeys, oKeys, detectors, observables, predicted},
    {d, o, h} = qecDemRowKeys[a];
    dKeys = Prepend[d, 0];
    oKeys = Prepend[o, 0];
    {detectors, observables} = Transpose @ Map[
        Function[rows,
            With[{p = N[a["Probabilities"][[rows]]]},
                With[{draw = RandomChoice[Append[p, 1 - Total[p]] -> Append[rows, 0], count]},
                    {dKeys[[draw + 1]], oKeys[[draw + 1]]}
                ]
            ]
        ],
        qecDemGroups[a]
    ];
    detectors = Fold[BitXor, 0, detectors];
    observables = Fold[BitXor, 0, observables];
    predicted = Lookup[qecDecoderLookup[qecMatchingLookup[qecDemMatching[a, True]], detectors], detectors, -1];
    Table[
        N @ Mean[MapThread[Boole[BitAnd[#1, 2^b] =!= BitAnd[#2, 2^b]] &, {predicted, observables}]],
        {b, 0, 1}
    ]
]


(* ============================================================================
   The matcher, against decoders it must agree with
   ============================================================================ *)

(* Matching on a line is majority voting: the rate is the binomial tail. *)
VerificationTest[
    Simplify[
        QECLogicalErrorRate[rep5, bitFlip, "Decoder" -> "Matching"] -
            Sum[Binomial[5, j] qecP^j (1 - qecP)^(5 - j), {j, 3, 5}]
    ],
    0,
    TestID -> "QEC-Matching-repetition-code-is-the-binomial-tail"
]

(* Under bit flips the surface code's X errors are a graph problem exactly, and
   matching is the maximum-likelihood decoder's equal. *)
VerificationTest[
    Simplify[
        QECLogicalErrorRate[surface3, bitFlip, "Decoder" -> "Matching"] -
            QECLogicalErrorRate[surface3, bitFlip],
        0 < qecP < 1/2
    ],
    0,
    TestID -> "QEC-Matching-surface-bit-flip-equals-maximum-likelihood"
]

VerificationTest[
    AllTrue[Tuples[{0, 1}, 8], surface3["Syndrome", surfaceDecoder["Decode", #]] === # &],
    True,
    TestID -> "QEC-Matching-every-syndrome-gets-a-matching-correction"
]

(* Every single-qubit X and Z is corrected up to a stabilizer. *)
VerificationTest[
    Module[{n = 9, singles},
        singles = Flatten[Table[StringJoin[ReplacePart[ConstantArray["I", n], q -> l]], {q, n}, {l, {"X", "Z"}}]];
        AllTrue[singles,
            Function[e, With[{c = surfaceDecoder["Decode", surface3["Syndrome", e]]},
                surface3["StabilizerMemberQ", qecPauliString[Append[
                    BitXor[Most[qecPauliVector[e]], Most[qecPauliVector[c]]], 0]]]
            ]]
        ]
    ],
    True,
    TestID -> "QEC-Matching-corrects-every-single-qubit-error"
]

VerificationTest[
    {surfaceDecoder["Method"], Head[surfaceDecoder["Graph"]], Length[surfaceDecoder["Table"]],
     surfaceDecoder["Decode", {0, 0, 0, 0, 1, 0, 0, 0}]},
    {{"Matching", "Approximate" -> True}, Graph, 256, "XIIIIIIII"},
    TestID -> "QEC-Matching-decoder-object"
]


(* ============================================================================
   The graph from a detector model
   ============================================================================ *)

(* Detector (round, i) is check i; surface-code checks 1-4 are X type, 5-8 Z. *)
VerificationTest[
    With[{m = qecDemMatching[First[surfaceModel], True]},
        With[{zType = Function[det, Mod[det - 1, 8] + 1 > 4]},
            {m["Detectors"], m["DroppedMechanisms"],
             Count[Keys[m["Edges"]], {u_, v_} /; v <= 32 && zType[u] =!= zType[v]]}
        ]
    ],
    {32, 0, 0},
    TestID -> "QEC-Matching-detector-graph-splits-X-from-Z"
]

(* PyMatching on Stim's graph of the same circuit: 0.00443 (two million shots).
   200 000 shots puts the standard error near 0.00015, so the window is four of it. *)
VerificationTest[
    BlockRandom[SeedRandom[11];
        With[{f = perObservableFailure[surfaceModel, 200000]},
            {0.0038 < f[[1]] < 0.0050, f[[2]] < 0.006}
        ]
    ],
    {True, True},
    TestID -> "QEC-Matching-circuit-level-matches-PyMatching"
]

VerificationTest[
    With[{dec = QECDecoder[surfaceModel, "Method" -> qecApproximate]},
        {dec["Method"], dec["Decode", ConstantArray[0, 32]], Head[dec["DetectorModel"]]}
    ],
    {{"Matching", "Approximate" -> True}, {0, 0}, QECDetectorModel},
    TestID -> "QEC-Matching-detector-model-decoder-object"
]

VerificationTest[
    BlockRandom[SeedRandom[12];
        0.004 < QECLogicalErrorRate[surface3, circuit500, 50000, "Rounds" -> 3, "Decoder" -> qecApproximate] < 0.012
    ],
    True,
    TestID -> "QEC-Matching-rate-through-the-public-entry-point"
]


(* ============================================================================
   Refusals
   ============================================================================ *)

VerificationTest[
    FailureQ[QECDecoder[QECCode["SteaneCode"], "Depolarizing"[1/100], "Method" -> "Matching"]],
    True,
    {QECDecoder::notgraphlike},
    TestID -> "QEC-Matching-refuses-Steane-at-code-capacity"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[QECCode["SteaneCode"], "Circuit"[1/500], 1000, "Rounds" -> 2, "Decoder" -> "Matching"]],
    True,
    {QECDecoder::notgraphlike},
    TestID -> "QEC-Matching-refuses-Steane-at-circuit-level"
]

(* Its X's and Z's trip two checks each; its Y's trip three. *)
VerificationTest[
    FailureQ[QECDecoder[QECCode["5QubitCode"], "Depolarizing"[1/100], "Method" -> "Matching"]],
    True,
    {QECDecoder::notgraphlike},
    TestID -> "QEC-Matching-refuses-the-5-qubit-code-for-its-Y"
]


(* ============================================================================
   Past d = 3
   ============================================================================ *)

(* Bit flips at code capacity: below the threshold (about 10.3 %) the larger code
   is better, above it worse. *)
VerificationTest[
    BlockRandom[SeedRandom[13];
        Table[
            Less @@ Table[QECLogicalErrorRate[QECCode["Surface"[d]], "BitFlip"[p], 20000, "Decoder" -> "Matching"], {d, {5, 3}}],
            {p, {1/25, 4/25}}
        ]
    ],
    {True, False},
    TestID -> "QEC-Matching-surface-codes-cross-under-bit-flips"
]


(* ============================================================================
   One location, several outcomes
   ============================================================================ *)

(* The outcomes of one noise location are mutually exclusive, so the outcomes that
   put the same flip on the same edge add: a depolarizing location's X and Y both
   flip a Z readout, and their probabilities 1/100 + 1/100 make 1/50.  Only distinct
   locations combine as independent flips, p + q - 2 p q.  In a Z experiment the
   bit-flip model below and the depolarizing one assign the same probability to
   every location, detector pattern and logical flip, so their matching graphs,
   decisions and failure rates must agree. *)
qecMatchingFromMechanisms = Symbol[qecScope <> "matchingFromMechanisms"];
qecZModels = QECDetectorModel[QECCode["BitFlipCode"], #, 2, "Basis" -> "Z"] & /@ {
    qecNoise[{"BitFlip"[1/50], "MeasurementError" -> 199/10000}],
    qecNoise[{"Depolarizing"[3/100], "MeasurementError" -> 199/10000}]};
qecEdgeProbabilities[dem_Association] := #["Probability"] & /@ qecDemMatching[dem]["Edges"];

VerificationTest[
    qecDemMatching[First[Last[qecZModels]]]["Edges"][{1, 7}]["Probability"],
    0.02,
    SameTest -> (Abs[#1 - #2] < 10^-12 &),
    TestID -> "QEC-08-exclusive-outcomes-add"
]

VerificationTest[
    SameQ @@ (qecEdgeProbabilities[First[#]] & /@ qecZModels) || Max[Abs[Subtract @@ (Values[KeySort[qecEdgeProbabilities[First[#]]]] & /@ qecZModels)]] < 10^-12,
    True,
    TestID -> "QEC-08-equivalent-models-same-graph"
]

VerificationTest[
    {SameQ @@ (QECDecoder[#, "Method" -> "Matching"][{1, 0, 0, 1, 0, 0}] & /@ qecZModels),
     Abs[Subtract @@ (QECLogicalErrorRate[QECCode["BitFlipCode"], #, "Rounds" -> 2, "Basis" -> "Z", "Decoder" -> "Matching"] & /@
        {qecNoise[{"BitFlip"[1/50], "MeasurementError" -> 199/10000}], qecNoise[{"Depolarizing"[3/100], "MeasurementError" -> 199/10000}]})] < 10^-12},
    {True, True},
    TestID -> "QEC-08-equivalent-models-same-decisions-and-rate"
]

(* The control: the same two outcomes at two independent locations combine as
   independent flips, 1/100 + 1/100 - 2/100^2. *)
VerificationTest[
    qecDemMatching[Join[First[Last[qecZModels]], <|"Locations" -> Range[Length[First[Last[qecZModels]]["Locations"]]]|>]]["Edges"][{1, 7}]["Probability"],
    0.0198,
    SameTest -> (Abs[#1 - #2] < 10^-12 &),
    TestID -> "QEC-08-independent-locations-combine-by-parity"
]

(* Reordering the rows describes the same noise and gives the same graph. *)
VerificationTest[
    With[{dem = First[Last[qecZModels]]},
        With[{perm = BlockRandom[SeedRandom[7]; RandomSample[Range[Length[dem["Locations"]]]]]},
            Max[Abs[Values[KeySort[qecEdgeProbabilities[dem]]] - Values[KeySort[qecEdgeProbabilities[
                Join[dem, AssociationMap[dem[#][[perm]] &, {"DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Probabilities", "Locations"}]]]]]]]
        ]
    ] < 10^-12,
    True,
    TestID -> "QEC-08-row-order-does-not-matter"
]

VerificationTest[
    With[{dem = First[Last[qecZModels]]},
        With[{split = Join[dem, <|
                "DetectorMatrix" -> Append[dem["DetectorMatrix"], First[dem["DetectorMatrix"]]],
                "ObservableMatrix" -> Append[dem["ObservableMatrix"], First[dem["ObservableMatrix"]]],
                "HeraldMatrix" -> Append[dem["HeraldMatrix"], First[dem["HeraldMatrix"]]],
                "Probabilities" -> Append[ReplacePart[dem["Probabilities"], 1 -> First[dem["Probabilities"]]/2], First[dem["Probabilities"]]/2],
                "Locations" -> Append[dem["Locations"], First[dem["Locations"]]]|>]},
            Max[Abs[Values[KeySort[qecEdgeProbabilities[dem]]] - Values[KeySort[qecEdgeProbabilities[split]]]]]
        ]
    ] < 10^-12,
    True,
    TestID -> "QEC-08-split-outcome-does-not-matter"
]

(* Read in both bases, the approximation sends the X part of each fault to the Z-check edges.
   On the bit-flip code every check is a Z check, so the edges are those of the Z experiment,
   X and Y of one location still adding.  Without it X and Y are two faults on that edge, with
   different logical flips, each with the probability q of an independent fault,
   (1 - 2 q)^2 = 1 - 4/100. *)
VerificationTest[
    With[{both = First[QECDetectorModel[QECCode["BitFlipCode"], {"Depolarizing"[3/100], "MeasurementError" -> 199/10000}, 2]]},
        qecDemMatching[both, #]["Edges"][{1, 7}]["Probability"] & /@ {True, False}
    ],
    {0.02, (1 - Sqrt[0.96]) / 2},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-12 &),
    TestID -> "QEC-08-both-bases-keep-exclusive-outcomes"
]

(* A fault that lights three detectors is split, in the approximation, into graph edges.  Its outcome and
   another outcome of the same location on one of those edges are exclusive, so
   their probabilities add there; at a separate location they combine by parity. *)
VerificationTest[
    With[{graph = qecMatchingFromMechanisms[3, #, True]["Edges"] &},
        {graph[{{{1, 2}, 0, 1/10, 0, "a", 1}, {{3}, 0, 1/10, 0, "b", 2}, {{1, 2, 3}, 0, 1/20, 0, "a", 3}}][{1, 2}]["Probability"],
         graph[{{{1, 2}, 0, 1/10, 0, "a", 1}, {{3}, 0, 1/10, 0, "b", 2}, {{1, 2, 3}, 0, 1/20, 0, "c", 3}}][{1, 2}]["Probability"]}
    ],
    {3/20, 1/10 + 1/20 - 2/200},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-15 &),
    TestID -> "QEC-08-correlated-fault-joins-its-location"
]


(* Two independent flips of one measured qubit, each with probability r, leave it flipped with
   probability u = 2 r (1 - r), and the edge weighs Log[(1 - u)/u], for r near zero or one. *)
VerificationTest[
    Function[r, With[
        {stim = "R 0\nX_ERROR(0.1) 0\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]", u = 2 r (1 - r)},
        Abs[First[PropertyValue[QECDecoder[QECCircuit[stim, 1/10 -> r]["DetectorModel"], "Method" -> "Matching"]["Graph"], EdgeWeight]] - N[Log[(1 - u)/u]]] < 10^-10
    ]] /@ {1/10, 10^-20, 1 - 10^-20},
    {True, True, True},
    TestID -> "QEC-Matching-weight-of-two-independent-flips"
]

(* A rate that is no probability at the reference point is refused on an imported circuit too. *)
VerificationTest[
    First[QECCircuit["R 0\nX_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]", 1/10 -> -qecT]["DetectorModel"]["LogicalErrorRate", #]] & /@
        {"Matching", {"MaximumLikelihood", 1/1000}},
    {"refrate", "refrate"},
    {QECLogicalErrorRate::refrate, QECLogicalErrorRate::refrate},
    TestID -> "QEC-Matching-impossible-reference-of-an-imported-circuit"
]


(* The check fires for X on the first qubit and for Z on the second, which has the larger
   probability by 3/10^18: it decides the correction, so that IZ is put right and XI is not. *)
VerificationTest[
    With[{c = QECCode[{"ZX"}]},
        {d = QECDecoder[c, <|"X" -> 1/50, "Y" -> 1/100, "Z" -> 1/50 + 3/10^18|>, "Method" -> "Matching"]},
        {d[{1}], QECLogicalErrorRate[c, "PhaseFlip"[1/2], "Decoder" -> d]}],
    {"IZ", 1/2},
    TestID -> "QEC-Matching-the-larger-probability-to-the-last-digit"
]


(* A Y error that never happens, written 0 or 0., leaves Z the likelier error. *)
VerificationTest[
    QECDecoder[QECCode[{"ZX"}], <|"X" -> 1/100, "Y" -> #, "Z" -> 1/100 + 10^-20|>, "Method" -> qecApproximate][{1}] & /@ {0, 0.},
    {"IZ", "IZ"},
    TestID -> "QEC-Matching-a-decimal-zero-hides-nothing"
]


(* X and Y spoil a Z readout, Y and Z an X readout: the weight of an edge is the log odds of
   that error on one qubit, 3 p against 5 p here. *)
VerificationTest[
    With[{n = <|"X" -> 1/100, "Y" -> 2/100, "Z" -> 3/100|>},
        Union[Round[PropertyValue[QECDecoder[QECCode[#], n, "Method" -> qecApproximate]["Graph"], EdgeWeight], 10.^-8]] & /@ {"BitFlipCode", "PhaseFlipCode"}],
    {{Log[97/3]}, {Log[95/5]}},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-7 &),
    TestID -> "QEC-Matching-the-error-that-spoils-the-readout"
]


(* ============================================================================
   What matching promises: the most likely set of independent faults
   ============================================================================ *)

qecIndependentRates = Symbol[First[Names["Wolfram`QuantumFramework`QEC`*`independentRates"]]];
qecDecodeKey = Symbol[qecScope <> "matchingDecodeKey"];

(* The law of the sum mod 2 of independent faults, one for each nonzero string of bits, by
   adding them one after the other. *)
qecSumLaw[rates_List] := Fold[
    {law, t} |-> (1 - rates[[t]]) law + rates[[t]] law[[BitXor[Range[0, Length[rates]], t] + 1]],
    Normal[UnitVector[Length[rates] + 1, 1]], Range[Length[rates]]]

(* Exclusive outcomes and the independent faults that replace them have the same law: errors X,
   Y, Z of one qubit, the fifteen of a two-qubit gate, and errors more likely than none. *)
VerificationTest[
    Max[Abs[N[qecSumLaw[qecIndependentRates[#]] - #, 30]]] < 10^-25 & /@
        {{97, 1, 1, 1}/100, Prepend[ConstantArray[1/1500, 15], 99/100], {1, 7, 1, 1}/10, {1, 9}/10, {3, 80, 5, 12}/100},
    {True, True, True, True, True},
    TestID -> "QEC-Matching-independent-faults-have-the-law-of-the-outcomes"
]

(* X or Z, never both and never Y: no independent faults do that. *)
VerificationTest[
    {qecIndependentRates[{98, 1, 1, 0}/100],
     Head[QECDecoder[QECCode["BitFlipCode"], <|"X" -> 1/100, "Z" -> 1/100|>, "Method" -> "Matching"]]},
    {None, Failure},
    {QECDecoder::notgraphlike},
    TestID -> "QEC-Matching-refuses-outcomes-that-exclude-each-other"
]

(* Four detectors, the last a parity observed as 0 in every run that is kept, and a random choice
   of the faults that fire one or two of them, some more likely than not.  Matching names the
   logical flip of the most likely set of faults, found here by trying all sets. *)
qecMostLikelyFlip[faults_List] := With[
    {sets = Tuples[{0, 1}, Length[faults]]},
    {seen = Mod[sets . Table[Boole[MemberQ[f[[1]], d]], {f, faults}, {d, 4}], 2],
     flips = Mod[sets . faults[[All, 2]], 2],
     weights = Times @@@ Transpose[MapThread[{s, q} |-> s q + (1 - s) (1 - q), {Transpose[sets], faults[[All, 3]]}]]},
    Function[key, Replace[
        Transpose[{weights, flips}][[Flatten[Position[seen, Append[IntegerDigits[key, 2, 3], 0], {1}]]]],
        {{} -> Missing["UndecodableSyndrome"], found_ :> Last[First[MaximalBy[found, First]]]}]] /@ Range[0, 7]
]
VerificationTest[
    BlockRandom[SeedRandom[5];
        Table[
            With[{faults = {#, RandomInteger[1], RandomChoice[{4, 1} -> {RandomInteger[{1, 400}], RandomInteger[{600, 999}]}]/1000} & /@
                    RandomSample[Join[List /@ Range[4], Subsets[Range[4], {2}]], 7]},
                {graph = qecMatchingFromMechanisms[3, Append[#, 0] & /@ faults, False, 1]},
                (qecDecodeKey[graph, #] & /@ Range[0, 7]) === qecMostLikelyFlip[faults]],
            {40}]],
    ConstantArray[True, 40],
    TestID -> "QEC-Matching-names-the-most-likely-set-of-faults"
]

(* One readout of the surface code: matching reads the checks that see its errors, whether or not
   the others are in the model. *)
VerificationTest[
    SameQ @@ (QECDetectorModel[surface3, "Circuit"[1/100], 1, "Basis" -> "Z", "Results" -> #]["LogicalErrorRate", "Matching"] & /@ {"AllChecks", "ReadoutChecks"}),
    True,
    TestID -> "QEC-Matching-one-readout-needs-only-its-checks"
]

(* With the approximation the report says so. *)
VerificationTest[
    QECLogicalErrorRate[surface3, "Depolarizing"[1/20], All, "Decoder" -> #]["Decision"]["Rule"] & /@
        {qecApproximate, "MaximumLikelihood"},
    {{"Matching", "Approximate" -> True}, "MostProbableClass"},
    TestID -> "QEC-Matching-the-report-names-the-approximation"
]

(* The report says which checks were read.  For one readout matching reads those of one type: a Y on
   one of three qubits with probability 1/10 is then seen only by the ZZ checks, and three X flips
   go unseen by the readout of X; the most probable readout uses all checks. *)
VerificationTest[
    With[{code = QECCode["Repetition"[3]], y = <|"Y" -> 1/10|>},
        {QECLogicalErrorRate[code, y, All, "Basis" -> "X", "Decoder" -> "Matching"]["Decision"]["Results"],
         QECDetectorModel[code, {y, "MeasurementError" -> 1/50}, 1, "Basis" -> "X"]["LogicalErrorRate", "Matching", All]["Decision"]["Results"],
         QECLogicalErrorRate[code, y, All, "Basis" -> "X", "Decoder" -> "Matching", "Rounds" -> 2]["Decision"]["Results"],
         QECLogicalErrorRate[code, y, All, "Basis" -> "X"]["Decision"]["Results"],
         QECLogicalErrorRate[code, y, All, "Decoder" -> "Matching"]["Decision"]["Results"]}],
    {"ReadoutChecks", "ReadoutChecks", "ReadoutChecksOfOneCycle", "AllChecks", "AllChecks"},
    TestID -> "QEC-Matching-the-report-names-the-checks-that-were-read"
]

(* A decoder that is given is reported by its own rule and by the checks of its own model. *)
VerificationTest[
    With[{code = QECCode["Repetition"[3]], noise = {"BitFlip"[1/10], "MeasurementError" -> 1/50}},
        {model = QECDetectorModel[code, noise, 1, "Basis" -> "Z"]},
        Lookup[#["Decision"], {"Results", "Rule"}] & /@ {
            QECLogicalErrorRate[code, "BitFlip"[1/10], All, "Decoder" -> QECDecoder[code, "BitFlip"[1/10], "Method" -> "Matching"]],
            QECLogicalErrorRate[code, "BitFlip"[1/10], All, "Decoder" -> QECDecoder[code, "BitFlip"[1/10], "Method" -> {"Matching", "Approximate" -> True}]],
            model["LogicalErrorRate", QECDecoder[model, "Method" -> "Matching"], All]}],
    {{"AllChecks", "Matching"}, {"AllChecks", {"Matching", "Approximate" -> True}}, {"ReadoutChecks", "Matching"}},
    TestID -> "QEC-Matching-the-report-of-a-decoder-that-is-given"
]

(* THE MOST LIKELY SET OF FAULTS, found by going through every set without the package (matching-direct.py): {code, noise,
   rounds, readout, failure rate}, with rates up to 9/10, joint errors and wrong check results.  Exact matching gives these
   rates.  Approximate matching gives them too where every error is of X only or of Z only, and it gives the same rate by
   name, from the circuit and with a decoder made from its table. *)
matchingCases = {
        {"PhaseFlipCode", {<|"XZ" -> 1/13|> -> {1, 2}, <|"ZX" -> 2/5|> -> {1, 2}, <|"Z" -> 1/13|> -> {3}, <|"Y" -> 13/17|> -> {1}}, 1, "Z", 503/1105},
        {"PhaseFlipCode", {<|"X" -> 1/11|> -> {3}, <|"X" -> 9/10|> -> {3}}, 1, "Z", 19/110},
        {"PhaseFlipCode", {<|"X" -> 9/10|> -> {2}, <|"X" -> 1/7|> -> {2}}, 1, All, 3/14},
        {"PhaseFlipCode", {<|"Z" -> 1/19|> -> {3}, <|"Z" -> 1/11|> -> {2}, <|"ZX" -> 13/17|> -> {1, 3}, <|"X" -> 1/23|> -> {1}}, 1, "Z", 101/391},
        {"PhaseFlipCode", {{<|"XZ" -> 9/10|> -> {1, 3}, <|"ZX" -> 1/19|> -> {1, 3}, <|"Z" -> 1/7|> -> {1}, <|"Z" -> 3/5|> -> {1}}, "MeasurementError" -> 3/7}, 1, "Z", 27/190},
        {"PhaseFlipCode", {<|"Y" -> 9/10|> -> {3}, <|"Y" -> 3/11|> -> {1}, <|"Z" -> 1/13|> -> {1}}, 1, "Z", 7/22},
        {"BitFlipCode", {<|"XXY" -> 3/5|> -> {1, 2, 3}, <|"XZ" -> 1/19|> -> {1, 2}, <|"XY" -> 5/9|> -> {2, 3}}, 1, "Z", 39/95},
        {"PhaseFlipCode", {<|"XZX" -> 1/23|> -> {1, 2, 3}, <|"ZX" -> 1/19|> -> {1, 3}, <|"ZXY" -> 2/5|> -> {1, 2, 3}, <|"Y" -> 13/17|> -> {2}}, 1, "Z", 5/19},
        {"BitFlipCode", {<|"Z" -> 1/17|> -> {3}, <|"Z" -> 3/5|> -> {3}}, 1, "X", 7/17},
        {"Repetition"[5], {{<|"Z" -> 1/13|> -> {1}, <|"ZYZ" -> 1/7|> -> {1, 2, 3}, <|"Y" -> 3/5|> -> {3}}, "MeasurementError" -> 1/29}, 1, "X", 40/91},
        {"Repetition"[5], {<|"Y" -> 3/5|> -> {5}, <|"XX" -> 1/23|> -> {1, 2}}, 1, "X", 2/5},
        {"PhaseFlipCode", {<|"XY" -> 1/23|> -> {2, 3}, <|"X" -> 5/9|> -> {3}, <|"Z" -> 3/5|> -> {3}}, 1, "Z", 4/9},
        {"Repetition"[5], {<|"Z" -> 3/5|> -> {1}, <|"X" -> 5/9|> -> {4}}, 1, All, 2/5},
        {"PhaseFlipCode", {<|"ZZZ" -> 13/17|> -> {1, 2, 3}, <|"X" -> 2/5|> -> {3}, <|"YXX" -> 1/23|> -> {1, 2, 3}}, 1, "X", 4/17},
        {"BitFlipCode", {<|"YXZ" -> 9/10|> -> {1, 2, 3}, <|"ZY" -> 3/5|> -> {2, 3}, <|"XXY" -> 5/9|> -> {1, 2, 3}}, 1, "Z", 41/90},
        {"Repetition"[5], {<|"Z" -> 3/5|> -> {1}, <|"Z" -> 3/11|> -> {1}}, 1, "X", 5/11},
        {"BitFlipCode", {<|"X" -> 1/17|> -> {2}, <|"Z" -> 3/5|> -> {3}, <|"X" -> 5/9|> -> {3}}, 1, All, 2/5},
        {"PhaseFlipCode", {<|"ZY" -> 1/17|> -> {2, 3}, <|"Y" -> 13/17|> -> {2}}, 1, "Z", 77/289},
        {"BitFlipCode", {<|"XXX" -> 9/10|> -> {1, 2, 3}, <|"X" -> 1/17|> -> {3}}, 1, "Z", 1/10},
        {"PhaseFlipCode", {<|"X" -> 1/23|> -> {3}, <|"Z" -> 3/11|> -> {3}, <|"X" -> 9/10|> -> {3}}, 1, "Z", 31/230},
        {"PhaseFlipCode", {{<|"Z" -> 1/13|> -> {2}, <|"Y" -> 9/10|> -> {3}}, "MeasurementError" -> 3/7}, 1, "Z", 1/10},
        {"BitFlipCode", {<|"Z" -> 1/11|> -> {1}, <|"ZZZ" -> 9/10|> -> {1, 2, 3}}, 1, All, 19/110},
        {"BitFlipCode", {<|"Z" -> 1/7|> -> {1}, <|"XZY" -> 3/5|> -> {1, 2, 3}, <|"Z" -> 13/17|> -> {1}, <|"Y" -> 1/11|> -> {2}}, 1, "X", 452/1309},
        {"BitFlipCode", {<|"X" -> 1/11|> -> {2}, <|"Z" -> 5/9|> -> {3}}, 1, All, 4/9},
        {"BitFlipCode", {<|"XXX" -> 5/9|> -> {1, 2, 3}, <|"Z" -> 3/11|> -> {2}, <|"YXZ" -> 3/11|> -> {1, 2, 3}}, 1, "Z", 4/9}};

matchingWays[{code_, noise_, rounds_, basis_, _}, method_] := With[
    {circuit = QECCircuit[QECCode[code], noise, rounds, "Basis" -> basis]},
    {circuit["LogicalErrorRate", method], circuit["LogicalErrorRate", QECDecoder[circuit["DetectorModel"], "Method" -> method]],
     QECLogicalErrorRate[QECCode[code], noise, "Rounds" -> rounds, "Basis" -> basis, "Decoder" -> method]}
]

VerificationTest[
    Union /@ (matchingWays[#, "Matching"] & /@ matchingCases),
    List /@ matchingCases[[All, 5]],
    TestID -> "QEC-Matching-the-most-likely-set-of-faults"
]

VerificationTest[
    Length[Union[matchingWays[#, {"Matching", "Approximate" -> True}]]] & /@ matchingCases,
    ConstantArray[1, Length[matchingCases]],
    TestID -> "QEC-Matching-approximate-is-one-rule"
]

VerificationTest[
    With[{oneType = Select[matchingCases, AllTrue[Cases[#[[2]], (letters_Association -> _) :> First[Keys[letters]], {0, Infinity}], StringMatchQ["X" .. | "Z" ..]] &]},
        {Length[oneType], Union /@ (matchingWays[#, {"Matching", "Approximate" -> True}] & /@ oneType) === List /@ oneType[[All, 5]]}],
    {10, True},
    TestID -> "QEC-Matching-approximate-is-exact-for-errors-of-one-type"
]


(* ============================================================================
   The correction that belongs to a decision, and flips that no check sees
   ============================================================================ *)

matchingPerfect = Join[
    Tuples[{QECCode /@ {"5QubitCode", "SteaneCode", "BitFlipCode", "ShorCode"}, {"Depolarizing"[1/20], <|"X" -> 1/1000, "Y" -> 1/100, "Z" -> 1/1000|>, <|"X" -> 1/50, "Y" -> 7/10, "Z" -> 1/40|>}}],
    {{QECCode["Repetition"[4]], <|"XI" -> 1/1000, "IX" -> 1/1000, "XX" -> 1/100|> -> {1, 3}},
     {QECCode["5QubitCode"], {"Depolarizing"[1/50] -> {1, 2, 3, 4, 5}, <|"XZ" -> 1/30, "YY" -> 1/60|> -> {2, 4}}}}];

(* A correction has the results it answers, and as a function of one's own, which is read by its logical effect,
   it fails as often as the decision itself. *)
VerificationTest[
    Function[{code, noise}, With[{decoder = QECDecoder[code, noise, "Method" -> {"Matching", "Approximate" -> True}]},
        {AllTrue[Normal[decoder["Table"]], code["Syndrome", Last[#]] === First[#] &],
         QECLogicalErrorRate[code, noise, "Decoder" -> decoder] === QECLogicalErrorRate[code, noise, "Decoder" -> QECDecoder[code, decoder[#] &]]}]] @@@ matchingPerfect,
    ConstantArray[{True, True}, Length[matchingPerfect]],
    TestID -> "QEC-Matching-the-correction-of-the-approximation"
]

(* YYY on the bit-flip code is seen by no check and flips both logical values: with probability q it is best
   undone if q > 1/2, and the rate is Min[q, 1 - q] *)
VerificationTest[
    Table[QECLogicalErrorRate[QECCircuit[QECCode["BitFlipCode"], <|"YYY" -> q|> -> {1, 2, 3}, 1, "Basis" -> basis], method],
        {q, {1/10, 9/10}}, {method, {"Matching", {"Matching", "Approximate" -> True}, Automatic}}, {basis, {All, "X", "Z"}}],
    ConstantArray[1/10, {2, 3, 3}],
    TestID -> "QEC-Matching-an-error-that-no-check-sees"
]
