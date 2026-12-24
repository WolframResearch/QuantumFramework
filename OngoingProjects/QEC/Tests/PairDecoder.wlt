(* ::Package:: *)

(* ============================================================================
   Tests/QEC/PairDecoder.wlt

   The detector-model decoder that knows single faults and pairs.  For each
   detector pattern it answers with the logical flip that the fewest faults
   producing the pattern make most probable together; faults at one location are
   exclusive outcomes of one channel, so a pair has its faults at two locations.

   Every expected value here is computed independently of the decoder: fault
   configurations are enumerated location by location from the model's public
   rows, and the rate's low-order coefficients are predicted from that
   enumeration.  Nothing compares the table with itself.

   Noise is circuit-level with one symbolic rate per kind of location, so every
   row's probability is a number times one rate.  Setting all rates to p, a
   configuration of w faults has probability c p^w to leading order, c the product
   of the rows' numbers; "weight" below means c.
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

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";
qecDetectorData = Symbol[qecScope <> "detectorData"];

surface = QECCode["Surface"[3]];
bitFlip = QECCode["BitFlipCode"];

(* the deck's noise: CNOT faults, readout faults and waiting-qubit faults, each at its own rate *)
deckNoise = "Circuit"[<|"OneQubit" -> 0, "TwoQubit" -> pC, "Measurement" -> pM, "Reset" -> 0, "Idle" -> pI|>];
equalRates = {pC -> p, pM -> p, pI -> p};

surfaceZ = QECDetectorModel[surface, deckNoise, 1, "Basis" -> "Z"];
surfaceAll = QECDetectorModel[surface, deckNoise, 1];
bitFlipTwo = QECDetectorModel[bitFlip, deckNoise, 2, "Basis" -> "Z"];


(* ---- the independent enumeration ---- *)

(* One row per fault: {location, detector bits, observable bits, weight}. *)
faultRows[dem_] := Transpose[{dem["Locations"], dem["DetectorMatrix"], dem["ObservableMatrix"],
    dem["Probabilities"] /. equalRates /. p -> 1}]

(* Every configuration of exactly w faults at distinct locations, as
   {detector bits, observable bits, weight}. *)
configurations[dem_, w_] := With[{byLocation = Values[GroupBy[faultRows[dem], First]]},
    Catenate[
        Function[locs,
            {Mod[Total[#[[All, 2]]], 2], Mod[Total[#[[All, 3]]], 2], Times @@ #[[All, 4]]} & /@ Tuples[locs]
        ] /@ Subsets[byLocation, {w}]
    ]
]

(* Pattern -> the flip of most total weight among configurations of one size; an
   exact tie goes to the flip whose bits read as the smaller binary number. *)
mostProbable[configs_] := GroupBy[configs, First -> Rest,
    Function[sets, With[{mass = GroupBy[sets, First -> Last, Total]},
        First[MinimalBy[MaximalBy[Keys[mass], mass], FromDigits[#, 2] &]]]]]

(* Maximum likelihood over all configurations of at most two faults: a pattern
   explained by fewer faults is decided by those. *)
bruteForceTable[dem_] := Join[
    mostProbable[configurations[dem, 2]],
    mostProbable[configurations[dem, 1]],
    <|ConstantArray[0, dem["Detectors"]] -> ConstantArray[0, dem["Observables"]]|>
]

pairTable[dem_] := QECDecoder[dem, "DecoderReach" -> 2]["Table"]

(* The weight of the configurations a table decodes wrongly: a pattern it does not
   answer is a failure. *)
misdecodedWeight[table_, configs_] := Total[
    If[Lookup[table, Key[#[[1]]], None] === #[[2]], 0, #[[3]]] & /@ configs
]

lowOrder[rate_, n_] := CoefficientList[Normal[Series[rate /. equalRates, {p, 0, n}]], p]

exactRate[dem_, table_] := dem["LogicalErrorRate", table]


(* ============================================================================
   The table is maximum likelihood over single faults and pairs
   ============================================================================ *)

VerificationTest[
    With[{table = pairTable[surfaceZ], reference = bruteForceTable[surfaceZ]},
        {Sort[Keys[table]] === Sort[Keys[reference]], Count[Keys[reference], k_ /; table[k] =!= reference[k]]}
    ],
    {True, 0},
    TestID -> "QEC-PairDecoder-surface-Z-memory-is-maximum-likelihood-over-pairs"
]

VerificationTest[
    With[{table = pairTable[bitFlipTwo], reference = bruteForceTable[bitFlipTwo]},
        {Sort[Keys[table]] === Sort[Keys[reference]], Count[Keys[reference], k_ /; table[k] =!= reference[k]]}
    ],
    {True, 0},
    TestID -> "QEC-PairDecoder-repetition-code-two-rounds-is-maximum-likelihood-over-pairs"
]

(* A single fault's pattern keeps the single fault's answer, however many pairs
   share it. *)
VerificationTest[
    With[{table = pairTable[surfaceZ], singles = mostProbable[configurations[surfaceZ, 1]]},
        AllTrue[Keys[singles], table[#] === singles[#] &]
    ],
    True,
    TestID -> "QEC-PairDecoder-single-fault-patterns-keep-the-single-answer"
]


(* ============================================================================
   The table does not depend on how the faults are listed
   ============================================================================ *)

relabelled[dem_, perm_] := With[{a = qecDetectorData[dem]},
    QECDetectorModel[Join[a, AssociationMap[a[#][[perm]] &,
        {"DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Probabilities", "Locations"}]]]
]

VerificationTest[
    With[{n = surfaceZ["Faults"]},
        SeedRandom[7];
        {
            KeySort[pairTable[relabelled[surfaceZ, Reverse[Range[n]]]]] === KeySort[pairTable[surfaceZ]],
            KeySort[pairTable[relabelled[surfaceZ, RandomSample[Range[n]]]]] === KeySort[pairTable[surfaceZ]]
        }
    ],
    {True, True},
    TestID -> "QEC-PairDecoder-table-is-invariant-under-relabelling-faults"
]


(* ============================================================================
   The failure series
   ============================================================================ *)

(* Every single fault is decoded right, so the rate starts at p^2, and its p^2
   coefficient is the weight of the pairs the decoder gets wrong -- the smallest
   such weight any decoder can reach, since the table is maximum likelihood over
   pairs.  Predicted from the enumeration, not read off the decoder. *)
VerificationTest[
    With[{reference = bruteForceTable[surfaceZ]},
        lowOrder[exactRate[surfaceZ, pairTable[surfaceZ]], 2] ===
            {0, misdecodedWeight[reference, configurations[surfaceZ, 1]],
                misdecodedWeight[reference, configurations[surfaceZ, 2]]}
    ],
    True,
    TestID -> "QEC-PairDecoder-p2-coefficient-is-the-misdecoded-pair-weight"
]

VerificationTest[
    With[{reference = bruteForceTable[bitFlipTwo]},
        lowOrder[exactRate[bitFlipTwo, pairTable[bitFlipTwo]], 2] ===
            {0, misdecodedWeight[reference, configurations[bitFlipTwo, 1]],
                misdecodedWeight[reference, configurations[bitFlipTwo, 2]]}
    ],
    True,
    TestID -> "QEC-PairDecoder-repetition-code-p2-coefficient-is-the-misdecoded-pair-weight"
]

(* Readout faults alone: two wrong readings of the surface code's eight checks are
   always a pair the table knows, so no pair defeats the pair decoder and its rate
   starts at p^3.  The single-fault decoder cannot answer any pair, so it fails on
   every one of the C(8, 2) = 28 pairs, and exactly when two or more readings are
   wrong. *)
VerificationTest[
    Module[{dem = QECDetectorModel[surface, "Circuit"[<|"OneQubit" -> 0, "TwoQubit" -> 0,
            "Measurement" -> pM, "Reset" -> 0, "Idle" -> 0|>], 1], one, two},
        one = dem["LogicalErrorRate", QECDecoder[dem, "DecoderReach" -> 1]];
        two = dem["LogicalErrorRate", QECDecoder[dem, "DecoderReach" -> 2]];
        {Expand[one - (1 - (1 - pM)^8 - 8 pM (1 - pM)^7)], Exponent[Expand[two], pM, Min],
         Length[configurations[dem, 2]], misdecodedWeight[pairTable[dem], configurations[dem, 2]]}
    ],
    {0, 3, 28, 0},
    TestID -> "QEC-PairDecoder-readout-only-starts-at-p3"
]

(* The five-qubit code read by bare ancillas: one fault on an ancilla spreads to
   several data qubits, and some of these hook faults fire the same detectors as
   other single faults while flipping a different logical.  No decoder can then
   avoid failing at order p, but the most probable flip per pattern fails only on
   the lighter side: the p coefficient is the weight of single faults outside the
   heaviest flip of their pattern, and nothing smaller is possible. *)
VerificationTest[
    Module[{dem = QECDetectorModel[QECCode["5QubitCode"], "Circuit"[p], 1]},
        lowOrder[dem["LogicalErrorRate"], 1][[2]] ===
            misdecodedWeight[mostProbable[configurations[dem, 1]], configurations[dem, 1]]
    ],
    True,
    TestID -> "QEC-PairDecoder-five-qubit-hook-faults-cost-only-the-lighter-flip"
]

(* Knowing pairs never hurts to second order: the single-fault decoder's p and p^2
   coefficients bound the pair decoder's. *)
VerificationTest[
    With[{one = lowOrder[exactRate[surfaceZ, QECDecoder[surfaceZ, "DecoderReach" -> 1]], 2],
          two = lowOrder[exactRate[surfaceZ, pairTable[surfaceZ]], 2]},
        {one[[2]] - two[[2]], Sign[one[[3]] - two[[3]]]}
    ],
    {0, 1},
    TestID -> "QEC-PairDecoder-never-worse-than-single-faults-to-second-order"
]


(* ============================================================================
   The deck's distance-3 surface code, one round, both bases
   ============================================================================ *)

(* The deck builds its pair table by hand from the same rows: pairs at distinct
   locations, weights at pC = pM = pI = 1, the heaviest flip per pattern, single
   faults on top.  Ties go to the smallest flip, as in the core. *)
deckTwo[dem_] := Module[{rows = faultRows[dem], sig, loc, w, pairs, pairSig},
    sig = FromDigits[#, 2] & /@ Join[rows[[All, 2]], rows[[All, 3]], 2];
    loc = rows[[All, 1]];
    w = rows[[All, 4]];
    pairs = Select[Subsets[Range[Length[sig]], {2}], loc[[#[[1]]]] =!= loc[[#[[2]]]] &];
    pairSig = BitXor @@@ (sig[[#]] & /@ pairs);
    Join[
        Map[Min[MaximalBy[Keys[#], #]] &,
            GroupBy[Transpose[{BitShiftRight[pairSig, 2], BitAnd[pairSig, 3], Times @@@ (w[[#]] & /@ pairs)}],
                First -> Rest, GroupBy[#, First -> Last, Total] &]],
        Association[0 -> 0, Thread[BitShiftRight[sig, 2] -> BitAnd[sig, 3]]]
    ]
]

VerificationTest[
    KeySort[QECDecoder[surfaceAll, "DecoderReach" -> 2]["Table"] // KeyMap[FromDigits[#, 2] &] // Map[FromDigits[#, 2] &]] ===
        KeySort[deckTwo[surfaceAll]],
    True,
    TestID -> "QEC-PairDecoder-surface-table-is-the-deck's-pair-table"
]

(* The deck's own exact failure polynomial of a table, as its cells compute it: for
   every k of the 2^18 effect bits, count the locations of each kind whose factor
   1 - 2 (probability of the outcomes odd at k) is not 1, from one Walsh-Hadamard
   transform per kind of the groups spanned by each location's effects; then sum the
   transformed failure indicator against u^a v^b w^c, u = 1 - 16 pC/15,
   v = 1 - 2 pM, w = 1 - 4 pI/3.  None of it goes through QECCore's own transform. *)
deckPolynomial[dem_, table_] := Module[{rows = faultRows[dem], nBits, sig, walsh, span, kinds, byKind, counts, idx, fail, terms},
    nBits = dem["Detectors"] + dem["Observables"];
    sig = FromDigits[#, 2] & /@ Join[rows[[All, 2]], rows[[All, 3]], 2];
    walsh = Sqrt[2^nBits] DiscreteHadamardTransform[#, Method -> "BitComplement"] &;
    span = Fold[Union[#1, BitXor[#1, #2]] &, {0}, #] &;
    kinds = {"TwoQubit", "Measurement", "Idle"};
    byKind = GroupBy[Transpose[{rows[[All, 1]], sig}], #[[1, 1]] &, Values[GroupBy[#, First -> Last]] &];
    counts = Transpose[Round[Length[byKind[#]] - walsh[Normal[Total[
        With[{g = span[#]}, SparseArray[Thread[(g + 1) -> 1./Length[g]], 2^nBits]] & /@ byKind[#]]]]] & /@ kinds];
    idx = Range[0, 2^nBits - 1];
    fail = Unitize[Lookup[table, BitShiftRight[idx, 2], -1] - BitAnd[idx, 3]];
    terms = DeleteCases[GroupBy[Transpose[{counts, Round[walsh[N[fail]]]}], First -> Last, Total], 0];
    Expand[Total[KeyValueMap[#2 (1 - 16 pC/15)^#1[[1]] (1 - 2 pM)^#1[[2]] (1 - 4 pI/3)^#1[[3]] &, terms]] / 2^nBits]
]

(* The rate QECLogicalErrorRate reports at reach 2 is the deck's polynomial of its
   pair table, exactly, as a polynomial in pC, pM, pI; at equal rates it begins
   591676 p^2/225 + 663121157 p^3/3375. *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[surface, deckNoise, "DecoderReach" -> 2, "Rounds" -> 1]},
        {Expand[rate - deckPolynomial[surfaceAll, deckTwo[surfaceAll]]], lowOrder[rate, 3]}
    ],
    {0, {0, 0, 591676/225, 663121157/3375}},
    TestID -> "QEC-PairDecoder-surface-rate-is-the-deck's-polynomial"
]

(* Past $QECDecoderSubsetLimit the table stops at the last weight it can afford and
   says so; below one fault it knows only the empty pattern, and the rate is that of
   correcting nothing. *)
VerificationTest[
    Block[{$QECDecoderSubsetLimit = 10},
        With[{dem = QECDetectorModel[bitFlip, "Circuit"[1/100], 1]},
            {QECDecoder[dem]["Table"] === <|ConstantArray[0, dem["Detectors"]] -> ConstantArray[0, dem["Observables"]]|>,
             dem["LogicalErrorRate"] === dem["LogicalErrorRate", <|0 -> 0|>]}
        ]
    ],
    {True, True},
    (* each table that is cut short says so, so the two requests give two messages *)
    {QECLogicalErrorRate::subsets, QECLogicalErrorRate::subsets},
    TestID -> "QEC-PairDecoder-subset-limit-stops-the-table"
]


(* ============================================================================
   A detector model scores any decoder
   ============================================================================ *)

(* A table the limit cut short is not remembered as the deeper one: once the limit
   is lifted, the same request gives the full table. *)
VerificationTest[
    With[{dem = QECDetectorModel[bitFlip, "Circuit"[1/100], 1]},
        Block[{$QECDecoderSubsetLimit = 10}, QECDecoder[dem, "DecoderReach" -> 2]["Table"]];
        Length[QECDecoder[dem, "DecoderReach" -> 2]["Table"]] > Length[QECDecoder[dem, "DecoderReach" -> 1]["Table"]]
    ],
    True,
    {QECLogicalErrorRate::subsets},
    TestID -> "QEC-PairDecoder-subset-limit-is-not-remembered"
]

(* Nor is the model's own rate computed from such a table. *)
VerificationTest[
    With[{dem = QECDetectorModel[bitFlip, "Circuit"[1/50], 1]},
        Block[{$QECDecoderSubsetLimit = 1}, dem["LogicalErrorRate"]];
        dem["LogicalErrorRate"] === dem["LogicalErrorRate", QECDecoder[dem]]
    ],
    True,
    {QECLogicalErrorRate::subsets},
    TestID -> "QEC-PairDecoder-subset-limit-rate-is-not-remembered"
]

(* Rates written as compound symbols are read at the probe rate like plain ones:
   three faults at 3 Subscript[r, 1] each against two at 2 Subscript[r, 2] each,
   one detector, two flips; equal rates make the heavier side win. *)
VerificationTest[
    With[{dem = QECDetectorModel[<|"DetectorMatrix" -> {{1}, {1}}, "ObservableMatrix" -> {{1}, {0}},
            "HeraldMatrix" -> {{}, {}}, "Heralds" -> 0, "Probabilities" -> {3 Subscript[r, 1], 2 Subscript[r, 2]},
            "Locations" -> {{"A"}, {"B"}}, "Detectors" -> 1, "Observables" -> 1, "Code" -> First[bitFlip]|>]},
        QECDecoder[<|"Method" -> "DetectorModel", "Code" -> First[bitFlip],
            "Model" -> Symbol[qecScope <> "detectorData"][dem], "Reach" -> 1|>]["Table"]
    ],
    <|{0} -> {0}, {1} -> {1}|>,
    TestID -> "QEC-PairDecoder-compound-rate-symbols-are-probed"
]

(* The rate's "Decoder" option refuses a detector-model decoder built for another
   model, as the model's own rate does. *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[surface, deckNoise, "Rounds" -> 1, "Basis" -> "Z",
        "Decoder" -> QECDecoder[bitFlipTwo, "DecoderReach" -> 2]]],
    True,
    {QECDetectorModel::othermodel},
    TestID -> "QEC-PairDecoder-rate-option-refuses-another-model's-decoder"
]

VerificationTest[
    With[{table = pairTable[surfaceZ]},
        {Expand[surfaceZ["LogicalErrorRate", table] - surfaceZ["LogicalErrorRate", QECDecoder[surfaceZ, "DecoderReach" -> 2]]],
         Expand[surfaceZ["LogicalErrorRate", KeyMap[FromDigits[#, 2] &, FromDigits[#, 2] & /@ table]] - surfaceZ["LogicalErrorRate", table]],
         Expand[surfaceZ["LogicalErrorRate", "MinimumWeight"] - surfaceZ["LogicalErrorRate"]]}
    ],
    {0, 0, 0},
    TestID -> "QEC-PairDecoder-model-rate-takes-a-table-a-decoder-or-a-name"
]

VerificationTest[
    Keys[surfaceZ["LogicalErrorRate", pairTable[surfaceZ], All]],
    {"Rate", "Acceptance", "Failure"},
    TestID -> "QEC-PairDecoder-model-rate-of-a-table-has-the-report"
]

VerificationTest[
    FailureQ[surfaceZ["LogicalErrorRate", <|{0, 1} -> {1}|>]],
    True,
    {QECDetectorModel::table},
    TestID -> "QEC-PairDecoder-model-rate-refuses-a-table-of-the-wrong-size"
]

(* The rate's "Decoder" option honours the reach a detector-model decoder carries. *)
VerificationTest[
    Expand[QECLogicalErrorRate[surface, deckNoise, "Rounds" -> 1, "Basis" -> "Z",
            "Decoder" -> QECDecoder[surfaceZ, "DecoderReach" -> 2]] -
        QECLogicalErrorRate[surface, deckNoise, "Rounds" -> 1, "Basis" -> "Z", "DecoderReach" -> 2]],
    0,
    TestID -> "QEC-PairDecoder-rate-option-honours-the-decoder's-reach"
]


(* ---- the decoder's reference point is a physical rate ----

   A symbolic model is decoded where its largest physical error rate equals
   $QECDecoderProbeRate, not where its symbols do.  Writing the two-qubit rate as
   p or as q/100 with q = 100 p describes the same circuit, with every location
   failing with the same probability, so the pair decoder must make the same
   choices and give the same exact rate.  The readout rate is nonlinear in the
   symbol so that the reference point is not a simple rescaling. *)
qecRewrite[z_] := qecNoise["Circuit"[<|"TwoQubit" -> z, "Measurement" -> 1000 z^2|>]];

VerificationTest[
    Table[
        With[{table = Normal[QECDecoder[QECDetectorModel[code, qecRewrite[#], 1], "DecoderReach" -> 2]["Table"]] &},
            table[qecP] === table[qecQ/100]],
        {code, {QECCode["BitFlipCode"], QECCode["Surface"[3]]}}],
    {True, True},
    TestID -> "QEC-09-rewritten-variable-same-table"
]

VerificationTest[
    Table[
        With[{rate = QECLogicalErrorRate[code, qecRewrite[#], "Rounds" -> 1, "DecoderReach" -> 2] &},
            Expand[rate[qecP] - (rate[qecQ/100] /. qecQ -> 100 qecP)]],
        {code, {QECCode["BitFlipCode"], QECCode["Surface"[3]]}}],
    {0, 0},
    TestID -> "QEC-09-rewritten-variable-same-rate"
]

(* The control: a different circuit, readout at 10 p^2 instead of 1000 p^2, is a
   different experiment and gives a different rate. *)
VerificationTest[
    With[{code = QECCode["BitFlipCode"]},
        Expand[QECLogicalErrorRate[code, qecRewrite[qecP], "Rounds" -> 1, "DecoderReach" -> 2] -
            QECLogicalErrorRate[code, "Circuit"[<|"TwoQubit" -> qecP, "Measurement" -> 10 qecP^2|>], "Rounds" -> 1, "DecoderReach" -> 2]] =!= 0],
    True,
    TestID -> "QEC-09-changed-circuit-changes-rate"
]

(* The decoder says at which rates its weights were taken. *)
VerificationTest[
    {QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[qecP], 1]]["ReferenceRates"],
     QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/100], 1]]["ReferenceRates"],
     QECDecoder[QECCode["BitFlipCode"]]["ReferenceRates"]},
    {{qecP -> 1/1000}, {}, Missing["NotApplicable"]},
    TestID -> "QEC-09-decoder-reports-reference-rates"
]
