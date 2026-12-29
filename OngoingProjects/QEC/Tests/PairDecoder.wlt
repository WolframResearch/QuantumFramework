(* ::Package:: *)

(* ============================================================================
   Tests/QEC/PairDecoder.wlt

   Tables that are given to a detector model, and the smallest failure to second order
   in the rate.  The tables are made in this file: for each detector pattern, the logical
   flip that single faults or, where no single fault gives the pattern, pairs of faults
   make most probable.  Faults at one location are exclusive outcomes of one channel, so a
   pair has its faults at two locations.

   Every expected value is computed from an enumeration of fault configurations, location by
   location, from the model's public rows.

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

(* the best table near zero noise, made by the package *)
bestTable = {"MaximumLikelihood", 10^-6};

(* The weight of the configurations a table decodes wrongly: a pattern it does not
   answer is a failure. *)
misdecodedWeight[table_, configs_] := Total[
    If[Lookup[table, Key[#[[1]]], None] === #[[2]], 0, #[[3]]] & /@ configs
]

lowOrder[rate_, n_] := CoefficientList[Normal[Series[rate /. equalRates, {p, 0, n}]], p]

exactRate[dem_, table_] := dem["LogicalErrorRate", table]


(* ============================================================================
   The best decision does not depend on how the faults are listed
   ============================================================================ *)

(* numbers for the three rates: the table for every value of them is too large for the surface code *)
deckNumbers = {pC -> 1/1000, pM -> 1/2000, pI -> 1/3000};

relabelled[dem_, perm_] := With[{a = qecDetectorData[dem]},
    QECDetectorModel[Join[a, AssociationMap[a[#][[perm]] &,
        {"DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Probabilities", "Locations"}]]]
]

VerificationTest[
    SeedRandom[7];
    With[{n = surfaceZ["Faults"], table = (QECDecoder[#, "Method" -> "MaximumLikelihood"] /. deckNumbers)["Table"] &},
        table[relabelled[surfaceZ, #]] === table[surfaceZ] & /@ {Reverse[Range[n]], RandomSample[Range[n]]}],
    {True, True},
    TestID -> "QEC-PairDecoder-best-table-is-invariant-under-relabelling-faults"
]


(* ============================================================================
   The failure series
   ============================================================================ *)

(* Every single fault is decoded right, so the rate starts at p^2.  Its p^2 coefficient is the
   weight of the pairs that are decoded wrongly.  The table of the most probable flips over
   single faults and pairs makes it as small as any decision can, so the best decision has the
   same two coefficients. *)
VerificationTest[
    Function[dem, With[{table = bruteForceTable[dem]}, {weights = misdecodedWeight[table, configurations[dem, #]] & /@ {1, 2}},
        Rest[lowOrder[exactRate[dem, #], 2]] === weights & /@ {table, bestTable}]] /@ {surfaceZ, bitFlipTwo},
    {{True, True}, {True, True}},
    TestID -> "QEC-PairDecoder-p2-coefficient-is-the-misdecoded-pair-weight"
]

(* Readout faults alone: two wrong readings of the surface code's eight checks are always
   told apart, so a table of pairs fails at p^3.  A table of single faults has no answer for
   any of the C(8, 2) = 28 pairs, so it fails exactly when two or more readings are wrong.  The
   data are never touched, so the best decision does not fail at all. *)
VerificationTest[
    Module[{dem = QECDetectorModel[surface, "Circuit"[<|"OneQubit" -> 0, "TwoQubit" -> 0,
            "Measurement" -> pM, "Reset" -> 0, "Idle" -> 0|>], 1], one, two},
        one = dem["LogicalErrorRate", Append[mostProbable[configurations[dem, 1]], ConstantArray[0, dem["Detectors"]] -> {0, 0}]];
        two = dem["LogicalErrorRate", bruteForceTable[dem]];
        {Expand[one - (1 - (1 - pM)^8 - 8 pM (1 - pM)^7)], Exponent[Expand[two], pM, Min],
         Length[configurations[dem, 2]], misdecodedWeight[bruteForceTable[dem], configurations[dem, 2]], dem["LogicalErrorRate"]}
    ],
    {0, 3, 28, 0, 0},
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
        lowOrder[Refine[dem["LogicalErrorRate"], 0 < p < 10^-6], 1][[2]] ===
            misdecodedWeight[mostProbable[configurations[dem, 1]], configurations[dem, 1]]
    ],
    True,
    TestID -> "QEC-PairDecoder-five-qubit-hook-faults-cost-only-the-lighter-flip"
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

(* The rate of the deck's pair table is the deck's polynomial, exactly, as a polynomial in pC,
   pM, pI; at equal rates it begins 591676 p^2/225 + 663121157 p^3/3375. *)
VerificationTest[
    With[{table = deckTwo[surfaceAll]}, {rate = surfaceAll["LogicalErrorRate", table]},
        {Expand[rate - deckPolynomial[surfaceAll, table]], lowOrder[rate, 3]}
    ],
    {0, {0, 0, 591676/225, 663121157/3375}},
    TestID -> "QEC-PairDecoder-surface-rate-is-the-deck's-polynomial"
]


(* ============================================================================
   A detector model scores a table, a decoder made for it, or a name
   ============================================================================ *)

(* The rate's "Decoder" option refuses a detector-model decoder built for another
   model, as the model's own rate does. *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[surface, deckNoise, "Rounds" -> 1, "Basis" -> "Z",
        "Decoder" -> (QECDecoder[bitFlipTwo] /. deckNumbers)]],
    True,
    {QECDetectorModel::othermodel},
    TestID -> "QEC-PairDecoder-rate-option-refuses-another-model's-decoder"
]

(* A table of patterns and flips as lists of bits, or as the integers with those bits. *)
VerificationTest[
    With[{table = bruteForceTable[surfaceZ], own = QECDecoder[surfaceZ] /. QECDecoder[surfaceZ, "Method" -> "Matching"]["ReferenceRates"]},
        {Expand[surfaceZ["LogicalErrorRate", KeyMap[FromDigits[#, 2] &, FromDigits[#, 2] & /@ table]] - surfaceZ["LogicalErrorRate", table]],
         Expand[surfaceZ["LogicalErrorRate", own["Table"]] - surfaceZ["LogicalErrorRate", own]],
         Expand[surfaceZ["LogicalErrorRate", {"MaximumLikelihood", 1/1000}] - surfaceZ["LogicalErrorRate", own]]}
    ],
    {0, 0, 0},
    TestID -> "QEC-PairDecoder-model-rate-takes-a-table-a-decoder-or-a-name"
]

VerificationTest[
    Keys[surfaceZ["LogicalErrorRate", bruteForceTable[surfaceZ], All]],
    {"Rate", "Acceptance", "Failure", "Decision"},
    TestID -> "QEC-PairDecoder-model-rate-of-a-table-has-the-report"
]

VerificationTest[
    FailureQ[surfaceZ["LogicalErrorRate", <|{0, 1} -> {1}|>]],
    True,
    {QECDetectorModel::table},
    TestID -> "QEC-PairDecoder-model-rate-refuses-a-table-of-the-wrong-size"
]

(* WITH NOISY CHECKS THE LIGHTEST ERROR IS NOT A DECISION, by any of its names. *)
VerificationTest[
    FailureQ /@ {
        QECLogicalErrorRate[surface, deckNoise, "Rounds" -> 1, "Decoder" -> "MinimumWeight"],
        surfaceZ["LogicalErrorRate", "MinimumWeight"],
        QECDecoder[surfaceZ, "Method" -> "MinimumWeight", "DecoderReach" -> 2]},
    {True, True, True},
    {QECLogicalErrorRate::lightest, QECLogicalErrorRate::lightest, QECLogicalErrorRate::lightest, General::stop},
    TestID -> "QEC-PairDecoder-lightest-error-needs-perfect-checks"
]

VerificationTest[
    FailureQ /@ {
        QECLogicalErrorRate[bitFlip, "Circuit"[1/100], 100, "Decoder" -> "MinimumWeight"],
        QECThreshold["Repetition"[{3, 5}], "Circuit"[p], "Shots" -> 100, "Decoder" -> "MinimumWeight"]},
    {True, True},
    {QECLogicalErrorRate::lightest, QECLogicalErrorRate::lightest},
    TestID -> "QEC-PairDecoder-lightest-error-refused-for-samples-and-thresholds"
]


(* ---- the decoder's reference point is a physical rate ----

   Where one table is asked for, a symbolic model is decoded where its largest physical error rate
   equals $QECDecoderProbeRate, not where its symbols do.  Writing the two-qubit rate as
   p or as q/100 with q = 100 p describes the same circuit, with every location
   failing with the same probability, so the decoder must make the same
   choices and give the same exact rate.  The readout rate is nonlinear in the
   symbol so that the reference point is not a simple rescaling. *)
qecRewrite[z_] := qecNoise["Circuit"[<|"TwoQubit" -> z, "Measurement" -> 1000 z^2|>]];

VerificationTest[
    Table[
        With[{table = Normal[(QECDecoder[QECDetectorModel[code, qecRewrite[#], 1]] /. {qecP -> 1/1000, qecQ -> 1/10})["Table"]] &},
            table[qecP] === table[qecQ/100]],
        {code, {QECCode["BitFlipCode"], QECCode["Surface"[3]]}}],
    {True, True},
    TestID -> "QEC-09-rewritten-variable-same-table"
]

VerificationTest[
    Table[
        With[{rate = QECLogicalErrorRate[code, qecRewrite[#], "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 1/1000}] &},
            Expand[rate[qecP] - (rate[qecQ/100] /. qecQ -> 100 qecP)]],
        {code, {QECCode["BitFlipCode"], QECCode["Surface"[3]]}}],
    {0, 0},
    TestID -> "QEC-09-rewritten-variable-same-rate"
]

(* The control: a different circuit, readout at 10 p^2 instead of 1000 p^2, is a
   different experiment and gives a different rate. *)
VerificationTest[
    With[{code = QECCode["BitFlipCode"]},
        Expand[QECLogicalErrorRate[code, qecRewrite[qecP], "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 1/1000}] -
            QECLogicalErrorRate[code, "Circuit"[<|"TwoQubit" -> qecP, "Measurement" -> 10 qecP^2|>], "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 1/1000}]] =!= 0],
    True,
    TestID -> "QEC-09-changed-circuit-changes-rate"
]

(* The decoder says at which rates its weights were taken.  The most probable class is found for every
   value of a symbol, so only matching has rates to name. *)
VerificationTest[
    {QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[qecP], 1]]["ReferenceRates"],
     QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[qecP], 1], "Method" -> "Matching"]["ReferenceRates"],
     QECDecoder[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/100], 1]]["ReferenceRates"],
     QECDecoder[QECCode["BitFlipCode"]]["ReferenceRates"]},
    {{}, {qecP -> 1/1000}, {}, Missing["NotApplicable"]},
    TestID -> "QEC-09-decoder-reports-reference-rates"
]
