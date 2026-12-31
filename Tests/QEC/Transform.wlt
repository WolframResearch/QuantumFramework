(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Transform.wlt

   Exact rates through the Walsh-Hadamard transform (Kernel/QEC/Transform.wl), the
   maximum-likelihood decoder it gives for a detector model, and a memory kept to
   one basis ("Basis" -> "X" | "Z").

   What each group is checked against.
   - The transform against the fold it replaced (the distribution itself, made in the test file as the
     reference): the same polynomial, symbol for symbol, on circuit-level and
     phenomenological models, on a model with heralds, and on exact numeric rates.
   - surface-code.nb (November 2026), which computed the exact rate of
     the d = 3 surface code under one noisy round of CNOT depolarizing (pC/15 for
     each of the 15 Paulis) and readout errors (pM), with a decoder that knows
     every single fault and one that also knows every pair.  The layer's
     detector model is his fault list exactly, its default decoder is his
     single-fault one (same polynomial, pinned here by its leading terms and its
     value at 1/1000), and maximum likelihood has the leading terms of his pair
     decoder and a lower rate.
   - Maximum likelihood is a lower bound on every other decoder of the same model.
   - The one-basis memory: its counts, its refusals, and that it decodes.

   Everything here runs on bare Wolfram.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";
qecExact = Symbol[qecScope <> "demExactFailure"];

(* The same failure from the distribution itself, made in this file: one location at a time, over
   all patterns of detectors, observables and heralds. *)
distribution[a_] := Fold[
    Function[{law, rows}, Expand[(1 - Total[a["Probabilities"][[rows]]]) law + Total[Table[
        a["Probabilities"][[r]] law[[BitXor[Range[0, Length[law] - 1], FromDigits[Join[a["DetectorMatrix"][[r]], a["ObservableMatrix"][[r]], a["HeraldMatrix"][[r]]], 2]] + 1]], {r, rows}]]]],
    UnitVector[2^(a["Detectors"] + a["Observables"] + Lookup[a, "Heralds", 0]), 1],
    Values[GroupBy[Range[Length[a["Locations"]]], a["Locations"][[#]] &]]];
qecFold[a_, table_] := With[{w = ArrayReshape[distribution[a], {2^a["Detectors"], 2^a["Observables"], 2^Lookup[a, "Heralds", 0]}][[All, All, 1]]},
    <|"Failure" -> Total[w, 2] - Sum[If[KeyExistsQ[table, r - 1], w[[r, table[r - 1] + 1]], 0], {r, Length[w]}], "Acceptance" -> Total[w, 2]|>];

sameAsFold[dem_QECDetectorModel] := With[{a = First[dem]},
    (* what single faults do to patterns and observables, the first one listed for a pattern *)
    {table = Append[GroupBy[Transpose[FromDigits[#, 2] & /@ # & /@ {a["DetectorMatrix"], a["ObservableMatrix"]}], First -> Last, First], 0 -> 0]},
    {new = qecExact[a, table], old = qecFold[a, table]},
    If[ AssociationQ[new],
        Simplify[{new["Failure"] - old["Failure"], new["Acceptance"] - old["Acceptance"]}] === {0, 0},
        Simplify[new - old["Failure"]] === 0
    ]
]

leading[expr_, order_] := Expand[Normal[Series[expr /. {pC -> t pC, pM -> t pM}, {t, 0, order}]] /. t -> 1]

surface3 = QECCode["Surface"[3]];
nbNoise = "Circuit"[<|"TwoQubit" -> pC, "Measurement" -> pM|>];


(* ============================================================================
   The transform is the fold
   ============================================================================ *)

VerificationTest[
    sameAsFold[QECDetectorModel[QECCode["Repetition"[3]], "Circuit"[qecP], 2]],
    True,
    TestID -> "QEC-Transform-equals-fold-repetition-circuit"
]

VerificationTest[
    sameAsFold[QECDetectorModel[QECCode["SteaneCode"], {"Depolarizing"[qecP], "MeasurementError" -> qecQ}, 1]],
    True,
    TestID -> "QEC-Transform-equals-fold-steane-phenomenological"
]

VerificationTest[
    sameAsFold[QECDetectorModel[surface3, "Circuit"[qecP], 1, "Basis" -> "Z", "Results" -> "ReadoutChecks"]],
    True,
    TestID -> "QEC-Transform-equals-fold-surface-one-basis"
]

VerificationTest[
    sameAsFold[QECDetectorModel[QECCode["Repetition"[3]], "Circuit"[1/100], 2]],
    True,
    TestID -> "QEC-Transform-equals-fold-exact-numeric-rates"
]

(* Heralds: the cat checks of the transversal extraction post-select, and both the
   joint failure and the acceptance must come out the same. *)
VerificationTest[
    sameAsFold[QECDetectorModel[QECCode["ShorCode"], "Circuit"[<|"TwoQubit" -> qecP, "Measurement" -> qecP|>], 1,
        "Extraction" -> "Transversal", "Basis" -> "X", "Results" -> "ReadoutChecks"]],
    True,
    TestID -> "QEC-Transform-equals-fold-with-heralds"
]

VerificationTest[
    $QECLimits["Results"],
    2^24,
    TestID -> "QEC-Transform-exact-limit"
]


(* ============================================================================
   The surface-code.nb study
   ============================================================================ *)

(* 352 faults that fire something: 24 CNOTs x 15 Paulis and 8 readouts, less the 16
   that do nothing; 16 detectors and both logical observables. *)
VerificationTest[
    With[{a = First[QECDetectorModel[surface3, nbNoise, 1]]},
        {Length[a["Probabilities"]], a["Detectors"], a["Observables"], Union[a["Probabilities"]]}
    ],
    {352, 16, 2, Union[{pC/15, pM}]},
    TestID -> "QEC-Transform-surface-nb-detector-model"
]

(* The table of single faults alone: no linear term, and this p^2 term.  For each pattern, the
   flip that single faults make most probable at equal rates. *)
nbSingles[dem_] := With[{a = First[dem]}, Append[
    GroupBy[Transpose[{FromDigits[#, 2] & /@ a["DetectorMatrix"], FromDigits[#, 2] & /@ a["ObservableMatrix"], a["Probabilities"] /. {pC -> 1/1000, pM -> 1/1000}}],
        First -> Rest, Function[rows, With[{mass = GroupBy[rows, First -> Last, Total]}, Min[MaximalBy[Keys[mass], mass]]]]], 0 -> 0]]

VerificationTest[
    With[{dem = QECDetectorModel[surface3, nbNoise, 1]}, {rate = dem["LogicalErrorRate", nbSingles[dem]]},
        {leading[rate, 2], Abs[(rate /. {pC -> 1/1000, pM -> 1/1000}) - 0.00038328649725612645] < 10^-15}],
    {(48326 pC^2)/225 + (2213 pC pM)/15 + 28 pM^2, True},
    TestID -> "QEC-Transform-surface-nb-single-fault-table"
]

(* Maximum likelihood: the leading terms of his pair decoder, 2438/45 pC^2 + pC pM/5,
   and a lower rate than his 5.5497e-5 at 1/1000. *)
VerificationTest[
    With[{r = QECLogicalErrorRate[surface3, nbNoise, "Rounds" -> 1, "Decoder" -> {"MaximumLikelihood", 1/1000}]},
        {leading[r, 2], r /. {pC -> 1/1000, pM -> 1/1000}}
    ],
    {(2438 pC^2)/45 + (pC pM)/5, 0.0000541174729859932},
    SameTest -> (#1[[1]] === #2[[1]] && Abs[#1[[2]] - #2[[2]]] < 10^-15 &),
    TestID -> "QEC-Transform-surface-nb-maximum-likelihood"
]


(* ============================================================================
   Maximum likelihood
   ============================================================================ *)

(* No decoder of the same model beats it, at the rate its table is built for. *)
VerificationTest[
    With[{n = qecNoise["Circuit"[1/200]]},
        Module[{ml, mt, fixed},
            ml = QECLogicalErrorRate[surface3, n, "Rounds" -> 2, "Basis" -> "Z", "Results" -> "ReadoutChecks", "Decoder" -> "MaximumLikelihood"];
            fixed = QECDetectorModel[surface3, n, 2, "Basis" -> "Z", "Results" -> "ReadoutChecks"]["LogicalErrorRate", <|0 -> 0|>];
            mt = QECLogicalErrorRate[surface3, n, "Rounds" -> 2, "Basis" -> "Z", "Decoder" -> "Matching"];
            ml < fixed && ml < mt
        ]
    ],
    True,
    TestID -> "QEC-Transform-maximum-likelihood-is-a-lower-bound"
]

(* The same table decodes sampled shots. *)
VerificationTest[
    With[{n = qecNoise["Circuit"[1/50]]},
        Abs[QECLogicalErrorRate[surface3, n, 20000, "Rounds" -> 1, "Basis" -> "Z", "Decoder" -> "MaximumLikelihood"] -
            QECLogicalErrorRate[surface3, n, "Rounds" -> 1, "Basis" -> "Z", "Decoder" -> "MaximumLikelihood"]] < 0.01
    ],
    True,
    TestID -> "QEC-Transform-maximum-likelihood-sampled"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[surface3, nbNoise, "Rounds" -> 1, "Decoder" -> "Fastest"]],
    True,
    {QECLogicalErrorRate::decoder},
    TestID -> "QEC-Transform-unknown-decoder-refused"
]


(* ============================================================================
   A memory in one basis
   ============================================================================ *)

VerificationTest[
    With[{m = QECDetectorModel[surface3, "Circuit"[qecP], 3, "Basis" -> "Z", "Results" -> #]},
        m /@ {"Basis", "Results", "Detectors", "Observables"}
    ] & /@ {"AllChecks", "ReadoutChecks"},
    {{"Z", "AllChecks", 32, 1}, {"Z", "ReadoutChecks", 16, 1}},
    TestID -> "QEC-Transform-one-basis-counts"
]

(* Both one-basis models of the d = 3 surface code have distance 3: no linear term. *)
VerificationTest[
    Table[
        Coefficient[QECLogicalErrorRate[surface3, "Circuit"[qecP], "Rounds" -> 2, "Basis" -> b, "Results" -> "ReadoutChecks", "Decoder" -> {"MaximumLikelihood", 1/1000}], qecP, 1],
        {b, {"X", "Z"}}
    ],
    {0, 0},
    TestID -> "QEC-Transform-one-basis-distance-three"
]

VerificationTest[
    FailureQ[QECDetectorModel[surface3, "Circuit"[qecP], 1, "Basis" -> "Y"]],
    True,
    {QECCircuit::basis},
    TestID -> "QEC-Transform-one-basis-unknown-refused"
]

VerificationTest[
    FailureQ[QECDetectorModel[QECCode[{"XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"}], "Circuit"[qecP], 1, "Basis" -> "Z", "Results" -> "ReadoutChecks"]],
    True,
    {QECCircuit::basiscss},
    TestID -> "QEC-Transform-one-basis-needs-css"
]

VerificationTest[
    FailureQ[QECDetectorModel[surface3, "Circuit"[qecP], 1, "Basis" -> "Z"]["Stim"]],
    True,
    {QECCircuit::stim},
    TestID -> "QEC-Transform-one-basis-no-stim"
]

(* ---- the maximum-likelihood table: rare syndromes and ties ----

   The table compares class probabilities built with non-negative steps only, so a
   syndrome far rarer than the most likely one is still decided correctly.  Each
   model below is a bare detector model whose mechanisms are independent, checked
   against the exact rational probability of every (syndrome, class). *)

qecMLData = Symbol[qecScope <> "demMaximumLikelihoodData"];
qecBareModel[det_, obs_, pr_] := <|"DetectorMatrix" -> det, "ObservableMatrix" -> obs,
    "HeraldMatrix" -> ConstantArray[{}, Length[pr]], "Heralds" -> 0, "Probabilities" -> pr,
    "Locations" -> Range[Length[pr]], "Detectors" -> Length[First[det]], "Observables" -> Length[First[obs]]|>;
(* the most probable class of every syndrome, the first on exact ties, by summing
   every subset of mechanisms exactly *)
qecExactML[det_, obs_, pr_] := With[
    {nd = Length[First[det]], no = Length[First[obs]]},
    With[{tab = GroupBy[
            Function[sel, {
                FromDigits[Mod[Total[det[[sel]]] + ConstantArray[0, nd], 2], 2],
                FromDigits[Mod[Total[obs[[sel]]] + ConstantArray[0, no], 2], 2],
                Times @@ pr[[sel]] Times @@ (1 - Delete[pr, List /@ sel])
            }] /@ Subsets[Range[Length[pr]]],
            First -> Rest, GroupBy[#, First -> Last, Total] &]},
        Table[With[{v = Lookup[Lookup[tab, s, <||>], Range[0, 2^no - 1], 0]}, First[FirstPosition[v, Max[v]]] - 1], {s, 0, 2^nd - 1}]
    ]
]

(* Two mechanisms of probability r flip the same detectors, one of them also the
   observable: exact ties at syndromes about r^2 rarer than the most likely one. *)
VerificationTest[
    With[{det = {{1, 1, 0, 0, 0, 0}, {1, 1, 0, 0, 0, 0}, {0, 0, 1, 0, 0, 0}, {0, 0, 0, 1, 0, 0}, {0, 0, 0, 0, 1, 0}, {0, 0, 0, 0, 0, 1}, {1, 0, 1, 0, 1, 0}},
          obs = {{1}, {0}, {1}, {0}, {1}, {0}, {0}}},
        Function[r, With[{pr = {r, r, 1/3, 2/5, 1/4, 1/2, 1/5}},
            First[qecMLData[qecBareModel[det, obs, pr], Automatic]["Table"]] === qecExactML[det, obs, pr]
        ]] /@ {10^-8, 10^-12, 10^-18}
    ],
    {True, True, True},
    TestID -> "QEC-Transform-ML-rare-syndromes-exact"
]

(* One syndrome, two classes at 1/10 each: an exact tie goes to the first class, a
   relative gap of 10^-11 either way goes to the larger. *)
VerificationTest[
    Function[p2, First[qecMLData[qecBareModel[{{1}, {1}}, {{0}, {1}}, {1/10, p2}], Automatic]["Table"]]] /@
        {1/10, 1/10 (1 + 10^-11), 1/10 (1 - 10^-11)},
    {{0, 0}, {0, 1}, {0, 0}},
    TestID -> "QEC-Transform-ML-ties-and-near-ties"
]

(* A gap below what machine arithmetic resolves goes to the larger class all the same. *)
VerificationTest[
    Function[p2, First[qecMLData[qecBareModel[{{1}, {1}}, {{0}, {1}}, {1/10, p2}], Automatic]["Table"]]] /@
        {1/10 (1 + 10^-17), 1/10 (1 - 10^-17), 1/10 (1 + 10^-40), 1/10 (1 - 10^-40)},
    {{0, 1}, {0, 0}, {0, 1}, {0, 0}},
    TestID -> "QEC-Transform-ML-near-ties-decided-exactly"
]

(* Four pairs of mechanisms with the same detectors and nearly the same rates, two of the
   four classes: every syndrome whose classes nearly tie, against exact arithmetic. *)
VerificationTest[
    With[{det = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {1, 1, 1}}, r = {1/10, 1/20, 3/100, 1/7},
          shift = 1 + {10^-17, -10^-21, 10^-19, -10^-25}},
        With[{pr = Join[r, r shift], obs = Join[ConstantArray[{0, 0}, 4], {{0, 1}, {1, 0}, {1, 1}, {0, 1}}]},
            With[{d = qecMLData[qecBareModel[Join[det, det], obs, pr], Automatic]},
                {First[d["Table"]] === qecExactML[Join[det, det], obs, pr], d["NearTies"] > 0}]]],
    {True, True},
    TestID -> "QEC-Transform-ML-near-ties-agree-with-exact-arithmetic"
]

(* A gap that is a multiple of 4194301 and of 4194287, the two largest primes below 2^22,
   is still a gap: the two classes agree modulo both. *)
VerificationTest[
    With[{gap = 4194301*4194287/10^30},
        Function[p2, Values[MapAt[First, qecMLData[qecBareModel[{{1}, {1}}, {{0}, {1}}, {1/10, p2}], Automatic], "Table"]]] /@
            {1/10 + gap, 1/10 - gap}],
    {{{0, 1}, 1}, {{0, 0}, 1}},
    TestID -> "QEC-Transform-ML-gap-divisible-by-large-primes"
]

(* Irrational rates: six mechanisms of one rate, with exact ties at two syndromes.  The
   classes are those at the rational 7/22 and the ties go to the first class.  They hold at
   every value of the rate, so they are exact and are not counted. *)
VerificationTest[
    With[{det = {{1, 1}, {1, 0}, {0, 0}, {0, 0}, {0, 0}, {1, 0}}, obs = {{0}, {0}, {1}, {1}, {0}, {1}}},
        Append[
            Values[MapAt[First, qecMLData[qecBareModel[det, obs, ConstantArray[#, 6]], Automatic], "Table"]] & /@ {1/Pi, 7/22},
            qecExactML[det, obs, ConstantArray[7/22, 6]]]],
    {{{0, 0, 0, 0}, 0}, {{0, 0, 0, 0}, 0}, {0, 0, 0, 0}},
    TestID -> "QEC-Transform-ML-irrational-rates"
]

(* Probabilities near 5 10^-324, the smallest machine number.  At the last syndrome the
   first class is the sum of two terms of 2.4 10^-324, each lost to underflow, and the second
   is a single 3 10^-324. *)
VerificationTest[
    With[{det = {{1, 0, 0}, {0, 1, 1}, {0, 1, 0}, {1, 0, 1}, {0, 0, 1}, {1, 1, 0}}, obs = {{0}, {0}, {0}, {0}, {1}, {0}},
          pr = 10^-162 {1, 12/5, 1, 12/5, 1, 3}},
        {First[qecMLData[qecBareModel[det, obs, pr], Automatic]["Table"]], qecExactML[det, obs, pr]}],
    {{0, 1, 0, 0, 0, 0, 0, 0}, {0, 1, 0, 0, 0, 0, 0, 0}},
    TestID -> "QEC-Transform-ML-below-the-machine-range"
]

(* Probabilities as small as 10^-291 and 10^-300 are told apart by machine numbers. *)
VerificationTest[
    Function[u, Values[MapAt[First, qecMLData[qecBareModel[{{1}, {1}}, {{0}, {1}}, u {10^-300, 10^-291}], Automatic], "Table"]]] /@ {1, Pi},
    {{{0, 1}, 0}, {{0, 1}, 0}},
    TestID -> "QEC-Transform-ML-small-probabilities-told-apart"
]

(* Decimal rates stand for fractions: 0.3 in one class against 0.1 + 0.2, two outcomes of one
   location, in the other is an exact tie, for a model with decimal rates and for a symbolic
   one read at a decimal rate.  So is 0.223456789 against 0.1 + 0.123456789. *)
VerificationTest[
    With[{model = Append[qecBareModel[{{1}, {1}, {1}}, {{0}, {1}, {1}}, #], "Locations" -> {1, 2, 2}] &},
        Values[MapAt[First, #, "Table"]] & /@ {
            qecMLData[model[{3/10, 1/10, 2/10}], Automatic], qecMLData[model[{0.3, 0.1, 0.2}], Automatic],
            qecMLData[model[{0.223456789, 0.1, 0.123456789}], Automatic],
            qecMLData[model[{\[FormalQ], \[FormalQ]/3, 2 \[FormalQ]/3}], \[FormalQ] -> 3/1000],
            qecMLData[model[{\[FormalQ], \[FormalQ]/3, 2 \[FormalQ]/3}], \[FormalQ] -> 0.003]}],
    ConstantArray[{{0, 0}, 0}, 5],
    TestID -> "QEC-Transform-ML-decimal-rates-are-fractions"
]

(* One location with 3000 outcomes over 11 detectors, and an observable flipped with
   probability 1/2 + 10^-19: the second class is the larger one at every syndrome. *)
VerificationTest[
    With[{outcomes = IntegerDigits[Range[2, 3001], 2, 12]},
        With[{det = Join[IdentityMatrix[11], {ConstantArray[0, 11]}, outcomes[[All, ;; 11]]],
              obs = Join[ConstantArray[{0}, 11], {{1}}, ConstantArray[{0}, 3000]],
              pr = Join[1/Range[3, 13], {1/2 + 10^-19}, ConstantArray[1/7000, 3000]]},
            Values[MapAt[Union @* First, qecMLData[Append[qecBareModel[det, obs, pr], "Locations" -> Join[Range[12], ConstantArray[13, 3000]]], Automatic], "Table"]]]],
    {{1}, 2048},
    TestID -> "QEC-Transform-ML-location-with-many-outcomes"
]

(* A gap of 10^-17 is below what machine arithmetic resolves: the residues show the
   classes differ, and the syndrome is counted as a near-tie. *)
VerificationTest[
    qecMLData[qecBareModel[{{1}, {1}}, {{0}, {1}}, {1/10, 1/10 (1 + 10^-17)}], Automatic]["NearTies"],
    1,
    TestID -> "QEC-Transform-ML-near-tie-counted"
]

VerificationTest[
    KeyTake[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/1000], 1]["LogicalErrorRate", "MaximumLikelihood", All], "NearTies"],
    <|"NearTies" -> 0|>,
    TestID -> "QEC-Transform-ML-report-counts-near-ties"
]

(* ---- the state-space limit comes before the likelihood table ----

   The likelihood table needs the whole joint distribution of detectors and
   observables, so the size check must run before any of it is built.  A tiny
   limit tests the order without a large allocation: the refusal arrives and no
   table is stored. *)
VerificationTest[
    Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];
    With[{before = Length[DownValues[Evaluate[qecMLData]]]},
        {FailureQ[Block[{$QECLimits = <|"Results" -> 4|>},
            QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[1/1000], "Rounds" -> 1, "Decoder" -> "MaximumLikelihood"]]],
         Length[DownValues[Evaluate[qecMLData]]] - before}],
    {True, 0},
    {QECLogicalErrorRate::detbig},
    TestID -> "QEC-14-exact-likelihood-refused-before-table"
]

VerificationTest[
    Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];
    With[{before = Length[DownValues[Evaluate[qecMLData]]],
            dem = First[QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[1/1000], 1]]},
        {FailureQ[Block[{$QECLimits = <|"Results" -> 4|>}, qecMLData[dem, Automatic]]],
         Length[DownValues[Evaluate[qecMLData]]] - before}],
    {True, 0},
    {QECLogicalErrorRate::detbig},
    TestID -> "QEC-14-likelihood-table-checks-its-own-size"
]

(* The control: at the ordinary limit the same request builds its table once. *)
VerificationTest[
    Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];
    With[{before = Length[DownValues[Evaluate[qecMLData]]]},
        {NumericQ[QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[1/1000], "Rounds" -> 1, "Decoder" -> "MaximumLikelihood"]],
         Length[DownValues[Evaluate[qecMLData]]] - before}],
    {True, 1},
    TestID -> "QEC-14-likelihood-table-built-within-limit"
]

(* ---- rates at which a transform factor vanishes ----

   A fault of probability 1/2 makes its factor 1 - 2 p exactly 0.  The rate there is
   the value of the rate's polynomial, exact or decimal as the input is. *)
VerificationTest[
    With[{code = QECCode["BitFlipCode"]},
        {rate = Function[noise, QECLogicalErrorRate[code, noise, "Rounds" -> 1]]},
        {circuit = rate[qecNoise["Circuit"[p]]], readout = rate[qecNoise[{"BitFlip"[1/10], "MeasurementError" -> q}]]},
        {Table[rate[qecNoise["Circuit"[r]]] === (circuit /. p -> r), {r, {1/2, 15/16}}],
         rate[qecNoise[{"BitFlip"[1/10], "MeasurementError" -> 1/2}]] === (readout /. q -> 1/2),
         Chop[rate[qecNoise["Circuit"[0.5]]] - (circuit /. p -> 1/2)]}
    ],
    {{True, True}, True, 0},
    TestID -> "QEC-Transform-rate-at-a-vanishing-factor"
]

(* The observable is the detector, so reading the detector corrects every fault. *)
VerificationTest[
    QECCircuit["R 0\nX_ERROR(0.01) 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]", 1/100 -> #]["DetectorModel"]["LogicalErrorRate"] & /@ {1/2, 0.5},
    {0, 0.},
    TestID -> "QEC-Transform-fault-of-probability-one-half-is-corrected"
]

(* ---- rare failures at decimal rates ----

   The repetition code on 13 qubits fails when 7 or more bits flip: a binomial tail,
   far below 10^-16 at these rates, and a sum of positive terms to compare with. *)
VerificationTest[
    With[{tail = Function[r, Sum[Binomial[13, j] r^j (1 - r)^(13 - j), {j, 7, 13}]]},
        AllTrue[{1/1000, 1/2000},
            Abs[QECLogicalErrorRate[QECCode["Repetition"[13]], "BitFlip"[N[#]]] / tail[#] - 1] < 10^-12 &]
    ],
    True,
    TestID -> "QEC-Transform-rare-failure-at-decimal-rate"
]

VerificationTest[
    With[{rate = Function[r, QECLogicalErrorRate[QECCode["Repetition"[5]], "Circuit"[r], "Rounds" -> 1]]},
        Abs[rate[1.*^-9] / rate[10^-9] - 1] < 10^-12
    ],
    True,
    TestID -> "QEC-Transform-rare-circuit-failure-at-decimal-rate"
]

(* A circuit with an observable and no detector: nothing warns the decoder, so the flip
   goes through at its own rate. *)
VerificationTest[
    With[{dem = QECCircuit["R 0\nX_ERROR(0.01) 0\nM 0\nOBSERVABLE_INCLUDE(0) rec[-1]", 1/100 -> 1/100]["DetectorModel"]},
        Function[method, Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[]; dem["LogicalErrorRate", QECDecoder[dem, "Method" -> method]]] /@
            {Automatic, "MaximumLikelihood", "Matching"}
    ],
    {1/100, 1/100, 1/100},
    TestID -> "QEC-Transform-nothing-detected-everything-passes"
]

(* A circuit that declares no observable has no logical error rate, whatever the decoder. *)
VerificationTest[
    With[{dem = QECCircuit["R 0\nX_ERROR(0.01) 0\nM 0", 1/100 -> 1/100]["DetectorModel"]},
        Function[method, Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[]; First[dem["LogicalErrorRate", QECDecoder[dem, "Method" -> method]]]] /@
            {Automatic, "MaximumLikelihood", "Matching"}
    ],
    {"nological", "nological", "nological"},
    {QECDetectorModel::nological, QECDetectorModel::nological, QECDetectorModel::nological, General::stop},
    TestID -> "QEC-Transform-nothing-observed-no-logical-rate"
]


(* A second qubit whose two classes differ by 2 10^-20 is a near tie at each of the four
   patterns of the first; every exact report of the likelihood decoder says so. *)
VerificationTest[
    KeyDrop[With[{c = QECCode[{"ZI"}], n = qecNoise[{"BitFlip"[1/2 + 10^-20], "MeasurementError" -> 1/4}]},
        {m = QECDetectorModel[c, n, 1]}, {
        QECLogicalErrorRate[c, n, All, "Rounds" -> 1, "Decoder" -> "MaximumLikelihood"],
        m["LogicalErrorRate", "MaximumLikelihood", All],
        m["LogicalErrorRate", QECDecoder[m, "Method" -> "MaximumLikelihood"], All]
    }], "Decision"],
    ConstantArray[<|"Rate" -> 1/2 - 10^-20, "Acceptance" -> 1, "Failure" -> 1/2 - 10^-20, "NearTies" -> 4|>, 3],
    TestID -> "QEC-Transform-near-ties-in-every-exact-report"
]


(* A flip rate this close to one half makes the two error patterns behind each syndrome of a
   repetition code equal to machine arithmetic, and the odd length keeps them different: every
   syndrome is a near tie, by enumeration and by the transform. *)
VerificationTest[
    With[{n = qecNoise["BitFlip"[1/2 + 10^-20]]}, {
        QECLogicalErrorRate[QECCode["Repetition"[#]], n, All, "Decoder" -> "MaximumLikelihood"]["NearTies"] & /@ {3, 5, 11},
        QECLogicalErrorRate[QECCode["Repetition"[5]], n, All]["NearTies"],
        KeyExistsQ[QECLogicalErrorRate[QECCode["Repetition"[5]], n, All, "Decoder" -> "MinimumWeight"], "NearTies"]
    }],
    {{4, 16, 1024}, 16, False},
    TestID -> "QEC-Transform-near-ties-with-perfect-checks"
]


(* The near ties are those of the decoder that was used: of a given decoder, which chooses
   between whole classes, also when one readout is scored; and of the one reference point a
   delayed option gives. *)
VerificationTest[
    With[{c = QECCode[{"ZI"}], e = 10^-20}, {
        With[{n = qecNoise[<|"X" -> 3/10 + e, "Y" -> 1/5, "Z" -> 1/10 - e|>]},
            KeyTake[QECLogicalErrorRate[c, n, All, "Decoder" -> QECDecoder[c, n], "Basis" -> "Z"], {"Rate", "NearTies"}] === <|"Rate" -> 1/2 + e, "NearTies" -> 0|>],
        Module[{i = 0},
            {QECLogicalErrorRate[c, "BitFlip"[qecP], All, "Decoder" :> {"MaximumLikelihood", If[++i == 1, 1/10, 1/2 + e]}]["NearTies"], i}],
        QECLogicalErrorRate[c, "BitFlip"[1/2 + e], All, "Decoder" -> "MaximumLikelihood", "Basis" -> #]["NearTies"] & /@ {"Z", All}
    }],
    {True, {0, 1}, {2, 2}},
    TestID -> "QEC-Transform-near-ties-of-the-decoder-that-was-used"
]


(* ============================================================================
   The transform's fallback, and codes past the sum over all errors
   ============================================================================ *)

(* Sixty-one faults with sixty-one different rates, each of which flips the readout: too many
   distinct factors to group, so the rate comes from the distribution itself.  It is the
   probability that an odd number of them happens. *)
VerificationTest[
    With[{rates = qecP / Range[61]},
        {a = qecBareModel[ConstantArray[{0}, 61], ConstantArray[{1}, 61], rates], table = <|0 -> 0, 1 -> 0|>},
        {Symbol[qecScope <> "whtGroups"][a] === $Failed, Expand[qecExact[a, table] - (1 - Times @@ (1 - 2 rates)) / 2]}],
    {True, 0},
    TestID -> "QEC-Transform-fallback-with-many-distinct-factors"
]

(* Past the sum over all errors, the bit-flip rate of a repetition code is the probability
   that more than half of its qubits flip. *)
VerificationTest[
    Simplify[QECLogicalErrorRate[QECCode["Repetition"[11]], "BitFlip"[qecP], "Decoder" -> "MaximumLikelihood"] -
        Sum[Binomial[11, j] qecP^j (1 - qecP)^(11 - j), {j, 6, 11}], 0 < qecP < 1/2],
    0,
    TestID -> "QEC-Transform-likelihood-past-the-enumeration-is-majority-vote"
]


(* ---- the measured checks are the ones that were given ---- *)

(* The Steane code with each X check multiplied by the Z check on the same qubits.  Phase errors and
   reading errors: with all results the rate is that of the plain Steane code, 0.1306432, because each mixed
   check still sees the phase errors through its X part.  Keeping the results of one type needs checks that
   have a type, so it is refused although the code is CSS. *)
VerificationTest[
    With[{mixed = QECCode[{"IYYIIYY", "YIYIYIY", "IIIYYYY", "IZZIIZZ", "ZIZIZIZ", "IIIZZZZ"}],
          noise = {<|"X" -> 0, "Y" -> 0, "Z" -> 1/10|>, "MeasurementError" -> 1/100}},
        {mixed["CSSQ"], QECLogicalErrorRate[#, noise, "Rounds" -> 1, "Basis" -> "X"] & /@ {QECCode["SteaneCode"], mixed},
         FailureQ[QECLogicalErrorRate[mixed, noise, "Rounds" -> 1, "Basis" -> "X", "Results" -> "ReadoutChecks"]]}],
    {True, {1306432, 1306432} / 10^7, True},
    {QECCircuit::basiscss},
    TestID -> "QEC-Transform-one-type-of-result-needs-typed-checks"
]
