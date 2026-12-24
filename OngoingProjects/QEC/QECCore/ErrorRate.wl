(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECLogicalErrorRate]
PackageExport[$QECExactEnumerationLimit]

PackageScope[exactDigits]
PackageScope[genericNumbers]
PackageScope[exactGreaterQ]
PackageScope[reportNearTies]
PackageScope[$exactDigits]
PackageScope[codeLabelMatrix]
PackageScope[$codeExtractions]        (* Measurement.wl *)
PackageScope[codeErrorLabels]
PackageScope[codeErrorTally]
PackageScope[codeCosetRepresentatives]
PackageScope[cosetProbabilities]
PackageScope[codeLabelKeys]
PackageScope[codeMaximumLikelihoodDecoder]
PackageScope[codeMinimumWeightDecoder]
PackageScope[decoderFor]
PackageScope[exactRateQ]
PackageScope[capacityProbeRules]
PackageScope[decoderReachFor]
PackageScope[exactLogicalErrorRate]
PackageScope[codeCapacityTransformQ]
PackageScope[demProbeRules]
PackageScope[referenceRateFailure]
PackageScope[exactRates]
PackageScope[machineOrZero]
PackageScope[exactModel]
PackageScope[decimalPrecision]
PackageScope[decoderReference]
PackageScope[referenceResolvedQ]
PackageScope[reachValidQ]
PackageScope[reachFailure]
PackageScope[codeCapacityModel]
PackageScope[sampledLogicalErrorRate]
PackageScope[$QECDecoderProbeRate]
PackageScope[rateReport]
PackageScope[rateValue]


(* ============================================================================ *)
(* Decoding by inference, and the figure of merit.                              *)
(*                                                                              *)
(* One observation organises this whole file.  Label every n-qubit Pauli error   *)
(* by two things: which checks it anticommutes with (its syndrome, n-k bits),    *)
(* and which logical operators it anticommutes with (its logical class, 2k bits). *)
(* Both are the same kind of question, so both are one matrix product over GF(2) *)
(* against the checks stacked on top of the logical operators, halves swapped.    *)
(*                                                                              *)
(* That label decides everything:                                                *)
(*                                                                              *)
(*   - Two errors with the same label differ by a stabilizer, so a correction     *)
(*     for one corrects the other.  The label's fibre IS the coset.               *)
(*   - Decoding is: given the syndrome half, guess the logical half.  The best    *)
(*     guess is the class carrying the most probability -- maximum likelihood.    *)
(*     Minimum weight is the p -> 0 limit of that, and on a degenerate code like   *)
(*     Shor the two genuinely differ: many light errors in one class can outweigh  *)
(*     a single lighter error in another.                                         *)
(*   - Correction succeeds exactly when the guessed class was right.  So the      *)
(*     logical error rate needs no residual algebra per trial, only a comparison  *)
(*     of labels.                                                                 *)
(*                                                                                *)
(* And because the noise is i.i.d., the probability of an error depends only on   *)
(* its {number of X, of Y, of Z}.  So one pass over the errors, tallying counts   *)
(* per (syndrome, class, profile), answers every question about this code under   *)
(* every noise model and every rate, symbolic or numeric.  The pass is memoised    *)
(* on the code alone; changing p costs nothing.                                    *)
(* ============================================================================ *)

QECLogicalErrorRate::usage = "QECLogicalErrorRate[code, noise] gives the probability that a correction cycle leaves a logical error, computed exactly by enumeration. With a symbolic noise rate the result is an exact expression in it.\nQECLogicalErrorRate[code, noise, n] estimates the same quantity from n sampled errors.\nQECLogicalErrorRate[code, noise, All] and QECLogicalErrorRate[code, noise, n, All] give the full report, <|\"Rate\" -> ..., \"Acceptance\" -> ..., ...|>, which matters when the circuit post-selects on heralds: the rate is then conditional on acceptance.\nThe option \"Decoder\" chooses which decoder the number describes: \"MaximumLikelihood\" (the most probable coset, needs the full enumeration), \"MinimumWeight\" (the lookup table, cheap at any size), or Automatic, which takes maximum likelihood when the code can be enumerated and minimum weight when it cannot.\nThe option \"Rounds\" gives the number of correction cycles: one by default when the checks are read perfectly, and as many as the code's distance when they are not.";

QECLogicalErrorRate::toobig = "Exact enumeration needs 4^`1` = `2` errors, above the limit $QECExactEnumerationLimit = `3`. Give a sample count as a third argument to estimate it instead, or raise the limit.";

QECLogicalErrorRate::neartie = "With the irrational rates of this model, the most probable classes at some of the `1` syndromes are too close for the arithmetic used to tell which is the larger; the lowest class was taken there. Give a rational reference rate.";
QECLogicalErrorRate::nological = "The code has no logical qubits, so there is no logical error to make.";

QECLogicalErrorRate::mwdecoder = "4^`1` errors is above $QECExactEnumerationLimit, so the estimate describes the minimum-weight lookup decoder rather than maximum likelihood. Pass \"Decoder\" -> \"MinimumWeight\" to choose it deliberately, or raise the limit for maximum likelihood.";

QECLogicalErrorRate::reachone = "The code has `1` qubits, too many to establish its distance cheaply, so the minimum-weight table reaches weight one only. Pass \"DecoderReach\" -> w for a deeper table.";

QECLogicalErrorRate::mlneedsall = "Maximum-likelihood decoding weighs every coset, so it needs all 4^`1` = `2` errors, above $QECExactEnumerationLimit = `3`. Use \"Decoder\" -> \"MinimumWeight\", or raise the limit.";

$QECExactEnumerationLimit = 4^10;

(* Where the decoder's argmax is resolved when the noise rate is symbolic.  A
   decoder is a fixed function; it has to be chosen before the rate is a free
   variable.  Choosing it at a small rate is both the physically relevant regime
   and the one where maximum likelihood agrees with minimum weight.  Once chosen,
   the error rate reported for it is exact for every p.  The value is a physical
   error rate, not a value of the symbol: see noiseProbeRules. *)
$QECDecoderProbeRate = 1/1000;

(* Every decimal number in an expression as an exact fraction: the decimal itself when it
   has at most 12 digits, and otherwise, as for 0.001/15, the simplest fraction that rounds
   to it. *)
exactRates[expr_] /; ! decimalQ[expr] := expr
exactRates[expr_] := onCoefficients[ReplaceAll[x_Real :> exactRate[x]], expr]
exactRate[x_ ? MachineNumberQ] := With[
    {d = Round[SetPrecision[x, Infinity], 10^(Last[MantissaExponent[x]] - 12)]},
    If[N[d] - x == 0, d, nearestFraction[x]]
]
exactRate[x_] := nearestFraction[x]

(* The simplest fraction that rounds to x.  A number that differs from 1 keeps the
   difference: 1 - x is the probability that nothing happens. *)
nearestFraction[x_] := With[{r = Rationalize[x, 0]}, If[r === 1 && x - 1 != 0, SetPrecision[x, Infinity], r]]

(* The probabilities of a noise record as fractions that still add up to one.  Each is read
   on its own except the largest, which is one minus the others, so that a tiny one
   beside a rate close to 1 is neither lost nor made up.  Symbolic ones are compared
   with every symbol at $QECDecoderProbeRate. *)
exactNoise[noise_Association] /; ! decimalQ[noise] := noise
exactNoise[noise_Association] := With[{exact = exactRates[noise]},
    If[ KeyExistsQ[noise, "Probabilities"],
        Append[exact, "Probabilities" -> With[{ps = exact["Probabilities"]},
            {sizes = atPoint[ps, Thread[freeSymbols[ps] -> $QECDecoderProbeRate]]},
            {k = If[VectorQ[sizes, NumericQ], First[Ordering[sizes, -1]], 1]},
            ReplacePart[ps, k -> 1 - Total[Delete[ps, k]]]]],
        exact
    ]
]

(* A detector model with its decimal rates read as fractions.  The rows of a model built
   from a noise description are read from that description again, since a rate divided over
   the outcomes of a location was already rounded once; the rows of any other model are read one by one,
   and a location whose outcomes then exceed one by that rounding is scaled back. *)
exactModel[a_Association] /; ! decimalQ[KeyTake[a, {"Probabilities", "Noise", "Rate"}]] := a
exactModel[a_Association] := Join[a, exactRates[KeyTake[a, {"Rate"}]],
    If[AssociationQ[Lookup[a, "Noise"]], <|"Noise" -> exactNoise[a["Noise"]]|>, <||>],
    <|"Probabilities" -> With[{again = modelProbabilities[a]},
        If[ Length[again] === Length[a["Probabilities"]] && sameRatesQ[again, a["Probabilities"]],
            again,
            normalisedLocations[a, exactRates[a["Probabilities"]]]
        ]]|>
]

(* the same rates up to rounding, with every symbol at $QECDecoderProbeRate *)
sameRatesQ[p1_List, p2_List] := With[{pairs = DeleteDuplicates[Transpose[{p1, p2}]]},
    AllTrue[atPoint[exactRates[pairs[[All, 1]] - pairs[[All, 2]]], Thread[freeSymbols[pairs] -> $QECDecoderProbeRate]],
        TrueQ[Abs[#] < 10^-12] &]]

modelProbabilities[a_Association] /; AssociationQ[Lookup[a, "Noise"]] && KeyExistsQ[a, "Code"] := Replace[
    demRestrictBasis[codeDetectorModel[a["Code"], exactNoise[a["Noise"]], a["Rounds"], a["Extraction"]], Lookup[a, "Basis", All]], {
        m_Association :> If[m["Locations"] === a["Locations"], m["Probabilities"], {}],
        _ -> {}
    }
]
(* the code-capacity model: X, Y and Z of every qubit *)
modelProbabilities[a_Association] /; AssociationQ[Lookup[a, "Noise"]] && KeyExistsQ[a["Noise"], "Probabilities"] :=
    Catenate[ConstantArray[exactNoise[a["Noise"]]["Probabilities"][[2 ;; 4]], Length[a["Probabilities"]] / 3]]
modelProbabilities[_Association] := {}

normalisedLocations[a_Association, ps_List] := If[ VectorQ[ps, NumericQ],
    Fold[With[{total = Total[#1[[#2]]]}, If[total > 1, ReplacePart[#1, Thread[#2 -> #1[[#2]] / total]], #1]] &, ps, demGroups[a]],
    ps
]

(* The precision a result computed from these decimals is given in. *)
decimalPrecision[expr_] := Precision[DeleteCases[Cases[expr, _Real, {0, Infinity}], x_ /; x == 0] /. {} -> 0.]

(* The probe point of a detector model, at physical rate r: its noise model's, when
   it carries one, or where the one rate of a circuit read from Stim equals r.  A model
   with neither has only its symbols to set. *)
demProbeRules[a_Association, r_ : $QECDecoderProbeRate] := Which[
    AssociationQ[Lookup[a, "Noise"]], noiseProbeRules[a["Noise"], r],
    KeyExistsQ[a, "Rate"], rateProbeRules[{a["Rate"]}, freeSymbols[a["Rate"]], r],
    True, Thread[freeSymbols[a["Probabilities"]] -> r]
]

(* THE REFERENCE POINT of a decoder: Automatic, a physical rate above 0 and at most 1, or
   rules for the symbols.  At a rate of zero every error has probability zero and there
   is nothing to weigh. *)
referenceSpecQ[Automatic] := True
referenceSpecQ[r_ ? NumericQ] := probabilityQ[r] && r != 0
referenceSpecQ[(_Rule | _RuleDelayed) | {(_Rule | _RuleDelayed) ...}] := True
referenceSpecQ[_] := False

(* The rules a reference point stands for, for a noise record or a detector model. *)
referenceRules[_, rules : (_List | _Rule | _RuleDelayed)] := rules
referenceRules[a_Association, ref_] := If[KeyExistsQ[a, "DetectorMatrix"], demProbeRules, noiseProbeRules][a, Replace[ref, Automatic :> $QECDecoderProbeRate]]

(* Whether every number of a record is a probability a physical channel can have: the Pauli
   probabilities, which add up to one, the readout error and the rate of each location.  In
   a detector model the mechanisms are exclusive outcomes of locations, so each location's
   total has to be a probability too; and so do the physical rates the model was built
   from, since mechanisms with no effect are left out of it. *)
resolvedRatesQ[a_Association] /; KeyExistsQ[a, "DetectorMatrix"] := With[{rates = a["Probabilities"]},
    VectorQ[rates, NumericQ] && AllTrue[Join[rates, Total[rates[[#]]] & /@ demGroups[a]], probabilityQ] &&
        (! AssociationQ[Lookup[a, "Noise"]] || resolvedRatesQ[a["Noise"]]) &&
        NumericQ[Lookup[a, "Rate", 0]] && probabilityQ[Lookup[a, "Rate", 0]]
]
resolvedRatesQ[noise_Association] := ! noiseSymbolicQ[noise] && noiseValidQ[noise]

(* THE ONE CHECK, made wherever a decoder is chosen from rates: the point has to turn every
   rate into a probability.  A record whose rates are numbers was checked when it was made, and
   its decoder is fixed at them, so it takes no other point. *)
referenceResolvedQ[a_Association, ref_ : Automatic] := If[recordNumericQ[a],
    ref === Automatic,
    referenceSpecQ[ref] && resolvedRatesQ[ratesAt[KeyTake[a, $ratedKeys], referenceRules[a, ref]]]
]

(* A record at a point.  Decimal rates are worked out to 40 digits, where the tail of a pulse
   is a small number like any other, and given in machine numbers. *)
ratesAt[record_Association, rules_] := ratesAt[#, rules] & /@ record
ratesAt[x_, _] /; ArrayQ[x, _, NumericQ] || freeSymbols[x] === {} := x
ratesAt[x_, rules_] /; ! decimalQ[{x, rules}] := x /. rules
ratesAt[x_, rules_] := machineOrZero[SetPrecision[x, 40] /. SetPrecision[rules, 40]]

(* Machine numbers, zero where one is below their range. *)
machineOrZero[x_] := N[x /. r_Real /; Abs[r] < 10^-300 -> 0.]

$ratedKeys = {"DetectorMatrix", "Probabilities", "Locations", "Noise", "Rate", "Rates", "Level", "MeasurementError", "Name"};

(* a detector model counts as numeric only when the noise it was built from is too, since a
   rate whose faults have no effect is in none of its rows *)
recordNumericQ[a_Association] := If[KeyExistsQ[a, "DetectorMatrix"],
    VectorQ[a["Probabilities"], NumericQ] && NumericQ[Lookup[a, "Rate", 0]] && (! AssociationQ[Lookup[a, "Noise"]] || ! noiseSymbolicQ[a["Noise"]]),
    ! noiseSymbolicQ[a]]

(* The rules of a reference point that passed the check, or the refusal. *)
decoderReference[a_Association, ref_ : Automatic] := Which[
    referenceResolvedQ[a, ref], referenceRules[a, ref],
    recordNumericQ[a], qecMessageFailure[QECLogicalErrorRate::decoderref, ref],
    True, referenceRateFailure[ref]
]

referenceRateFailure[ref_] := qecMessageFailure[QECLogicalErrorRate::refrate, Replace[ref, Automatic :> $QECDecoderProbeRate]]


(* ---- the label ---- *)

(* Checks stacked on logical operators, X and Z halves exchanged, so that
   row . labelMatrix^T is the vector of symplectic products. *)
codeLabelMatrix[a_Association] := qecMemoKey[codeLabelMatrix[a]] = swapHalves[
    Join[a["CheckMatrix"], symplecticPart /@ Join @@ Values[codeLogicalVectors[a]]]
]

(* {syndrome bits, class bits} for a list of Pauli rows, in one product. *)
codeErrorLabels[a_Association, rows_List] := rowProducts[rows, codeLabelMatrix[a]]

(* Both halves of the label as integers, from one product: {syndrome keys, class keys}.
   Computing them together matters -- the sampled route calls this on every draw. *)
codeLabelKeys[a_Association, rows_List] := With[
    {m = codeStabilizerCount[a], labels = codeErrorLabels[a, rows]},
    {bitRowsToIntegers[labels[[All, 1 ;; m]]], bitRowsToIntegers[labels[[All, m + 1 ;; -1]]]}
]

(* All 4^n Pauli rows on n qubits, phase 0. *)
allPauliRows[n_Integer] := With[
    {pairs = Tuples[Values[$pauliLetterXZ], n]},
    Join[pairs[[All, All, 1]], pairs[[All, All, 2]], ConstantArray[0, {4^n, 1}], 2]
]


(* ---- the one pass ---- *)

(* <|{synKey, classKey, nx, ny, nz} -> count|> over every error, plus a
   minimum-weight representative per (synKey, classKey).  Memoised on the code:
   it is a fact about the code, not about any noise model. *)
codeErrorTally[a_Association] := qecMemoKey[codeErrorTally[a]] = With[
    {n = a["Qubits"], rows = allPauliRows[a["Qubits"]]},
    {labels = Transpose[codeLabelKeys[a, rows]], profiles = rowProfile[rows]},
    (* Heaviest first, so that building the Association leaves the lightest
       representative in place (a later key overwrites an earlier one). *)
    {order = Ordering[Total[profiles, {2}], All, Greater]},
    <|
        "Counts" -> Counts[Join[labels, profiles, 2]],
        "Representatives" -> AssociationThread[labels[[order]], rows[[order]]],
        "Qubits" -> n,
        "Checks" -> codeStabilizerCount[a]
    |>
]

exactEnumerableQ[a_Association] := 4^a["Qubits"] <= $QECExactEnumerationLimit


(* ---- code capacity as a fault model ---- *)

(* Each qubit is one location whose X, Y and Z are exclusive outcomes; an outcome's
   effect is its label, the syndrome bits and the logical-class bits.  The
   distribution over labels is then the XOR convolution of the qubits, which the
   Walsh-Hadamard route of a detector model computes over the 2^(m + 2k) labels
   instead of the 4^n errors.  It is the route taken wherever the labels fit; the
   enumeration of errors gives the lightest error of each class, and answers where the
   transform cannot. *)
codeCapacityModel[a_Association, noise_Association] := qecMemoKey[codeCapacityModel[a, noise]] = Module[
    {n = a["Qubits"], m = codeStabilizerCount[a], rows, labels},
    rows = Catenate @ Table[
        Join[xz[[1]] UnitVector[n, q], xz[[2]] UnitVector[n, q], {0}],
        {q, n}, {xz, $oneQubitPaulis}
    ];
    labels = codeErrorLabels[a, rows];
    <|
        "DetectorMatrix" -> labels[[All, 1 ;; m]],
        "ObservableMatrix" -> labels[[All, m + 1 ;; -1]],
        "HeraldMatrix" -> ConstantArray[{}, 3 n],
        "Heralds" -> 0,
        "Probabilities" -> Catenate[ConstantArray[noise["Probabilities"][[2 ;; 4]], n]],
        "Locations" -> Catenate[Table[{q, q, q}, {q, n}]],
        "Detectors" -> m,
        "Observables" -> Length[First[labels]] - m,
        "Noise" -> noise
    |>
]

(* one readout has half the observables of the logical class *)
codeCapacityTransformQ[a_Association, basis_ : All] :=
    2^(codeStabilizerCount[a] + If[basis === All, 2, 1] codeLogicalQubits[a]) <= $QECExactDetectorLimit


(* ---- maximum-likelihood decoding ---- *)

(* Probability of each (syndrome, class) under the noise, as an exact expression. *)
cosetProbabilities[a_Association, noise_Association] := qecMemoKey[cosetProbabilities[a, noise]] = With[
    {tally = codeErrorTally[a]},
    Merge[
        KeyValueMap[#1[[;; 2]] -> #2 noiseProfileProbability[noise, tally["Qubits"], #1[[3 ;; 5]]] &, tally["Counts"]],
        Total
    ]
]

(* syndrome -> the class carrying the most probability.  With a symbolic rate the
   comparison is made at a reference point: by default where the physical error rate
   is $QECDecoderProbeRate (see the note above), or at the physical rate r of
   {"MaximumLikelihood", r}, or at the point a list of rules sets. *)
codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_ : Automatic] := codeMaximumLikelihoodDecoder[a, noise, ref, All]

(* THE SCORED READOUT.  Maximum likelihood weighs together the classes that agree on it and
   picks its most probable value, which is not in general the readout of the most probable
   whole class.  The value is kept as a class key with the other readout's bits zero.  With
   All the readout is the whole class.

   There are two exact ways to it, kept as checks of each other: the convolution over the
   qubits, taken wherever its labels fit, and the sum over all errors. *)
codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_, basis_] /; codeCapacityTransformQ[a, basis] :=
    qecMemoKey[codeMaximumLikelihoodDecoder[a, noise, ref, basis]] = With[{k = codeLogicalQubits[a]},
        Replace[
            demMaximumLikelihoodTable[readoutModel[codeCapacityModel[a, noise], basis, k], ref],
            syndromeVector[v_List] :> AssociationThread[Range[0, Length[v] - 1] ->
                If[basis === "X", Replace[v, x_Integer /; x >= 0 :> x 2^k, {1}], v]]
        ]
    ]

codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_, basis_] :=
    qecMemoKey[codeMaximumLikelihoodDecoder[a, noise, ref, basis]] = With[
        {mask = readoutMask[basis, codeLogicalQubits[a]]},
        {marginal = Function[probs, Merge[KeyValueMap[{#1[[1]], BitAnd[#1[[2]], mask]} -> #2 &, probs], Total]] /@ decoderProbabilities[a, noise, ref]},
        reportNearTies[GroupBy[Keys[First[marginal]], First, Last[mostProbable[#, First[marginal], Last[marginal]]] &], 2^codeStabilizerCount[a]]
    ]

(* The coset probabilities a likelihood decoder compares, as exact numbers: a symbolic
   model at its reference point, decimal rates and references read as fractions first; and
   the same with the irrational numbers made generic. *)
decoderProbabilities[a_Association, noise_Association, ref_] := With[
    {exact = exactNoise[noise]},
    {rules = If[noiseSymbolicQ[noise], Flatten[{capacityProbeRules[exact, exactRates[ref]]}], {}]},
    {probs = cosetProbabilities[a, exact] /. rules},
    (* the same with generic numbers for the irrational ones, needed only when there are some *)
    {probs, If[AllTrue[probs, MatchQ[#, _Integer | _Rational] &], probs,
        cosetProbabilities[a, Append[exact, "Probabilities" -> genericNumbers[exact["Probabilities"] /. rules]]]]}
]

(* The most probable key, the lowest class on an exact tie: every method that decodes by
   maximum likelihood breaks a tie this way.  Machine numbers settle every comparison
   further apart than their rounding; the keys left are compared exactly. *)
mostProbable[unordered_List, probs_, generic_] := With[{keys = Sort[unordered]}, {v = machineOrZero[N[Lookup[probs, keys], 20]]},
    Fold[If[exactGreaterQ[probs[#2], probs[#1], With[{a = #1, b = #2}, Function[MatchQ[generic[a], _Integer | _Rational] && generic[a] === generic[b]]]], #2, #1] &, Pick[keys, UnitStep[v - (1 - 10^-9) Max[v]], 1]]
]

(* Whether y is the larger of two exact probabilities.  Rational numbers are compared as
   they are; irrational ones to $exactDigits digits.  Two that agree to nine tenths of those
   are equal when they are the same function of the irrational numbers in them, which
   sameQ tells; otherwise the comparison is not settled, and is reported with Sow.  The
   transform follows the same rule. *)
exactGreaterQ[y : (_Integer | _Rational), x : (_Integer | _Rational), _] := y > x
exactGreaterQ[y_, x_, sameQ_] := With[{v = exactDigits[{y, x}, $exactDigits]},
    Which[
        Abs[v[[1]] - v[[2]]] > 10^(-9 $exactDigits / 10) Max[v], v[[1]] > v[[2]],
        TrueQ[sameQ[]], False,
        True, Sow[1, "NearTie"]; False
    ]
]

(* An expression with every irrational number in it replaced by a rational one near it, the
   same number always by the same one.  Two probabilities that stay equal are equal for a
   reason that does not depend on the value of the irrational number. *)
genericNumbers[x_ ? AtomQ] /; ! NumericQ[x] || MatchQ[x, _Integer | _Rational] := x
genericNumbers[Power[b_, n_Integer]] := genericNumbers[b]^n
genericNumbers[Power[b_ ? NumericQ, r_Rational]] := genericNumber[Power[b, 1 / Denominator[r]]]^Numerator[r]
genericNumbers[x : (_Plus | _Times | _List | _Association | _Rule)] := genericNumbers /@ x
genericNumbers[x_] /; NumericQ[x] := genericNumber[x]
genericNumbers[x_] := genericNumbers /@ x
genericNumber[x_] := genericNumber[x] = Rationalize[N[x, 30], Abs[N[x, 30]] 10^-6] (1 + 1 / Prime[10^4 + Mod[Hash[x], 10^4]])

(* An expression whose near ties are reported once. *)
SetAttributes[reportNearTies, HoldFirst];
reportNearTies[expr_, total_] := With[{r = Reap[expr, "NearTie"]},
    If[Last[r] =!= {}, Message[QECLogicalErrorRate::neartie, total]];
    First[r]
]

$exactDigits = 1000;
exactDigits[x_, digits_Integer] := Block[{$MaxExtraPrecision = 10 digits}, N[x, digits]]

capacityProbeRules[noise_, ref_] := referenceRules[noise, ref]

(* The same syndrome -> class map, read off the minimum-weight lookup table instead.

   This is the decoder for codes that cannot be enumerated.  The table only needs the
   errors up to the weight the code guarantees (see codeDecoderToWeight), not all 4^n,
   so it is cheap at any size; what it gives up is the weighing of whole cosets, which
   is what maximum likelihood adds and what pays off under biased noise.

   A syndrome the table does not cover has no correction, and an uncorrectable syndrome
   is a failure, so it is simply absent here and the caller counts it as one. *)
codeMinimumWeightDecoder[a_Association, reach_Integer] := qecMemoKey[codeMinimumWeightDecoder[a, reach]] =
    AssociationThread @@ codeLabelKeys[a, Values[codeDecoderToWeight[a, reach]]]

(* How far up the table reaches.  Deliberately NOT the code's guaranteed weight by
   default on a large code: that weight is floor((d-1)/2), and knowing d means running
   the distance search, whose only bound is the weight of the standard-form logical
   operators.  When those come out heavy -- the [[n,n-2,2]] family is the case that
   caught this -- the bound bounds nothing and the search degenerates to nearly the
   full 4^n it was supposed to avoid.  So a code small enough to enumerate uses its
   real guaranteed weight, and a larger one defaults to weight one and says so; raise
   it explicitly with "DecoderReach" when the code deserves more, at the cost of
   enumerating every error up to that weight. *)
decoderReachFor[a_Association ? exactEnumerableQ, Automatic] := codeDecoderReach[a]

decoderReachFor[a_Association, Automatic] := (Message[QECLogicalErrorRate::reachone, a["Qubits"]]; 1)

decoderReachFor[_Association, w_Integer ? Positive] := w

decoderReachFor[_Association, w_] := reachFailure[w]

(* What "DecoderReach" may be.  Every function that takes the option checks it, whether or
   not the decoder it goes on to use reads a reach. *)
reachValidQ[w_] := MatchQ[w, Automatic | _Integer ? Positive]

QECLogicalErrorRate::reach = "\"DecoderReach\" -> `1` is not a number of errors a decoder can reach; give a positive integer or Automatic.";
reachFailure[w_] := qecMessageFailure[QECLogicalErrorRate::reach, w]

(* THE ONE READING OF A DECODER CHOICE, {kind, reference point}: Automatic, maximum likelihood
   with the point its rates are read at when they are symbols, matching, minimum weight, or a
   QECDecoder, whose record is the second entry.  None is anything else, refused by
   decoderRefusal rather than read as a default. *)
$decoderNames = {Automatic, "MaximumLikelihood", "Matching", "MinimumWeight"};
decoderChoice[{"MaximumLikelihood", ref_}] := {"MaximumLikelihood", ref}
decoderChoice[QECDecoder[d_Association]] := {"Object", d}
decoderChoice[spec_] := If[choiceQ[$decoderNames, spec], {spec, Automatic}, None]

decoderRefusal[spec_] := qecMessageFailure[QECLogicalErrorRate::decoder, spec,
    "Automatic, \"MinimumWeight\", \"Matching\", \"MaximumLikelihood\", {\"MaximumLikelihood\", p0} or a QECDecoder"]

(* The decoder of a code-capacity rate, as syndrome key -> class key.  A likelihood decoder
   maximises the readout that is scored; every other decoder is the same whatever is scored. *)
decoderFor[a_Association, noise_Association, spec_, reachSpec_, basis_ : All] := Replace[decoderChoice[spec], {
    None :> decoderRefusal[spec],
    {"Object", d_} :> capacityObjectDecoder[a, d],
    {"Matching", _} :> Replace[codeMatching[a, noise], m_Association :> matchingLookup[m]],
    {"MinimumWeight", _} :> codeMinimumWeightDecoder[a, decoderReachFor[a, reachSpec]],
    {kind_, ref_} :> likelihoodDecoder[a, noise, kind, ref, reachSpec, basis]
}]

(* Automatic is maximum likelihood, and minimum weight where the sum it needs is out of
   reach.  It says so, because the two answer different questions. *)
likelihoodDecoder[a_Association, noise_Association, kind_, ref_, reachSpec_, basis_] := Which[
    kind === Automatic && ! exactRateQ[a, basis],
        With[{reach = decoderReachFor[a, reachSpec]},
            Message[QECLogicalErrorRate::mwdecoder, a["Qubits"]];
            codeMinimumWeightDecoder[a, reach]],
    ! referenceResolvedQ[noise, ref],
        decoderReference[noise, ref],
    ! exactRateQ[a, basis],
        enumerationFailure[a],
    True,
        codeMaximumLikelihoodDecoder[a, noise, ref, basis]
]

(* Whether the sum over all errors can be made at all, by enumeration or by the transform. *)
exactRateQ[a_Association, basis_ : All] := exactEnumerableQ[a] || codeCapacityTransformQ[a, basis]

enumerationFailure[a_Association] :=
    qecMessageFailure[QECLogicalErrorRate::mlneedsall, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit]

(* The corrections of maximum likelihood are read off the enumeration of all errors, at rates
   that are numbers or can be made so: the refusal, or None. *)
likelihoodRefusal[a_Association, noise_Association] := Which[
    noiseLevel[noise] === "Circuit", qecMessageFailure[QECCode::datanoise, "Decoder"],
    ! exactEnumerableQ[a], enumerationFailure[a],
    ! referenceResolvedQ[noise], decoderReference[noise],
    True, None
]

(* The correction the decoder applies for a syndrome: a minimum-weight member of
   the chosen coset. *)
codeCosetRepresentatives[a_Association, noise_Association] := qecMemoKey[codeCosetRepresentatives[a, noise]] = With[
    {tally = codeErrorTally[a], decoder = codeMaximumLikelihoodDecoder[a, noise]},
    Association @ KeyValueMap[#1 -> tally["Representatives"][{#1, #2}] &, decoder]
]


(* ---- the figure of merit ---- *)

(* Exact: sum, over syndromes, of the probability the decoder guessed the class
   wrong.  Every term is exact, so a symbolic rate gives a polynomial. *)
(* WHICH READOUT FAILS.  A class key holds 2k bits, the products with the Xbar first
   and with the Zbar last.  An error whose Zbar bits differ from the correction's
   flips the Z readout; one whose Xbar bits differ flips the X readout.  "Basis" -> All
   scores any change of logical class, "Z" only the Z readout and "X" only the X
   readout; the decoder is the same in all three. *)
readoutMask[All, k_Integer] := 2^(2 k) - 1
readoutMask["Z", k_Integer] := 2^k - 1
readoutMask["X", k_Integer] := 2^(2 k) - 2^k

(* The code-capacity model with only the scored readout's observables, and a table
   reduced to them. *)
readoutModel[model_Association, All, _Integer] := model
readoutModel[model_Association, basis_String, k_Integer] := With[{cols = If[basis === "Z", Range[k + 1, 2 k], Range[k]]},
    Join[model, <|"ObservableMatrix" -> model["ObservableMatrix"][[All, cols]], "Observables" -> k|>]
]
readoutTable[table_Association, All, _Integer] := table
readoutTable[table_Association, "Z", k_Integer] := Mod[table, 2^k]
readoutTable[table_Association, "X", k_Integer] := Quotient[table, 2^k]

exactLogicalErrorRate[a_Association, noise_Association, decoder_] := exactLogicalErrorRate[a, noise, decoder, All]

exactLogicalErrorRate[a_Association, noise_Association, decoder_, basis_] /; codeCapacityTransformQ[a, basis] := With[
    {r = demTransformFailure[
        readoutModel[codeCapacityModel[a, noise], basis, codeLogicalQubits[a]],
        readoutTable[decoderLookup[decoder, Range[0, 2^codeStabilizerCount[a] - 1]], basis, codeLogicalQubits[a]]
    ]},
    Which[
        ! FailureQ[r], Expand[First[r]],
        exactEnumerableQ[a], exactEnumeratedRate[a, noise, decoder, basis],
        True, qecMessageFailure[QECLogicalErrorRate::toobig, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit]
    ]
]

exactLogicalErrorRate[a_Association, noise_Association, decoder_, basis_] := exactEnumeratedRate[a, noise, decoder, basis]

exactEnumeratedRate[a_Association, noise_Association, decoder_] := exactEnumeratedRate[a, noise, decoder, All]

(* An unanswered syndrome (-1) fails whatever the readout. *)
exactEnumeratedRate[a_Association, noise_Association, decoder_, basis_] := With[
    {table = decoderLookup[decoder, Keys[cosetProbabilities[a, noise]][[All, 1]]], mask = readoutMask[basis, codeLogicalQubits[a]]},
    Expand @ Total @ KeyValueMap[
        With[{guess = Lookup[table, #1[[1]], -1]}, If[guess =!= -1 && BitAnd[BitXor[#1[[2]], guess], mask] === 0, 0, #2]] &,
        cosetProbabilities[a, noise]
    ]
]

(* Sampled: draw errors, label them, and count the ones whose class the decoder
   would have missed.  No per-trial GF(2) work -- the label already decides it. *)
sampledLogicalErrorRate[a_Association, noise_Association, count_Integer, decoder_] :=
    sampledLogicalErrorRate[a, noise, count, decoder, All]

sampledLogicalErrorRate[a_Association, noise_Association, count_Integer, decoder_, basis_] :=
    sampledLogicalErrorRate[a, noise, count, decoder, basis, 1]

(* Every run is so many cycles; the classes they leave add up, and one unanswered syndrome
   among them fails the run. *)
sampledLogicalErrorRate[a_Association, noise_Association, count_Integer, decoder_, basis_, rounds_Integer] := With[
    {keys = codeLabelKeys[a, noiseSampleRows[noise, a["Qubits"], count rounds]]},
    (* a matching decoder decodes only the syndromes the sample actually drew *)
    {table = decoderLookup[decoder, First[keys]]},
    (* A syndrome absent from the decoder is one it cannot correct, which is a failure:
       the -1 default is counted as one whatever the readout. *)
    {guess = Lookup[table, First[keys], -1]},
    {left = BitAnd[BitXor[guess, Last[keys]], readoutMask[basis, codeLogicalQubits[a]]], unanswered = 1 - Unitize[guess + 1]},
    {cycles = Function[v, Transpose[Partition[v, rounds]]]},
    N @ Divide[Total[Unitize[(BitXor @@ cycles[left]) + Total[cycles[unanswered]]]], count]
]


Options[QECLogicalErrorRate] = {"Decoder" -> Automatic, "DecoderReach" -> Automatic,
    "Rounds" -> Automatic, "Extraction" -> "BareAncilla", "Basis" -> All};

(* ONE RETURN TYPE.  QECLogicalErrorRate gives the rate and only the rate: a number,
   or an exact expression when the noise is symbolic, and Indeterminate when a
   post-selected circuit accepts nothing (with the message saying so).  It used to
   return an Association instead whenever the circuit had heralds, so the caller had
   to know the circuit's internals to know the shape of the answer.

   The whole report -- the conditional rate, the acceptance, and the joint failure
   probability they come from -- is one argument away, QECLogicalErrorRate[..., All],
   on the QuantumLinearSolve[m, b, All] precedent, and it has the same keys whether or
   not anything was post-selected: without heralds the acceptance is 1 and the failure
   is the rate.  It is also what the detector model answers as dem["LogicalErrorRate"],
   dem["Acceptance"] and dem["Failure"]. *)
rateArguments[opts___] := Sequence @@ (OptionValue[QECLogicalErrorRate, {opts}, #] & /@
    {"Decoder", "DecoderReach", "Rounds", "Extraction", "Basis"})

(* The report of a rate, exact (None) or from a number of shots.  A conditional rate is
   already a report, and a refusal is passed on. *)
rateReport[r_Association, _] := r
rateReport[r : (_ ? FailureQ | _Missing), _] := r
rateReport[r_, None] := <|"Rate" -> r, "Acceptance" -> 1, "Failure" -> r|>
rateReport[r_, count_Integer] := <|"Rate" -> r, "Acceptance" -> 1., "Accepted" -> count, "Shots" -> count|>

(* The syndromes at which a likelihood decoder of perfect checks chose between classes that
   machine arithmetic cannot separate, as in the report of a detector model.  Automatic is
   maximum likelihood wherever an exact rate is.  A decoder that is given was chosen with its
   own noise and between whole classes, whatever readout is scored.  A sum over all errors
   that was allowed allows its patterns too, which are fewer. *)
capacityNearTies[a_Association, _, QECDecoder[d_Association], _] := If[d["Method"] === "MaximumLikelihood",
    capacityNearTies[a, d["Noise"], "MaximumLikelihood", All], <||>]
capacityNearTies[a_Association, noise_Association, spec_, basis_] := Block[
    {$QECExactDetectorLimit = Max[$QECExactDetectorLimit, If[exactEnumerableQ[a], 4^a["Qubits"], 0]]},
    nearTieCount[readoutModel[codeCapacityModel[a, noise], basis, codeLogicalQubits[a]], Replace[spec, Automatic -> "MaximumLikelihood"]]
]

rateValue[r_Association] := r["Rate"]
rateValue[r_] := r

(* A code that failed has said why; the failure is passed on, as that of a noise description
   is by withNoise. *)
QECLogicalErrorRate[f_ ? FailureQ, ___] := f

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, All, opts : OptionsPattern[]] := withNoise[spec, Function[noise,
    With[{options = {rateArguments[opts]}}, Replace[
        rateReport[logicalErrorRate[a, noise, None, Sequence @@ options], None],
        r_Association /; noiseLevel[noise] === "CodeCapacity" :> Join[r, capacityNearTies[a, noise, First[options], Last[options]]]]]]]

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, count_Integer ? Positive, All, opts : OptionsPattern[]] :=
    withNoise[spec, rateReport[logicalErrorRate[a, #, count, rateArguments[opts]], count] &]

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, opts : OptionsPattern[]] :=
    withNoise[spec, rateValue[logicalErrorRate[a, #, None, rateArguments[opts]]] &]

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, count_Integer ? Positive, opts : OptionsPattern[]] :=
    withNoise[spec, rateValue[logicalErrorRate[a, #, count, rateArguments[opts]]] &]

(* With noisy checks the rounds default to the code distance -- the standard memory
   experiment, where the time direction is protected as well as the space ones.  With
   perfect ones they are correction cycles, one after the other, and the default is a
   single one. *)
logicalErrorRate[a_Association, _, _, _, _, _, _, _] /; codeLogicalQubits[a] === 0 := qecMessageFailure[QECLogicalErrorRate::nological]
logicalErrorRate[_, _, _, _, reachSpec_, _, _, _] /; ! reachValidQ[reachSpec] := reachFailure[reachSpec]

logicalErrorRate[a_Association, noise_Association, count_, spec_, reachSpec_, roundSpec_, mode_, basis_] /;
        noiseLevel[noise] =!= "CodeCapacity" := With[{rounds = Replace[roundSpec, Automatic :> defaultRounds[a]]},
    Replace[memoryRefusal[a, noise, rounds, mode, basis], None :> demRate[a, noise, rounds, count, reachSpec, mode, spec, basis]]
]

(* Code capacity has no circuit, so it has no extraction to choose; the option is
   accepted and ignored rather than refused, since a sweep across noise levels
   should not have to strip it.  The basis chooses the logical readout scored. *)
logicalErrorRate[_, _, _, _, _, rounds : Except[Automatic | _Integer ? Positive], _, _] := qecMessageFailure[QECCircuit::rounds, rounds]

logicalErrorRate[a_Association, noise_Association, count_, spec_, reachSpec_, roundSpec_, _, basis_] := Replace[basisRefusal[basis], None :> Which[
    (* the exact route sums over every coset, so it needs the sum whatever decoder it is
       describing *)
    count === None && ! exactRateQ[a, basis],
        qecMessageFailure[QECLogicalErrorRate::toobig, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit],
    IntegerQ[count] && noiseSymbolicQ[noise],
        qecMessageFailure[QECLogicalErrorRate::symbolicshots],
    True,
        Replace[decoderFor[a, noise, spec, reachSpec, basis], {
            f_ ? FailureQ :> f,
            decoder_ :> capacityRate[a, noise, count, decoder, basis, Replace[roundSpec, Automatic -> 1]]
        }]
]]

(* CYCLES OF PERFECT CHECKS.  In each cycle the data suffers the noise, the syndrome is read
   without error, and the decoder corrects it; so the cycles are independent, and the
   logical classes they leave are added up. *)
capacityRate[a_Association, noise_Association, None, decoder_, basis_, 1] := exactLogicalErrorRate[a, noise, decoder, basis]
capacityRate[a_Association, noise_Association, count_Integer, decoder_, basis_, rounds_] := sampledLogicalErrorRate[a, noise, count, decoder, basis, rounds]

(* One cycle leaves the class c with the probability that a decoder whose every answer is
   changed by c would be right.  Several cycles leave the sum of their classes mod 2, and the
   experiment succeeds when that is no change of the scored readout.  The transform over the
   classes turns their distribution over many cycles into a power.  A syndrome the decoder
   does not answer is a failure for good, so these probabilities may add up to less than
   one. *)
capacityRate[a_Association, noise_Association, None, decoder_, basis_, rounds_Integer] := With[
    {k = codeLogicalQubits[a], table = decoderLookup[decoder, Range[0, 2^codeStabilizerCount[a] - 1]]},
    {classes = Switch[basis, All, Range[0, 4^k - 1], "Z", Range[0, 2^k - 1], "X", 2^k Range[0, 2^k - 1]]},
    {left = 1 - exactLogicalErrorRate[a, noise, BitXor[#, table], basis] & /@ classes},
    Expand[1 - Total[Table[(-1)^DigitCount[BitAnd[c, #] & /@ classes, 2, 1] . left, {c, classes}]^rounds] / Length[classes]]
]
