(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECLogicalErrorRate]
PackageExport[$QECExactEnumerationLimit]

PackageScope[exactDigits]
PackageScope[genericNumbers]
PackageScope[$exactDigits]
PackageScope[codeLabelMatrix]
PackageScope[$codeExtractions]        (* Measurement.wl *)
PackageScope[codeErrorLabels]
PackageScope[classRepresentatives]
PackageScope[codeCosetRepresentatives]
PackageScope[codeLabelKeys]
PackageScope[codeMinimumWeightDecoder]
PackageScope[codeCapacityTransformQ]
PackageScope[sumTooLarge]
PackageScope[demProbeRules]
PackageScope[referenceRateFailure]
PackageScope[referenceRules]
PackageScope[exactRates]
PackageScope[machineOrZero]
PackageScope[$leastWeight]
PackageScope[exactModel]
PackageScope[decimalPrecision]
PackageScope[withDecimals]
PackageScope[decoderReference]
PackageScope[referenceResolvedQ]
PackageScope[reachValidQ]
PackageScope[reachFailure]
PackageScope[codeCapacityModel]
PackageScope[oneCycleQ]
PackageScope[readoutDecision]
PackageScope[cyclesFailure]
PackageScope[decoderReachFor]
PackageScope[$QECDecoderProbeRate]
PackageScope[rateReport]
PackageScope[decoderChoice]
PackageScope[recordNumericQ]
PackageScope[bestEverywhereQ]
PackageScope[symbolicDecoderQ]
PackageScope[demSameShapeQ]          (* Memory.wl *)
PackageScope[withDecision]
PackageScope[decisionOf]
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
(*   - Which class is best can change with the rate p, and so with a symbol.  Every *)
(*     table fails with the probability of the classes it does not name, so the    *)
(*     best failure rate at every p is the sum, over the syndromes, of the smallest *)
(*     such probability (demBestFailure in Transform.wl).                         *)
(*                                                                                *)
(* The rate itself is the common sum of Transform.wl, with the qubits as the      *)
(* locations of a small detector model (codeCapacityModel).                      *)
(* ============================================================================ *)

QECLogicalErrorRate::usage = "QECLogicalErrorRate[code, noise] gives the probability that a correction cycle leaves a logical error, computed exactly. With a symbolic noise rate the result is an exact expression in it.\nQECLogicalErrorRate[code, noise, n] estimates the same quantity from n sampled errors.\nQECLogicalErrorRate[code, noise, All] and QECLogicalErrorRate[code, noise, n, All] give the full report, <|\"Rate\" -> ..., \"Acceptance\" -> ..., ...|>, which matters when the circuit post-selects on heralds: the rate is then conditional on acceptance.\nThe rate belongs to a decision, the class of errors that is undone for each result of the checks. The default is the most probable class given the results of all checks, at the rates of the experiment; no other decision fails less often. \"Basis\" -> \"Z\" or \"X\" scores one readout; the decision still uses all checks, also those of the last round, which is read without error. With noisy checks and a CSS code, \"Results\" -> \"ReadoutChecks\" lets it use only the checks that see the errors which change this readout. The most probable readout is then never wrong less often, but there are half as many results, so larger experiments can be calculated. If the rate is a symbol, the result is the smallest failure rate at every value of the symbol. It is written in ranges or with Min; for its expansion near zero noise take the first range, as in Series[Refine[rate, 0 < p < 10^-6], {p, 0, 2}]. The ranges are written if the rates are polynomials in one symbol or have fixed ratios; for other rates, name a small p0 below to get a formula that can be expanded. The option \"Decoder\" names another decision: {\"MaximumLikelihood\", p0} makes the table once, where the largest physical error rate is p0, and keeps it; \"MinimumWeight\" takes the lightest error, for checks that are read without error; \"Matching\" pairs the results that changed; a QECDecoder is used as it is, and refused where it does not fit the experiment. The report says under \"Decision\" to which one the rate belongs. An exact rate sums over all records. With a number of samples the default is calculated for the records that were drawn, so much larger experiments are possible. Where that is too large as well, it is refused.\nThe option \"DecoderReach\" gives the number of errors up to which \"MinimumWeight\" lists explanations; no other decision reads it.\nThe option \"Rounds\" gives the number of correction cycles: one by default when the checks are read perfectly, and as many as the code's distance when they are not.";

QECLogicalErrorRate::toobig = "The exact rate is a sum of `1` numbers, one for each result and logical class, above the limit $QECExactDetectorLimit = `2`. Give a number of samples as a third argument, or raise the limit.";

QECLogicalErrorRate::neartie = "With the irrational rates of this model, the most probable classes at some of the `1` syndromes are too close for the arithmetic used to tell which is the larger; the lowest class was taken there. Give a rational reference rate.";
QECLogicalErrorRate::perfectchecks = "With perfect checks the decision uses the results of all checks; \"Results\" -> \"ReadoutChecks\" is for noisy checks.";
QECLogicalErrorRate::nological = "The code has no logical qubits, so there is no logical error to make.";

QECLogicalErrorRate::reachone = "The code has `1` qubits, too many to establish its distance cheaply, so the minimum-weight table reaches weight one only. Pass \"DecoderReach\" -> w for a deeper table.";

QECLogicalErrorRate::mlneedsall = "The most probable class of every syndrome needs `1` numbers, above the limit `2` = `3`. A sampled rate does not need all of them: give a number of samples as a third argument of QECLogicalErrorRate. Or name another decision, \"Decoder\" -> \"Matching\" or \"Decoder\" -> \"MinimumWeight\", or raise the limit.";

$QECExactEnumerationLimit = 4^10;

(* The physical error rate at which one table is made when the rate is a symbol and a table
   is needed: the weights of matching, and {"MaximumLikelihood", Automatic} where a table is asked for.
   The failure rate computed for that table is then exact for every p.  The default failure rate, the
   logical channel and a QECDecoder need no such point: they take the best decision at every p
   (Transform.wl).  The value is a physical error rate, not a value of the symbol: see
   noiseProbeRules. *)
$QECDecoderProbeRate = 1/1000;

(* Every decimal number in an expression as an exact fraction: the decimal itself when it
   has at most 12 digits, up to the rounding of a product such as 0.1 0.1, and otherwise, as for 0.001/15, the simplest fraction that rounds
   to it. *)
exactRates[expr_] /; ! decimalQ[expr] := expr
(* an association does not evaluate what a rule puts into it, so the fraction is worked out first *)
exactRates[expr_] := onCoefficients[ReplaceAll[x_Real :> With[{fraction = exactRate[x]}, fraction /; True]], expr]
exactRate[x_ ? MachineNumberQ] := With[
    {d = Round[SetPrecision[x, Infinity], 10^(Last[MantissaExponent[x]] - 12)]},
    If[Abs[N[d] - x] <= If[d === 1, 0, 4 $MachineEpsilon Abs[x]], d, nearestFraction[x]]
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
    demRestrictBasis[codeDetectorModel[a["Code"], exactNoise[a["Noise"]], a["Rounds"], a["Extraction"]], Lookup[a, "Basis", All], Lookup[a, "Results", "AllChecks"]], {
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

(* The named entries of a report on this noise as decimals, in the precision of its rates;
   an exact zero stays one. *)
withDecimals[noise_Association, report_Association, keys_List] := With[{digits = decimalPrecision[noise]},
    Join[report, Replace[x : Except[0] :> onCoefficients[N[#, digits] &, x]] /@ KeyTake[report, keys]]]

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
$leastWeight = 1.*^-300;
machineOrZero[x_] := N[x /. r_Real /; Abs[r] < $leastWeight -> 0.]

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


(* ---- the list of all errors ---- *)

(* {synKey, classKey} -> the lightest error with them, from the list of all errors.  Heaviest
   first, so that building the Association leaves the lightest one in place (a later key
   overwrites an earlier one).  Memoised on the code: it is a fact about the code, not
   about any noise model. *)
classRepresentatives[a_Association] := qecMemoKey[classRepresentatives[a]] = With[{rows = allPauliRows[a["Qubits"]]},
    {order = Ordering[Total[rowProfile[rows], {2}], All, Greater]},
    AssociationThread[Transpose[codeLabelKeys[a, rows]][[order]], rows[[order]]]
]

exactEnumerableQ[a_Association] := 4^a["Qubits"] <= $QECExactEnumerationLimit


(* ---- code capacity as a fault model ---- *)

(* Each qubit is one location whose X, Y and Z are exclusive outcomes; an outcome's
   effect is its label, the syndrome bits and the logical-class bits.  The
   distribution over labels is then the XOR convolution of the qubits, which the
   Walsh-Hadamard route of a detector model computes over the 2^(m + 2k) labels
   instead of the 4^n errors.  The list of all errors is needed only for the lightest error
   of each class.

   Several cycles are the same model with one location per cycle and qubit: each cycle has
   its own syndrome, and the classes of all cycles add up. *)
codeCapacityModel[a_Association, noise_Association, rounds_Integer : 1] := qecMemoKey[codeCapacityModel[a, noise, rounds]] = With[
    {n = a["Qubits"], m = codeStabilizerCount[a]},
    {labels = codeErrorLabels[a, Catenate @ Table[
        Join[xz[[1]] UnitVector[n, q], xz[[2]] UnitVector[n, q], {0}],
        {q, n}, {xz, $oneQubitPaulis}
    ]]},
    <|
        "DetectorMatrix" -> If[m === 0, labels[[All, {}]][[Flatten[ConstantArray[Range[3 n], rounds]]]], KroneckerProduct[IdentityMatrix[rounds], labels[[All, 1 ;; m]]]],
        "ObservableMatrix" -> Join @@ ConstantArray[labels[[All, m + 1 ;; -1]], rounds],
        "HeraldMatrix" -> ConstantArray[{}, 3 n rounds],
        "Heralds" -> 0,
        "Probabilities" -> Catenate[ConstantArray[noise["Probabilities"][[2 ;; 4]], n rounds]],
        "Locations" -> Flatten[Table[{r, q}, {r, rounds}, {q, n}, 3], 2],
        "Detectors" -> rounds m,
        "Observables" -> Length[First[labels]] - m,
        "Noise" -> noise,
        "Basis" -> All,
        (* the code whose single cycle this is *)
        If[rounds === 1, "OneCycleOf" -> a, Nothing]
    |>
]
oneCycleQ[m_Association] := KeyExistsQ[m, "OneCycleOf"]

(* The numbers in the exact sum, records times classes; one readout has half the observables of
   the logical class. *)
capacitySumSize[a_Association, basis_ : All] := 2^(codeStabilizerCount[a] + If[basis === All, 2, 1] codeLogicalQubits[a])
codeCapacityTransformQ[a_Association, basis_ : All] := capacitySumSize[a, basis] <= $QECExactDetectorLimit
sumTooLarge[a_Association, basis_ : All] := qecMessageFailure[QECLogicalErrorRate::toobig, capacitySumSize[a, basis], $QECExactDetectorLimit]


(* ---- exact comparisons ---- *)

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

$exactDigits = 1000;
exactDigits[x_, digits_Integer] := Block[{$MaxExtraPrecision = Max[1000, 10 digits]}, N[x, digits]]


(* ---- the lightest error ---- *)

(* syndrome -> class, read off the minimum-weight lookup table.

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

(* THE ONE READING OF A DECODER CHOICE, {kind, reference point}: maximum likelihood, matching,
   minimum weight, or a QECDecoder, whose record is the second entry.  THE DEFAULT IS MAXIMUM
   LIKELIHOOD, the most probable class given all the results, at every noise level (law 25).
   Its reference point is Automatic, the rates of the experiment themselves, or one named
   rate at which the table is made and then kept.  None is anything else, refused by
   decoderRefusal rather than read as a default. *)
$decoderNames = {Automatic, "MaximumLikelihood", "Matching", "MinimumWeight"};
decoderChoice[Automatic] := {"MaximumLikelihood", Automatic}
decoderChoice[{"MaximumLikelihood", ref_}] := {"MaximumLikelihood", ref}
decoderChoice[QECDecoder[d_Association]] := {"Object", d}
decoderChoice[spec_] := If[choiceQ[$decoderNames, spec], {spec, Automatic}, None]

(* A rate that is a symbol, with no rate named at which to make the table: the best table is
   then taken at every value of the symbol.  So it is with a decoder that was made for this experiment. *)
bestEverywhereQ[a_Association, spec_] := ! recordNumericQ[a] && Replace[decoderChoice[spec], {
    {"MaximumLikelihood", Automatic} -> True,
    {"Object", d_} :> symbolicDecoderQ[d] && sameExperimentQ[a, d],
    _ -> False
}]

(* A decoder for the most probable class whose rates have symbols answers for every value of them. *)
symbolicDecoderQ[d_Association] := d["Method"] === "MaximumLikelihood" && ! recordNumericQ[Lookup[d, "Model", d["Noise"]]]

(* however they are written: 1 - p - 1/10 is 9/10 - p, and p/(1 + p) is 1 - 1/(1 + p) *)
sameProbabilitiesQ[ps_List, qs_List] := Length[ps] === Length[qs] &&
    AllTrue[Expand[exactRates[ps] - exactRates[qs]], # === 0 || TrueQ[PossibleZeroQ[#]] &]

(* The same experiment with the same noise.  Faults that never happen are not listed, so bit flips and phase
   flips can have the same list of probabilities: what each fault does has to agree as well. *)
sameExperimentQ[a_Association, d_Association] := If[KeyExistsQ[d, "Model"],
    demSameShapeQ[d["Model"], a] &&
        AllTrue[{"DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Locations"}, Lookup[d["Model"], #] === Lookup[a, #] &] &&
        sameProbabilitiesQ[d["Model"]["Probabilities"], a["Probabilities"]],
    oneCycleQ[a] && a["Basis"] === All && d["Noise"][[{"Level", "MeasurementError"}]] === a["Noise"][[{"Level", "MeasurementError"}]] &&
        sameProbabilitiesQ[d["Noise"]["Probabilities"], a["Noise"]["Probabilities"]] && (d["Code"] === a["OneCycleOf"] || TrueQ[QECCode[d["Code"]] == QECCode[a["OneCycleOf"]]])
]

decoderRefusal[spec_] := qecMessageFailure[QECLogicalErrorRate::decoder, spec,
    "Automatic, \"MinimumWeight\", \"Matching\", \"MaximumLikelihood\", {\"MaximumLikelihood\", p0} or a QECDecoder"]

enumerationFailure[a_Association] :=
    qecMessageFailure[QECLogicalErrorRate::mlneedsall, 4^a["Qubits"], "$QECExactEnumerationLimit", $QECExactEnumerationLimit]

(* The corrections of maximum likelihood are read off the enumeration of all errors: the refusal,
   or None. *)
likelihoodRefusal[a_Association, noise_Association] := Which[
    noiseLevel[noise] === "Circuit", qecMessageFailure[QECCode::datanoise, "Decoder"],
    ! exactEnumerableQ[a], enumerationFailure[a],
    True, None
]

(* The correction the decoder applies for a syndrome: a minimum-weight member of
   the chosen coset, or a Piecewise of them if the rates have symbols. *)
codeCosetRepresentatives[a_Association, noise_Association] := Replace[classesOfCode[codeCapacityModel[a, noise]], d_List :>
    (qecMemoKey[codeCosetRepresentatives[a, noise]] = With[{lightest = classRepresentatives[a]},
        Association[MapIndexed[Function[{class, r}, First[r] - 1 -> onPieces[lightest[{First[r] - 1, #}] &, class]], d]]])]
classesOfCode[model_Association] := If[bestEverywhereQ[model, Automatic],
    demBestClasses[model, All],
    demTableVector[model, decisionTable[model, "MaximumLikelihood", Automatic]]]


(* ---- the figure of merit ---- *)

(* WHICH READOUT FAILS.  A class key holds 2k bits, the products with the Xbar first
   and with the Zbar last.  An error whose Zbar bits differ from the correction's
   flips the Z readout; one whose Xbar bits differ flips the X readout.  "Basis" -> All
   scores any change of logical class, "Z" only the Z readout and "X" only the X
   readout; the decoder is the same in all three. *)

(* The code-capacity model with only the scored readout's observables. *)
readoutModel[model_Association, All, _Integer] := model
readoutModel[model_Association, basis_String, k_Integer] := With[{cols = If[basis === "Z", Range[k + 1, 2 k], Range[k]]},
    Join[model, <|"ObservableMatrix" -> model["ObservableMatrix"][[All, cols]], "Observables" -> k, "Basis" -> basis|>]
]
(* a decision over whole classes, -1 for no answer, as the scored readout it names *)
readoutDecision[d_List, All, _Integer] := d
readoutDecision[d_List, "X", k_Integer] := Quotient[d, 2^k]
readoutDecision[d_List, "Z", k_Integer] := BitOr[BitAnd[d, 2^k - 1], -UnitStep[-1 - d]]


Options[QECLogicalErrorRate] = {"Decoder" -> Automatic, "DecoderReach" -> Automatic,
    "Rounds" -> Automatic, "Extraction" -> "BareAncilla", "Basis" -> All, "Results" -> "AllChecks"};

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
    {"Decoder", "DecoderReach", "Rounds", "Extraction", "Basis", "Results"})

(* The report of a rate, exact (None) or from a number of shots.  A conditional rate is
   already a report, and a refusal is passed on. *)
rateReport[r_Association, _] := r
rateReport[r : (_ ? FailureQ | _Missing), _] := r
rateReport[r_, None] := <|"Rate" -> r, "Acceptance" -> 1, "Failure" -> r|>
rateReport[r_, count_Integer] := <|"Rate" -> r, "Acceptance" -> 1., "Accepted" -> count, "Shots" -> count|>

(* WHAT A FAILURE RATE BELONGS TO.  Every report says which decision it is the rate of:
     "Results"  the results the decision uses: those of all checks, those of the checks that
                see the errors which change the readout that is scored, or, where cycles of perfect checks are
                corrected one by one, those of all checks of one cycle
     "Rule"     how it answers; the most probable class is that of all logical qubits, the most
                probable readout adds up the classes with the same effect on what is scored
     "Tie"      what it takes when two answers are equally good
     "Rates"    the rates at which its table is made: "Physical", those of the experiment, for
                a symbol at each of its values; rules, one named point; None, it reads no rates
     "Kept"     the runs that are counted: all, or those in which no herald fired *)
withDecision[__][report_Association] /; KeyExistsQ[report, "Decision"] := report
withDecision[experiment__][report_Association] := Append[report, "Decision" -> decisionOf[experiment]]
withDecision[__][other_] := other

decisionOf[a_Association, spec_, basis_, cycles_ : 1] := With[
    {noisy = KeyExistsQ[a, "DetectorMatrix"] || noiseLevel[a] =!= "CodeCapacity"},
    {choice = Replace[decoderChoice[spec], None -> {"Table", None}]},
    <|
        "Results" -> Which[
            noisy, Lookup[a, "Results", "AllChecks"],
            IntegerQ[cycles] && cycles > 1 && choice =!= {"MaximumLikelihood", Automatic}, "AllChecksOfOneCycle",
            True, "AllChecks"],
        decisionRule[choice, noisy, basis],
        "Rates" -> decisionRates[a, choice, noisy],
        "Kept" -> If[Lookup[a, "Heralds", 0] > 0, "NoHeraldFired", All]
    |>
]

(* a decoder that is given was made for the readout of its own model, or for whole classes *)
decisionRule[{"Object", d_}, noisy_, _] := decisionRule[{d["Method"], Automatic}, noisy, Lookup[Lookup[d, "Model", <||>], "Basis", All]]
decisionRule[{"MaximumLikelihood", _}, _, basis_] := Sequence["Rule" -> mostProbable[basis], "Tie" -> "LowestClass"]
decisionRule[{"MinimumWeight", _}, _, _] := Sequence["Rule" -> "LightestError", "Tie" -> "FirstQubits"]
decisionRule[{"Matching", _}, _, _] := Sequence["Rule" -> "Matching", "Tie" -> "Unspecified"]
decisionRule[{kind_, _}, _, _] := Sequence["Rule" -> kind, "Tie" -> None]

mostProbable[All] := "MostProbableClass"
mostProbable[_] := "MostProbableReadout"

decisionRates[_, {"Object", d_}, _] := Replace[QECDecoder[d]["ReferenceRates"], {_Missing -> None, {} -> Lookup[d, "Noise", Lookup[Lookup[d, "Model", <||>], "Noise", "Physical"]] /. n_Association :> noiseDescription[n]}]
decisionRates[a_, {"MaximumLikelihood", ref : Except[Automatic]}, _] := referenceRules[a, ref]
decisionRates[_, {"MaximumLikelihood", _}, _] := "Physical"
decisionRates[_, {"Table" | "Function", _}, _] := None
decisionRates[_, {"MinimumWeight", _}, _] := None
decisionRates[a_, _, _] := If[recordNumericQ[a], "Physical", referenceRules[a, Automatic]]

rateValue[r_Association] := r["Rate"]
rateValue[r_] := r

(* A code that failed has said why; the failure is passed on, as that of a noise description
   is by withNoise. *)
QECLogicalErrorRate[f_ ? FailureQ, ___] := f

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, All, opts : OptionsPattern[]] := withNoise[spec, Function[noise,
    With[{options = {rateArguments[opts]}}, withDecision[noise, First[options], options[[5]], options[[3]]][
        rateReport[logicalErrorRate[a, noise, None, Sequence @@ options], None]]]]]

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, count_Integer ? Positive, All, opts : OptionsPattern[]] :=
    withNoise[spec, withDecision[#, OptionValue["Decoder"], OptionValue["Basis"], OptionValue["Rounds"]][rateReport[logicalErrorRate[a, #, count, rateArguments[opts]], count]] &]

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, opts : OptionsPattern[]] :=
    withNoise[spec, rateValue[logicalErrorRate[a, #, None, rateArguments[opts]]] &]

QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, count_Integer ? Positive, opts : OptionsPattern[]] :=
    withNoise[spec, rateValue[logicalErrorRate[a, #, count, rateArguments[opts]]] &]

(* With noisy checks the rounds default to the code distance -- the standard memory
   experiment, where the time direction is protected as well as the space ones.  With
   perfect ones they are correction cycles, one after the other, and the default is a
   single one. *)
logicalErrorRate[a_Association, __] /; codeLogicalQubits[a] === 0 := qecMessageFailure[QECLogicalErrorRate::nological]
logicalErrorRate[_, _, _, _, reachSpec_, __] /; ! reachValidQ[reachSpec] := reachFailure[reachSpec]

logicalErrorRate[a_Association, noise_Association, count_, spec_, reachSpec_, roundSpec_, mode_, basis_, results_] /;
        noiseLevel[noise] =!= "CodeCapacity" := With[{rounds = Replace[roundSpec, Automatic :> defaultRounds[a]]},
    Replace[memoryRefusal[a, noise, rounds, mode, basis, results], None :> demRate[a, noise, rounds, count, reachSpec, mode, spec, basis, results]]
]

(* Code capacity has no circuit, so it has no extraction to choose; the option is
   accepted and ignored rather than refused, since a sweep across noise levels
   should not have to strip it.  The basis chooses the logical readout scored. *)
logicalErrorRate[_, _, _, _, _, rounds : Except[Automatic | _Integer ? Positive], __] := qecMessageFailure[QECCircuit::rounds, rounds]

logicalErrorRate[a_Association, noise_Association, count_, spec_, reachSpec_, roundSpec_, _, basis_, results_] := Replace[basisRefusal[basis, results], None :> Which[
    results === "ReadoutChecks" && basis =!= All,
        qecMessageFailure[QECLogicalErrorRate::perfectchecks],
    count === None && ! codeCapacityTransformQ[a, basis],
        sumTooLarge[a, basis],
    IntegerQ[count] && noiseSymbolicQ[noise],
        qecMessageFailure[QECLogicalErrorRate::symbolicshots],
    (* the most probable class is that given the syndromes of all cycles together; every other
       decision corrects one cycle at a time *)
    True,
        With[{cycles = Replace[roundSpec, Automatic -> 1], together = decoderChoice[spec] === {"MaximumLikelihood", Automatic}},
            demRateOf[capacityReadoutModel[a, noise, basis, If[together, cycles, 1]], count, spec, reachSpec, If[together, 1, cycles]]]
]]

capacityReadoutModel[a_Association, noise_Association, basis_, rounds_Integer] :=
    readoutModel[codeCapacityModel[a, noise, rounds], basis, codeLogicalQubits[a]]

(* CYCLES OF PERFECT CHECKS under a decoder that corrects each cycle by itself: a lookup
   table, matching, or a decoder that was given.  In each cycle the data suffers the noise,
   the syndrome is read without error, and the decoder corrects it; so the cycles are
   independent.  With q(e) the probability that one cycle leaves the logical error e, the
   errors of several cycles add up mod 2, and the run succeeds when they add up to none; the transform over
   the errors turns the distribution over many cycles into a power.  A syndrome without an
   answer is a failure for good, so the q(e) may add up to less than one. *)
cyclesFailure[q_List, cycles_Integer] := With[{errors = Range[0, Length[q] - 1]},
    Expand[1 - Total[((1 - 2 bitParity[Outer[BitAnd, errors, errors]]) . q)^cycles] / Length[q]]
]
