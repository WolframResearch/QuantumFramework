(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECLogicalErrorRate]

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
PackageScope[readoutDecision]
PackageScope[cyclesFailure]
PackageScope[decoderReachFor]
PackageScope[$QECDecoderProbeRate]
PackageScope[wrongRunsQ]
PackageScope[rateReport]
PackageScope[decoderChoice]
PackageScope[allRoundsQ]
PackageScope[recordNumericQ]
PackageScope[bestEverywhereQ]
PackageScope[symbolicDecoderQ]
PackageScope[demSameShapeQ]          (* Memory.wl *)
PackageScope[withDecision]
PackageScope[decisionOf]
PackageScope[rateValue]
PackageScope[genericNumber]


(* THE DECISION AND ITS FAILURE RATE.  An n-qubit Pauli error has a syndrome (the n - k checks it
   anticommutes with) and a logical class (the 2k logical operators it anticommutes with).  Both
   come from one product over GF(2) with the checks stacked on the logical operators, halves
   swapped.

   - Errors with the same syndrome and class differ by a stabilizer, so a correction for one
     corrects the other.
   - Decoding is choosing the class from the syndrome.  The best choice is the most probable
     class.  The lightest error is its limit for p -> 0, and for a degenerate code the two can
     differ.
   - The correction succeeds exactly when the class was right, so a rate needs only the classes.
   - The best class can change with p.  A table fails with the probability of the classes it does
     not name, so the best failure rate at every p is the sum over the syndromes of the smallest
     such probability (demBestFailure in Transform.wl). *)

QECLogicalErrorRate::usage = "QECLogicalErrorRate[circuit, decoder] gives the probability that a logical error is left when the decoder decides from the results of the circuit, a QECCircuit with its noise. It is calculated exactly; if the noise has symbols, the result is an expression in them. The decoder can be a QECDecoder, also one made for a circuit with other rates, or a name such as \"Matching\".\nQECLogicalErrorRate[circuit] uses the default decision.\nIn noise given by name, p is the probability that a qubit has an error: \"Depolarizing\"[p] gives X, Y and Z the probability p/3 each. QuantumChannel[\"Depolarizing\"[p]] gives them p/4 each, so its error probability is 3 p/4.\nQECLogicalErrorRate[code, noise] is the short form of QECLogicalErrorRate[QECCircuit[code, noise]]; the option \"Decoder\" names the decision, and \"Rounds\", \"Extraction\", \"Basis\" and \"Results\" are those of the circuit.\nIn every form a number n, after the decoder or the noise, estimates the rate from n random runs, and All as the last argument gives the report. Its \"Acceptance\" is the probability that a run is kept, \"Failure\" the probability that a run is kept and fails, and \"Rate\" their ratio, \"Failure\" divided by \"Acceptance\".\nThe rate belongs to a decision, the class of errors that is undone for each result of the checks. The default is the most probable class given the results of all checks, at the rates of the experiment; no other decision fails less often. \"Basis\" -> \"Z\" or \"X\" scores one readout; the decision still uses all checks, also those of the last round, which is read without error. With noisy checks, each made of X only or of Z only, \"Results\" -> \"ReadoutChecks\" lets it use only the checks that see the errors which change this readout. The most probable readout is then never wrong less often, but there can be fewer results, so larger experiments can be calculated. If the rate is a symbol, the result is the smallest failure rate at every value of the symbol. It is written in ranges or with Min; for its expansion near zero noise take the first range, as in Series[Refine[rate, 0 < p < 10^-6], {p, 0, 2}]. The ranges are written if the rates are polynomials in one symbol or have fixed ratios; for other rates, name a small p0 below to get a formula that can be expanded. The option \"Decoder\" names another decision: {\"MaximumLikelihood\", p0} makes the table once, where the largest physical error rate that depends on a symbol is p0, and keeps it; \"MinimumWeight\" takes the lightest error, for checks that are read without error; \"Matching\" pairs the results that changed (if the rate is a symbol, the pairing is chosen once, where the largest physical error rate that depends on a symbol is 1/1000), and for one readout of a CSS code it reads the checks of one type only: for an error with a Y, or with X and Z together, the other checks can tell more, so the default can fail less often; a QECDecoder is used as it is, and refused where it does not fit the experiment. The report says under \"Decision\" to which one the rate belongs. An exact rate sums over all records. With a number of samples the default is calculated for the records that were drawn, so much larger experiments are possible. Where that is too large as well, it is refused.\nThe option \"DecoderReach\" gives the number of errors up to which \"MinimumWeight\" lists explanations; no other decision reads it.\nThe option \"Rounds\" gives the number of correction cycles: one by default when the checks are read perfectly, and as many as the code's distance when they are not.";

QECLogicalErrorRate::toobig = "The exact rate is a sum of `1` numbers, one for each result and logical class, above the limit $QECLimits[\"Results\"] = `2`. Give a number of samples as a third argument, or raise the limit.";

QECLogicalErrorRate::neartie = "With the irrational rates of this model, the most probable classes at some of the `1` syndromes are too close for the arithmetic used to tell which is the larger; the lowest class was taken there. Give a rational reference rate.";
QECLogicalErrorRate::perfectchecks = "With perfect checks the decision uses the results of all checks; \"Results\" -> \"ReadoutChecks\" is for noisy checks.";
QECLogicalErrorRate::nological = "The code has no logical qubits, so there is no logical error to make.";

QECLogicalErrorRate::reachone = "The code has `1` qubits, too many to establish its distance cheaply, so the minimum-weight table reaches weight one only. Pass \"DecoderReach\" -> w for a deeper table.";

QECLogicalErrorRate::mlneedsall = "The most probable class of every syndrome needs `1` numbers, above the limit `2` = `3`. A sampled rate does not need all of them: give a number of samples as a third argument of QECLogicalErrorRate. Or name another decision, \"Decoder\" -> \"Matching\" or \"Decoder\" -> \"MinimumWeight\", or raise the limit.";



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
    If[Abs[N[d] - x] <= If[Abs[d] === 1, 0, 4 $MachineEpsilon Abs[x]], d, nearestFraction[x]]
]
exactRate[x_] := nearestFraction[x]

(* The simplest fraction that rounds to x.  A number that differs from 1 keeps the
   difference: 1 - x is the probability that nothing happens. *)
nearestFraction[x_] := With[{r = If[MachineNumberQ[x] && x != 0, storedAs[x], Rationalize[x, 0]]}, If[Abs[r] === 1 && x - r != 0, SetPrecision[x, Infinity], r]]

(* A machine number stands for all numbers up to half a unit of its last binary digit away, half of
   that below a power of two.  The simplest fraction between two numbers is an integer between
   them or, when there is none, the common whole part and one over the simplest fraction between
   the inverses of what is left. *)
storedAs[x_] := With[{e = SetPrecision[Abs[x], Infinity], size = MantissaExponent[Abs[x], 2]}, {half = 2^(Last[size] - 54) (1 - 2^-64)},
    Sign[x] simplestBetween[e - If[First[size] == 1/2, half/2, half], e + half]]
simplestBetween[a_, b_] := With[{n = Ceiling[a]}, If[n <= b, n, n - 1 + 1 / simplestBetween[1 / (b - n + 1), 1 / (a - n + 1)]]]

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
        If[elementNoiseQ[noise], Append[exact, "Elements" -> exactNoise /@ noise["Elements"]], exact]
    ]
]

(* A detector model with its decimal rates read as fractions.  The rates of a table that has a description of its
   noise are read from that description, since a rate divided over the outcomes of a location was
   already rounded once.  The rates of any other table are read one by one. *)
exactModel[a_Association] /; ! decimalQ[KeyTake[a, {"Probabilities", "WithoutEffect", "Noise", "Rate"}]] := a
exactModel[a_Association] /; AssociationQ[Lookup[a, "Noise"]] := With[{noise = exactNoise[a["Noise"]], rows = nonzeroRows[a["Probabilities"]]},
    Replace[describedTable[Append[a, "Noise" -> noise]], {
        t_Association /; t["Locations"] === a["Locations"][[rows]] :> Join[a, <|"Noise" -> noise, "WithoutEffect" -> t["WithoutEffect"],
            "Probabilities" -> If[Length[rows] === Length[a["Probabilities"]], t["Probabilities"], ReplacePart[0 a["Probabilities"], Thread[rows -> t["Probabilities"]]]]|>],
        _ :> ratesOneByOne[a]}]]
exactModel[a_Association] := ratesOneByOne[a]

(* a location whose outcomes exceed one by the rounding of the decimals is scaled back *)
ratesOneByOne[a_Association] := With[{exact = MapAt[exactRates, a, Select[{{Key["Probabilities"]}, {Key["Rate"]}, {Key["WithoutEffect"], Key["Probabilities"]}}, KeyExistsQ[a, #[[1, 1]]] &]]},
    {over = Select[Total /@ placeRates[exact], NumericQ[#] && TrueQ[# > 1] &]},
    {scaled = Function[t, Append[t, "Probabilities" -> t["Probabilities"] / Lookup[over, t["Locations"], 1]]]},
    If[over === <||>, exact, Join[exact, scaled[KeyTake[exact, {"Locations", "Probabilities"}]], If[KeyExistsQ[exact, "WithoutEffect"], <|"WithoutEffect" -> scaled[exact["WithoutEffect"]]|>, <||>]]]]

(* The precision a result computed from these decimals is given in. *)
decimalPrecision[expr_] := Precision[DeleteCases[Cases[expr, _Real, {0, Infinity}], x_ /; x == 0] /. {} -> 0.]

(* The named entries of a report on this noise as decimals, in the precision of its rates;
   an exact zero stays one. *)
withDecimals[noise_Association, report_Association, keys_List] := With[{digits = decimalPrecision[noise]},
    Join[report, Replace[x : Except[0] :> onCoefficients[inDecimals[digits], x]] /@ KeyTake[report, keys]]]

(* The probe point of a detector model, at physical rate r: where the largest probability that depends on a
   symbol, of a fault at one location, is r.  All faults of a location count, also those without effect.
   Symbols that only a rate of the noise has, for a kind of location that the circuit does not have, are
   set from the noise in the same way. *)
demProbeRules[a_Association, r_ : Automatic] := With[{exact = exactModel[a]},
    {outcomes = DeleteDuplicates[completeRates[exact]], totals = DeleteDuplicates[placeTotals[exact]]},
    {rules = rateProbeRules[totals, freeSymbols[outcomes], r, Join[outcomes, totals]]},
    If[MissingQ[rules] || ! AssociationQ[Lookup[a, "Noise"]] || SubsetQ[First /@ rules, noiseVariables[a["Noise"]]],
        rules,
        Replace[noiseProbeRules[a["Noise"] /. rules, r], more_List :> Join[rules, more]]]
]

(* THE REFERENCE POINT of a decoder: Automatic, a physical rate above 0 and at most 1, or
   rules for the symbols.  At a rate of zero every error has probability zero and there
   is nothing to weigh. *)
referenceSpecQ[Automatic] := True
referenceSpecQ[r_ ? NumericQ] := probabilityQ[r] && r != 0
referenceSpecQ[(_Rule | _RuleDelayed) | {(_Rule | _RuleDelayed) ...}] := True
referenceSpecQ[_] := False

(* The rules a reference point stands for, for a noise record or a detector model, or
   Missing["NotReached"] for a named rate that is reached at no point that can be found. *)
referenceRules[_, rules : (_List | _Rule | _RuleDelayed)] := rules
referenceRules[a_Association, ref_] := If[KeyExistsQ[a, "DetectorMatrix"], demProbeRules, noiseProbeRules][a, ref]

(* Whether every number of a record is a probability a physical channel can have: the Pauli
   probabilities, which add up to one, the readout error and the rate of each location.  In
   a detector model the mechanisms are exclusive outcomes of locations, so each location's
   total has to be a probability too, with the outcomes that have no effect; and so do the rates of the
   noise, of which some may belong to no location.  Without a noise only the rows need numbers: nothing that is
   calculated depends on a fault without effect. *)
resolvedRatesQ[a_Association] /; KeyExistsQ[a, "DetectorMatrix"] := VectorQ[a["Probabilities"], NumericQ] && impossibleRate[a] === None &&
    (! AssociationQ[Lookup[a, "Noise"]] || resolvedRatesQ[a["Noise"]])
resolvedRatesQ[noise_Association] := ! noiseSymbolicQ[noise] && noiseValidQ[noise]

(* THE ONE CHECK, made wherever a decoder is chosen from rates: the point has to turn every
   rate into a probability.  A record whose rates are numbers was checked when it was made, and
   its decoder is fixed at them, so it takes no other point.  If only faults without effect have a symbol in
   their rates, a point can be named. *)
referenceResolvedQ[a_Association, ref_ : Automatic] := If[recordNumericQ[a] && (ref === Automatic || onlyNumbersQ[a]),
    ref === Automatic,
    referenceSpecQ[ref] && With[{rules = referenceRules[a, ref]}, ! MissingQ[rules] && resolvedRatesQ[ratesAt[KeyTake[a, $ratedKeys], rules]]]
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

$ratedKeys = {"DetectorMatrix", "Probabilities", "Locations", "WithoutEffect", "Noise", "Rates", "Level", "MeasurementError", "Name"};

(* a detector model with a noise counts as numeric only when all rates of the noise are numbers too, since a rate whose
   faults have no effect is in none of its rows *)
recordNumericQ[a_Association] := If[KeyExistsQ[a, "DetectorMatrix"],
    VectorQ[a["Probabilities"], NumericQ] && (! AssociationQ[Lookup[a, "Noise"]] || ! noiseSymbolicQ[a["Noise"]]),
    ! noiseSymbolicQ[a]]

(* no symbol in the rates of the faults without effect either *)
onlyNumbersQ[a_Association] := freeSymbols[Lookup[Lookup[a, "WithoutEffect", <||>], "Probabilities", {}]] === {}

(* The rules of a reference point that passed the check, or the refusal. *)
decoderReference[a_Association, ref_ : Automatic] := Which[
    referenceResolvedQ[a, ref], referenceRules[a, ref],
    recordNumericQ[a] && onlyNumbersQ[a], qecMessageFailure[QECLogicalErrorRate::decoderref, ref],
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

exactEnumerableQ[a_Association] := 4^a["Qubits"] <= qecLimit["ErrorList"]


(* ---- the size of an exact sum ---- *)

(* The numbers in the exact sum, records times classes; one readout has half the observables of
   the logical class. *)
capacitySumSize[a_Association, basis_ : All] := 2^(codeStabilizerCount[a] + If[basis === All, 2, 1] codeLogicalQubits[a])
codeCapacityTransformQ[a_Association, basis_ : All] := capacitySumSize[a, basis] <= qecLimit["Results"]
sumTooLarge[a_Association, basis_ : All] := qecMessageFailure[QECLogicalErrorRate::toobig, capacitySumSize[a, basis], qecLimit["Results"]]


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
genericNumber[x_] := qecMemoKey[genericNumber[x]] = Rationalize[N[x, 30], Abs[N[x, 30]] 10^-6] (1 + 1 / Prime[10^4 + Mod[Hash[x], 10^4]])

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
   minimum weight, or a QECDecoder, whose record is the second entry; for matching the second
   entry says whether an approximation is accepted.  THE DEFAULT IS MAXIMUM
   LIKELIHOOD, the most probable class given all the results, at every noise level (law 25).
   Its reference point is Automatic, the rates of the experiment themselves, or one named
   rate at which the table is made and then kept.  None is anything else, refused by
   decoderRefusal rather than read as a default. *)
$decoderNames = {Automatic, "MaximumLikelihood", "Matching", "MinimumWeight"};
decoderChoice[Automatic] := {"MaximumLikelihood", Automatic}
decoderChoice[{"MaximumLikelihood", ref_}] := {"MaximumLikelihood", ref}
decoderChoice[QECDecoder[d_Association]] := {"Object", d}
decoderChoice["Matching"] := {"Matching", False}
decoderChoice[{"Matching", "Approximate" -> approximate : True | False}] := {"Matching", approximate}
decoderChoice[spec_] := If[choiceQ[$decoderNames, spec], {spec, Automatic}, None]

(* With several rounds of perfect checks, the decisions that use the results of all of them together:
   the most probable class, and a decoder made from a table with that number of rounds, or from one that
   does not say how many rounds it is of.  Every other
   decision corrects one round at a time. *)
allRoundsQ[{"MaximumLikelihood", Automatic}, _] := True
allRoundsQ[{"Object", d_Association}, rounds_] := KeyExistsQ[d, "Model"] && Lookup[d["Model"], "Rounds", rounds] === rounds
allRoundsQ[_, _] := False

(* A rate that is a symbol, with no rate named at which to make the table: the best table is
   then taken at every value of the symbol.  So it is with a decoder that was made for this experiment. *)
bestEverywhereQ[a_Association, spec_] := ! recordNumericQ[a] && Replace[decoderChoice[spec], {
    {"MaximumLikelihood", Automatic} -> True,
    {"Object", d_} :> symbolicDecoderQ[d] && sameExperimentQ[a, d],
    _ -> False
}]

(* A decoder for the most probable class whose rates have symbols answers for every value of them. *)
symbolicDecoderQ[d_Association] := d["Method"] === "MaximumLikelihood" && ! recordNumericQ[Lookup[d, "Model", d["Noise"]]]

(* The same experiment with the same faults.  A decoder made from a code and its noise has the table of one round
   of perfect checks; the same code written with other generators is read through those of the experiment. *)
sameExperimentQ[a_Association, d_Association] /; KeyExistsQ[d, "Model"] := demSameShapeQ[d["Model"], a] && sameFaultsQ[d["Model"], a]
sameExperimentQ[a_Association, d_Association] := oneCycleQ[a] &&
    sameExperimentQ[a, Append[d, "Model" -> codeDetectorModel[If[TrueQ[QECCode[d["Code"]] == QECCode[a["Code"]]], a, d]["Code"], d["Noise"], 1]]]

decoderRefusal[spec_] := qecMessageFailure[QECLogicalErrorRate::decoder, spec,
    "Automatic, \"MinimumWeight\", \"Matching\", {\"Matching\", \"Approximate\" -> True}, \"MaximumLikelihood\", {\"MaximumLikelihood\", p0} or a QECDecoder"]

enumerationFailure[a_Association] :=
    qecMessageFailure[QECLogicalErrorRate::mlneedsall, 4^a["Qubits"], "$QECLimits[\"ErrorList\"]", qecLimit["ErrorList"]]

(* The corrections of maximum likelihood are read off the enumeration of all errors: the refusal,
   or None. *)
likelihoodRefusal[a_Association, noise_Association] := Which[
    noiseLevel[noise] === "Circuit", qecMessageFailure[QECCode::datanoise, "Decoder"],
    noiseLevel[noise] =!= "CodeCapacity", qecMessageFailure[QECCode::noisychecks],
    ! exactEnumerableQ[a], enumerationFailure[a],
    True, None
]

(* The correction the decoder applies for a syndrome: a minimum-weight member of
   the chosen coset, or a Piecewise of them if the rates have symbols. *)
codeCosetRepresentatives[a_Association, noise_Association] := codeCosetRepresentatives[a, noise, qecLimits[]]
codeCosetRepresentatives[a_Association, noise_Association, limits_List] := Replace[classesOfCode[codeDetectorModel[a, noise, 1]], d_List :>
    (qecMemoKey[codeCosetRepresentatives[a, noise, limits]] = With[{lightest = classRepresentatives[a]},
        Association[MapIndexed[Function[{class, r}, First[r] - 1 -> onPieces[lightest[{First[r] - 1, #}] &, class]], d]]])]
classesOfCode[model_Association] := If[bestEverywhereQ[model, Automatic],
    demBestClasses[model, All],
    Replace[decisionTable[model, "MaximumLikelihood", Automatic], table : Except[_ ? FailureQ] :> demTableVector[model, table]]]


(* ---- the figure of merit ---- *)

(* WHICH READOUT FAILS.  A class key holds 2k bits, the products with the Xbar first
   and with the Zbar last.  An error whose Zbar bits differ from the correction's
   flips the Z readout; one whose Xbar bits differ flips the X readout.  "Basis" -> All
   scores any change of logical class, "Z" only the Z readout and "X" only the X
   readout; the decoder is the same in all three. *)

(* a decision over whole classes, -1 for no answer, as the scored readout it names *)
readoutDecision[d_List, All, _Integer] := d
readoutDecision[d_List, "X", k_Integer] := Quotient[d, 2^k]
readoutDecision[d_List, "Z", k_Integer] := BitOr[BitAnd[d, 2^k - 1], -UnitStep[-1 - d]]


Options[QECLogicalErrorRate] = {"Decoder" -> Automatic, "DecoderReach" -> Automatic,
    "Rounds" -> Automatic, "Extraction" -> "BareAncilla", "Basis" -> All, "Results" -> "AllChecks"};

(* WHAT IS RETURNED.  QECLogicalErrorRate gives the rate: a number, an exact expression for
   symbolic noise, or Indeterminate if no run is accepted.  With All it gives the report, with
   the acceptance and the joint failure probability.  Without heralds the acceptance is 1 and the
   failure is the rate. *)
rateArguments[opts___] := Sequence @@ (OptionValue[QECLogicalErrorRate, {opts}, #] & /@
    {"Decoder", "DecoderReach", "Rounds", "Extraction", "Basis", "Results"})

(* The report of a rate, exact (None) or from a number of shots.  A conditional rate is
   already a report, and a refusal is passed on. *)
rateReport[r_Association, _] := r
rateReport[r : (_ ? FailureQ | _Missing), _] := r
rateReport[r_, None] := <|"Rate" -> r, "Acceptance" -> 1, "Failure" -> r|>
rateReport[r_, count_Integer] := <|"Rate" -> r, "Acceptance" -> 1., "Failure" -> r, "Accepted" -> count, "Shots" -> count|>

(* WHAT A FAILURE RATE BELONGS TO.  Every report says which decision it is the rate of:
     "Results"  the results the decision uses: those of all checks, or those of the checks that
                see the errors which change the readout that is scored; of one cycle, where cycles of
                perfect checks are corrected one by one
     "Rule"     how it answers; the most probable class is that of all logical qubits, the most
                probable readout adds up the classes with the same effect on what is scored
     "Tie"      what it takes when two answers are equally good
     "Rates"    the rates at which its table is made: "Physical", those of the experiment, for
                a symbol at each of its values; rules, one named point; None, it reads no rates;
                "Decoder", those of the table of faults a decoder was made from, dec["DetectorModel"],
                if the table does not say of which noise they are and they are not the physical ones
     "Kept"     the runs that are counted: all, or those in which no herald fired *)
withDecision[__][report_Association] /; KeyExistsQ[report, "Decision"] := report
withDecision[experiment__][report_Association] := Append[report, "Decision" -> decisionOf[experiment]]
withDecision[__][other_] := other

decisionOf[a_Association, spec_, basis_, cycles_ : 1] := With[
    {noisy = If[KeyExistsQ[a, "DetectorMatrix"], ! perfectChecksQ[a], noiseLevel[a] =!= "CodeCapacity"]},
    {choice = Replace[decoderChoice[spec], None -> {"Table", None}]},
    <|
        "Results" -> With[{read = If[KeyExistsQ[a, "Code"], resultsRead[a["Code"], spec, basis, #], #] &[Lookup[a, "Results", "AllChecks"]]},
            If[! noisy && IntegerQ[cycles] && cycles > 1 && ! allRoundsQ[choice, cycles], read <> "OfOneCycle", read]],
        decisionRule[choice, basis],
        "Rates" -> decisionRates[a, choice],
        "Kept" -> If[Lookup[a, "Heralds", 0] > 0, "NoHeraldFired", All]
    |>
]

(* a decoder that is given was made for the readout of its own model, or for whole classes *)
decisionRule[{"Object", d_}, basis_] := decisionRule[If[matchingMethodQ[d], decoderChoice[d["Method"]], {d["Method"], Automatic}], Lookup[Lookup[d, "Model", <||>], "Basis", All]]
decisionRule[{"MaximumLikelihood", _}, basis_] := Sequence["Rule" -> mostProbable[basis], "Tie" -> "LowestClass"]
decisionRule[{"MinimumWeight", _}, _] := Sequence["Rule" -> "LightestError", "Tie" -> "FirstQubits"]
decisionRule[{"Matching", approximate_}, _] := Sequence["Rule" -> If[approximate, {"Matching", "Approximate" -> True}, "Matching"], "Tie" -> "Unspecified"]
decisionRule[{kind_, _}, _] := Sequence["Rule" -> kind, "Tie" -> None]

mostProbable[All] := "MostProbableClass"
mostProbable[_] := "MostProbableReadout"

decisionRates[a_, {"Object", d_}] := Replace[QECDecoder[d]["ReferenceRates"], {_Missing -> None, {} :> Replace[assumedNoise[d],
    _Missing :> If[sameFaultsQ[d["Model"], a], "Physical", "Decoder"]]}]
decisionRates[a_, {"MaximumLikelihood", ref : Except[Automatic]}] := referenceRules[a, ref]
decisionRates[_, {"MaximumLikelihood", _}] := "Physical"
decisionRates[_, {"Table" | "Function", _}] := None
decisionRates[_, {"MinimumWeight", _}] := None
decisionRates[a_, _] := If[recordNumericQ[a], "Physical", referenceRules[a, Automatic]]

rateValue[r_Association] := r["Rate"]
rateValue[r_] := r

(* A code that failed has said why; the failure is passed on, as that of a noise description
   is by withNoise. *)
QECLogicalErrorRate[f_ ? FailureQ, ___] := f

(* THE SHORT FORM states the experiment, as QECCircuit[code, noise, rounds] does, and asks it.  With noisy checks the
   rounds default to the code distance, the standard memory experiment, where the time direction is
   protected as well as the space ones.  With perfect ones they are correction cycles, one after
   the other, and the default is a single one. *)
QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, runs : Repeated[_Integer ? Positive, {0, 1}], All, opts : OptionsPattern[]] :=
    codeRate[a, spec, First[{runs}, None], rateArguments[opts]]
QECLogicalErrorRate[QECCode[a_Association], spec_ ? noiseQ, runs : Repeated[_Integer ? Positive, {0, 1}], opts : OptionsPattern[]] :=
    rateValue[codeRate[a, spec, First[{runs}, None], rateArguments[opts]]]

QECLogicalErrorRate[QECCode[_Association], spec_ ? notNoiseQ, ___] := noNoise[spec]
QECLogicalErrorRate[QECCode[_Association], _ ? noiseQ, runs_ ? wrongRunsQ, ___] := qecMessageFailure[QECLogicalErrorRate::runs, runs]
wrongRunsQ[runs_] := NumericQ[runs] && ! MatchQ[runs, _Integer ? Positive]

codeRate[a_Association, spec_, count_, decision_, reachSpec_, rounds_, mode_, basis_, results_] := withNoise[a, spec, Function[noise,
    Replace[codeExperiment[a, noise, rounds, mode, basis, results], e : Except[_ ? FailureQ] :> decisionReport[e, decision, count, reachSpec]]]]

(* CYCLES OF PERFECT CHECKS under a decoder that corrects each cycle by itself: a lookup
   table, matching, or a decoder that was given.  In each cycle the data suffers the noise,
   the syndrome is read without error, and the decoder corrects it; so the cycles are
   independent.  With q(e) the probability that one cycle leaves the logical error e, the
   errors of several cycles add up mod 2, and the run succeeds when they add up to none; the transform over
   the errors turns the distribution over many cycles into a power.  A syndrome without an
   answer is a failure for good, so the q(e) may add up to less than one. *)
cyclesFailure[q_List, cycles_Integer] := Expand[1 - Total[parityTransform[q]^cycles] / Length[q]]
cyclesFailure[refused_ ? FailureQ, _] := refused

(* the sums of q(e) with the signs (-1)^(e.s) for every s, one bit after the other, for numbers and symbols *)
parityTransform[q_List] := Nest[Flatten[Transpose[{{1, 1}, {1, -1}} . ArrayReshape[#, {2, Length[#] / 2}]]] &, q, Log2[Length[q]]]
