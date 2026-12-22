(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECLogicalErrorRate]
PackageExport[$QECExactEnumerationLimit]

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
PackageScope[capacityProbeRules]
PackageScope[decoderReachFor]
PackageScope[exactLogicalErrorRate]
PackageScope[codeCapacityTransformQ]
PackageScope[demProbeRules]
PackageScope[referenceRateQ]
PackageScope[referenceRateFailure]
PackageScope[demReferenceRateQ]
PackageScope[exactRates]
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

QECLogicalErrorRate::usage = "QECLogicalErrorRate[code, noise] gives the probability that a correction cycle leaves a logical error, computed exactly by enumeration. With a symbolic noise rate the result is an exact expression in it.\nQECLogicalErrorRate[code, noise, n] estimates the same quantity from n sampled errors.\nQECLogicalErrorRate[code, noise, All] and QECLogicalErrorRate[code, noise, n, All] give the full report, <|\"Rate\" -> ..., \"Acceptance\" -> ..., ...|>, which matters when the circuit post-selects on heralds: the rate is then conditional on acceptance.\nThe option \"Decoder\" chooses which decoder the number describes: \"MaximumLikelihood\" (the most probable coset, needs the full enumeration), \"MinimumWeight\" (the lookup table, cheap at any size), or Automatic, which takes maximum likelihood when the code can be enumerated and minimum weight when it cannot.";

QECLogicalErrorRate::toobig = "Exact enumeration needs 4^`1` = `2` errors, above the limit $QECExactEnumerationLimit = `3`. Give a sample count as a third argument to estimate it instead, or raise the limit.";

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
exactRates[expr_] := expr /. x_Real :> exactRate[x]
exactRate[x_ ? MachineNumberQ] := With[
    {d = Round[SetPrecision[x, Infinity], 10^(Last[MantissaExponent[x]] - 12)]},
    If[N[d] - x == 0, d, Rationalize[x, 0]]
]
exactRate[x_] := Rationalize[x, 0]

(* The probe point of a detector model, at physical rate r: its noise model's, when
   it carries one, or where the one rate of a circuit read from Stim equals r.  A model
   with neither has only its symbols to set. *)
demProbeRules[a_Association, r_ : $QECDecoderProbeRate] := Which[
    AssociationQ[Lookup[a, "Noise"]], noiseProbeRules[a["Noise"], r],
    KeyExistsQ[a, "Rate"], rateProbeRules[{a["Rate"]}, freeSymbols[a["Rate"]], r],
    True, Thread[freeSymbols[a["Probabilities"]] -> r]
]

(* Whether a likelihood decoder can be chosen at a reference point: a physical rate
   above 0 and at most 1, or rules that turn every one of the given rates into a
   probability.  At a reference without noise every error has probability zero and
   there is nothing to weigh. *)
referenceRateQ[_, Automatic] := True
referenceRateQ[_, r_ ? NumericQ] := probabilityQ[r] && r != 0
referenceRateQ[rates_List, rules : ((_Rule | _RuleDelayed) | {(_Rule | _RuleDelayed) ...})] :=
    AllTrue[rates /. rules, NumericQ[#] && probabilityQ[#] &]
referenceRateQ[_, _] := False

(* The same for a detector model.  Its mechanisms are exclusive outcomes of locations, so
   each location's total has to be a probability too; and so do the physical rates the
   model was built from, since mechanisms with no effect are left out of it. *)
demReferenceRateQ[a_Association, ref_] := With[{rates = a["Probabilities"]},
    referenceRateQ[Join[rates, Total[rates[[#]]] & /@ demGroups[a]], ref] &&
        AllTrue[
            Join[If[AssociationQ[Lookup[a, "Noise"]], noiseNumbers[a["Noise"]], {}], Lookup[a, {"Rate"}, 0]] /.
                Replace[ref, Except[_List | _Rule | _RuleDelayed] -> {}],
            probabilityQ
        ]
]

referenceRateFailure[ref_] := qecMessageFailure[QECLogicalErrorRate::refrate, ref]


(* ---- the label ---- *)

(* Checks stacked on logical operators, X and Z halves exchanged, so that
   row . labelMatrix^T is the vector of symplectic products. *)
codeLabelMatrix[a_Association] := qecMemoKey[codeLabelMatrix[a]] = RotateLeft[
    Join[a["CheckMatrix"], symplecticPart /@ Join @@ Values[codeLogicalVectors[a]]],
    {0, a["Qubits"]}
]

(* {syndrome bits, class bits} for a list of Pauli rows, in one product. *)
codeErrorLabels[a_Association, rows_List] :=
    Mod[(symplecticPart /@ rows) . Transpose[codeLabelMatrix[a]], 2]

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
(* {nx, ny, nz} of each row *)
rowProfiles[rows_List, n_Integer] := With[{x = rows[[All, ;; n]], z = rows[[All, n + 1 ;; 2 n]]},
    Transpose[{Total[x (1 - z), {2}], Total[x z, {2}], Total[(1 - x) z, {2}]}]
]

codeErrorTally[a_Association] := qecMemoKey[codeErrorTally[a]] = With[
    {n = a["Qubits"], rows = allPauliRows[a["Qubits"]]},
    {labels = Transpose[codeLabelKeys[a, rows]], profiles = rowProfiles[rows, n]},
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
   instead of the 4^n errors.  It serves the codes too large to enumerate; below
   that limit the enumeration stays, since it also gives the coset representatives
   and its own order among equally likely classes. *)
codeCapacityModel[a_Association, noise_Association] := qecMemoKey[codeCapacityModel[a, noise]] = Module[
    {n = a["Qubits"], m = codeStabilizerCount[a], rows, labels},
    rows = Catenate @ Table[
        Join[xz[[1]] UnitVector[n, q], xz[[2]] UnitVector[n, q], {0}],
        {q, n}, {xz, {{1, 0}, {1, 1}, {0, 1}}}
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

codeCapacityTransformQ[a_Association] :=
    2^(codeStabilizerCount[a] + 2 codeLogicalQubits[a]) <= $QECExactDetectorLimit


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
codeMaximumLikelihoodDecoder[a_Association, noise_Association] := codeMaximumLikelihoodDecoder[a, noise, Automatic]

(* When only one readout is scored, maximum likelihood weighs the classes that agree
   on that readout together and picks the most probable readout value, which is not
   in general the readout of the most probable whole class.  The value is kept as a
   class key with the other readout's bits zero. *)
codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_, All] := codeMaximumLikelihoodDecoder[a, noise, ref]

codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_, basis_String] /; ! exactEnumerableQ[a] && codeCapacityTransformQ[a] :=
    qecMemoKey[codeMaximumLikelihoodDecoder[a, noise, ref, basis]] = With[{k = codeLogicalQubits[a]},
        Replace[
            demMaximumLikelihoodTable[readoutModel[codeCapacityModel[a, noise], basis, k], ref],
            syndromeVector[v_List] :> AssociationThread[Range[0, Length[v] - 1] ->
                If[basis === "X", Replace[v, x_Integer /; x >= 0 :> x 2^k, {1}], v]]
        ]
    ]

codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_, basis_String] :=
    qecMemoKey[codeMaximumLikelihoodDecoder[a, noise, ref, basis]] = With[
        {mask = readoutMask[basis, codeLogicalQubits[a]], concrete = decoderProbabilities[a, noise, ref]},
        {marginal = Merge[KeyValueMap[{#1[[1]], BitAnd[#1[[2]], mask]} -> #2 &, concrete], Total]},
        GroupBy[Keys[marginal], First, Last[mostProbable[#, marginal]] &]
    ]

codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_] /; ! exactEnumerableQ[a] && codeCapacityTransformQ[a] :=
    qecMemoKey[codeMaximumLikelihoodDecoder[a, noise, ref]] = Replace[
        demMaximumLikelihoodTable[codeCapacityModel[a, noise], ref],
        syndromeVector[v_List] :> AssociationThread[Range[0, Length[v] - 1] -> v]
    ]

(* The coset probabilities a likelihood decoder compares, as exact numbers: a symbolic
   model at its reference point, decimal rates and references read as fractions first. *)
decoderProbabilities[a_Association, noise_Association, ref_] := With[
    {exact = exactRates[noise]},
    cosetProbabilities[a, exact] /. If[noiseSymbolicQ[noise], capacityProbeRules[exact, exactRates[ref]], {}]
]

(* The first of the most probable keys.  Machine numbers settle every comparison further
   apart than their rounding; the keys left are compared exactly. *)
mostProbable[keys_List, probs_] := With[{v = N[Lookup[probs, keys]]},
    Fold[If[exactPositiveQ[probs[#2] - probs[#1]], #2, #1] &, Pick[keys, UnitStep[v - (1 - 10^-9) Max[v]], 1]]
]

exactPositiveQ[d : (_Integer | _Rational)] := d > 0
exactPositiveQ[d_] := ! PossibleZeroQ[d] && TrueQ[d > 0]

capacityProbeRules[noise_, Automatic] := noiseProbeRules[noise]
capacityProbeRules[noise_, r_ ? NumericQ] := noiseProbeRules[noise, r]
capacityProbeRules[_, rules : (_List | _Rule | _RuleDelayed)] := rules

(* Keys of `concrete` are {syndrome, class} pairs; group them by syndrome and keep
   the class of the heaviest.  The value is the class alone, not the pair. *)
codeMaximumLikelihoodDecoder[a_Association, noise_Association, ref_] := qecMemoKey[codeMaximumLikelihoodDecoder[a, noise, ref]] = With[
    {concrete = decoderProbabilities[a, noise, ref]},
    GroupBy[Keys[concrete], First, Last[mostProbable[#, concrete]] &]
]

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

(* Which decoder a call describes.  Automatic prefers maximum likelihood and falls back
   to minimum weight when the enumeration it needs is out of reach -- saying so, because
   the two answer different questions and a silent switch would make the number mean
   something the caller did not ask for. *)
(* The decoders a code-capacity rate accepts.  Anything else is refused rather than
   read as maximum likelihood. *)
capacityDecoderSpecQ[spec_] := MatchQ[spec,
    Automatic | "MaximumLikelihood" | {"MaximumLikelihood", _} | "Matching" | "MinimumWeight" | _QECDecoder]

decoderFor[_Association, _Association, spec_, _] /; ! capacityDecoderSpecQ[spec] :=
    qecMessageFailure[QECLogicalErrorRate::decoder, spec,
        "Automatic, \"MinimumWeight\", \"Matching\", \"MaximumLikelihood\", {\"MaximumLikelihood\", p0} or a QECDecoder"]

decoderFor[_Association, noise_Association ? noiseSymbolicQ, {"MaximumLikelihood", ref_}, _, _] /; ! referenceRateQ[noiseNumbers[noise], ref] :=
    referenceRateFailure[ref]

(* With one readout scored, a likelihood decoder maximises that readout's marginal;
   every other decoder is the same whatever is scored. *)
decoderFor[a_Association, noise_Association, spec_, reach_, All] := decoderFor[a, noise, spec, reach]

decoderFor[a_Association, noise_Association, spec : Automatic | "MaximumLikelihood" | {"MaximumLikelihood", _}, reach_, basis_String] /;
        (exactEnumerableQ[a] || codeCapacityTransformQ[a]) && ! (! noiseSymbolicQ[noise] && MatchQ[spec, {_, r_ /; r =!= Automatic}]) :=
    codeMaximumLikelihoodDecoder[a, noise, Replace[spec, {{_, r_} :> r, _ -> Automatic}], basis]

decoderFor[a_Association, noise_Association, spec_, reach_, _] := decoderFor[a, noise, spec, reach]

decoderFor[a_Association, noise_Association, "Matching", _] :=
    Replace[codeMatching[a, noise], m_Association :> matchingLookup[m]]

decoderFor[a_Association, _, "MinimumWeight", reach_] := codeMinimumWeightDecoder[a, reach]

decoderFor[a_Association, noise_Association, spec_, reach_] :=
    likelihoodDecoder[a, noise, spec, reach, exactEnumerableQ[a] || codeCapacityTransformQ[a]]

likelihoodDecoder[_, noise_ /; ! noiseSymbolicQ[noise], {"MaximumLikelihood", ref_ /; ref =!= Automatic}, _, _] :=
    qecMessageFailure[QECLogicalErrorRate::decoderref, ref]
likelihoodDecoder[a_, noise_, {"MaximumLikelihood", ref_}, _, True] := codeMaximumLikelihoodDecoder[a, noise, ref]
likelihoodDecoder[a_, noise_, _, _, True] := codeMaximumLikelihoodDecoder[a, noise]

likelihoodDecoder[a_, _, "MaximumLikelihood", _, False] :=
    qecMessageFailure[QECLogicalErrorRate::mlneedsall, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit]

likelihoodDecoder[a_, _, _, reach_, False] :=
    (Message[QECLogicalErrorRate::mwdecoder, a["Qubits"]]; codeMinimumWeightDecoder[a, reach])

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

exactLogicalErrorRate[a_Association, noise_Association, decoder_, basis_] /; ! exactEnumerableQ[a] && codeCapacityTransformQ[a] := With[
    {r = demTransformFailure[
        readoutModel[codeCapacityModel[a, noise], basis, codeLogicalQubits[a]],
        readoutTable[decoderLookup[decoder, Range[0, 2^codeStabilizerCount[a] - 1]], basis, codeLogicalQubits[a]]
    ]},
    If[ FailureQ[r],
        qecMessageFailure[QECLogicalErrorRate::toobig, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit],
        Expand[First[r]]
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

sampledLogicalErrorRate[a_Association, noise_Association, count_Integer, decoder_, basis_] := With[
    {keys = codeLabelKeys[a, noiseSampleRows[noise, a["Qubits"], count]]},
    (* a matching decoder decodes only the syndromes the sample actually drew *)
    {table = decoderLookup[decoder, First[keys]]},
    (* A syndrome absent from the decoder is one it cannot correct, which is a failure:
       the -1 default is counted as one whatever the readout. *)
    {guess = Lookup[table, First[keys], -1]},
    N @ Divide[Total[Unitize[
        BitAnd[BitXor[guess, Last[keys]], readoutMask[basis, codeLogicalQubits[a]]] + (1 - Unitize[guess + 1])]], count]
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

rateReport[r_Association, _] := r
rateReport[r : (_ ? FailureQ | _Missing), _] := r
rateReport[r_, None] := <|"Rate" -> r, "Acceptance" -> 1, "Failure" -> r|>
rateReport[r_, count_Integer] := <|"Rate" -> r, "Acceptance" -> 1., "Accepted" -> count, "Shots" -> count|>

rateValue[r_Association] := r["Rate"]
rateValue[r_] := r

(* A noise model that failed, as one made invalid by substitution, has said why;
   the failure is passed on. *)
QECLogicalErrorRate[_QECCode, f_ ? FailureQ, ___] := f
QECLogicalErrorRate[f_ ? FailureQ, ___] := f

QECLogicalErrorRate[code_QECCode, noise_QECNoiseModel, All, opts : OptionsPattern[]] :=
    rateReport[logicalErrorRate[First[code], First[noise], None, rateArguments[opts]], None]

QECLogicalErrorRate[code_QECCode, noise_QECNoiseModel, count_Integer ? Positive, All, opts : OptionsPattern[]] :=
    rateReport[logicalErrorRate[First[code], First[noise], count, rateArguments[opts]], count]

QECLogicalErrorRate[code_QECCode, noise_QECNoiseModel, opts : OptionsPattern[]] :=
    rateValue @ logicalErrorRate[First[code], First[noise], None, rateArguments[opts]]

QECLogicalErrorRate[code_QECCode, noise_QECNoiseModel, count_Integer ? Positive, opts : OptionsPattern[]] :=
    rateValue @ logicalErrorRate[First[code], First[noise], count, rateArguments[opts]]

(* A one-qubit Pauli QuantumChannel is the same noise said in the framework's own
   terms; QECNoiseModel reads it back (and refuses a non-Pauli one with its reason). *)
QECLogicalErrorRate[code_QECCode, qc_Wolfram`QuantumFramework`QuantumChannel, rest___] :=
    Replace[QECNoiseModel[qc], {noise_QECNoiseModel :> QECLogicalErrorRate[code, noise, rest], f_ ? FailureQ :> f, _ -> $Failed}]

(* Rounds only mean something once a check can lie, so a code-capacity model ignores
   them and the other two levels default to the code distance -- the standard memory
   experiment, where the time direction is protected as well as the space ones. *)
roundsFor[a_Association, Automatic] := defaultRounds[a]
roundsFor[_Association, r_Integer ? Positive] := r

logicalErrorRate[a_Association, noise_Association, count_, spec_, reachSpec_, roundSpec_, mode_, basis_] /;
        noiseLevel[noise] =!= "CodeCapacity" := Which[
    codeLogicalQubits[a] === 0,
        qecMessageFailure[QECLogicalErrorRate::nological],
    ! MemberQ[$codeExtractions, mode],
        qecMessageFailure[QECDetectorModel::extraction, mode, $codeExtractions],
    ! MemberQ[{All, "X", "Z"}, basis],
        qecMessageFailure[QECDetectorModel::basis, basis],
    (* matching and maximum likelihood need no table of lightest faults, so they need
       no reach either *)
    True,
        demRate[a, noise, roundsFor[a, roundSpec], count,
            If[matchingSpecQ[spec] || maximumLikelihoodSpecQ[spec], 1, decoderReachFor[a, reachSpec]],
            mode, spec, basis]
]

(* Code capacity has no circuit, so it has no extraction to choose; the option is
   accepted and ignored rather than refused, since a sweep across noise levels
   should not have to strip it.  The basis chooses the logical readout scored. *)
logicalErrorRate[a_Association, noise_Association, count_, spec_, reachSpec_, _, _, basis_] := Which[
    codeLogicalQubits[a] === 0,
        qecMessageFailure[QECLogicalErrorRate::nological],
    ! MemberQ[{All, "X", "Z"}, basis],
        qecMessageFailure[QECDetectorModel::basis, basis],
    (* the exact route sums over every coset, so it needs the enumeration whatever
       decoder it is describing *)
    count === None && ! exactEnumerableQ[a] && ! codeCapacityTransformQ[a],
        qecMessageFailure[QECLogicalErrorRate::toobig, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit],
    IntegerQ[count] && noiseSymbolicQ[noise],
        qecMessageFailure[QECLogicalErrorRate::symbolicshots],
    True,
        Replace[decoderFor[a, noise, spec, capacityReach[a, spec, reachSpec], basis], {
            f_ ? FailureQ :> f,
            decoder_ :> capacityRate[a, noise, count, decoder, basis]
        }]
]

(* maximum likelihood, asked for or the default, needs no table of lightest
   errors, so no reach and no message about one *)
capacityReach[a_Association, spec_, reachSpec_] := If[
    matchingSpecQ[spec] || (MatchQ[spec, Automatic | "MaximumLikelihood" | {"MaximumLikelihood", _}] && ! exactEnumerableQ[a] && codeCapacityTransformQ[a]),
    1,
    decoderReachFor[a, reachSpec]
]

capacityRate[a_Association, noise_Association, None, decoder_, basis_] := exactLogicalErrorRate[a, noise, decoder, basis]
capacityRate[a_Association, noise_Association, count_Integer, decoder_, basis_] := sampledLogicalErrorRate[a, noise, count, decoder, basis]
