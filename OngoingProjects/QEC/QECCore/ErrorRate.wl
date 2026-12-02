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
PackageScope[decoderReachFor]
PackageScope[exactLogicalErrorRate]
PackageScope[codeCapacityTransformQ]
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
   the error rate reported for it is exact for every p. *)
$QECDecoderProbeRate = 1/1000;


(* ---- the label ---- *)

(* Checks stacked on logical operators, X and Z halves exchanged, so that
   row . labelMatrix^T is the vector of symplectic products. *)
codeLabelMatrix[a_Association] := qecMemoKey[codeLabelMatrix[a]] = With[
    {n = a["Qubits"], rows = Join[a["CheckMatrix"], symplecticPart /@ Join @@ Values[codeLogicalVectors[a]]]},
    Join[rows[[All, n + 1 ;; 2 n]], rows[[All, 1 ;; n]], 2]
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
codeErrorTally[a_Association] := qecMemoKey[codeErrorTally[a]] = Module[
    {n = a["Qubits"], m = codeStabilizerCount[a], rows, labels, synKeys, classKeys, x, z, nx, ny, nz, weights, order, keys},

    rows = allPauliRows[n];
    labels = codeErrorLabels[a, rows];

    synKeys = bitRowsToIntegers[labels[[All, 1 ;; m]]];
    classKeys = If[m === Length[First[labels]], ConstantArray[0, Length[labels]], bitRowsToIntegers[labels[[All, m + 1 ;; -1]]]];

    x = rows[[All, 1 ;; n]];
    z = rows[[All, n + 1 ;; 2 n]];
    nx = Total[x (1 - z), {2}];
    ny = Total[x z, {2}];
    nz = Total[(1 - x) z, {2}];
    weights = nx + ny + nz;

    keys = Transpose[{synKeys, classKeys, nx, ny, nz}];

    (* Heaviest first, so that building the Association leaves the lightest
       representative in place (a later key overwrites an earlier one). *)
    order = Ordering[weights, All, Greater];

    <|
        "Counts" -> Counts[keys],
        "Representatives" -> Association[Thread[Transpose[{synKeys[[order]], classKeys[[order]]}] -> rows[[order]]]],
        "Qubits" -> n,
        "Checks" -> m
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
        "Observables" -> Length[First[labels]] - m
    |>
]

codeCapacityTransformQ[a_Association] :=
    2^(codeStabilizerCount[a] + 2 codeLogicalQubits[a]) <= $QECExactDetectorLimit


(* ---- maximum-likelihood decoding ---- *)

(* Probability of each (syndrome, class) under the noise, as an exact expression. *)
cosetProbabilities[a_Association, noise_Association] := qecMemoKey[cosetProbabilities[a, noise]] = Module[
    {tally = codeErrorTally[a], n},
    n = tally["Qubits"];
    Merge[
        KeyValueMap[
            {#1[[1]], #1[[2]]} -> #2 noiseProfileProbability[noise, n, #1[[3 ;; 5]]] &,
            tally["Counts"]
        ],
        Total
    ]
]

(* syndrome -> the class carrying the most probability.  With a symbolic rate the
   comparison is made at $QECDecoderProbeRate; see the note above. *)
codeMaximumLikelihoodDecoder[a_Association, noise_Association] /; ! exactEnumerableQ[a] && codeCapacityTransformQ[a] :=
    qecMemoKey[codeMaximumLikelihoodDecoder[a, noise]] = Replace[
        demMaximumLikelihoodTable[codeCapacityModel[a, noise]],
        syndromeVector[v_List] :> AssociationThread[Range[0, Length[v] - 1] -> v]
    ]

codeMaximumLikelihoodDecoder[a_Association, noise_Association] := qecMemoKey[codeMaximumLikelihoodDecoder[a, noise]] = Module[
    {probs = cosetProbabilities[a, noise], concrete, grouped},

    concrete = If[
        noiseSymbolicQ[noise],
        With[{rules = Thread[noise["Parameters"] -> $QECDecoderProbeRate]}, N[probs /. rules]],
        N[probs]
    ];

    (* Keys of `concrete` are {syndrome, class} pairs; group them by syndrome and keep
       the class of the heaviest.  The value is the class alone, not the pair. *)
    grouped = GroupBy[Keys[concrete], First];

    Association @ KeyValueMap[
        #1 -> Last[First[MaximalBy[#2, concrete[#] &, 1]]] &,
        grouped
    ]
]

(* The same syndrome -> class map, read off the minimum-weight lookup table instead.

   This is the decoder for codes that cannot be enumerated.  The table only needs the
   errors up to the weight the code guarantees (see codeDecoderToWeight), not all 4^n,
   so it is cheap at any size; what it gives up is the weighing of whole cosets, which
   is what maximum likelihood adds and what pays off under biased noise.

   A syndrome the table does not cover has no correction, and an uncorrectable syndrome
   is a failure, so it is simply absent here and the caller counts it as one. *)
codeMinimumWeightDecoder[a_Association, reach_Integer] := qecMemoKey[codeMinimumWeightDecoder[a, reach]] = With[
    {corrections = Values[codeDecoderToWeight[a, reach]]},
    With[{keys = codeLabelKeys[a, corrections]},
        AssociationThread[First[keys] -> Last[keys]]
    ]
]

(* How far up the table reaches.  Deliberately NOT the code's guaranteed weight by
   default on a large code: that weight is floor((d-1)/2), and knowing d means running
   the distance search, whose only bound is the weight of the standard-form logical
   operators.  When those come out heavy -- the [[n,n-2,2]] family is the case that
   caught this -- the bound bounds nothing and the search degenerates to nearly the
   full 4^n it was supposed to avoid.  So a code small enough to enumerate uses its
   real guaranteed weight, and a larger one defaults to weight one and says so; raise
   it explicitly with "DecoderReach" when the code deserves more, at the cost of
   enumerating every error up to that weight. *)
decoderReachFor[a_Association, Automatic] := If[
    exactEnumerableQ[a],
    codeDecoderReach[a],
    Message[QECLogicalErrorRate::reachone, a["Qubits"]]; 1
]

decoderReachFor[_Association, w_Integer ? Positive] := w

(* Which decoder a call describes.  Automatic prefers maximum likelihood and falls back
   to minimum weight when the enumeration it needs is out of reach -- saying so, because
   the two answer different questions and a silent switch would make the number mean
   something the caller did not ask for. *)
decoderFor[a_Association, noise_Association, spec_, reach_] := Switch[spec,
    "Matching",
        Replace[codeMatching[a, noise], m_Association :> matchingLookup[m]],
    "MaximumLikelihood",
        If[ exactEnumerableQ[a] || codeCapacityTransformQ[a],
            codeMaximumLikelihoodDecoder[a, noise],
            qecMessageFailure[QECLogicalErrorRate::mlneedsall, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit]
        ],
    "MinimumWeight",
        codeMinimumWeightDecoder[a, reach],
    _,
        If[ exactEnumerableQ[a] || codeCapacityTransformQ[a],
            codeMaximumLikelihoodDecoder[a, noise],
            Message[QECLogicalErrorRate::mwdecoder, a["Qubits"]];
            codeMinimumWeightDecoder[a, reach]
        ]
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
exactLogicalErrorRate[a_Association, noise_Association, decoder_] /; ! exactEnumerableQ[a] && codeCapacityTransformQ[a] := With[
    {r = demTransformFailure[
        codeCapacityModel[a, noise],
        decoderLookup[decoder, Range[0, 2^codeStabilizerCount[a] - 1]]
    ]},
    If[ FailureQ[r],
        qecMessageFailure[QECLogicalErrorRate::toobig, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit],
        Expand[First[r]]
    ]
]

exactLogicalErrorRate[a_Association, noise_Association, decoder_] := exactEnumeratedRate[a, noise, decoder]

exactEnumeratedRate[a_Association, noise_Association, decoder_] := With[
    {table = decoderLookup[decoder, Keys[cosetProbabilities[a, noise]][[All, 1]]]},
    Expand @ Total @ KeyValueMap[
        If[#1[[2]] === Lookup[table, #1[[1]], -1], 0, #2] &,
        cosetProbabilities[a, noise]
    ]
]

(* Sampled: draw errors, label them, and count the ones whose class the decoder
   would have missed.  No per-trial GF(2) work -- the label already decides it. *)
sampledLogicalErrorRate[a_Association, noise_Association, count_Integer, decoder_] := Module[
    {rows, synKeys, classKeys, table},

    rows = noiseSampleRows[noise, a["Qubits"], count];
    {synKeys, classKeys} = codeLabelKeys[a, rows];
    (* a matching decoder decodes only the syndromes the sample actually drew *)
    table = decoderLookup[decoder, synKeys];

    (* A syndrome absent from the decoder is one it cannot correct, which is a failure;
       the -1 default never equals a real class key, so those draws count as such. *)
    N @ Divide[
        Count[Transpose[{synKeys, classKeys}], {s_, c_} /; Lookup[table, s, -1] =!= c],
        count
    ]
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
        noiseLevel[noise] =!= "CodeCapacity" := Module[{reach},
    If[ codeLogicalQubits[a] === 0,
        Return[qecMessageFailure[QECLogicalErrorRate::nological]]
    ];
    If[ ! MemberQ[$codeExtractions, mode],
        Return[qecMessageFailure[QECDetectorModel::extraction, mode, $codeExtractions]]
    ];
    (* matching and maximum likelihood need no table of lightest faults, so they need
       no reach either *)
    reach = If[matchingSpecQ[spec] || maximumLikelihoodSpecQ[spec], 1, decoderReachFor[a, reachSpec]];
    If[ ! MemberQ[{All, "X", "Z"}, basis],
        Return[qecMessageFailure[QECDetectorModel::basis, basis]]
    ];
    demRate[a, noise, roundsFor[a, roundSpec], count, reach, mode, spec, basis]
]

(* Code capacity has no circuit, so it has no extraction to choose; the option is
   accepted and ignored rather than refused, since a sweep across noise levels
   should not have to strip it. *)
logicalErrorRate[a_Association, noise_Association, count_, spec_, reachSpec_, _, _, _] := Module[{decoder, reach},
    Which[
        codeLogicalQubits[a] === 0,
            Return[qecMessageFailure[QECLogicalErrorRate::nological]],
        (* the exact route sums over every coset, so it needs the enumeration whatever
           decoder it is describing *)
        count === None && ! exactEnumerableQ[a] && ! codeCapacityTransformQ[a],
            Return[qecMessageFailure[QECLogicalErrorRate::toobig, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit]],
        IntegerQ[count] && noiseSymbolicQ[noise],
            Return[qecMessageFailure[QECNoiseModel::rates, noise["Probabilities"]]]
    ];

    (* maximum likelihood, asked for or the default, needs no table of lightest
       errors, so no reach and no message about one *)
    reach = If[
        matchingSpecQ[spec] || (MatchQ[spec, Automatic | "MaximumLikelihood"] && ! exactEnumerableQ[a] && codeCapacityTransformQ[a]),
        1,
        decoderReachFor[a, reachSpec]
    ];
    decoder = decoderFor[a, noise, spec, reach];
    If[FailureQ[decoder], Return[decoder]];

    If[ count === None,
        exactLogicalErrorRate[a, noise, decoder],
        sampledLogicalErrorRate[a, noise, count, decoder]
    ]
]
