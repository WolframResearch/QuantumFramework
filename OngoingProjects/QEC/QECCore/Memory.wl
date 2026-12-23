(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECExactDetectorLimit]
PackageExport[$QECDecoderSubsetLimit]

PackageScope[demRowKeys]
PackageScope[demGroups]
PackageScope[demDecoderTable]
PackageScope[demSampledFailure]
PackageScope[demExactFailure]
PackageScope[demExactFailureFold]
PackageScope[maximumLikelihoodSpecQ]
PackageScope[demRate]
PackageScope[demSampledReport]
PackageScope[demTableFor]
PackageScope[demTableUpTo]
PackageScope[demAffordableWeight]


(* ============================================================================ *)
(* The memory experiment.                                                       *)
(*                                                                              *)
(* Prepare a codeword, run r rounds of noisy syndrome extraction, read the data  *)
(* out perfectly at the end, decode the whole detector history, and ask whether  *)
(* the logical qubit survived.  With the detector model already built this is     *)
(* GF(2) bookkeeping on top of it, and it comes in the same two routes as the     *)
(* code-capacity rate: exact, or sampled.                                        *)
(*                                                                              *)
(* The exact route is the interesting one, because it is the move a sampling      *)
(* simulator cannot make.  Every fault mechanism is a coin, and its effect is a    *)
(* fixed vector of detector bits and observable bits.  Rather than enumerate the   *)
(* 2^(number of faults) configurations -- hopeless -- carry the *distribution over *)
(* effects*, a vector of length 2^(detectors + observables), and fold the coins in *)
(* one at a time:                                                                 *)
(*                                                                              *)
(*     P'[s] = P[s] (1 - sum_i p_i) + sum_i p_i P[s xor sig_i]                    *)
(*                                                                              *)
(* the sum running over the mutually exclusive outcomes of one location, so a     *)
(* three-way depolarizing channel is handled exactly rather than as three          *)
(* independent coins.  Cost is (locations) x (state space), not 2^faults, and     *)
(* with symbolic rates the answer is an exact polynomial in p and q -- a           *)
(* circuit-level logical error rate in closed form.  The state space is what       *)
(* bounds it: 2^((r+1) m + 2k) grows fast, so this is for the small codes and few  *)
(* rounds, and $QECExactDetectorLimit says where it stops.                        *)
(*                                                                              *)
(* The decoder reads the fewest faults whose detector pattern matches what was     *)
(* seen and, among those, the logical flip they make most probable together,      *)
(* precomputed into a lookup table (demDecoderTable below).  A detector pattern    *)
(* the table does not reach is undecodable and counts as a failure.  This is the   *)
(* honest built-in; matching decoders (PyMatching) plug in at exactly this point,  *)
(* reading the detector model and returning the same thing.                       *)
(*                                                                              *)
(* This is a different kind of decoder from the book's, not a variant of it.       *)
(* Gottesman's FTEC (QECC book sec. 12.2.3) uses the repetitions only as a         *)
(* certificate: find the last run of t+1 agreeing syndromes, conclude that one of  *)
(* them was taken with no faults, discard everything else, and look that single    *)
(* (n-k)-bit syndrome up in a table.  Correctness comes from an existence           *)
(* argument.  What happens here instead is an optimisation over the whole           *)
(* spacetime history: nothing is discarded, all rounds are used jointly, and the    *)
(* answer is the most probable flip among the lightest fault configurations        *)
(* consistent with every detector.                                                 *)
(* That is the strategy sec. 12.2.2 raises and then sets aside as hard to analyse   *)
(* in general, so it inherits none of that section's guarantees -- what is exact     *)
(* here is the error rate of a stated protocol, not a fault-tolerance proof.        *)
(* ============================================================================ *)

$QECExactDetectorLimit = 2^24;

$QECDecoderSubsetLimit = 2 * 10^6;

QECLogicalErrorRate::detbig = "The detector model has `1` detectors and `2` observables, so an exact sum or a maximum-likelihood table needs a state space of `3`, past $QECExactDetectorLimit (`4`). Use fewer rounds, or sample with a decoder that needs no such table.";
QECLogicalErrorRate::subsets = "Stopping the decoder table at weight `1`: weight `2` would need `3` fault subsets, past $QECDecoderSubsetLimit (`4`).";
QECLogicalErrorRate::symbolicshots = "A sampled rate needs numeric noise rates.";
QECLogicalErrorRate::decoder = "`1` is not a decoder; the choices are `2`.";
QECLogicalErrorRate::refrate = "A decoder cannot be chosen at the reference `1`; give a physical error rate above 0 and at most 1, or rules that make every rate of the noise a probability.";
QECLogicalErrorRate::decoderref = "A reference rate `1` fixes the decoder of noise written in a symbolic rate; this noise has numeric rates, so its decoder is already fixed at them.";
QECLogicalErrorRate::allrejected = "Every one of the `1` shots was rejected by a herald, so there is no accepted sample to take a rate from. Raise the shot count or lower the noise.";
QECLogicalErrorRate::noacceptance = "The heralds reject with certainty, so the accepted probability is zero and there is no conditional rate to report. \"Rate\" comes back Indeterminate; \"Acceptance\" and \"Failure\" are still exact.";


(* ---- packing a detector model into integers ---- *)

(* Detector and observable patterns are bit vectors that are only ever XORed and
   compared, so they are carried as integers: one BitXor replaces a vector Mod. *)

demRowKeys[a_Association] := qecMemoKey[demRowKeys[a]] = {
    bitRowsToIntegers[a["DetectorMatrix"]],
    bitRowsToIntegers[a["ObservableMatrix"]],
    bitRowsToIntegers[Lookup[a, "HeraldMatrix", ConstantArray[{}, Length[a["Probabilities"]]]]]
}

(* Mechanisms that belong to the same physical location are alternatives, not
   independent coins: at most one of the three Paulis of a depolarizing channel
   happens.  The location label already carries that grouping. *)
demGroups[a_Association] := qecMemoKey[demGroups[a]] = Values @ GroupBy[
    Range[Length[a["Probabilities"]]],
    a["Locations"][[#]] &
]


(* ---- the decoder ---- *)

(* Detector pattern -> the observable flip the decoder applies.  Built once per
   (model, reach).

   THE RULE IS THE MOST PROBABLE FLIP AMONG THE LIGHTEST EXPLANATIONS.  For each
   pattern take the smallest number w of faults that can produce it; among the
   w-fault sets that do, add the probabilities of the sets that flip the same
   observables, and answer with the flip that carries the most probability.  At
   small noise that is maximum likelihood order by order: a pattern one fault
   explains is answered by single faults alone, since any pair is a factor p
   rarer, and a pattern only pairs explain is answered by the flip the pairs
   favour together, not by whichever pair happens to be listed first.

   A fault SET has its faults at distinct locations.  The rows of one location are
   the mutually exclusive outcomes of one channel (the 15 Paulis after a CNOT), so
   two of them never happen together and a pair of them is no explanation at all.
   A set's probability is the product of its rows' probabilities, read at the
   model's rates when they are numbers and at $QECDecoderProbeRate when they are
   symbols, the same point the maximum-likelihood decoders choose at; exact
   rationals throughout, so equal weights compare as equal.  An exact tie goes to
   the smallest observable key.  Nothing in the rule refers to the order of the
   rows, so the table is the same however the faults are listed.

   The table covers exactly the patterns some set of at most `reach` faults
   produces; any other pattern is undecodable and the rate counts it as a failure.

   ONLY FAULT SETS THAT ARE ACCEPTED ARE EXPLANATIONS.  The decoder only ever runs on a
   shot in which no herald fired, so a set of faults explains a detector pattern only when
   the heralds its faults trip cancel, bit by bit mod 2.  One fault that trips a
   verification check is therefore no explanation, but two that trip the same checks are:
   the run is accepted and the decoder has to answer it.  Faults of probability zero are
   left out first. *)
demDecoderTable[a_Association, _Integer] /; ! referenceResolvedQ[a] := decoderReference[a]
demDecoderTable[a_Association, reach_Integer] := With[{stop = demAffordableWeight[a, reach]},
    If[ stop < reach,
        Message[QECLogicalErrorRate::subsets, stop, stop + 1, demSubsetCount[a, stop + 1], $QECDecoderSubsetLimit]
    ];
    demTableUpTo[a, stop]
]

(* The largest weight up to reach whose fault sets fit under $QECDecoderSubsetLimit. *)
demAffordableWeight[a_Association, reach_Integer] :=
    LengthWhile[Range[reach], demSubsetCount[a, #] <= $QECDecoderSubsetLimit &]

(* How many sets of w faults the table goes through.  Two faults trip heralds that cancel
   only when they trip the same ones, so pairs are formed among those. *)
demSubsetCount[a_Association, 2] := Total[Binomial[Values[Counts[demRowKeys[a][[3, demDecoderRows[a]]]]], 2]]
demSubsetCount[a_Association, w_Integer] := Binomial[Length[demDecoderRows[a]], w]

(* The rows a decoder may draw its fault sets from: every fault that can happen. *)
demDecoderRows[a_Association] := Pick[Range[Length[a["Probabilities"]]], zeroRateQ /@ a["Probabilities"], False]

(* The table over sets of at most w faults, cached under the weight it really
   reaches, so a table the subset limit cut short is never handed out later as the
   deeper one, and under the reference point its weights were read at.  Lightest
   first wins: the weight-w answers are joined after the heavier ones, and the empty
   association keeps the join well formed at w = 0. *)
demTableUpTo[a_Association, w_Integer] := demTableUpTo[a, w, demProbeRules[a]]

demTableUpTo[a_Association, w_Integer, rules_List] := qecMemoKey[demTableUpTo[a, w, rules]] = With[
    {keys = demRowKeys[a], rows = demDecoderRows[a]},
    KeySort @ Join[
        Join @@ Prepend[
            Reverse[
                demWeightTable[keys[[1, rows]], keys[[2, rows]], keys[[3, rows]], a["Locations"][[rows]], demDecoderWeights[a, rules][[rows]], #] & /@ Range[w]
            ],
            <||>
        ],
        <|0 -> 0|>
    ]
]

(* The rows' probabilities as exact numbers to weigh fault sets with, read at the
   reference point: where the largest physical error rate is $QECDecoderProbeRate,
   as for the likelihood and matching decoders, so that rewriting a symbol (p as
   q/100) leaves the decoder unchanged.  Exact rationals stay as they are; any other
   value, an algebraic number from inverting a nonlinear rate or a machine real, is
   read as the exact rational of its 40-digit value. *)
demDecoderWeights[a_Association, rules_List] := exactWeight /@ (a["Probabilities"] /. rules)

exactWeight[x : (_Integer | _Rational)] := x
exactWeight[x_ ? NumericQ] := Rationalize[N[x, 40], 0]

(* Pattern -> most probable flip over the sets of exactly w faults at distinct
   locations whose heralds h cancel. *)
demWeightTable[d_List, o_List, h_List, locations_List, weights_List, w_Integer] := With[
    (* one list of row indices per position in the set *)
    {cols = Transpose[Select[Subsets[Range[Length[d]], {w}], BitXor @@ h[[#]] === 0 && DuplicateFreeQ[locations[[#]]] &]]},
    If[ cols === {},
        <||>,
        GroupBy[
            Transpose[{
                BitXor @@ (d[[#]] & /@ cols),
                BitXor @@ (o[[#]] & /@ cols),
                Times @@ (weights[[#]] & /@ cols)
            }],
            First -> Rest,
            mostProbableFlip
        ]
    ]
]

(* Pairs are about n^2/2 sets, so they are built and keyed as whole integer vectors:
   index columns by arithmetic, one integer key per pair (pattern shifted above the
   flip), exact weights scaled to integers so the per-key sums stay integer.  A
   positive common scale keeps both the order of the masses and their ties. *)
demWeightTable[d_List, o_List, h_List, locations_List, weights : {(_Integer | _Rational) ..}, 2] := Module[
    {ids, ii, jj, keep, shift, keys, scaled, pairMass, mass, groups},
    ids = Lookup[PositionIndex[DeleteDuplicates[locations]][[All, 1]], locations];
    (* the pairs within each set of rows that trip the same heralds *)
    {ii, jj} = Join @@@ Transpose[Function[rows, With[{n = Length[rows]}, {
        rows[[Flatten[ConstantArray[#, n - #] & /@ Range[n - 1]]]],
        rows[[Flatten[Range[# + 1, n] & /@ Range[n - 1]]]]
    }]] /@ Values[PositionIndex[h]]];
    keep = Unitize[ids[[ii]] - ids[[jj]]];
    {ii, jj} = {Pick[ii, keep, 1], Pick[jj, keep, 1]};
    If[ ii === {}, Return[<||>, Module]];
    shift = Max[1, BitLength[Max[o]]];
    keys = BitShiftLeft[BitXor[d[[ii]], d[[jj]]], shift] + BitXor[o[[ii]], o[[jj]]];
    scaled = weights LCM @@ Denominator[weights];
    pairMass = scaled[[ii]] scaled[[jj]];
    groups = PositionIndex[keys];
    mass = Total[pairMass[[#]]] & /@ Values[groups];
    GroupBy[
        Transpose[{BitShiftRight[Keys[groups], shift], BitAnd[Keys[groups], 2^shift - 1], mass}],
        First -> Rest,
        mostProbableFlip
    ]
]

(* {{flip, probability}, ...} -> the flip with the most total probability, the
   smallest on a tie. *)
mostProbableFlip[sets_List] := With[{mass = GroupBy[sets, First -> Last, Total]},
    Min[MaximalBy[Keys[mass], mass]]
]


(* ---- sampled ---- *)

(* One draw per location, all shots at once: the group's own probabilities plus the
   leftover mass for "nothing happened".  Mechanisms dropped from the model because
   they had no effect are simply part of that leftover, which is why the weights
   still add up. *)
(* One draw per location, all shots at once.  When the circuit has heralds the shots
   they trip are DISCARDED, and the answer becomes conditional -- so it comes back as
   an association carrying its own acceptance rather than as a bare number that could
   be mistaken for an unconditional probability. *)
demSampledFailure[a_Association, count_Integer, reach_Integer, dec_ : Automatic] := With[
    {table = If[dec === Automatic, demDecoderTable[a, reach], dec]},
    If[FailureQ[table], table, demSampledWith[a, count, table]]
]

demSampledWith[a_Association, count_Integer, table_] := With[
    {keys = Prepend[#, 0] & /@ demRowKeys[a]},
    (* {detectors, observables, heralds} of every shot: one draw per location, each
       draw's effect read off its row (row 0 is "nothing happened"), XORed over the
       locations *)
    {shots = Fold[
        BitXor,
        ConstantArray[0, {3, count}],
        Function[rows,
            keys[[All, RandomChoice[
                Append[a["Probabilities"][[rows]], 1 - Total[a["Probabilities"][[rows]]]] -> Append[rows, 0],
                count
            ] + 1]]
        ] /@ demGroups[a]
    ]},
    (* A pattern the table does not reach is undecodable, hence a failure; -1 is
       never a real observable key, so those shots count as one. *)
    {wrong = Unitize[Lookup[decoderLookup[table, shots[[1]]], shots[[1]], -1] - shots[[2]]]},
    sampledRate[wrong, shots[[3]], count, Lookup[a, "Heralds", 0]]
]

(* Without heralds every shot counts.  With them, the shots they trip are discarded and
   the rate is conditional on acceptance. *)
sampledRate[wrong_List, _, count_Integer, 0] := N[Total[wrong] / count]
sampledRate[wrong_List, heralds_List, count_Integer, _] := acceptedReport[Pick[wrong, heralds, 0], count]

acceptedReport[{}, count_Integer] := (
    Message[QECLogicalErrorRate::allrejected, count];
    <|"Rate" -> Indeterminate, "Acceptance" -> 0., "Accepted" -> 0, "Shots" -> count|>
)
acceptedReport[accepted_List, count_Integer] := <|
    "Rate" -> N[Total[accepted] / Length[accepted]],
    "Acceptance" -> N[Length[accepted] / count],
    "Accepted" -> Length[accepted],
    "Shots" -> count
|>


(* ---- exact ---- *)

(* Heralds join the state space, because conditioning needs the JOINT distribution:
   P(fail | accepted) = P(fail and accepted) / P(accepted), and both numerator and
   denominator are slices of the same fold.  That makes the space 2^(det+obs+heralds),
   so $QECExactDetectorLimit bites sooner on a post-selected circuit -- which is
   honest, since post-selection is exactly where sampling is the better route. *)
(* The exact failure probability, through the Walsh-Hadamard transform (Transform.wl):
   the same number the fold below gives, at a fraction of the cost and for state
   spaces up to $QECExactDetectorLimit = 2^24 rather than 2^16.  The fold is kept as
   the reference the transform is tested against, and as the fallback for the rare
   model whose rates are too varied to group. *)
demExactFailure[a_Association, reach_Integer, dec_ : Automatic] := With[
    {nd = a["Detectors"], no = a["Observables"], nh = Lookup[a, "Heralds", 0]},
    If[ 2^(nd + no + nh) > $QECExactDetectorLimit,
        qecMessageFailure[QECLogicalErrorRate::detbig, nd, no + nh, 2^(nd + no + nh), $QECExactDetectorLimit],
        Replace[If[dec === Automatic, demDecoderTable[a, reach], dec], table : Except[_ ? FailureQ] :> Replace[
            demTransformFailure[a, table],
            {_ ? FailureQ :> demExactFailureFold[a, reach, dec], r_List :> conditionalReport[r, nh]}
        ]]
    ]
]

(* The failure, or with heralds {failure, acceptance} and the rate conditional on it.
   Acceptance can be exactly zero -- a herald that fires with certainty -- and then
   there is no conditional rate to report.  The guard has to come before the division
   and not after it, because the Association is built eagerly: without it, asking for
   "Acceptance" alone still evaluates "Rate" and emits Power::infy.  Reported rather
   than silent, to match the sampled route's ::allrejected. *)
conditionalReport[{num_}, 0] := num
conditionalReport[{num_, den_}, _] /; TrueQ[PossibleZeroQ[den]] := (
    Message[QECLogicalErrorRate::noacceptance];
    <|"Rate" -> Indeterminate, "Acceptance" -> den, "Failure" -> num|>
)
conditionalReport[{num_, den_}, _] := <|
    "Rate" -> Together[num / den],
    "Acceptance" -> den,
    "Failure" -> num
|>

(* The fold: the distribution itself, one location at a time. *)
demExactFailureFold[a_Association, reach_Integer, dec_ : Automatic] := With[
    {nd = a["Detectors"], no = a["Observables"], nh = Lookup[a, "Heralds", 0]},
    If[ 2^(nd + no + nh) > $QECExactDetectorLimit,
        qecMessageFailure[QECLogicalErrorRate::detbig, nd, no + nh, 2^(nd + no + nh), $QECExactDetectorLimit],
        foldFailure[a, reach, dec, no, nh, 2^(nd + no + nh)]
    ]
]

foldFailure[a_Association, reach_Integer, dec_, no_Integer, nh_Integer, dim_Integer] := With[
    {keys = demRowKeys[a], idx = Range[0, dim - 1]},
    {sigs = BitShiftLeft[keys[[1]], no + nh] + BitShiftLeft[keys[[2]], nh] + keys[[3]]},
    (* the distribution over every state, one location at a time *)
    {dist = Fold[
        Function[{d, rows},
            Expand[
                d (1 - Total[a["Probabilities"][[rows]]]) +
                Sum[a["Probabilities"][[r]] d[[BitXor[idx, sigs[[r]]] + 1]], {r, rows}]
            ]
        ],
        UnitVector[dim, 1],
        demGroups[a]
     ],
     table = If[ dec === Automatic,
        demDecoderTable[a, reach],
        decoderLookup[dec, DeleteDuplicates[BitShiftRight[idx, no + nh]]]
     ]},
    (* 1 on the states the decoder gets wrong, and 1 on the states that survive
       post-selection.  With no heralds every state is accepted and this reduces to
       what it was before. *)
    {wrong = Unitize[Lookup[table, BitShiftRight[idx, no + nh], -1] - BitAnd[BitShiftRight[idx, nh], 2^no - 1]],
     accept = 1 - Unitize[BitAnd[idx, 2^nh - 1]]},
    conditionalReport[foldTotals[wrong, accept, dist, nh], nh]
]

foldTotals[wrong_, _, dist_, 0] := {Expand[wrong . dist]}
foldTotals[wrong_, accept_, dist_, _] := {Expand[(wrong accept) . dist], Expand[accept . dist]}


(* ---- any decoder as a table ---- *)

(* What dem["LogicalErrorRate", dec] scores: a table, a detector-model or matching
   QECDecoder, or a decoder name as the rate's "Decoder" option takes it. *)
(* A table is read in either spelling: a detector pattern as its 0/1 list or as the
   integer of those bits (most significant first), an observable flip likewise. *)
demTableFor[a_Association, t_Association] := With[
    {nd = a["Detectors"], no = a["Observables"], rules = DeleteCases[Normal[t], _ -> _Missing]},
    If[ AllTrue[rules, demPatternQ[First[#], nd] && demPatternQ[Last[#], no] &],
        Association[(demPatternKey[First[#]] -> demPatternKey[Last[#]]) & /@ rules],
        qecMessageFailure[QECDetectorModel::table, nd, no]
    ]
]
demTableFor[a_Association, QECDecoder[d_Association]] /; d["Method"] === "DetectorModel" := If[
    demSameShapeQ[d["Model"], a],
    demDecoderTable[d["Model"], d["Reach"]],
    qecMessageFailure[QECDetectorModel::othermodel]
]
(* a model read from a circuit has no code, so its minimum-weight table covers single faults *)
demTableFor[a_Association, spec_] := Replace[demDecoderFor[a, spec],
    Automatic :> demDecoderTable[a, demReach[a]]]

demPatternQ[k_Integer, bits_Integer] := 0 <= k < 2^bits
demPatternQ[v_List, bits_Integer] := Length[v] === bits && VectorQ[v, MatchQ[0 | 1]]
demPatternQ[_, _] := False

demPatternKey[k_Integer] := k
demPatternKey[v_List] := FromDigits[v, 2]


(* ---- the entry point for the two noisy levels ---- *)

demRate[a_Association, noise_Association, rounds_Integer, count_, reach_Integer] :=
    demRate[a, noise, rounds, count, reach, "BareAncilla"]

demRate[a_Association, noise_Association, rounds_Integer, count_, reach_Integer,
    mode_String] := demRate[a, noise, rounds, count, reach, mode, Automatic]

(* The decoder at the two noisy levels: the detector model's own table
   unless matching is asked for, by name or by a matching QECDecoder. *)
demRate[a_Association, noise_Association, rounds_Integer, count_, reach_Integer,
    mode_String, spec_] := demRate[a, noise, rounds, count, reach, mode, spec, All]

demRate[a_Association, noise_Association, rounds_Integer, count_, reach_Integer,
    mode_String, spec_, basis_] := Replace[
    demRestrictBasis[codeDetectorModel[a, noise, rounds, mode], basis],
    dem_Association :> Replace[
        demDecoderFor[dem, spec],
        dec : Except[_ ? FailureQ] :> Which[
            count === None, demExactFailure[dem, reach, dec],
            noiseSymbolicQ[noise], qecMessageFailure[QECLogicalErrorRate::symbolicshots],
            True, demSampledFailure[dem, count, reach, dec]
        ]
    ]
]

(* The sampled report for a model already built.  A sweep over the noise rate --
   QECThreshold's -- builds the model once with the rate symbolic and substitutes
   each value into it, since the fault list and the detectors do not depend on the
   rate; building it again at every point is what the sweep would otherwise spend
   nearly all its time on.  The report has the shape of QECLogicalErrorRate[..., All]
   whether or not anything was post-selected. *)
demSampledReport[_Association, _Integer, _, reachSpec_] /; ! reachValidQ[reachSpec] := reachFailure[reachSpec]
demSampledReport[dem_Association, count_Integer, spec_, reachSpec_] := Replace[
    demDecoderFor[dem, spec],
    dec : Except[_ ? FailureQ] :> shotsReport[
        demSampledFailure[dem, count,
            If[matchingSpecQ[spec] || maximumLikelihoodSpecQ[spec], 1, decoderReachFor[dem["Code"], reachSpec]], dec],
        count
    ]
]

shotsReport[r_Association, _] := r
shotsReport[r_, count_Integer] := <|"Rate" -> r, "Acceptance" -> 1., "Accepted" -> count, "Shots" -> count|>

demDecoderFor[dem_Association, "Matching"] := Replace[demMatching[dem], m_Association :> matchingLookup[m]]

(* A decoder object built from a detector model is a fixed rule, not a recipe: it
   decodes with the model it was built from, at that model's rates, and scores any
   experiment of the same shape -- same code, rounds, extraction, basis and
   detectors -- whatever its rates.  For a circuit read from Stim the experiment is its
   operations and the records its detectors and observables compare, in order: two
   circuits with the same number of detectors can still mean different things by the
   first one.  A model that says neither what code nor what circuit it came from is
   matched by its responses.  An experiment of another shape is refused, and
   a decoder built for code-capacity noise has no detector patterns to read. *)
demSameShapeQ[m1_Association, m2_Association] := AllTrue[
    Join[
        {"Code", "Rounds", "Extraction", "Basis", "Checks", "Detectors", "Observables", "Heralds", "Experiment"},
        If[KeyExistsQ[m1, "Code"] || KeyExistsQ[m1, "Experiment"], {}, {"DetectorMatrix", "ObservableMatrix"}]
    ],
    Lookup[m1, #, None] === Lookup[m2, #, None] &
]

demDecoderFor[dem_Association, QECDecoder[d_Association]] /; ! KeyExistsQ[d, "Model"] && MemberQ[{"Matching", "MaximumLikelihood"}, d["Method"]] :=
    qecMessageFailure[QECDecoder::level]
demDecoderFor[dem_Association, QECDecoder[d_Association]] /; KeyExistsQ[d, "Model"] && ! demSameShapeQ[d["Model"], dem] :=
    qecMessageFailure[QECDetectorModel::othermodel]
demDecoderFor[dem_Association, QECDecoder[d_Association]] /; d["Method"] === "Matching" :=
    Replace[demMatching[d["Model"]], m_Association :> matchingLookup[m]]
demDecoderFor[dem_Association, QECDecoder[d_Association]] /; d["Method"] === "MaximumLikelihood" :=
    demMaximumLikelihoodTable[d["Model"], Automatic]
(* Maximum likelihood over the whole detector history, from the exact distribution
   (Transform.wl): at the model's own rates, at $QECDecoderProbeRate when they are
   symbolic, or at a reference point given as {"MaximumLikelihood", p0} or
   {"MaximumLikelihood", rules}. *)
maximumLikelihoodSpecQ["MaximumLikelihood" | {"MaximumLikelihood", _}] := True
maximumLikelihoodSpecQ[_] := False

demDecoderFor[dem_Association, "MaximumLikelihood"] := demMaximumLikelihoodTable[dem, Automatic]
demDecoderFor[dem_Association, {"MaximumLikelihood", ref_}] := demMaximumLikelihoodTable[dem, ref]
(* a model read from a circuit has maximum likelihood as its own decoder *)
demDecoderFor[dem_Association ? demCodeFreeQ, Automatic] := demMaximumLikelihoodTable[dem, Automatic]
demDecoderFor[_, Automatic | "MinimumWeight"] := Automatic
(* a detector-model decoder carries its own reach, and the rate honours it *)
demDecoderFor[dem_Association, dec : QECDecoder[d_Association]] /; d["Method"] === "DetectorModel" := demTableFor[dem, dec]
demDecoderFor[dem_Association, QECDecoder[d_Association]] /; d["Method"] === "MinimumWeight" && ! TrueQ[QECCode[d["Code"]] == QECCode[dem["Code"]]] :=
    qecMessageFailure[QECDecoder::othercode]
(* a lookup decoder is rebuilt on the faults of this model, with its own reach *)
demDecoderFor[dem_Association, QECDecoder[d_Association]] /; d["Method"] === "MinimumWeight" := demDecoderTable[dem, d["Reach"]]
demDecoderFor[_, spec_] := (
    qecMessageFailure[QECLogicalErrorRate::decoder, spec,
        "Automatic, \"MinimumWeight\", \"Matching\", \"MaximumLikelihood\", {\"MaximumLikelihood\", p0}"]
)
