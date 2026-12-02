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

QECLogicalErrorRate::detbig = "The detector model has `1` detectors and `2` observables, so an exact sum needs a state space of `3`, past $QECExactDetectorLimit (`4`). Give a shot count to sample instead, or use fewer rounds.";
QECLogicalErrorRate::subsets = "Stopping the decoder table at weight `1`: weight `2` would need `3` fault subsets, past $QECDecoderSubsetLimit (`4`).";
QECLogicalErrorRate::symbolicshots = "A sampled rate needs numeric noise rates.";
QECLogicalErrorRate::decoder = "`1` is not a decoder for a detector model; the choices are `2`.";
QECLogicalErrorRate::allrejected = "Every one of the `1` shots was rejected by a herald, so there is no accepted sample to take a rate from. Raise the shot count or lower the noise.";
QECLogicalErrorRate::noacceptance = "The heralds reject with certainty, so the accepted probability is zero and there is no conditional rate to report. \"Rate\" comes back Indeterminate; \"Acceptance\" and \"Failure\" are still exact.";


(* ---- packing a detector model into integers ---- *)

(* Detector and observable patterns are bit vectors that are only ever XORed and
   compared, so they are carried as integers: one BitXor replaces a vector Mod. *)
bitsToInteger[bits_List] := If[bits === {}, 0, FromDigits[bits, 2]]

demRowKeys[a_Association] := qecMemoKey[demRowKeys[a]] = {
    bitsToInteger /@ a["DetectorMatrix"],
    bitsToInteger /@ a["ObservableMatrix"],
    bitsToInteger /@ Lookup[a, "HeraldMatrix", ConstantArray[{}, Length[a["Probabilities"]]]]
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

   ROWS THAT A HERALD REJECTS ARE NOT IN THE HYPOTHESIS SPACE.  The decoder only
   ever runs on a shot that was ACCEPTED, and a fault that trips a verification
   check cannot have happened in an accepted shot.  Offering it as an explanation
   lets it claim a detector pattern on behalf of a fault the experiment already
   threw away, and the decoder returns the wrong logical class; that is what held
   the verified-cat exponent at 1.73 instead of 1.965.  This is the decoder-side
   twin of the filter QECPauliMeasurement applies when it reports its residual data
   weight: both statements are conditional on acceptance. *)
demDecoderTable[a_Association, reach_Integer] := With[
    {rows = demDecoderRows[a]},
    With[{stop = demAffordableWeight[a, reach]},
        If[ stop < reach,
            Message[QECLogicalErrorRate::subsets, stop, stop + 1, Binomial[Length[rows], stop + 1], $QECDecoderSubsetLimit]
        ];
        demTableUpTo[a, stop]
    ]
]

(* The largest weight up to reach whose fault sets fit under $QECDecoderSubsetLimit. *)
demAffordableWeight[a_Association, reach_Integer] := With[{nf = Length[demDecoderRows[a]]},
    LengthWhile[Range[reach], Binomial[nf, #] <= $QECDecoderSubsetLimit &]
]

(* The rows a decoder may offer as explanations: all of them, or the ones no herald
   rejects. *)
demDecoderRows[a_Association] := With[{h = demRowKeys[a][[3]]},
    If[Lookup[a, "Heralds", 0] === 0, Range[Length[h]], Pick[Range[Length[h]], h, 0]]
]

(* The table over sets of at most w faults, cached under the weight it really
   reaches, so a table the subset limit cut short is never handed out later as the
   deeper one.  Lightest first wins: the weight-w answers are joined after the
   heavier ones, and the empty association keeps the join well formed at w = 0. *)
demTableUpTo[a_Association, w_Integer] := qecMemoKey[demTableUpTo[a, w]] = With[
    {keys = demRowKeys[a], rows = demDecoderRows[a]},
    KeySort @ Join[
        Join @@ Prepend[
            Reverse[
                demWeightTable[keys[[1, rows]], keys[[2, rows]], a["Locations"][[rows]], demDecoderWeights[a][[rows]], #] & /@ Range[w]
            ],
            <||>
        ],
        <|0 -> 0|>
    ]
]

(* The rows' probabilities as exact numbers to weigh fault sets with. *)
demDecoderWeights[a_Association] := With[
    {p = a["Probabilities"]},
    Rationalize[
        p /. Thread[Variables[p] -> $QECDecoderProbeRate],
        0
    ]
]

(* Pattern -> most probable flip over the sets of exactly w faults at distinct
   locations. *)
demWeightTable[d_List, o_List, locations_List, weights_List, w_Integer] := With[
    (* one list of row indices per position in the set *)
    {cols = Transpose[Select[Subsets[Range[Length[d]], {w}], DuplicateFreeQ[locations[[#]]] &]]},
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
demWeightTable[d_List, o_List, locations_List, weights : {(_Integer | _Rational) ..}, 2] := Module[
    {n = Length[d], ids, ii, jj, keep, shift, keys, scaled, pairMass, mass, groups},
    ids = Lookup[PositionIndex[DeleteDuplicates[locations]][[All, 1]], locations];
    ii = Flatten[ConstantArray[#, n - #] & /@ Range[n - 1]];
    jj = Flatten[Range[# + 1, n] & /@ Range[n - 1]];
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
demSampledFailure[a_Association, count_Integer, reach_Integer, dec_ : Automatic] := Module[
    {d, o, h, groups, table, dKeys, oKeys, hKeys,
     detectors, observables, heralds, predicted, wrong, accepted, nAcc},

    {d, o, h} = demRowKeys[a];
    groups = demGroups[a];
    table = If[dec === Automatic, demDecoderTable[a, reach], dec];

    (* index 0 means no fault, so the key lists are padded at the front *)
    dKeys = Prepend[d, 0];
    oKeys = Prepend[o, 0];
    hKeys = Prepend[h, 0];

    {detectors, observables, heralds} = Transpose @ Map[
        Function[rows,
            With[{draw = RandomChoice[
                    Append[a["Probabilities"][[rows]], 1 - Total[a["Probabilities"][[rows]]]] ->
                        Append[rows, 0],
                    count]},
                {dKeys[[draw + 1]], oKeys[[draw + 1]], hKeys[[draw + 1]]}
            ]
        ],
        groups
    ];

    detectors = Fold[BitXor, ConstantArray[0, count], detectors];
    observables = Fold[BitXor, ConstantArray[0, count], observables];
    heralds = Fold[BitXor, ConstantArray[0, count], heralds];

    (* A pattern the table does not reach is undecodable, hence a failure; -1 is
       never a real observable key, so those shots count as one. *)
    predicted = Lookup[decoderLookup[table, detectors], detectors, -1];
    wrong = MapThread[Boole[#1 =!= #2] &, {predicted, observables}];

    If[ Lookup[a, "Heralds", 0] === 0,
        Return[N[Total[wrong] / count]]
    ];

    accepted = Flatten[Position[heralds, 0]];
    nAcc = Length[accepted];
    If[ nAcc === 0,
        Message[QECLogicalErrorRate::allrejected, count];
        Return[<|"Rate" -> Indeterminate, "Acceptance" -> 0., "Accepted" -> 0, "Shots" -> count|>]
    ];
    <|
        "Rate" -> N[Total[wrong[[accepted]]] / nAcc],
        "Acceptance" -> N[nAcc / count],
        "Accepted" -> nAcc,
        "Shots" -> count
    |>
]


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
demExactFailure[a_Association, reach_Integer, dec_ : Automatic] := Module[
    {nd, no, nh, dim, table, r, num, den},

    nd = a["Detectors"];
    no = a["Observables"];
    nh = Lookup[a, "Heralds", 0];
    dim = 2^(nd + no + nh);

    If[ dim > $QECExactDetectorLimit,
        Return[qecMessageFailure[QECLogicalErrorRate::detbig, nd, no + nh, dim, $QECExactDetectorLimit]]
    ];

    table = If[dec === Automatic, demDecoderTable[a, reach], dec];
    r = demTransformFailure[a, table];
    If[FailureQ[r], Return[demExactFailureFold[a, reach, dec]]];

    If[ nh === 0, Return[First[r]] ];

    {num, den} = r;
    If[ TrueQ[PossibleZeroQ[den]],
        Message[QECLogicalErrorRate::noacceptance];
        Return[<|"Rate" -> Indeterminate, "Acceptance" -> den, "Failure" -> num|>]
    ];
    <|
        "Rate" -> Simplify[num / den],
        "Acceptance" -> den,
        "Failure" -> num
    |>
]

(* The fold: the distribution itself, one location at a time. *)
demExactFailureFold[a_Association, reach_Integer, dec_ : Automatic] := Module[
    {d, o, h, no, nd, nh, dim, sigs, groups, dist, idx, table, wrong, accept, num, den},

    nd = a["Detectors"];
    no = a["Observables"];
    nh = Lookup[a, "Heralds", 0];
    dim = 2^(nd + no + nh);

    If[ dim > $QECExactDetectorLimit,
        Return[qecMessageFailure[QECLogicalErrorRate::detbig, nd, no + nh, dim, $QECExactDetectorLimit]]
    ];

    {d, o, h} = demRowKeys[a];
    sigs = BitShiftLeft[d, no + nh] + BitShiftLeft[o, nh] + h;
    groups = demGroups[a];
    idx = Range[0, dim - 1];

    dist = ConstantArray[0, dim];
    dist[[1]] = 1;

    Do[
        dist = Expand[
            dist (1 - Total[a["Probabilities"][[rows]]]) +
            Sum[a["Probabilities"][[r]] dist[[BitXor[idx, sigs[[r]]] + 1]], {r, rows}]
        ],
        {rows, groups}
    ];

    table = If[ dec === Automatic,
        demDecoderTable[a, reach],
        decoderLookup[dec, DeleteDuplicates[BitShiftRight[idx, no + nh]]]
    ];

    (* 1 on the states the decoder gets wrong, and 1 on the states that survive
       post-selection.  With no heralds every state is accepted and this reduces to
       what it was before. *)
    wrong = Table[
        Boole[
            Lookup[table, Key[BitShiftRight[s, no + nh]], -1] =!=
                BitAnd[BitShiftRight[s, nh], 2^no - 1]
        ],
        {s, idx}
    ];
    accept = Table[Boole[BitAnd[s, 2^nh - 1] === 0], {s, idx}];

    If[ nh === 0, Return[Simplify[wrong . dist]] ];

    num = Simplify[(wrong accept) . dist];
    den = Simplify[accept . dist];

    (* Acceptance can be exactly zero -- a herald that fires with certainty -- and then
       there is no conditional rate to report.  The guard has to come before the division
       and not after it, because the Association is built eagerly: without it, asking for
       "Acceptance" alone still evaluates "Rate" and emits Power::infy.  Reported rather
       than silent, to match the sampled route's ::allrejected. *)
    If[ TrueQ[PossibleZeroQ[den]],
        Message[QECLogicalErrorRate::noacceptance];
        Return[<|"Rate" -> Indeterminate, "Acceptance" -> den, "Failure" -> num|>]
    ];

    <|
        "Rate" -> Simplify[num / den],
        "Acceptance" -> den,
        "Failure" -> num
    |>
]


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
    d["Model"] === a,
    demDecoderTable[a, d["Reach"]],
    qecMessageFailure[QECDetectorModel::othermodel]
]
demTableFor[a_Association, spec_] := Replace[demDecoderFor[a, spec], Automatic :> demDecoderTable[a, decoderReachFor[a["Code"], Automatic]]]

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
    mode_String, spec_, basis_] := Module[{dem, dec},
    dem = demRestrictBasis[codeDetectorModel[a, noise, rounds, mode], basis];
    If[ FailureQ[dem], Return[dem]];
    dec = demDecoderFor[dem, spec];
    If[ FailureQ[dec], Return[dec]];
    If[ count === None,
        demExactFailure[dem, reach, dec],
        If[ noiseSymbolicQ[noise],
            qecMessageFailure[QECLogicalErrorRate::symbolicshots],
            demSampledFailure[dem, count, reach, dec]
        ]
    ]
]

(* The sampled report for a model already built.  A sweep over the noise rate --
   QECThreshold's -- builds the model once with the rate symbolic and substitutes
   each value into it, since the fault list and the detectors do not depend on the
   rate; building it again at every point is what the sweep would otherwise spend
   nearly all its time on.  The report has the shape of QECLogicalErrorRate[..., All]
   whether or not anything was post-selected. *)
demSampledReport[dem_Association, count_Integer, spec_, reachSpec_] := Module[{dec, reach, r},
    dec = demDecoderFor[dem, spec];
    If[FailureQ[dec], Return[dec]];
    reach = If[matchingSpecQ[spec] || maximumLikelihoodSpecQ[spec], 1, decoderReachFor[dem["Code"], reachSpec]];
    r = demSampledFailure[dem, count, reach, dec];
    If[ AssociationQ[r], r, <|"Rate" -> r, "Acceptance" -> 1., "Accepted" -> count, "Shots" -> count|>]
]

demDecoderFor[dem_Association, "Matching"] := Replace[demMatching[dem], m_Association :> matchingLookup[m]]
demDecoderFor[dem_Association, QECDecoder[d_Association]] /; d["Method"] === "Matching" :=
    demDecoderFor[dem, "Matching"]
(* Maximum likelihood over the whole detector history, from the exact distribution
   (Transform.wl): at the model's own rates, at $QECDecoderProbeRate when they are
   symbolic, or at a reference point given as {"MaximumLikelihood", p0} or
   {"MaximumLikelihood", rules}. *)
maximumLikelihoodSpecQ["MaximumLikelihood" | {"MaximumLikelihood", _}] := True
maximumLikelihoodSpecQ[_] := False

demDecoderFor[dem_Association, "MaximumLikelihood"] := demMaximumLikelihoodTable[dem, Automatic]
demDecoderFor[dem_Association, {"MaximumLikelihood", ref_}] := demMaximumLikelihoodTable[dem, ref]
demDecoderFor[_, Automatic | "MinimumWeight"] := Automatic
(* a detector-model decoder carries its own reach, and the rate honours it *)
demDecoderFor[dem_Association, dec : QECDecoder[d_Association]] /; d["Method"] === "DetectorModel" := demTableFor[dem, dec]
demDecoderFor[_, QECDecoder[d_Association]] /; d["Method"] === "MinimumWeight" := Automatic
demDecoderFor[_, spec_] := (
    qecMessageFailure[QECLogicalErrorRate::decoder, spec,
        "Automatic, \"MinimumWeight\", \"Matching\", \"MaximumLikelihood\", {\"MaximumLikelihood\", p0}"]
)
