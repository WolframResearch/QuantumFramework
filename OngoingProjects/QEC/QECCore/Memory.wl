(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECExactDetectorLimit]

PackageScope[demRowKeys]
PackageScope[demGroups]
PackageScope[drawnRuns]
PackageScope[decisionAt]
PackageScope[failedRuns]
PackageScope[demSampledWith]
PackageScope[sampledRate]
PackageScope[demExactFailure]
PackageScope[demRate]
PackageScope[demRateOf]
PackageScope[decisionTable]
PackageScope[exactDecision]
PackageScope[conditionalReport]
PackageScope[demSampledReport]
PackageScope[demTableFor]
PackageScope[resultsRead]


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
(* The default decoder names the most probable logical flip given the whole        *)
(* detector history: from the table of all histories (Transform.wl) or, for the    *)
(* sampled runs of an experiment too large for it, run by run (Posterior.wl).      *)
(* Matching decoders plug in at the same point, reading the detector model and      *)
(* returning the same thing.  The lightest error is a rule for perfect checks       *)
(* only: with noisy ones it would ask for the fewest faults, which leaves every     *)
(* history that needs more of them without an answer.                               *)
(*                                                                              *)
(* This is a different kind of decoder from the book's, not a variant of it.       *)
(* Gottesman's FTEC (QECC book sec. 12.2.3) uses the repetitions only as a         *)
(* certificate: find the last run of t+1 agreeing syndromes, conclude that one of  *)
(* them was taken with no faults, discard everything else, and look that single    *)
(* (n-k)-bit syndrome up in a table.  Correctness comes from an existence           *)
(* argument.  What happens here instead is an optimisation over the whole           *)
(* spacetime history: nothing is discarded, and all rounds are used jointly.         *)
(* That is the strategy sec. 12.2.2 raises and then sets aside as hard to analyse   *)
(* in general, so it inherits none of that section's guarantees -- what is exact     *)
(* here is the error rate of a stated protocol, not a fault-tolerance proof.        *)
(* ============================================================================ *)

$QECExactDetectorLimit::usage = "$QECExactDetectorLimit is the most numbers that one table or matrix may have, among them the probabilities of all records and classes that an exact logical error rate with noisy checks sums over.";
$QECExactDetectorLimit = 2^24;

QECLogicalErrorRate::detbig = "The detector model has `1` detectors and `2` observables, so an exact rate, or a table of all decisions, needs `3` numbers, above $QECExactDetectorLimit = `4`. Give a number of samples as a third argument, use fewer rounds, or for one readout of a CSS code let the decision use fewer checks, \"Results\" -> \"ReadoutChecks\".";
QECLogicalErrorRate::lightest = "\"MinimumWeight\" undoes the lightest error that explains one syndrome, so it needs checks that are read without error. With noisy checks use the default, the most probable class given the results of all rounds, or \"Decoder\" -> \"Matching\".";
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


(* ---- sampled ---- *)

(* One draw per location, all shots at once: the group's own probabilities plus the
   leftover mass for "nothing happened".  Mechanisms dropped from the model because
   they had no effect are simply part of that leftover, which is why the weights
   still add up. *)
drawnRuns[a_Association, count_Integer] := With[
    (* {detectors, observables, heralds} of every shot: one draw per location, each
       draw's effect read off its row (row 0 is "nothing happened"), XORed over the
       locations *)
    {keys = Prepend[#, 0] & /@ demRowKeys[a]},
    Fold[
        BitXor,
        ConstantArray[0, {3, count}],
        Function[rows,
            keys[[All, RandomChoice[
                Append[a["Probabilities"][[rows]], 1 - Total[a["Probabilities"][[rows]]]] -> Append[rows, 0],
                count
            ] + 1]]
        ] /@ demGroups[a]
    ]
]

(* One cycle of perfect checks: the errors are drawn on the qubits and labelled, which is much
   faster for many qubits than drawing one location after the other. *)
drawnRuns[m_Association ? oneCycleQ, count_Integer] := With[
    {labels = codeErrorLabels[m["Code"], noiseSampleRows[m["Noise"], m["Code"]["Qubits"], count]],
     read = readoutColumns[m["Code"], Lookup[m, "Basis", All], Lookup[m, "Results", "AllChecks"]]},
    Append[bitRowsToIntegers[labels[[All, #]]] & /@ {First[read], m["Checks"] + Last[read]}, ConstantArray[0, count]]
]

(* What a decision answers to each of the results, -1 where it gives no answer.  A matching
   decoder decodes only the results that were drawn. *)
decisionAt[table_, results_List] := Lookup[decoderLookup[table, results], results, -1]

(* THE ONE COUNT OF FAILURES, 1 for a run that fails: the logical error left behind, d xor c,
   is not none.  No answer stays negative under xor, so it is a failure.  Where a run is
   several cycles, listed one after the other, the errors they leave add up, and one cycle
   without an answer fails the run. *)
failedRuns[d_List, classes_List, 1] := Unitize[BitXor[d, classes]]
failedRuns[d_List, classes_List, cycles_Integer] := With[{left = Transpose[Partition[BitXor[d, classes], cycles]]},
    Unitize[(BitXor @@ Ramp[left]) + Total[UnitStep[-1 - left]]]
]

(* When the circuit has heralds the shots they trip are DISCARDED, and the answer becomes
   conditional -- so it comes back as an association carrying its own acceptance rather than
   as a bare number that could be mistaken for an unconditional probability. *)
demSampledWith[a_Association, count_Integer, table_, cycles_Integer : 1] := With[
    {runs = drawnRuns[a, count cycles], nh = Lookup[a, "Heralds", 0]},
    {kept = If[nh === 0, runs, Pick[#, runs[[3]], 0] & /@ runs]},
    sampledRate[If[kept[[1]] === {}, {}, failedRuns[decisionAt[table, kept[[1]]], kept[[2]], cycles]], count, nh]
]

(* Without heralds every shot counts, and with them those that were kept: the rate is
   conditional on acceptance. *)
sampledRate[wrong_List, count_Integer, 0] := N[Total[wrong] / count]
sampledRate[wrong_List, count_Integer, _] := acceptedReport[wrong, count]

acceptedReport[accepted_List, count_Integer] := (
    If[accepted === {}, Message[QECLogicalErrorRate::allrejected, count]];
    <|
        "Rate" -> N[conditionalRate[Total[accepted], Length[accepted]]],
        "Acceptance" -> N[Length[accepted] / count],
        "Accepted" -> Length[accepted],
        "Shots" -> count
    |>
)

(* THE LOGICAL ERROR RATE of a post-selected experiment is the failure probability given
   acceptance, p_L = F/A, with F that of an accepted run that fails and A the acceptance.
   Where nothing is accepted there is no rate. *)
conditionalRate[_, acceptance_] /; TrueQ[PossibleZeroQ[acceptance]] := Indeterminate
(* one quotient for each range of a failure written in ranges; a sum of minima is divided as it is *)
conditionalRate[HoldPattern[Piecewise[pieces_, rest_]], acceptance_] := Piecewise[{conditionalRate[#1, acceptance], #2} & @@@ pieces, conditionalRate[rest, acceptance]]
conditionalRate[failure_, acceptance_] /; ! FreeQ[failure, Min] := failure / acceptance
conditionalRate[failure_, acceptance_] := Together[failure / acceptance]


(* ---- exact ---- *)

(* Heralds join the state space, because conditioning needs the JOINT distribution:
   P(fail | accepted) = P(fail and accepted) / P(accepted), and both numerator and
   denominator are sums over it.  That makes the space 2^(det+obs+heralds), so
   $QECExactDetectorLimit bites sooner on a post-selected circuit -- which is
   honest, since post-selection is exactly where sampling is the better route. *)
(* The report of a table on a model, exact: the common sum of Transform.wl, over state spaces up
   to $QECExactDetectorLimit = 2^24. *)
demExactFailure[a_Association, table_, cycles_Integer : 1] := Replace[patternsRefusal[a], None :>
    exactly[failureReport[demTableVector[a, table], cycles], a]
]

(* The failure of the decision d, and with heralds the acceptance; or that of several cycles of
   perfect checks, each corrected by d. *)
failureReport[d_List, 1][a_Association] := With[{nh = Lookup[a, "Heralds", 0]},
    conditionalReport[keptSums[a, {failureWeights[d, a["Observables"]], If[nh === 0, Nothing, everyRun[a]]}], nh]
]
failureReport[d_List, cycles_][a_Association] := cyclesFailure[leftSums[a, d], cycles]

(* The failure, or with heralds the failure, the acceptance and the rate conditional on it.
   An acceptance of exactly zero, a herald that fires with certainty, is reported, as on the
   sampled route. *)
conditionalReport[{num_}, 0] := num
conditionalReport[{num_, den_}, _] := With[{rate = conditionalRate[num, den]},
    If[rate === Indeterminate, Message[QECLogicalErrorRate::noacceptance]];
    <|"Rate" -> rate, "Acceptance" -> den, "Failure" -> num|>
]


(* ---- any decoder as a table ---- *)

(* What the exact rate dem["LogicalErrorRate", dec] scores: a table, a detector-model or matching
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
demTableFor[a_Association, spec_] := exactDecision[a, spec, Automatic]

demPatternQ[k_Integer, bits_Integer] := 0 <= k < 2^bits
demPatternQ[v_List, bits_Integer] := Length[v] === bits && VectorQ[v, MatchQ[0 | 1]]
demPatternQ[_, _] := False

demPatternKey[k_Integer] := k
demPatternKey[v_List] := FromDigits[v, 2]


(* ---- the entry point for the two noisy levels ---- *)

demRate[a_Association, noise_Association, rounds_Integer, count_, reachSpec_, mode_String, spec_, basis_, results_] := With[
    {dem = demRestrictBasis[codeDetectorModel[a, noise, rounds, mode], basis, resultsRead[a, spec, basis, results]]},
    withDecision[dem, spec, basis] @ rateReport[demRateOf[dem, count, spec, reachSpec], count]
]

(* Matching on a CSS code pairs the results of the X checks and of the Z checks apart, so for
   one readout it reads one type only, and its rate is that of the smaller model.  A decoder that
   is given reads the results of the model it was made for. *)
resultsRead[a_Association, spec_, "X" | "Z", _] /; typedChecksQ[a] && MatchQ[decoderChoice[spec], {"Matching", _}] := "ReadoutChecks"
resultsRead[a_Association, QECDecoder[d_Association ? matchingMethodQ], _, results_] /; KeyExistsQ[d, "Model"] := resultsRead[a, d["Method"], Lookup[d["Model"], "Basis", All], results]
resultsRead[_, _, _, results_] := results

(* THE RATE OF A DECISION on a model that is built, exact (None) or from a number of shots; with
   perfect checks also over several cycles that are corrected one by one. *)
demRateOf[dem_Association, count_, spec_, reachSpec_, cycles_Integer : 1] := Which[
    count === None && cycles === 1 && bestEverywhereQ[dem, spec], demBestReport[dem],
    count =!= None && decoderChoice[spec] =!= None && ! recordNumericQ[dem], qecMessageFailure[QECLogicalErrorRate::symbolicshots],
    True, Replace[If[count === None, exactDecision, decisionTable][dem, spec, reachSpec], table : Except[_ ? FailureQ] :>
        If[count === None, demTableReport[dem, table, spec, cycles], demSampledWith[dem, count, table, cycles]]]
]

(* A decision for an exact rate, which is a sum over all records.  Its size is looked at before
   the table is made, but after the question whether there is a decision at all. *)
exactDecision[dem_Association, spec_, reachSpec_] := With[{choice = decoderChoice[spec]},
    Replace[If[choice === None || ! oneCycleQ[dem] && oneSyndromeQ[choice], None, patternsRefusal[dem]],
        None :> decisionTable[dem, spec, reachSpec]]
]

(* The choices that read one syndrome, which are refused with noisy checks. *)
oneSyndromeQ[{"MinimumWeight", _}] := True
oneSyndromeQ[{"Object", d_Association}] := ! KeyExistsQ[d, "Model"]
oneSyndromeQ[_] := False

(* The sampled report for a model already built.  A sweep over the noise rate --
   QECThreshold's -- builds the model once with the rate symbolic and substitutes
   each value into it, since the fault list and the detectors do not depend on the
   rate; building it again at every point is what the sweep would otherwise spend
   nearly all its time on.  The report has the shape of QECLogicalErrorRate[..., All]
   whether or not anything was post-selected. *)
demSampledReport[_Association, _Integer, _, reachSpec_] /; ! reachValidQ[reachSpec] := reachFailure[reachSpec]
demSampledReport[dem_Association, count_Integer, spec_, reachSpec_] := Replace[
    decisionTable[dem, spec, reachSpec],
    table : Except[_ ? FailureQ] :> withDecision[dem, spec, Lookup[dem, "Basis", All]][rateReport[demSampledWith[dem, count, table], count]]
]

(* THE ONE READING OF A DECISION, for perfect and for noisy checks: results -> observable flip,
   as a table or as a rule that decoderLookup asks about the results it needs.  Results
   without an answer are left out.

   Maximum likelihood, the default, is the most probable flip given all the results, from
   the exact distribution (Transform.wl, Posterior.wl).  Minimum weight is the correction by
   the lightest error, for perfect checks.  With perfect checks minimum weight and a decoder
   that is given name whole logical classes, whatever is scored. *)
decisionTable[m_Association, spec_, reachSpec_] := Replace[decoderChoice[spec], {
    None :> decoderRefusal[spec],
    {"Object", d_ ? symbolicDecoderQ} :> qecMessageFailure[QECDecoder::symbolic, Row[freeSymbols[Lookup[d, "Model", d["Noise"]]], ", "]],
    {"Object", d_} :> givenDecision[m, d],
    {"MaximumLikelihood", ref_} :> demMaximumLikelihoodTable[m, ref],
    {"Matching", approximate_} :> Replace[demMatching[m, approximate], graph_Association :> matchingLookup[graph]],
    {"MinimumWeight", _} :> If[oneCycleQ[m],
        onReadout[With[{a = m["Code"]}, codeMinimumWeightDecoder[a, decoderReachFor[a, reachSpec]]], m],
        qecMessageFailure[QECLogicalErrorRate::lightest]]
}]

(* a decision over whole classes as the scored readout it names *)
onReadout[table_, m_Association] := If[FailureQ[table] || ! oneCycleQ[m] || Lookup[m, "Basis", All] === All,
    table,
    readoutOf[table, Lookup[m, "Basis", All], codeLogicalQubits[m["Code"]]]
]
decoderLookup[readoutOf[table_, basis_, k_], results_List] := With[{answers = decoderLookup[table, results]},
    AssociationThread[Keys[answers], readoutDecision[Values[answers], basis, k]]
]

(* A decoder object built from a detector model with numbers for its rates is a fixed rule, not a recipe: it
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
        {"Code", "Rounds", "Extraction", "Basis", "Results", "Checks", "Detectors", "Observables", "Heralds", "Experiment"},
        If[KeyExistsQ[m1, "Code"] || KeyExistsQ[m1, "Experiment"], {}, {"DetectorMatrix", "ObservableMatrix"}]
    ],
    Lookup[m1, #, None] === Lookup[m2, #, None] &
]

(* One cycle of perfect checks.  A detector-model decoder has no answer to a syndrome, and
   a decoder built for one code cannot score another.  A code equal to the decoder's but
   written with other generators is the same stabilizer group: minimum weight and
   maximum likelihood choose the correction from the group alone, so they are built
   again on the scored generators; a matching graph or a decoding function reads the
   generators themselves, and is refused. *)
givenDecision[m_Association ? oneCycleQ, d_Association] := With[{a = m["Code"]}, Which[
    KeyExistsQ[d, "Model"],
        qecMessageFailure[QECDecoder::detector],
    d["Code"] =!= a && ! TrueQ[QECCode[d["Code"]] == QECCode[a]],
        qecMessageFailure[QECDecoder::othercode],
    d["Method"] === "MinimumWeight",
        decisionTable[m, "MinimumWeight", d["Reach"]],
    d["Method"] === "MaximumLikelihood" || matchingMethodQ[d] && d["Code"] === a,
        onReadout[decisionTable[codeDetectorModel[a, d["Noise"], 1], d["Method"], Automatic], m],
    d["Code"] =!= a,
        qecMessageFailure[QECDecoder::othergens],
    True,
        onReadout[functionClasses[d], m]
]]

(* Noisy checks.  A decoder made from a code turns one syndrome into a correction.  Here there is
   one syndrome after every round, and whether it acts after each of them or on the last one
   only is another experiment with another failure rate, so it is refused. *)
givenDecision[dem_Association, d_Association] := Which[
    ! KeyExistsQ[d, "Model"],
        qecMessageFailure[QECDecoder::level],
    ! demSameShapeQ[d["Model"], dem],
        qecMessageFailure[QECDetectorModel::othermodel],
    True,
        decisionTable[d["Model"], d["Method"], Automatic]
]
