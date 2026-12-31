(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]


PackageScope[tableDecision]
PackageScope[demRowKeys]
PackageScope[demGroups]
PackageScope[drawnRuns]
PackageScope[decisionAt]
PackageScope[failedRuns]
PackageScope[demSampledWith]
PackageScope[sampledRate]
PackageScope[demExactFailure]
PackageScope[codeExperiment]
PackageScope[$experimentKeys]
PackageScope[experimentTableOf]
PackageScope[decisionReport]
PackageScope[rateCallQ]
PackageScope[askedRate]
PackageScope[decisionTable]
PackageScope[exactDecision]
PackageScope[conditionalReport]
PackageScope[resultsRead]
PackageScope[readTable]
PackageScope[oneTypeRead]
PackageScope[functionDecision]
PackageScope[readoutOf]
PackageScope[otherExperiment]
PackageScope[otherExperimentRefusal]
PackageScope[functionAnswers]


(* THE MEMORY EXPERIMENT.  Prepare a codeword, run r noisy rounds, read all checks once without
   error, choose a correction from all results, and ask whether the logical state survived.

   A fault location has outcomes that exclude each other, each with probability p_i and a fixed
   effect sig_i on the detectors, observables and heralds.  Adding one location changes the joint
   law of these bits by

       P'[s] = P[s] (1 - sum_i p_i) + sum_i p_i P[s xor sig_i],

   and the exact rate is a sum over this law (Transform.wl), an exact expression if the rates
   have symbols.  $QECLimits["Results"] bounds its size; larger experiments are sampled.

   The default decision is the most probable class given all results: from the table of all
   records (Transform.wl) or, for the sampled runs of a larger experiment, run by run
   (Posterior.wl).  Matching reads the same model.  The lightest error is a rule for perfect
   checks only: with noisy ones it would ask for the fewest faults, and leave the other records
   without an answer.

   Got26 sec. 12.2.3 instead waits for t + 1 agreeing syndromes in a row and uses only that one,
   for which it proves fault tolerance.  Here all rounds are used together.  The failure rate is
   exact, and it is no proof of fault tolerance. *)


QECLogicalErrorRate::detbig = "The detector model has `1` detectors and `2` observables, so an exact rate, or a table of all decisions, needs `3` numbers, above $QECLimits[\"Results\"] = `4`. Give a number of samples as a third argument, use fewer rounds, or for one readout of a CSS code let the decision use fewer checks, \"Results\" -> \"ReadoutChecks\".";
QECLogicalErrorRate::lightest = "\"MinimumWeight\" undoes the lightest error that explains one syndrome, so it needs checks that are read without error. With noisy checks use the default, the most probable class given the results of all rounds, or \"Decoder\" -> \"Matching\".";
QECLogicalErrorRate::runs = "The number of random runs must be a positive integer; got `1`.";
QECLogicalErrorRate::symbolicshots = "A sampled rate needs numeric noise rates.";
QECLogicalErrorRate::decoder = "`1` is not a decoder; the choices are `2`.";
QECLogicalErrorRate::refrate = "A decoder cannot be chosen at the reference `1`; give a physical error rate above 0 and at most 1 that the noise reaches, or rules that make every rate of the noise a probability.";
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
                Append[a["Probabilities"][[rows]], Max[0, 1 - Total[a["Probabilities"][[rows]]]]] -> Append[rows, 0],
                count
            ] + 1]]
        ] /@ demGroups[a]
    ]
]

(* One cycle of perfect checks with the same independent choice on every qubit: the errors
   of all qubits are drawn at once and labelled, which is much faster for many qubits than drawing
   one location after the other.  A table without a description of its noise is drawn row by row. *)
drawnRuns[m_Association ? oneCycleQ, count_Integer] /; KeyExistsQ[m, "Noise"] && ! elementNoiseQ[m["Noise"]] := With[
    {labels = codeErrorLabels[m["Code"], noiseSampleRows[m["Noise"], m["Code"]["Qubits"], count]],
     read = readoutColumns[m["Code"], Lookup[m, "Basis", All], Lookup[m, "Results", "AllChecks"]]},
    Append[bitRowsToIntegers[labels[[All, #]]] & /@ {Lookup[m, "Read", First[read]], m["Checks"] + Last[read]}, ConstantArray[0, count]]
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
        "Failure" -> N[Total[accepted] / count],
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

(* The quotient can have a value where the acceptance vanishes, since common factors cancel.  If
   some possible rates of the model make the acceptance zero, the range where it is not is
   written with the rate. *)
whereAccepted[Indeterminate, _, _] := Indeterminate
whereAccepted[rate_, acceptance_, a_Association] := Replace[acceptedRange[acceptance, a], {True -> rate, range_ :> Piecewise[{{rate, range}}, Indeterminate]}]

acceptedRange[acceptance_, _] /; NumericQ[acceptance] := True
acceptedRange[acceptance_, a_Association] := With[{symbols = freeSymbols[acceptance]}, {possible = possibleRates[a, symbols]},
    And @@ (nonzeroRange[#, possible, symbols] & /@ DeleteCases[First /@ FactorList[acceptance], _ ? NumericQ])]
nonzeroRange[factor_, possible_, {x_}] /; PolynomialQ[factor, x] := Not[Reduce[factor == 0 && possible, x, Reals]]
nonzeroRange[factor_, possible_, _] := Simplify[factor != 0, possible]

(* What the rates in the given symbols alone ask of them.  The outcomes of a location exclude each
   other, so each has a probability and their total too. *)
possibleRates[a_Association, symbols_List] := With[{rates = a["Probabilities"]},
    And @@ (0 <= # <= 1 & /@ Select[Union[rates, Total[rates[[#]]] & /@ demGroups[a]], MatchQ[freeSymbols[#], {__}] && SubsetQ[symbols, freeSymbols[#]] &])]


(* ---- exact ---- *)

(* Heralds join the state space, because conditioning needs the JOINT distribution:
   P(fail | accepted) = P(fail and accepted) / P(accepted), and both numerator and
   denominator are sums over it.  That makes the space 2^(det+obs+heralds), so
   $QECLimits["Results"] bites sooner on a post-selected circuit -- which is
   honest, since post-selection is exactly where sampling is the better route. *)
(* The report of a table on a model, exact: the common sum of Transform.wl, over state spaces up
   to $QECLimits["Results"] = 2^24. *)
demExactFailure[a_Association, table_, cycles_Integer : 1] := Replace[patternsRefusal[a], None :>
    exactly[failureReport[demTableVector[a, table], cycles], a]
]

(* The failure of the decision d, and with heralds the acceptance; or that of several cycles of
   perfect checks, each corrected by d. *)
failureReport[d_List, 1][a_Association] := With[{nh = Lookup[a, "Heralds", 0]},
    conditionalReport[keptSums[a, {failureWeights[d, a["Observables"]], If[nh === 0, Nothing, everyRun[a]]}], a]
]
failureReport[d_List, cycles_][a_Association] := cyclesFailure[leftSums[a, d], cycles]

(* The failure, or with heralds the failure, the acceptance and the rate conditional on it.
   An acceptance of exactly zero, a herald that fires with certainty, is reported, as on the
   sampled route. *)
conditionalReport[{num_}, _] := num
conditionalReport[{num_, den_}, a_Association] := With[{rate = whereAccepted[conditionalRate[num, den], den, a]},
    If[rate === Indeterminate, Message[QECLogicalErrorRate::noacceptance]];
    <|"Rate" -> rate, "Acceptance" -> den, "Failure" -> num|>
]


(* ---- a table that is given ---- *)

(* A table from results to logical flips.  It is read in either spelling: the results as their 0/1 list or as the
   integer of those bits (most significant first), the flips likewise. *)
tableDecision[a_Association, t_Association] := With[
    {nd = a["Detectors"], no = a["Observables"], rules = DeleteCases[Normal[t], _ -> _Missing]},
    If[ ! AllTrue[rules, demPatternQ[First[#], nd] && demPatternQ[Last[#], no] &],
        qecMessageFailure[QECDetectorModel::table, nd, no],
        With[{answers = GroupBy[rules, demPatternKey @* First -> demPatternKey @* Last, DeleteDuplicates]},
            If[ AllTrue[answers, Length[#] === 1 &],
                First /@ answers,
                qecMessageFailure[QECDetectorModel::twice, IntegerDigits[First[Keys[Select[answers, Length[#] > 1 &]]], 2, nd]]]]
    ]
]

demPatternQ[k_Integer, bits_Integer] := 0 <= k < 2^bits
demPatternQ[v_List, bits_Integer] := Length[v] === bits && VectorQ[v, MatchQ[0 | 1]]
demPatternQ[_, _] := False

demPatternKey[k_Integer] := k
demPatternKey[v_List] := FromDigits[v, 2]


(* ---- from an experiment and a decision to the rate ---- *)

(* THE EXPERIMENT of a code: the code, the noise, the rounds, the way the checks are measured, the readout that is
   scored and the results a decision may use; or the reason why there is none.  A circuit, a detector
   model and the short form QECLogicalErrorRate[code, noise] all state it here. *)
$experimentKeys = {"Code", "Noise", "Rounds", "Extraction", "Basis", "Results"};
codeExperiment[a_Association, noise_Association, given_, mode_, basis_, results_] := With[{rounds = experimentRounds[a, noise, given]},
    Replace[memoryRefusal[a, noise, rounds, mode, basis, results], None :> AssociationThread[$experimentKeys, {a, noise, rounds, mode, basis, results}]]
]

(* Its table of faults.  A detector model is that table already. *)
experimentTableOf[e_Association] /; KeyExistsQ[e, "DetectorMatrix"] := e
experimentTableOf[e_Association] := demRestrictBasis[codeDetectorModel[e["Code"], e["Noise"], e["Rounds"], e["Extraction"]], e["Basis"], e["Results"]]

(* THE ONE WAY FROM AN EXPERIMENT AND A DECISION TO THE REPORT, exact (None) or from a number of runs.
   Every rate of the package is asked for here.

   - Rounds of perfect checks that a decision corrects one by one need the table of one round only
     (cyclesFailure in ErrorRate.wl).  The errors are independent from round to round, each decision
     reads its own round, and the errors that are left add up, so this is exact.
   - Matching for one readout reads the checks of one type (readTable).
   - The random runs of one round with the same noise on every qubit draw all qubits at once (drawnRuns). *)
decisionReport[e_Association, spec_, count_ : None, reachSpec_ : Automatic] := Which[
    ! logicalReadoutQ[e], If[KeyExistsQ[e, "DetectorMatrix"], qecMessageFailure[QECDetectorModel::nological], qecMessageFailure[QECLogicalErrorRate::nological]],
    ! reachValidQ[reachSpec], reachFailure[reachSpec],
    otherExperiment[e, spec] =!= {}, otherExperimentRefusal[e, spec],
    KeyExistsQ[e, "DetectorMatrix"] && roundByRoundQ[e, decoderChoice[spec]] && ! KeyExistsQ[e, "Noise"], qecMessageFailure[QECDetectorModel::ownrates],
    True, With[
        {cycles = If[roundByRoundQ[e, decoderChoice[spec]], e["Rounds"], 1]},
        {table = experimentTableOf[If[cycles === 1, e, oneRoundOf[e]]]},
        {m = readTable[table, spec], decision = readDecision[spec]},
        withDecision[m, spec, Lookup[m, "Basis", All], cycles] @ rateReport[Catch[decisionRate[m, decision, count, reachSpec, cycles], functionDecision], count]
    ]
]

(* The lightest error as the decision of a circuit is a rule for its results: the same code, readout and rounds, or
   any number of rounds if it was made for one.  With perfect checks no choice of results leaves any out. *)
otherExperiment[e_Association, QECDecoder[d_Association]] /; KeyExistsQ[d, "Circuit"] := With[
    {two = KeyTake[#, If[d["Circuit"]["Rounds"] === 1, {"Code", "Basis", "Results"}, {"Code", "Rounds", "Basis", "Results"}]] & /@ {d["Circuit"], e}},
    If[demSameShapeQ @@ two, {}, two]]
otherExperiment[_, _] := {}
otherExperimentRefusal[e_, spec_] := qecMessageFailure[QECDecoder::detector, differenceNames @@ otherExperiment[e, spec]]

(* the same experiment with one round; a table that scores whole classes says nothing about readout and results *)
oneRoundOf[e_Association] := Join[<|"Extraction" -> "BareAncilla", "Basis" -> All, "Results" -> "AllChecks"|>, KeyTake[e, $experimentKeys], <|"Rounds" -> 1|>]

logicalReadoutQ[e_Association] := If[KeyExistsQ[e, "DetectorMatrix"], e["Observables"], codeLogicalQubits[e["Code"]]] > 0

(* Rounds of perfect checks under a decision that corrects each of them by itself (allRoundsQ). *)
roundByRoundQ[e_Association, choice_] := Lookup[e, "Rounds", 1] > 1 && perfectChecksQ[e] &&
    choice =!= None && ! allRoundsQ[choice, e["Rounds"]]

decisionRate[m_Association, spec_, count_, reachSpec_, cycles_Integer] := Which[
    count === None && oneCycleQ[m] && 2^demBits[m] > qecLimit["Results"], qecMessageFailure[QECLogicalErrorRate::toobig, 2^demBits[m], qecLimit["Results"]],
    count === None && cycles === 1 && bestEverywhereQ[m, spec], demBestReport[m],
    count =!= None && decisionQ[spec] && ! recordNumericQ[m], qecMessageFailure[QECLogicalErrorRate::symbolicshots],
    True, Replace[If[count === None, exactDecision, decisionTable][m, spec, reachSpec], table : Except[_ ? FailureQ] :>
        If[count === None, demTableReport[m, table, spec, cycles], demSampledWith[m, count, table, cycles]]]
]

(* what names a decision: a choice, a decoder, or a table *)
decisionQ[spec_] := decoderChoice[spec] =!= None || AssociationQ[spec]

(* HOW A RATE IS ASKED of a circuit or a detector model: after "LogicalErrorRate" the decision, a number of runs,
   and All for the report; each can be left out.  The report of the default decision is remembered. *)
rateCallQ[asked___] := MatchQ[{asked}, {Repeated[Except[_Integer | All], {0, 1}], Repeated[_Integer ? Positive, {0, 1}], Repeated[All, {0, 1}]}]
askedRate[e_Association, asked_List] := If[MemberQ[asked, All], Identity, demReportPart[#, "Rate"] &] @ With[
    {spec = FirstCase[asked, Except[_Integer | All], Automatic], count = FirstCase[asked, _Integer, None]},
    If[spec === Automatic && count === None, demExactReport[e], decisionReport[e, spec, count]]]

(* WHICH RESULTS A DECISION READS.  Matching on a CSS code pairs the results of the X checks and of the Z
   checks apart, so for one readout it reads one type only.  This is so for matching by name and for
   a matching decoder made from the table of one readout.  A decoder made from a code reads all checks and names a
   whole logical class; every other decision reads all the results there are. *)
resultsRead[a_Association, spec_, "X" | "Z", _] /; typedChecksQ[a] && MatchQ[decoderChoice[spec], {"Matching", _}] := "ReadoutChecks"
resultsRead[a_Association, QECDecoder[d_Association ? matchingMethodQ], _, results_] /; KeyExistsQ[d, "Model"] := resultsRead[a, d["Method"], Lookup[d["Model"], "Basis", All], results]
resultsRead[_, _, _, results_] := results

(* The table with the results that a decision reads.  "Read" gives their numbers among all the results.  The
   others do not enter the decision, so leaving them out is an exact marginal. *)
readTable[m_Association, spec_] /; MatchQ[Lookup[m, "Basis", All], "X" | "Z"] && KeyExistsQ[m, "Code"] && ! KeyExistsQ[m, "Read"] &&
    Lookup[m, "Results", "AllChecks"] === "AllChecks" && resultsRead[m["Code"], spec, m["Basis"], "AllChecks"] === "ReadoutChecks" := oneTypeRead[m]
readTable[m_Association, _] := m

oneTypeRead[m_Association] := qecMemoKey[oneTypeRead[m]] = With[
    {read = Flatten[Outer[Plus, Range[0, m["Detectors"] - 1, Max[m["Checks"], 1]], First[readoutColumns[m["Code"], m["Basis"], "ReadoutChecks"]]]]},
    Append[tableColumns[m, read, Range[m["Observables"]]], "Read" -> read]
]

(* a matching decoder with its own table read in the same way *)
readDecision[QECDecoder[d_Association ? matchingMethodQ]] /; KeyExistsQ[d, "Model"] := QECDecoder[Append[d, "Model" -> readTable[d["Model"], d["Method"]]]]
readDecision[spec_] := spec

(* A decision for an exact rate, which is a sum over all records.  Its size is looked at before
   the table is made, but after the question whether there is a decision at all. *)
exactDecision[dem_Association, spec_, reachSpec_] := With[{choice = decoderChoice[spec]},
    Replace[If[! decisionQ[spec] || ! oneCycleQ[dem] && oneSyndromeQ[choice], None, patternsRefusal[dem]],
        None :> decisionTable[dem, spec, reachSpec]]
]

(* The choices that read one syndrome, which are refused with noisy checks. *)
oneSyndromeQ[{"MinimumWeight", _}] := True
oneSyndromeQ[{"Object", d_Association}] := ! KeyExistsQ[d, "Model"]
oneSyndromeQ[_] := False

(* THE ONE READING OF A DECISION, for perfect and for noisy checks: results -> observable flip,
   as a table or as a rule that decoderLookup asks about the results it needs.  Results
   without an answer are left out.

   Maximum likelihood, the default, is the most probable flip given all the results, from
   the exact distribution (Transform.wl, Posterior.wl).  Minimum weight is the correction by
   the lightest error, for perfect checks.  With perfect checks minimum weight and a decoder made
   from a code name whole logical classes, whatever is scored. *)
decisionTable[m_Association, spec_, reachSpec_] := Replace[decoderChoice[spec], {
    None :> If[AssociationQ[spec], tableDecision[m, spec], decoderRefusal[spec]],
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
   experiment of the same shape -- same code, rounds, basis and detectors, and with
   noisy checks the same extraction -- whatever its rates.  For a circuit read from Stim the experiment is its
   operations and the records its detectors and observables compare, in order: two
   circuits with the same number of detectors can still mean different things by the
   first one.  A table that says neither what code nor what circuit it is of, as one that was
   measured, is taken to list its results in the order of the experiment, so only their numbers
   are compared.  An experiment of another shape is refused, and the refusal says in what
   it differs. *)
demSameShapeQ[m1_Association, m2_Association] := shapeDifferences[m1, m2] === {}
shapeDifferences[m1_Association, m2_Association] /; statedTableQ[m1] || statedTableQ[m2] :=
    Select[Keys[$countNames], Lookup[m1, #, 0] =!= Lookup[m2, #, 0] &]
statedTableQ[m_Association] := KeyExistsQ[m, "DetectorMatrix"] && ! KeyExistsQ[m, "Code"] && ! KeyExistsQ[m, "Experiment"]
shapeDifferences[m1_Association, m2_Association] := Replace[Select[
    Join[
        {"Code", "Rounds", "Basis", "Results", "Experiment"},
        If[AllTrue[{m1, m2}, perfectChecksQ], {}, {"Extraction"}],
        {"Checks", "Detectors", "Observables", "Heralds"}
    ],
    Lookup[m1, #, shapeDefault[#]] =!= Lookup[m2, #, shapeDefault[#]] &
    (* the same number of results: "ReadoutChecks" left none out, because all checks are of the type of the readout *)
], {"Results"} -> {}]
shapeDefault["Basis"] = All;
shapeDefault["Results"] = "AllChecks";
shapeDefault[_] = None;

(* in words, the first of them that says something: the numbers of results follow from the others *)
$shapeNames = <|"Code" -> "the code", "Rounds" -> "the number of rounds", "Basis" -> "the readout that is scored", "Results" -> "the results a decision may use",
    "Experiment" -> "the operations, or the results that the detectors and observables compare", "Extraction" -> "the way the checks are measured"|>;
$countNames = <|"Detectors" -> "the number of results", "Observables" -> "the number of logical values", "Heralds" -> "the number of results that reject a run"|>;
differenceNames[m1_Association, m2_Association] := With[{differences = shapeDifferences[m1, m2]},
    {names = Values[KeyTake[$shapeNames, differences]]},
    StringRiffle[If[names === {}, Values[KeyTake[$countNames, differences]], names], ", "]]

(* One cycle of perfect checks.  A function made from a circuit gives the logical flips itself, one made
   from a code gives a correction.  A decoder of another experiment has no answer to a syndrome, and
   a decoder built for one code cannot score another.  A code equal to the decoder's but
   written with other generators is the same stabilizer group: minimum weight and
   maximum likelihood choose the correction from the group alone, so they are built
   again on the scored generators; a matching graph or a decoding function reads the
   generators themselves, and is refused. *)
givenDecision[m_Association ? oneCycleQ, d_Association] /; ! (KeyExistsQ[d, "Model"] && demSameShapeQ[d["Model"], m]) := With[{a = m["Code"]}, Which[
    KeyExistsQ[d, "Model"],
        qecMessageFailure[QECDecoder::detector, differenceNames[d["Model"], m]],
    d["Code"] =!= a && ! TrueQ[QECCode[d["Code"]] == QECCode[a]],
        qecMessageFailure[QECDecoder::othercode],
    d["Method"] === "MinimumWeight",
        decisionTable[m, "MinimumWeight", d["Reach"]],
    d["Method"] === "MaximumLikelihood" || matchingMethodQ[d] && d["Code"] === a,
        onReadout[decisionTable[codeDetectorModel[a, d["Noise"], 1], d["Method"], Automatic], m],
    d["Code"] =!= a,
        qecMessageFailure[QECDecoder::othergens],
    True,
        onReadout[functionDecision[d], m]
]]

(* Noisy checks.  A decoder made from a code turns one syndrome into a correction.  Here there is
   one syndrome after every round, and whether it acts after each of them or on the last one
   only is another experiment with another failure rate, so it is refused. *)
givenDecision[dem_Association, d_Association] := Which[
    ! KeyExistsQ[d, "Model"],
        qecMessageFailure[QECDecoder::level],
    ! demSameShapeQ[d["Model"], dem],
        qecMessageFailure[QECDetectorModel::othermodel, differenceNames[d["Model"], dem]],
    d["Method"] === "Function",
        functionDecision[d],
    True,
        decisionTable[d["Model"], d["Method"], Automatic]
]

(* A FUNCTION OF THE USER as a decision, asked about the results it is needed for: all of them for an exact rate,
   those that were drawn for a sampled one.  An answer that is refused refuses the rate. *)
decoderLookup[functionDecision[d_Association], results_List] := functionAnswers[d, DeleteDuplicates[results]]
functionAnswers[_Association, {}] := <||>
functionAnswers[d_Association, results_List] := With[
    {answers = DeleteMissing[AssociationMap[
        Replace[decoderDecode[d, IntegerDigits[#, 2, decoderSyndromeLength[d]]], f_ ? FailureQ :> Throw[f, functionDecision]] &, results]]},
    Which[
        answers === <||>, <||>,
        KeyExistsQ[d, "Model"], FromDigits[#, 2] & /@ answers,
        True, AssociationThread[Keys[answers], Last[codeLabelKeys[d["Code"], pauliVector /@ Values[answers]]]]
    ]
]
