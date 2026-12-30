(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECDetectorModel]

PackageScope[detectorData]
PackageScope[demExactReport]
PackageScope[demTableReport]
PackageScope[nearTieCount]
PackageScope[codeDetectorModel]
PackageScope[demCodeFreeQ]
PackageScope[demDecoderReport]
PackageScope[demAcceptance]
PackageScope[patternsRefusal]
PackageScope[ratesValidQ]
PackageScope[ratesChecked]
PackageScope[demRestrictBasis]
PackageScope[circuitFaultMechanisms]
PackageScope[faultLocation]
PackageScope[depolarizingOutcomes]
PackageScope[flipOutcomes]
PackageScope[faultTable]
PackageScope[oneCycleQ]
PackageScope[readoutColumns]
PackageScope[idleMechanisms]
PackageScope[circuitMechanisms]
PackageScope[faultEffectsBatch]
PackageScope[recordDetectors]
PackageScope[codeExtraction]   (* Measurement.wl *)
PackageScope[$codeExtractions] (* Measurement.wl *)
PackageScope[recordSyndromes]  (* Measurement.wl *)
PackageScope[defaultRounds]


(* THE DETECTOR MODEL.  With noisy checks one syndrome cannot tell a data error from a wrong
   readout.  The extraction is repeated, and the changes from round to round are used:

       D_1     = S_1
       D_r     = S_r xor S_(r-1)     2 <= r <= R
       D_(R+1) = S_final xor S_R

   A detector is a parity that is 0 when nothing goes wrong, and a readout error fires two of
   them in a row.  S_final is the syndrome of the Pauli left on the data, read without error.
   D_1 = S_1 is a detector because the experiment starts in the code space.  The model is that of
   a memory, not of a gadget that receives a block with errors.

   The circuit is Clifford and the noise is Pauli, so each fault flips fixed detectors and
   observables (Circuit.wl), and a set of faults flips the XOR of what each one flips.  The model
   is the matrix with a row for each outcome of a fault and a column for each detector and
   observable, with the probabilities of the rows.  Outcomes of the same location exclude each
   other.  Sampling, decoding, exact rates and the export to Stim all read this table.

   Noise sits at the locations of Got26 Def 10.1: preparation, gate, wait and measurement.  The
   book lets anything happen at a faulty location.  Here a one-qubit gate or a wait has X, Y or Z
   with rate/3 each, and a two-qubit gate one of the 15 Paulis with rate/15 each.

   Decoding the changes of the syndrome over all rounds is due to Dennis, Kitaev, Landahl and
   Preskill, arXiv:quant-ph/0110143; the table with its error model is that of Gidney,
   arXiv:2103.02202.  The book instead repeats until t + 1 syndromes agree (sec. 12.2.2-12.2.3),
   and its proofs of fault tolerance do not carry over. *)

QECDetectorModel::usage = "QECDetectorModel[code, noise] gives the detector error model of a code under a phenomenological or circuit-level noise model, over the default number of rounds.\nQECDetectorModel[code, noise, r] uses r rounds of syndrome extraction followed by one noiseless readout.\nEach row is an elementary fault, with the detectors it fires and the logical observables it flips.\ndem[\"LogicalErrorRate\"] gives the exact rate of the default decision, the most probable flip given all the results; dem[\"LogicalErrorRate\", dec] gives that of dec, a QECDecoder, a decoder name, or a table from detector patterns to observable flips.\nThe option \"Basis\" -> \"Z\" or \"X\" scores one readout; the option \"Results\" says which results the decision may use, \"AllChecks\" by default, or \"ReadoutChecks\", those of the checks that see the errors which change this readout.\ndem[prop] gives a property; dem[\"Properties\"] lists them.";

QECDetectorModel::table = "A decoder table maps detector patterns (0/1 lists of length `1`, or their integers) to observable flips (0/1 lists of length `2`, or their integers).";
QECDetectorModel::othermodel = "The decoder was built for a different detector model.";


(* ---- elementary faults ---- *)

(* ONE PLACE WHERE A FAULT CAN HAPPEN, the only form in which noise enters a circuit.  Its outcomes
   exclude each other, and with the rest of the probability nothing happens.  An outcome is one
   Pauli {x, z} on each of the qubits, placed after the instruction with the given number, where 0
   is before the circuit starts.  Every outcome is one row,
   <|"Faults" -> {{index, qubit, {x, z}}, ...}, "Probability" -> p, "Location" -> label|>. *)
faultLocation[label_, at_Integer, qubits_List, {paulis_List, rates_List}] := MapThread[
    <|"Faults" -> MapThread[{at, #1, #2} &, {qubits, #1}], "Probability" -> #2, "Location" -> label|> &,
    {paulis, rates}
]

(* {outcomes, probabilities}: X, Y and Z of one qubit with their own probabilities, depolarizing noise on
   one or two qubits, and a flip. *)
pauliOutcomes[{_, pX_, pY_, pZ_}] := {List /@ $oneQubitPaulis, {pX, pY, pZ}}
depolarizingOutcomes[p_, 1] := {List /@ $oneQubitPaulis, ConstantArray[depolarizingWeight[p, 1], 3]}
depolarizingOutcomes[p_, 2] := {$twoQubitPaulis, ConstantArray[depolarizingWeight[p, 2], 15]}
flipOutcomes[p_] := {{{{1, 0}}}, {p}}

circuitMechanisms[instr_List, rates_Association] :=
    Catenate @ MapIndexed[instructionMechanisms[#1, First[#2], rates] &, instr]

(* The ways one instruction, the i-th, can fail, by its kind. *)
instructionMechanisms[{op_, q_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitOneQubitOps, op] :=
    faultLocation[{"OneQubit", i}, i, {q}, depolarizingOutcomes[rates["OneQubit"], 1]]
instructionMechanisms[{op_, c_, t_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitTwoQubitOps, op] :=
    faultLocation[{"TwoQubit", i}, i, {c, t}, depolarizingOutcomes[rates["TwoQubit"], 2]]
instructionMechanisms[{op_, q_, ___}, i_Integer, rates_Association] /; MemberQ[$circuitMeasureOps, op] := wrongReading[i, q, rates["Measurement"]]
instructionMechanisms[{"R", q_, ___}, i_Integer, rates_Association] := faultLocation[{"Reset", i}, i, {q}, flipOutcomes[rates["Reset"]]]
instructionMechanisms[_, _Integer, _Association] := {}

(* A WRONG READING of the measurement at index i: an X just before it, which flips the record
   and is then wiped by the next reset. *)
wrongReading[i_Integer, qubit_Integer, rate_] := faultLocation[{"Measurement", i}, i - 1, {qubit}, flipOutcomes[rate]]

(* Phenomenological: the data is hit between rounds and a check result can be wrong,
   but the extraction itself is treated as a black box.  The data faults sit at the
   instruction index just before each round begins.

   The rate q is that of one wrong check result, one independent flip per check and
   round.  A check read through a cat state is the parity of several measurements, and
   flipping one of them flips it; the measurements that verify the cat are part of the
   black box and are never wrong at this level.  The blocks give the number of
   measurements behind each check of a round. *)
phenomenologicalMechanisms[instr_List, a_Association, noise_Association, rounds_Integer] :=
    phenomenologicalMechanisms[instr, a, noise, rounds, ConstantArray[1, Count[instr, {"M", ___}] / rounds]]

phenomenologicalMechanisms[instr_List, a_Association, noise_Association, rounds_Integer, blocks_List] := With[
    {len = Length[instr] / rounds, probs = noise["Probabilities"],
     (* the first measurement of every check, in every round *)
     reads = First /@ TakeList[Flatten[Position[instr, {"M", ___}, {1}, Heads -> False]], Join @@ ConstantArray[blocks, rounds]]},
    Join[
        Catenate @ Flatten[Table[faultLocation[{"Data", r, qubit}, (r - 1) len, {qubit}, pauliOutcomes[probs]], {r, rounds}, {qubit, a["Qubits"]}], 1],
        Catenate[wrongReading[#, instr[[#, 2]], noiseMeasurementError[noise]] & /@ reads]
    ]
]

(* WAITING.  A qubit that no instruction of a time step touches is a location with the outcomes
   X, Y and Z, placed by circuitIdleSlots.  Nothing is listed for the rate zero.  A wait of an
   ancilla before its reset has no effect and is dropped later; one between its reset and its
   measurement acts as a readout error. *)
idleMechanisms[_List, _Integer, rates_Association] /; zeroRateQ[rates["Idle"]] := {}

idleMechanisms[instr_List, nq_Integer, rates_Association] := Catenate[
    faultLocation[{"Idle", #[[2]], #[[3]]}, #[[1]], {#[[3]]}, depolarizingOutcomes[rates["Idle"], 1]] & /@ circuitIdleSlots[instr, nq]]

acceptEitherSpelling[circuitMechanisms, phenomenologicalMechanisms, idleMechanisms];

(* The three-argument form is the bare-ancilla circuit, which is what every caller
   meant before an extraction could be chosen. *)
circuitFaultMechanisms[a_Association, noise_Association, rounds_Integer] :=
    circuitFaultMechanisms[a, noise, rounds, codeExtraction[a, rounds, "BareAncilla"]]

circuitFaultMechanisms[a_Association, noise_Association, rounds_Integer, ex_Association] /; noiseLevel[noise] === "Circuit" :=
    With[{instr = ex["Instructions"], rates = noiseCircuitRates[noise]},
        Join[circuitMechanisms[instr, rates], idleMechanisms[instr, ex["Qubits"], rates]]
    ]

circuitFaultMechanisms[a_Association, noise_Association, rounds_Integer, ex_Association] :=
    phenomenologicalMechanisms[ex["Instructions"], a, noise, rounds, ex["BlockSizes"]]


(* ---- what a fault does ---- *)

(* Detector vector of a syndrome record: first round bare, later rounds
   differenced, and a final difference against the noiseless readout of whatever
   Pauli survives on the data. *)
recordDetectors[_, _, 0, _] := {}   (* a code without checks *)
recordDetectors[record_List, finalSyndrome_List, m_Integer, rounds_Integer] := With[
    {blocks = Partition[record[[;; rounds m]], m]},
    Join[First[blocks], Flatten[BitXor[Rest[blocks], Most[blocks]]], BitXor[finalSyndrome, Last[blocks]]]
]

(* What each set of faults does, {detectors, logical flips, heralds} for each set.  All
   the sets go through the circuit in one pass, as the bits of wide integers.

   The Pauli a set leaves on the data is read through the code's label matrix: the first
   m bits are the syndrome a perfect final round would see, the rest are the logical
   class, i.e. which logical operators the survivor anticommutes with.  The block sizes
   say how many measurements each generator has in a round, whose parity is its syndrome
   bit.  Heralds need no differencing: a verification check reads 0 when nothing goes
   wrong, so the raw outcome already is the "something is wrong" bit. *)
faultEffectsBatch[_Association, _List, _Integer, _Integer, _Integer, {}, _List] := {}

faultEffectsBatch[a_Association, instr_List, nq_Integer, m_Integer, rounds_Integer, faultSets_List, blocks_List] := Replace[
    framePropagateBatch[instr, nq, faultSets],
    run_Association :> With[
        {frame = run["Frame"]},
        {labels = codeErrorLabels[a, Join[frame[[1, All, ;; a["Qubits"]]], frame[[2, All, ;; a["Qubits"]]], 2]]},
        MapThread[
            {recordDetectors[recordSyndromes[#1, blocks, rounds], #2[[;; m]], m, rounds], #2[[m + 1 ;;]], #3} &,
            {run["Record"], labels, run["Heralds"]}
        ]
    ]
]


(* ---- assembling the model ---- *)

(* THE TABLE OF AN EXPERIMENT, whatever its circuit was made from: one row for each outcome of each
   location, with the detectors, the logical values and the rejecting parities it flips.  more[keep] adds
   what else there is to say, for the rows that are kept.

   Two kinds of row are dropped.  Outcomes that flip nothing: they belong to the probability that nothing
   happens.  An outcome that fires no detector but does flip a logical value is kept: it is an
   undetectable logical fault, and the fewest faults that make one is the circuit-level distance.  And
   outcomes of probability zero, exact or decimal, since a rule that does not read probabilities could
   choose them.  A symbolic rate is never dropped, since nothing can be concluded about it. *)
faultTable[mechanisms_List, effects_List, more_] := With[
    {keep = Pick[Range[Length[mechanisms]], MapThread[effectfulQ, {Lookup[mechanisms, "Probability", {}], effects}]]},
    <|
        "DetectorMatrix" -> effects[[keep, 1]],
        "ObservableMatrix" -> effects[[keep, 2]],
        "HeraldMatrix" -> effects[[keep, 3]],
        (* the default matters when nothing is kept: Lookup reads an empty list as an empty
           association, not as a list of none *)
        "Probabilities" -> Lookup[mechanisms[[keep]], "Probability", {}],
        "Locations" -> Lookup[mechanisms[[keep]], "Location", {}],
        more[keep]
    |>
]

(* A code measured for a number of rounds.  The final reading of the checks has no errors.  When no reading
   has errors it repeats the last round, so it is left out: perfect checks are the smallest
   experiment of this kind. *)
codeDetectorModel[a_Association, noise_Association, rounds_Integer] :=
    codeDetectorModel[a, noise, rounds, "BareAncilla"]

codeDetectorModel[a_Association, noise_Association, rounds_Integer, mode_String] :=
    qecMemoKey[codeDetectorModel[a, noise, rounds, mode]] = With[
    {ex = codeExtraction[a, rounds, mode], m = codeStabilizerCount[a]},
    {mechanisms = circuitFaultMechanisms[a, noise, rounds, ex], detectors = If[noiseLevel[noise] === "CodeCapacity", rounds, rounds + 1] m},
    Replace[
        faultEffectsBatch[a, ex["Instructions"], ex["Qubits"], m, rounds, Lookup[mechanisms, "Faults", {}], ex["BlockSizes"]],
        effects_List :> faultTable[mechanisms, MapAt[Take[#, detectors] &, effects, {All, 1}], <|
            "Heralds" -> Count[ex["Instructions"], {"MH", ___}],
            "Detectors" -> detectors,
            "Observables" -> 2 codeLogicalQubits[a],
            "Rounds" -> rounds,
            "Checks" -> m,
            "Code" -> a,
            "Noise" -> noise,
            "Extraction" -> mode,
            (* {qubit, {x, z}}: with one round of perfect checks a correction is a Pauli on the data *)
            If[detectors === m, "Errors" -> Lookup[mechanisms[[#]], "Faults", {}][[All, 1, {2, 3}]], Nothing]
        |> &]
    ]
]

(* one round whose checks are read without error: the only record there is, is one syndrome *)
oneCycleQ[m_Association] := Lookup[m, "Rounds"] === 1 && noiseLevel[Lookup[m, "Noise", <|"Level" -> "Circuit"|>]] === "CodeCapacity"

(* A row that only trips a herald is NOT effectless: it discards the shot, which is
   an outcome the rate has to account for.  So the filter looks at all three. *)
effectfulQ[p_, effect_List] := ! zeroRateQ[p] && ! AllTrue[Flatten[effect], # === 0 &]


(* ---- construction ---- *)

(* THE DEFAULT NUMBER OF ROUNDS is the distance of the code, so that a history of wrong readouts
   is as long as a chain of data errors (Dennis, Kitaev, Landahl, Preskill,
   arXiv:quant-ph/0110143).  This is not the criterion of fault-tolerant error correction of
   Got26 sec. 12.2.2, which asks for t + 1 agreeing syndromes in a row and needs up to (t + 1)^2
   repetitions; "Rounds" sets another number. *)
defaultRounds[a_Association] := Replace[codeDistance[a], {d_Integer ? Positive :> d, _ -> 1}]

Options[QECDetectorModel] = {"Extraction" -> "BareAncilla", "Basis" -> All, "Results" -> "AllChecks"};

(* A model is checked again whenever it is evaluated, so one whose rates were made
   impossible by substitution, as dem /. p -> 2, is refused with the reason its noise
   gives.  The noise record is what is checked, not the rows: outcomes that do nothing
   are not among the rows, yet they count towards what a location can add up to. *)
QECDetectorModel[a_Association] /; ! ratesValidQ[a] := ratesChecked[modelAgain, a]

(* the same experiment with the noise the record now holds, its faults worked out afresh *)
modelAgain[a_Association] := QECDetectorModel[QECCode[a["Code"]], a["Noise"], a["Rounds"],
    "Extraction" -> a["Extraction"], "Basis" -> Lookup[a, "Basis", All], "Results" -> Lookup[a, "Results", "AllChecks"]]

(* The rates of any record that carries a noise model ("Noise") or the one rate of a
   circuit read from Stim ("Rate"): whether they are possible, and when they are not, the
   object with the rounding of its noise taken out, or the refusal. *)
ratesValidQ[a_Association] :=
    (! AssociationQ[Lookup[a, "Noise"]] || noiseValidQ[a["Noise"]]) && probabilityQ[Lookup[a, "Rate", 0]]

ratesChecked[head_, a_Association] := If[probabilityQ[Lookup[a, "Rate", 0]],
    Replace[noiseRecord[a["Noise"]], n_Association :> head[Append[a, "Noise" -> n]]],
    qecMessageFailure[QECCircuit::rate, a["Rate"]]
]

QECDetectorModel[code_QECCode, spec_ ? noiseQ, opts : OptionsPattern[]] := QECDetectorModel[code, spec, defaultRounds[First[code]], opts]

QECDetectorModel[QECCode[a_Association], spec_ ? noiseQ, rounds : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] := With[
    {mode = OptionValue["Extraction"], basis = OptionValue["Basis"], results = OptionValue["Results"]},
    withNoise[spec, Function[noise, Replace[memoryRefusal[a, noise, rounds, mode, basis, results], None :>
        QECDetectorModel[demRestrictBasis[codeDetectorModel[a, noise, rounds, mode], basis, results]]]]]
]


(* ---- a memory in one basis ---- *)

(* The same experiment with one readout scored: the wrong Zbar results, or the wrong Xbar
   results.  It is an exact marginal of the full model: keep the observables of that readout
   and drop the rows left empty.

   WHICH RESULTS THE DECISION USES is stated apart from the readout.  "AllChecks" keeps every
   detector.  The checks of the other type help too: a Y fault trips checks of both types, so
   its Z part tells where its X part is.  "ReadoutChecks" is the restriction, on a CSS code,
   to the checks of the type of the readout, the only ones that see the errors which change
   it.  The decision then never does better.  It can have fewer detectors, so experiments of
   more rounds or qubits are in reach. *)
demRestrictBasis[a_Association, All, _ : "AllChecks"] := a

demRestrictBasis[a_Association, basis : "X" | "Z", results_ : "AllChecks"] := qecMemoKey[demRestrictBasis[a, basis, results]] = With[
    {read = readoutColumns[a["Code"], basis, results]},
    {dets = Flatten[Outer[Plus, Range[0, a["Detectors"] - 1, Max[a["Checks"], 1]], First[read]]], obs = Last[read]},
    {dm = matrixColumns[a["DetectorMatrix"], dets], om = matrixColumns[a["ObservableMatrix"], obs], hm = a["HeraldMatrix"]},
    {rows = Select[Range[Length[dm]], MemberQ[dm[[#]], 1] || MemberQ[om[[#]], 1] || MemberQ[hm[[#]], 1] &]},
    Join[a, <|
        "DetectorMatrix" -> dm[[rows]],
        "ObservableMatrix" -> om[[rows]],
        "HeraldMatrix" -> hm[[rows]],
        "Probabilities" -> a["Probabilities"][[rows]],
        "Locations" -> a["Locations"][[rows]],
        If[KeyExistsQ[a, "Errors"], "Errors" -> a["Errors"][[rows]], Nothing],
        "Detectors" -> Length[dets],
        "Observables" -> Length[obs],
        "Basis" -> basis,
        "Results" -> results
    |>]
]

(* {checks, logical values} through which one round is read, by their numbers *)
readoutColumns[a_Association, All, _] := {Range[codeStabilizerCount[a]], Range[2 codeLogicalQubits[a]]}
readoutColumns[a_Association, basis_, results_] := {
    If[results === "ReadoutChecks", Flatten[Position[codeCheckTypes[a], basis]], Range[codeStabilizerCount[a]]],
    If[basis === "X", 0, codeLogicalQubits[a]] + Range[codeLogicalQubits[a]]}

matrixColumns[{}, _] := {}
matrixColumns[mat_List, cols_List] := mat[[All, cols]]


(* ---- properties ---- *)

$detectorProperties = {
    "DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Probabilities", "Locations",
    "Detectors", "Observables", "Heralds", "Rounds", "Checks", "Faults", "Code", "Noise",
    "LocationCounts", "UndetectableFaults", "DetectorRates", "ObservableRates",
    "HeraldRates", "PostSelectedQ", "Extraction", "Basis", "Results",
    "LogicalErrorRate", "Acceptance", "Failure", "Stim", "Properties"
};

(* How often each detector fires, exactly.  A detector fires when an odd number of
   the mechanisms touching it fire.  In closed form, one factor per independent location:

       P(odd) = (1 - prod_locations (1 - 2 sum_(i in location, i touches d) p_i)) / 2

   the inner sum being over the mutually exclusive outcomes of that one location.
   Exact, symbolic if the rates are, and the natural quantity to check an external
   simulator against: it is basis-free and every detector is a separate test.

   For numbers the even and odd probabilities are carried from location to location
   instead, by sums of products of probabilities.  Nothing is subtracted from one at the
   end, so a very small rate keeps all its digits. *)
(* ONE LOCATION ADDED to the distribution v over the effects x of the faults so far: nothing
   happens with probability rest, and outcome i, of effect keys[[i]], with probability
   ps[[i]],

       P'[x] = rest P[x] + sum_i ps_i P[x xor keys_i] .

   Every exact route adds its locations by this step; red reduces each term, for modular
   arithmetic. *)
convolutionStep[v_, rest_, keys_, ps_, red_ : Identity] := With[{r = Range[0, Length[v] - 1]},
    red[rest v + Total[MapThread[red[#2 v[[BitXor[r, #1] + 1]]] &, {keys, ps}]]]]

(* THE PARITY OF INDEPENDENT FAULTS: {even, odd} after one more location whose outcomes that
   count have probability s, given as {1 - s, s}.  Only positive terms are added. *)
oddEvenStep[{even_, odd_}, {none_, s_}] := {even none + odd s, even s + odd none}

(* The parity of all of them.  Exact symbolic rates give the product (1 - prod_i (1 - 2 s_i)) / 2.
   Beside decimals that difference would lose a small number put in for a symbol, so there the
   numeric rates are put together first, and m equal symbolic ones as a sum over their odd and
   even subsets.  Each different rate doubles that expression, so it is kept to six of them. *)
oddParityRate[a_Association, column_List] := With[
    {rates = Function[rows, Total[a["Probabilities"][[Select[rows, column[[#]] === 1 &]]]]] /@ demGroups[a]},
    {numeric = Fold[oddEvenStep, {1, 0}, {1 - #, #} & /@ Select[rates, NumericQ]], symbolic = Tally[Select[rates, ! NumericQ[#] &]]},
    If[ symbolic === {} || decimalQ[rates] && Length[symbolic] <= 6,
        Last @ Fold[oddEvenStep, numeric, equalParity @@@ symbolic],
        With[{s = Last[numeric], rest = Times @@ ((1 - 2 #1)^#2 & @@@ symbolic)}, s + (1 - 2 s) (1 - rest) / 2]
    ]
]

(* {even, odd} for m independent faults of probability s each *)
equalParity[s_, m_Integer] := Total[Table[Binomial[m, k] s^k (1 - s)^(m - k), {k, #, m, 2}]] & /@ {0, 1}

(* One parity rate per column; a model with no rows has every rate zero. *)
parityRates[_Association, {}, count_Integer] := ConstantArray[0, count]
parityRates[a_Association, mat_List, count_Integer] := Table[oddParityRate[a, mat[[All, k]]], {k, count}]

detectorFiringRates[a_Association] := parityRates[a, a["DetectorMatrix"], a["Detectors"]]
heraldFiringRates[a_Association] := parityRates[a, a["HeraldMatrix"], a["Heralds"]]
observableFlipRates[a_Association] := parityRates[a, a["ObservableMatrix"], a["Observables"]]


detectorData[QECDetectorModel[a_Association]] := a

QECDetectorModel[_Association]["Properties"] := $detectorProperties

QECDetectorModel[a_Association][prop : ("DetectorMatrix" | "ObservableMatrix" |
    "HeraldMatrix" | "Probabilities" | "Locations" | "Detectors" | "Observables" |
    "Heralds" | "Rounds" | "Checks")] := a[prop]

(* Whether any of the circuit's measurements is a herald, i.e. whether a rate computed
   from this model is conditional on acceptance. *)
QECDetectorModel[a_Association]["PostSelectedQ"] := a["Heralds"] > 0
QECDetectorModel[a_Association]["Extraction"] := Lookup[a, "Extraction", "BareAncilla"]
QECDetectorModel[a_Association]["Basis"] := Lookup[a, "Basis", All]
QECDetectorModel[a_Association]["Results"] := Lookup[a, "Results", "AllChecks"]

QECDetectorModel[a_Association]["Faults"] := Length[a["Probabilities"]]
(* a model read from a circuit has no code and no noise model of its own *)
QECDetectorModel[a_Association]["Code"] := Replace[Lookup[a, "Code", Missing["NotApplicable"]], c_Association :> QECCode[c]]
QECDetectorModel[a_Association]["Noise"] := Replace[Lookup[a, "Noise", Missing["NotApplicable"]], n_Association :> noiseDescription[n]]
QECDetectorModel[a_Association]["LocationCounts"] := Counts[First /@ DeleteDuplicates[a["Locations"]]]
QECDetectorModel[a_Association]["DetectorRates"] := detectorFiringRates[a]
QECDetectorModel[a_Association]["ObservableRates"] := observableFlipRates[a]
QECDetectorModel[a_Association]["HeraldRates"] := heraldFiringRates[a]

(* An exact sum over the patterns of a model, or a table of them, needs 2^bits numbers: the
   refusal when that is past the limit, or None. *)
patternsRefusal[a_Association ? oneCycleQ] := If[2^demBits[a] > $QECExactDetectorLimit,
    qecMessageFailure[QECLogicalErrorRate::mlneedsall, 2^demBits[a], "$QECExactDetectorLimit", $QECExactDetectorLimit],
    None
]
patternsRefusal[a_Association] := If[2^demBits[a] > $QECExactDetectorLimit,
    qecMessageFailure[QECLogicalErrorRate::detbig, a["Detectors"], a["Observables"] + Lookup[a, "Heralds", 0], 2^demBits[a], $QECExactDetectorLimit],
    None
]

(* The rate this model implies, with the default decoder -- the same number
   QECLogicalErrorRate[code, noise] gives at this level, and here the natural home of the
   post-selected report: the acceptance is a property of the heralds, which are a property
   of the model.  Exact; a sample count estimates it. *)
(* A model read from a circuit written in Stim's format has no code. *)
demCodeFreeQ[a_Association] := ! KeyExistsQ[a, "Code"]

(* The model's own decoder is the default one, the most probable class.  A refusal is not
   remembered, since it depends on the size limits of the moment. *)
demExactReport[a_Association] := demExactReport[a, $QECExactDetectorLimit]
demExactReport[a_Association, limit_] := Replace[demDecoderReport[a, Automatic], r_Association /; ! FailureQ[r["Rate"]] :> (qecMemoKey[demExactReport[a, limit]] = r)]

demSampledReport[a_Association, _Integer] /; ! recordNumericQ[a] :=
    qecMessageFailure[QECLogicalErrorRate::symbolicshots]

demSampledReport[a_Association, count_Integer] := demSampledReport[a, count, Automatic, Automatic]

(* The exact report of a decoder on a model, from its table.  For the maximum-likelihood
   decoder it also counts the syndromes whose two best classes differ by less than machine
   arithmetic can resolve ("NearTies"). *)
demTableReport[a_Association, table_, dec_, cycles_Integer : 1] := Replace[
    rateReport[demExactFailure[a, table, cycles], None],
    r_Association :> Join[r, nearTieCount[a, dec]]
]
nearTieCount[a_Association, Automatic | "MaximumLikelihood"] := nearTieCount[a, {"MaximumLikelihood", Automatic}]
nearTieCount[a_Association, {"MaximumLikelihood", ref_}] := KeyTake[demMaximumLikelihoodData[a, ref], "NearTies"]
(* a decoder that is given was chosen with its own noise and between whole classes, whatever
   readout is scored *)
nearTieCount[_, QECDecoder[d_Association]] /; d["Method"] === "MaximumLikelihood" :=
    nearTieCount[If[KeyExistsQ[d, "Model"], d["Model"], codeDetectorModel[d["Code"], d["Noise"], 1]], "MaximumLikelihood"]
nearTieCount[_, _] := <||>

demDecoderReport[a_Association, dec_] := withDecision[a, dec, Lookup[a, "Basis", All]] @ If[bestEverywhereQ[a, dec],
    demBestReport[a],
    With[{table = demTableFor[a, dec]}, If[FailureQ[table], table, demTableReport[a, table, dec]]]
]

demReportPart[r_Association, key_String] := r[key]
demReportPart[r_, _] := r

(* A model with no observable has no logical readout to get wrong; its acceptance is still
   the probability that every herald is quiet. *)
demAcceptance[a_Association] /; Lookup[a, "Heralds", 0] === 0 := 1
demAcceptance[a_Association] := With[{none = ConstantArray[{}, Length[a["Probabilities"]]]},
    demReportPart[
        demExactFailure[Join[a, <|"DetectorMatrix" -> none, "Detectors" -> 0, "ObservableMatrix" -> none, "Observables" -> 0|>], <|0 -> 0|>],
        "Acceptance"]
]
QECDetectorModel::nological = "The detector model has no logical observable, so it has no logical error rate. \"Acceptance\" is still defined.";

QECDetectorModel[a_Association]["LogicalErrorRate" | "Failure", ___] /; a["Observables"] === 0 :=
    qecMessageFailure[QECDetectorModel::nological]

QECDetectorModel[a_Association]["LogicalErrorRate"] := demReportPart[demExactReport[a], "Rate"]
QECDetectorModel[a_Association]["LogicalErrorRate", All] := demExactReport[a]
QECDetectorModel[a_Association]["LogicalErrorRate", count_Integer ? Positive] :=
    demReportPart[demSampledReport[a, count], "Rate"]
QECDetectorModel[a_Association]["LogicalErrorRate", count_Integer ? Positive, All] := demSampledReport[a, count]
(* The rate of any decoder on this model: a QECDecoder, a decoder name as the rate's
   "Decoder" option takes it, or a table from detector patterns to observable flips.
   A pattern the table leaves out is undecodable and counts as a failure. *)
QECDetectorModel[a_Association]["LogicalErrorRate", dec : Except[_Integer | All]] :=
    demReportPart[demDecoderReport[a, dec], "Rate"]
QECDetectorModel[a_Association]["LogicalErrorRate", dec : Except[_Integer | All], All] := demDecoderReport[a, dec]
QECDetectorModel[a_Association]["Acceptance"] := demAcceptance[a]
QECDetectorModel[a_Association]["Failure"] := demReportPart[demExactReport[a], "Failure"]

(* Faults that no detector can see and that no verification rejects.  Their existence is not a bug: they are the
   circuit-level analogue of a logical operator, and how many faults it takes to
   build one is the circuit-level distance. *)
QECDetectorModel[a_Association]["UndetectableFaults"] :=
    Pick[a["Locations"], AllTrue[#, # === 0 &] & /@ (Join @@@ Transpose[{a["DetectorMatrix"], a["HeraldMatrix"]}])]



(* ---- formatting ---- *)

QECDetectorModel /: MakeBoxes[obj : QECDetectorModel[a_Association] /; KeyExistsQ[a, "DetectorMatrix"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECDetectorModel,
        obj,
        ArrayPlot[If[a["DetectorMatrix"] === {}, {{0}}, a["DetectorMatrix"]],
            ColorRules -> {0 -> White, 1 -> RGBColor[0.15, 0.5, 0.65]},
            ImageSize -> {Automatic, 34}, Frame -> False],
        {
            BoxForm`SummaryItem[{"Faults: ", Length[a["Probabilities"]]}],
            BoxForm`SummaryItem[{"Detectors: ", a["Detectors"]}],
            BoxForm`SummaryItem[{"Rounds: ", Lookup[a, "Rounds", "-"]}]
        },
        {
            BoxForm`SummaryItem[{"Level: ", noiseLevel[Lookup[a, "Noise", <|"Level" -> "Circuit"|>]]}],
            BoxForm`SummaryItem[{"Observables: ", a["Observables"]}],
            BoxForm`SummaryItem[{"Locations: ", Counts[First /@ a["Locations"]]}]
        },
        form,
        "Interpretable" -> False
    ]
