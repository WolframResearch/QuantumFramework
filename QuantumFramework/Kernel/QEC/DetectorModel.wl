(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECDetectorModel]

PackageScope[detectorData]
PackageScope[demExactReport]
PackageScope[demTableReport]
PackageScope[demReportPart]
PackageScope[tableColumns]
PackageScope[modelNoise]
PackageScope[nearTieCount]
PackageScope[codeDetectorModel]
PackageScope[tableOfForm]
PackageScope[demCodeFreeQ]
PackageScope[demAcceptance]
PackageScope[patternsRefusal]
PackageScope[ratesValidQ]
PackageScope[impossibleRate]
PackageScope[completeRates]
PackageScope[placeRates]
PackageScope[placeTotals]
PackageScope[sameFaultsQ]
PackageScope[sameRatesQ]
PackageScope[nonzeroRows]
PackageScope[descriptionHoldsQ]
PackageScope[tableProblem]
PackageScope[experimentProblem]
PackageScope[describedTable]
PackageScope[perfectChecksQ]
PackageScope[partsOfRowsQ]
PackageScope[ratesChecked]
PackageScope[demRestrictBasis]
PackageScope[experimentTable]
PackageScope[faultTable]
PackageScope[oneCycleQ]
PackageScope[experimentRounds]
PackageScope[readoutColumns]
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
   other.  Decoding and exact rates read this table, and so does sampling, except in one round of
   perfect checks with the same noise on every qubit (Memory.wl).  The table is made from the circuit with its noise in place
   (CircuitNoise.wl).

   Decoding the changes of the syndrome over all rounds is due to Dennis, Kitaev, Landahl and
   Preskill, arXiv:quant-ph/0110143; the table with its error model is that of Gidney,
   arXiv:2103.02202.  The book instead repeats until t + 1 syndromes agree (sec. 12.2.2-12.2.3),
   and its proofs of fault tolerance do not carry over. *)

QECDetectorModel::usage = "QECDetectorModel[code, noise] gives the detector error model of a code under any noise, over the default number of rounds: one round for perfect checks, and otherwise the distance of the code, or one round when the distance is not a finite positive integer.\nQECDetectorModel[code, noise, r] uses r rounds of syndrome extraction followed by one noiseless readout.\nEach row is an elementary fault, with the detectors it fires and the logical observables it flips.\ndem[\"LogicalErrorRate\"] gives the exact rate of the default decision, the most probable flip given all the results; dem[\"LogicalErrorRate\", dec] gives that of dec, a QECDecoder, a decoder name, or a table from detector patterns to observable flips.\nThe option \"Basis\" -> \"Z\" or \"X\" scores one readout; the option \"Results\" says which results the decision may use, \"AllChecks\" by default, or \"ReadoutChecks\", those of the checks that see the errors which change this readout.\ndem[prop] gives a property; dem[\"Properties\"] lists them.\nQECDetectorModel[<|\"DetectorMatrix\" -> d, \"ObservableMatrix\" -> l, \"Probabilities\" -> p|>] is a table that was measured: row i of d says which results fault i changes, row i of l which logical values it flips, and p[[i]] is its probability. The faults are independent. With \"Locations\" -> {label1, label2, ...}, faults with the same label exclude each other. A decoder made from it decides for a circuit with as many results and logical values, in the same order.";

QECDetectorModel::twice = "The decoder table has two different answers for the results `1`, once written as a list and once as an integer.";
QECDetectorModel::table = "A decoder table maps detector patterns (0/1 lists of length `1`, or their integers) to observable flips (0/1 lists of length `2`, or their integers).";
QECDetectorModel::entries = "This is not a table of faults: `1`. A table is stated as <|\"DetectorMatrix\" -> the results that each fault changes, \"ObservableMatrix\" -> the logical values that it flips, \"Probabilities\" -> the probabilities|>, with one row of 0 and 1 for each fault. \"Locations\" gives the same label to faults that exclude each other, and \"HeraldMatrix\" says which faults make a run be rejected.";
QECDetectorModel::ownrates = "The probabilities of this table are not those of the noise that it names, so its rounds cannot be corrected one by one. Use the default decision, which reads the results of all rounds together, or a decoder made from this table, as QECDecoder[table, \"Method\" -> \"Matching\"].";
QECDetectorModel::othermodel = "The decoder was made for another experiment. What differs: `1`. A decoder decides for the same code, rounds, readout and results; only the rates may differ.";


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

   Outcomes that flip nothing have no row: for the results they belong to the probability that nothing
   happens.  Their probabilities stand apart, under "WithoutEffect", since they count towards what a
   location adds up to and towards its physical error rate.  An outcome that fires no detector but does
   flip a logical value has a row: it is an undetectable logical fault, and the fewest faults that make
   one is the circuit-level distance.  Outcomes of probability zero, exact or decimal, are dropped, since
   a rule that does not read probabilities could choose them.  A symbolic rate is never dropped, since
   nothing can be concluded about it. *)
faultTable[mechanisms_List, effects_List, more_] := With[
    {possible = Pick[Range[Length[mechanisms]], zeroRateQ /@ Lookup[mechanisms, "Probability", {}], False]},
    {keep = Select[possible, effectfulQ[effects[[#]]] &]},
    {rest = mechanisms[[Complement[possible, keep]]]},
    <|
        "DetectorMatrix" -> effects[[keep, 1]],
        "ObservableMatrix" -> effects[[keep, 2]],
        "HeraldMatrix" -> effects[[keep, 3]],
        (* the default matters when nothing is kept: Lookup reads an empty list as an empty
           association, not as a list of none *)
        "Probabilities" -> Lookup[mechanisms[[keep]], "Probability", {}],
        "Locations" -> Lookup[mechanisms[[keep]], "Location", {}],
        "WithoutEffect" -> <|"Locations" -> Lookup[rest, "Location", {}], "Probabilities" -> Lookup[rest, "Probability", {}]|>,
        more[keep]
    |>
]

(* A code measured for a number of rounds.  The final reading of the checks has no errors.  When no reading
   has errors it repeats the last round, so it is left out: perfect checks are the smallest
   experiment of this kind. *)
codeDetectorModel[a_Association, noise_Association, rounds_Integer] :=
    codeDetectorModel[a, noise, rounds, "BareAncilla"]

(* checks without errors give the same results however they are measured, and no run is rejected *)
codeDetectorModel[a_Association, noise_Association, rounds_Integer, mode : Except["BareAncilla", _String]] /; noiseLevel[noise] === "CodeCapacity" :=
    Replace[codeDetectorModel[a, noise, rounds, "BareAncilla"], model_Association :> Append[model, "Extraction" -> mode]]

codeDetectorModel[a_Association, noise_Association, rounds_Integer, mode_String] :=
    qecMemoKey[codeDetectorModel[a, noise, rounds, mode]] = With[{form = rateSymbols[noise]}, {table = tableOfForm[a, First[form], rounds, mode]}, Join[
        table,
        <|"Probabilities" -> (table["Probabilities"] /. Last[form]), "WithoutEffect" -> MapAt[ReplaceAll[Last[form]], table["WithoutEffect"], "Probabilities"],
          "Code" -> a, "Noise" -> noise, "Extraction" -> mode|>
    ]]

(* WHAT EACH FAULT DOES does not depend on how probable it is.  So the table is made once with a symbol for each
   rate of the noise that is not zero, and the rates are put in afterwards. *)
tableOfForm[a_Association, form_Association, rounds_Integer, mode_String] := qecMemoKey[tableOfForm[a, form, rounds, mode]] = With[
    {ex = codeExtraction[a, rounds, mode]},
    KeyDrop[experimentTable[a, noisyCircuit[a, form, rounds, ex], ex, rounds, noiseLevel[form] === "CodeCapacity"], "Code"]
]

(* {the record with \[FormalR][i] for its i-th rate, the rules that put the rates back} *)
rateSymbols[noise_Association] := With[
    {record = If[elementNoiseQ[noise],
        Append[KeyTake[noise, {"Level", "MeasurementError"}], "Elements" -> (KeyTake[#, {"Qubits", "Paulis", "Probabilities"}] & /@ noise["Elements"])],
        KeyTake[noise, {"Level", "Probabilities", "MeasurementError", "Rates"}]]},
    {places = Select[ratePlaces[record], ! zeroRateQ[Extract[record, #]] &]},
    {symbols = Array[\[FormalR], Length[places]]},
    {ReplacePart[record, Thread[places -> symbols]], Thread[symbols -> (Extract[record, #] & /@ places)]}
]
ratePlaces[record_Association] := Join[
    If[KeyExistsQ[record, "MeasurementError"], {{Key["MeasurementError"]}}, {}],
    Table[{Key["Probabilities"], i}, {i, Length[Lookup[record, "Probabilities", {}]]}],
    {Key["Rates"], Key[#]} & /@ Keys[Lookup[record, "Rates", <||>]],
    Catenate[MapIndexed[Function[{element, j}, Table[{Key["Elements"], First[j], Key["Probabilities"], i}, {i, Length[element["Probabilities"]]}]], Lookup[record, "Elements", {}]]]
]

(* The table of a circuit with its noise in place.  The extraction ex says how many qubits there
   are and how many measurements are behind each check; perfectQ, that no reading has errors. *)
experimentTable[a_Association, circuit_List, ex_Association, rounds_Integer, perfectQ_] := With[
    {mechanisms = noiseLocations[circuit], instr = noiselessCircuit[circuit], m = codeStabilizerCount[a]},
    {detectors = If[perfectQ, rounds, rounds + 1] m},
    Replace[
        faultEffectsBatch[a, instr, ex["Qubits"], m, rounds, Lookup[mechanisms, "Faults", {}], ex["BlockSizes"]],
        effects_List :> faultTable[mechanisms, MapAt[Take[#, detectors] &, effects, {All, 1}], <|
            "Heralds" -> Count[instr, {"MH", ___}],
            "Detectors" -> detectors,
            "Observables" -> 2 codeLogicalQubits[a],
            "Rounds" -> rounds,
            "Checks" -> m,
            "PerfectChecks" -> perfectQ,
            "Code" -> a,
            (* {qubit, {x, z}} of every qubit it hits: with one round of perfect checks a correction is a
               Pauli on the data *)
            If[detectors === m, "Errors" -> Lookup[mechanisms[[#]], "Faults", {}][[All, All, {2, 3}]], Nothing]
        |> &]
    ]
]

(* Whether the checks of an experiment are read without error.  A table says it itself, since its results mean
   the same whatever its probabilities are. *)
perfectChecksQ[e_Association] := If[KeyExistsQ[e, "DetectorMatrix"], TrueQ[Lookup[e, "PerfectChecks"]],
    AssociationQ[Lookup[e, "Noise"]] && noiseLevel[e["Noise"]] === "CodeCapacity"]

(* one round of them: the only record there is, is one syndrome *)
oneCycleQ[m_Association] := Lookup[m, "Rounds"] === 1 && perfectChecksQ[m]

(* A row that only trips a herald is NOT effectless: it discards the shot, which is
   an outcome the rate has to account for.  So the filter looks at all three. *)
effectfulQ[effect_List] := ! AllTrue[Flatten[effect], # === 0 &]


(* ---- the table as it stands ---- *)

(* A TABLE OF FAULTS AS IT STANDS DECIDES EVERYTHING that is calculated from it: what each fault does, how
   probable it is, and which faults exclude each other.  Entries can be put in by hand, such as measured
   probabilities, and then the noise that the table was made from says nothing about it any more.  So a
   description of noise stays in a table only as long as it gives exactly this table, and is dropped otherwise.
   Whatever reads the description can therefore rely on it. *)

(* THE ONE COMPARISON of two tables: the faults that can happen, in order, with the results, the logical values
   and the rejecting parities each one flips, its location and its probability. *)
sameFaultsQ[a_Association, b_Association] := With[{rows = possibleFaults /@ {a, b}},
    FreeQ[rows, $Failed] && Most[First[rows]] === Most[Last[rows]] && sameRatesQ[Last[First[rows]], Last[Last[rows]]]]
possibleFaults[a_Association] := With[{entries = Lookup[a, {"DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Locations", "Probabilities"}]},
    If[AllTrue[entries, ListQ] && SameQ @@ Length /@ entries,
        With[{rows = nonzeroRows[Last[entries]]}, If[Length[rows] === Length[Last[entries]], entries, #[[rows]] & /@ entries]],
        $Failed]]
nonzeroRows[ps_List] := Pick[Range[Length[ps]], zeroRateQ /@ ps, False]

(* The same rates, however they are written: 1 - p - 1/10 is 9/10 - p, and p/(1 + p) is 1 - 1/(1 + p).  They are
   compared as expressions in the symbols.  Decimals are the same if every coefficient is, up to rounding. *)
sameRatesQ[ps_List, qs_List] := Length[ps] === Length[qs] && (ps === qs || AllTrue[DeleteDuplicates[Transpose[{ps, qs}]], sameRateQ])
sameRateQ[{p_, q_}] := p === q || With[{exact = Expand[exactRates[{p, q}]]},
    {difference = Expand[First[exact] - Last[exact]]},
    difference === 0 || TrueQ[PossibleZeroQ[difference]] || decimalQ[{p, q}] && withinRoundingQ[coefficientsByForm /@ exact, {p, q}]]
coefficientsByForm[x_] := GroupBy[Replace[summands[x], {Times[n_ ? NumericQ, rest__] :> {n, Times[rest]}, n_ ? NumericQ :> {n, 1}, rest_ :> {1, rest}}, {1}], Last -> First, Total]
withinRoundingQ[{c1_Association, c2_Association}, given_] := With[{rounding = numberRounding[N[1, Min[decimalPrecision[given], 100]]]},
    AllTrue[Union[Keys[c1], Keys[c2]], With[{x = Lookup[c1, #, 0], y = Lookup[c2, #, 0]}, TrueQ[Abs[x - y] <= rounding Max[Abs[x], Abs[y]]]] &]]

(* the table that the description in a table gives, or None where it gives none *)
describedTable[a_Association] := With[{e = Join[<|"Extraction" -> "BareAncilla", "Basis" -> All, "Results" -> "AllChecks"|>, KeyTake[a, $experimentKeys]]},
    If[ AssociationQ[Lookup[e, "Code"]] && TrueQ[QECCodeQ[QECCode[e["Code"]]]] && MatchQ[Lookup[e, "Rounds"], _Integer ? Positive] && choiceQ[$codeExtractions, e["Extraction"]] &&
            MatchQ[e["Basis"], All | "X" | "Z"] && MatchQ[e["Results"], "AllChecks" | "ReadoutChecks"] && readableNoiseQ[e["Noise"], e["Code"]["Qubits"]],
        If[KeyExistsQ[a, "Read"], oneTypeRead, Identity][experimentTableOf[e]],
        None]]
(* a record that noise can be written from, whatever its rates are *)
readableNoiseQ[noise_Association, n_Integer] := If[elementNoiseQ[noise],
    MatchQ[noise["Elements"], {KeyValuePattern[{"Qubits" -> {__Integer}, "Probabilities" -> {_, __}}] ...}] && Max[0, Lookup[noise["Elements"], "Qubits", {}]] <= n,
    MatchQ[noise, KeyValuePattern["Probabilities" -> {_, _, _, _}] | KeyValuePattern[{"Level" -> "Circuit", "Rates" -> _Association}]]]
readableNoiseQ[_, _] := False

(* Whether the description of the noise in a table gives exactly this table.  A circuit read from Stim says only
   how probable each fault is: every noise of it has the same rate, shared by the 1, 3 or 15 outcomes of a
   location. *)
descriptionHoldsQ[a_Association] := Which[
    KeyExistsQ[a, "Noise"], Replace[describedTable[a], {None -> False,
        t_Association :> SameQ @@ (Lookup[#, {"Detectors", "Observables", "Heralds", "Checks", "PerfectChecks", "Read"}] & /@ {a, t}) && sameFaultsQ[a, t] && sameWithoutEffectQ[a, t] &&
            (! KeyExistsQ[a, "Errors"] || ListQ[a["Errors"]] && Length[a["Errors"]] === Length[a["Probabilities"]] && a["Errors"][[nonzeroRows[a["Probabilities"]]]] === Lookup[t, "Errors"])}],
    KeyExistsQ[a, "Errors"], False,
    KeyExistsQ[a, "Rate"], KeyExistsQ[a, "Marker"] && SubsetQ[Keys[a], $tableKeys] && ListQ[Lookup[a, "Probabilities"]] && ListQ[Lookup[a, "Locations"]] && Length[a["Probabilities"]] === Length[a["Locations"]] &&
        AllTrue[DeleteDuplicates[Values[placeRates[a]]], MemberQ[{1, 3, 15}, Length[#]] && sameRatesQ[#, ConstantArray[a["Rate"] / Length[#], Length[#]]] &],
    True, True
]
sameWithoutEffectQ[a_, b_] := With[{two = Function[t, With[{w = Lookup[t, "WithoutEffect", $noneWithoutEffect]}, With[{rows = nonzeroRows[w["Probabilities"]]}, w[[All, rows]]]]] /@ {a, b}},
    First[two]["Locations"] === Last[two]["Locations"] && sameRatesQ[First[two]["Probabilities"], Last[two]["Probabilities"]]]
$noneWithoutEffect = <|"Locations" -> {}, "Probabilities" -> {}|>;

(* The table without what was said about its noise.  The faults without effect stay: other probabilities of the
   rows say nothing about them. *)
withoutDescription[a_Association] := KeyDrop[a, {"Noise", "Marker", "Rate", "Errors"}]

(* THE COMPLETE PROBABILITIES of the outcomes of each location, also of those without effect. *)
placeRates[a_Association] := With[{rest = Lookup[a, "WithoutEffect", $noneWithoutEffect]},
    GroupBy[Transpose[{Join[a["Locations"], rest["Locations"]], completeRates[a]}], First -> Last]]
completeRates[a_Association] := Join[a["Probabilities"], Lookup[a, "WithoutEffect", $noneWithoutEffect]["Probabilities"]]
(* the physical error rate of each location, the probability that anything happens there *)
placeTotals[a_Association] := Total /@ DeleteDuplicates[Values[placeRates[a]]]

(* The first probability of an outcome, or of all outcomes of one location, that is not between 0 and 1; None if
   there is none.  Decimals can add up to more than one by their rounding, exact numbers cannot.  With symbols it is
   the first that no values of them make possible together with those before it. *)
impossibleRate[a_Association] := With[{ps = Union[completeRates[a]]},
    (* no location can add up to more than the largest probability times the largest number of its outcomes *)
    If[ ps === {} || VectorQ[ps, NumericQ[#] && probabilityQ[#] &] && TrueQ[Max[ps] Max[Counts[Join[a["Locations"], Lookup[a, "WithoutEffect", $noneWithoutEffect]["Locations"]]]] <= 1],
        None,
        Replace[SelectFirst[Join[List /@ DeleteDuplicates[completeRates[a]], DeleteDuplicates[Values[placeRates[a]]]], ! possibleTogetherQ[#] &], {
            _Missing :> impossiblePlace[DeleteDuplicates[Values[placeRates[a]]]], outcomes_ :> Total[outcomes]}]]]
impossiblePlace[places_List] /; possibleForSomeValueQ[places] := None
impossiblePlace[places_List] := Total[places[[SelectFirst[Range[Length[places]], ! possibleForSomeValueQ[Take[places, #]] &]]]]
possibleTogetherQ[ps_List] := With[{total = Total[ps]},
    probabilityQ[total] || NumericQ[total] && TrueQ[Im[total] == 0 && 1 < Re[total] <= 1 + Total[numberRounding /@ Select[ps, InexactNumberQ]]]]


(* ---- construction ---- *)

(* THE DEFAULT NUMBER OF ROUNDS is the distance of the code, so that a history of wrong readouts
   is as long as a chain of data errors (Dennis, Kitaev, Landahl, Preskill,
   arXiv:quant-ph/0110143).  This is not the criterion of fault-tolerant error correction of
   Got26 sec. 12.2.2, which asks for t + 1 agreeing syndromes in a row and needs up to (t + 1)^2
   repetitions; "Rounds" sets another number. *)
defaultRounds[a_Association] := Replace[codeDistance[a], {d_Integer ? Positive :> d, _ -> 1}]

(* The rounds of an experiment: perfect checks need no repetition. *)
experimentRounds[a_Association, noise_Association, Automatic] := If[noiseLevel[noise] === "CodeCapacity", 1, defaultRounds[a]]
experimentRounds[_, _, rounds_] := rounds

Options[QECDetectorModel] = {"Extraction" -> "BareAncilla", "Basis" -> All, "Results" -> "AllChecks"};

(* A model is checked again whenever it is evaluated.  A description that does not give the table is dropped
   first.  Then one whose rates were made impossible by substitution, as dem /. p -> 2, is refused, with
   the reason that its noise gives if it has a description. *)
QECDetectorModel[a_Association] /; ! listedQ[a] := QECDetectorModel[listed[a]]
QECDetectorModel[a_Association] /; ! descriptionHoldsQ[a] := QECDetectorModel[withoutDescription[a]]
QECDetectorModel[a_Association] /; tableProblem[a] =!= None := qecMessageFailure[QECDetectorModel::entries, tableProblem[a]]
QECDetectorModel[a_Association] /; incompleteQ[a] := completedTable[a]
QECDetectorModel[a_Association] /; ! ratesValidQ[a] := ratesChecked[modelAgain, a]

(* matrices and rates are kept as lists *)
$listedKeys = {"DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Probabilities"};
listedQ[a_Association] := NoneTrue[Lookup[a, $listedKeys, {}], otherArrayQ]
otherArrayQ[x_] := ! ListQ[x] && ArrayQ[x]
listed[a_Association] := Join[a, If[otherArrayQ[#], Normal[#], #] & /@ KeyTake[a, $listedKeys]]

(* A TABLE THAT IS STATED, as one that was measured: the results that each fault changes, the logical values it
   flips, and its probability.  The counts follow from the matrices.  Every fault is independent of the others,
   unless "Locations" gives two of them the same label: then they exclude each other. *)
$tableKeys = {"DetectorMatrix", "ObservableMatrix", "HeraldMatrix", "Probabilities", "Locations", "Detectors", "Observables", "Heralds"};
ownNoiseQ[a_Association] := KeyExistsQ[a, "Noise"] || KeyExistsQ[a, "Rate"]
incompleteQ[a_Association] := ! ownNoiseQ[a] && IntersectingQ[Keys[a], $tableKeys] && ! (AllTrue[$tableKeys, KeyExistsQ[a, #] &] && freeSymbols[a["Locations"]] === {})
(* what else a stated table may say of its experiment *)
$experimentEntries = {"Code", "Rounds", "Checks", "PerfectChecks", "Basis", "Results", "Extraction", "Experiment", "PauliParts", "DetectorCoordinates", "Source"};
$tableCounts = <|"Detectors" -> "DetectorMatrix", "Observables" -> "ObservableMatrix", "Heralds" -> "HeraldMatrix"|>;
completedTable[a_Association] := With[
    {n = Length[a["Probabilities"]], matrices = Normal[Lookup[a, {"DetectorMatrix", "ObservableMatrix"}]]},
    {effects = Append[matrices, Normal[Lookup[a, "HeraldMatrix", ConstantArray[{}, n]]]],
     rest = Lookup[a, "WithoutEffect", $noneWithoutEffect]},
    {mechanisms = MapThread[<|"Probability" -> #1, "Location" -> #2|> &, {completeRates[a], locationLabels[Join[Lookup[a, "Locations", Range[n]], rest["Locations"]]]}],
     none = ConstantArray[0 First[#], Length[rest["Probabilities"]]] & /@ effects},
    QECDetectorModel[faultTable[mechanisms, Transpose[MapThread[Join, {effects, none}]],
        Join[AssociationThread[Keys[$tableCounts], Length[First[#]] & /@ effects], KeyTake[a, $experimentEntries]] &]]
]

(* A label is a list whose first entry says what it counts.  Labels that differ stay different, also when a symbol in
   them is a symbol of the rates and is replaced by a number: they are kept as text. *)
plainLabelsQ[labels_] := MatchQ[labels, {{__} ...}] && freeSymbols[labels] === {}
locationLabels[labels_List] := Which[
    plainLabelsQ[labels], labels,
    freeSymbols[labels] === {}, {"Row", #} & /@ labels,
    True, {"Row", ToString[#, InputForm]} & /@ labels]

(* a matrix without rows has as many columns as the table says *)
columnCount[a_Association, key_] := Replace[Lookup[a, $tableCounts[key], {}], {{} :> a[key], m_ :> Length[First[m]]}]

(* WHAT A TABLE SAYS OF ITS EXPERIMENT has to agree with its columns: every round has one result for each check that
   is read, and wrong readings need one reading more. *)
experimentProblem[a_Association] /; ! KeyExistsQ[a, "Code"] := Which[
    perfectChecksQ[a], "\"PerfectChecks\" needs the code whose checks were measured",
    ! SubsetQ[Keys[a], {"Rounds", "Checks"}] || MemberQ[{a["Rounds"], a["Rounds"] + 1} a["Checks"], columnCount[a, "Detectors"]], None,
    True, "its number of results is not that of its rounds and checks"]
experimentProblem[a_Association] := Which[
    ! AssociationQ[a["Code"]] || ! TrueQ[QECCodeQ[QECCode[a["Code"]]]], "\"Code\" is not a code",
    ! MatchQ[Lookup[a, "Rounds", 1], _Integer ? Positive], "\"Rounds\" is not a positive integer",
    ! MatchQ[Lookup[a, "Basis", All], All | "X" | "Z"] || ! MatchQ[Lookup[a, "Results", "AllChecks"], "AllChecks" | "ReadoutChecks"], "\"Basis\" or \"Results\" is not one of its choices",
    a["Checks"] =!= codeStabilizerCount[a["Code"]], "\"Checks\" is not the number of checks of its code",
    True, With[{read = readoutColumns[a["Code"], Lookup[a, "Basis", All], If[KeyExistsQ[a, "Read"], "ReadoutChecks", Lookup[a, "Results", "AllChecks"]]],
            readings = Lookup[a, "Rounds", 1] + If[perfectChecksQ[a], 0, 1]},
        If[ KeyExistsQ[a, "Rounds"] && columnCount[a, "Detectors"] =!= readings Length[First[read]] || columnCount[a, "Observables"] =!= Length[Last[read]] ||
                KeyExistsQ[a, "Read"] && a["Read"] =!= Flatten[Outer[Plus, a["Checks"] Range[0, readings - 1], First[read]]],
            "its numbers of results and of logical values are not those of its code, rounds and readout",
            None]]
]

(* In words, why an association is not a table of faults; None if it is one.  A table that says of which noise it
   is was made by the package. *)
tableProblem[a_Association] /; KeyExistsQ[a, "Noise"] || ! IntersectingQ[Keys[a], $tableKeys] := None
tableProblem[a_Association] := With[
    {given = Select[{"DetectorMatrix", "ObservableMatrix", "HeraldMatrix"}, KeyExistsQ[a, #] &],
     missing = Select[{"DetectorMatrix", "ObservableMatrix", "Probabilities"}, ! KeyExistsQ[a, #] &],
     rest = Lookup[a, "WithoutEffect", $noneWithoutEffect]},
    {unknown = If[incompleteQ[a], Complement[Keys[a], $tableKeys, $experimentEntries, {"WithoutEffect"}], {}]},
    Which[
        missing =!= {}, "the entry \"" <> First[missing] <> "\" is missing",
        unknown =!= {}, "it has the unknown entry " <> ToString[First[unknown], InputForm],
        ! probabilityListQ[a["Probabilities"]], "\"Probabilities\" is not a list of probabilities",
        ! MatchQ[rest, KeyValuePattern[{"Locations" -> _List, "Probabilities" -> _ ? probabilityListQ}]] || Length[rest["Locations"]] =!= Length[rest["Probabilities"]],
            "\"WithoutEffect\" does not give the locations and the probabilities of the faults without effect",
        incompleteQ[a] && a["Probabilities"] === {}, "it has no rows",
        AnyTrue[given, ! bitRowsQ[a[#]] &], "\"" <> SelectFirst[given, ! bitRowsQ[a[#]] &] <> "\" is not a matrix of 0 and 1",
        ! SameQ @@ Length /@ Lookup[a, Join[given, {"Probabilities"}, Select[{"Locations"}, KeyExistsQ[a, #] &]]],
            "its entries do not have the same number of rows",
        AnyTrue[Keys[$tableCounts], KeyExistsQ[a, #] && ! (MatchQ[a[#], _Integer ? NonNegative] && a[#] === columnCount[a, #]) &],
            "the numbers of its columns are not those that it states",
        True, experimentProblem[a]
    ]
]
probabilityListQ[ps_] := VectorQ[ps, ! ListQ[#] && FreeQ[#, _String | _Association | _Rule | $notARate] &]
bitRowsQ[m_] := m === {} || MatrixQ[m] && SubsetQ[{0, 1}, DeleteDuplicates[Flatten[Normal[m]]]]

(* the same experiment with the noise the record now holds, its faults worked out afresh *)
modelAgain[a_Association] := QECDetectorModel[QECCode[a["Code"]], a["Noise"], a["Rounds"],
    "Extraction" -> a["Extraction"], "Basis" -> Lookup[a, "Basis", All], "Results" -> Lookup[a, "Results", "AllChecks"]]

(* The rates of any record that carries a noise model ("Noise") or the one rate of a
   circuit read from Stim ("Rate"): whether they are possible, and when they are not, the
   object with the rounding of its noise taken out, or the refusal. *)
ratesValidQ[a_Association] := Which[
    AssociationQ[Lookup[a, "Noise"]], noiseValidQ[a["Noise"]],
    KeyExistsQ[a, "Rate"], possibleRateQ[a["Rate"]],
    KeyExistsQ[a, "DetectorMatrix"], impossibleRate[a] === None,
    True, True
]
ratesChecked[head_, a_Association] := Which[
    AssociationQ[Lookup[a, "Noise"]], Replace[noiseRecord[a["Noise"]], n_Association :> head[Append[a, "Noise" -> n]]],
    plainRates[a] =!= a && ratesValidQ[plainRates[a]], If[head === modelAgain, QECDetectorModel, head][plainRates[a]],
    KeyExistsQ[a, "Rate"], qecMessageFailure[QECCircuit::rate, a["Rate"]],
    True, qecMessageFailure[QECCircuit::rate, impossibleRate[a]]
]

QECDetectorModel[code_QECCode, spec_ ? noiseQ, opts : OptionsPattern[]] := QECDetectorModel[code, spec, Automatic, opts]

QECDetectorModel[QECCode[a_Association], spec_ ? noiseQ, given : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] := With[
    {mode = OptionValue["Extraction"], basis = OptionValue["Basis"], results = OptionValue["Results"]},
    withNoise[a, spec, Function[noise, Replace[codeExperiment[a, noise, given, mode, basis, results], e : Except[_ ? FailureQ] :> QECDetectorModel[experimentTableOf[e]]]]]
]

QECDetectorModel[QECCode[_Association], spec_ ? notNoiseQ, ___] := noNoise[spec]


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
    {dets = Flatten[Outer[Plus, Range[0, a["Detectors"] - 1, Max[a["Checks"], 1]], First[read]]]},
    Join[tableColumns[a, dets, Last[read]], <|"Basis" -> basis, "Results" -> results|>]
]

(* A table with some of its detectors and observables only.  The rows that are left empty are faults without effect. *)
tableColumns[a_Association, dets_List, obs_List] := With[
    {dm = matrixColumns[a["DetectorMatrix"], dets], om = matrixColumns[a["ObservableMatrix"], obs], hm = a["HeraldMatrix"]},
    {rows = Select[Range[Length[dm]], MemberQ[dm[[#]], 1] || MemberQ[om[[#]], 1] || MemberQ[hm[[#]], 1] &]},
    {empty = Complement[Range[Length[dm]], rows]},
    Join[a, <|
        "DetectorMatrix" -> dm[[rows]],
        "ObservableMatrix" -> om[[rows]],
        "HeraldMatrix" -> hm[[rows]],
        "Probabilities" -> a["Probabilities"][[rows]],
        "Locations" -> a["Locations"][[rows]],
        "WithoutEffect" -> Merge[{Lookup[a, "WithoutEffect", $noneWithoutEffect], #[[empty]] & /@ KeyTake[a, {"Locations", "Probabilities"}]}, Catenate],
        If[KeyExistsQ[a, "Errors"], "Errors" -> a["Errors"][[rows]], Nothing],
        "Detectors" -> Length[dets],
        "Observables" -> Length[obs]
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
    "JointProbabilities", "LogicalErrorRate", "Acceptance", "Failure", "Stim", "Properties"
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

(* the noise of a table as it was stated: a description, or for a circuit read from Stim marker -> rate *)
modelNoise[a_Association] := Which[
    KeyExistsQ[a, "Noise"], noiseDescription[a["Noise"]],
    KeyExistsQ[a, "Marker"], a["Marker"] -> a["Rate"],
    True, Missing["NotApplicable"]]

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
QECDetectorModel[a_Association]["Noise"] := modelNoise[a]
QECDetectorModel[a_Association]["LocationCounts"] := Counts[First /@ DeleteDuplicates[a["Locations"]]]
QECDetectorModel[a_Association]["DetectorRates"] := detectorFiringRates[a]
QECDetectorModel[a_Association]["ObservableRates"] := observableFlipRates[a]
QECDetectorModel[a_Association]["HeraldRates"] := heraldFiringRates[a]

(* An exact sum over the patterns of a model, or a table of them, needs 2^bits numbers: the
   refusal when that is past the limit, or None. *)
patternsRefusal[a_Association ? oneCycleQ] := If[2^demBits[a] > qecLimit["Results"],
    qecMessageFailure[QECLogicalErrorRate::mlneedsall, 2^demBits[a], "$QECLimits[\"Results\"]", qecLimit["Results"]],
    None
]
patternsRefusal[a_Association] := If[2^demBits[a] > qecLimit["Results"],
    qecMessageFailure[QECLogicalErrorRate::detbig, a["Detectors"], a["Observables"] + Lookup[a, "Heralds", 0], 2^demBits[a], qecLimit["Results"]],
    None
]

(* THE JOINT PROBABILITIES of all results and logical flips (law 18), {results, flips} -> probability, and
   {results, flips, heralds} -> probability if there are checks that reject a run; those runs are listed too.
   All are 0/1 lists, and what never happens is left out.  The results are in the order of the detectors:
   the checks of the first round, then the changes from each round to the next, then, if readings can be
   wrong, the change to a last reading without error.  The flips are those of the logical X operators and
   then those of the logical Z operators, or of the readout that is scored.  A flip of a logical operator
   means that the error left on the data anticommutes with it. *)
QECDetectorModel::joint = "The list of the joint probabilities needs `1` numbers, above `2` = `3`. Use a smaller experiment, or score one readout with \"Basis\".";
jointProbabilities[a_Association] := With[
    {bits = demBits[a], parts = {a["Detectors"], a["Observables"], If[a["Heralds"] > 0, a["Heralds"], Nothing]}, numeric = VectorQ[a["Probabilities"], NumericQ]},
    {size = 2^bits (bits + 1), over = If[numeric, {"Results"}, {"Results", "SymbolicTerms"}]},
    {name = SelectFirst[over, size > qecLimit[#] &, None]},
    If[ name =!= None,
        qecMessageFailure[QECDetectorModel::joint, size, "$QECLimits[\"" <> name <> "\"]", qecLimit[name]],
        DeleteCases[AssociationThread[
            TakeList[#, parts] & /@ If[bits === 0, {{}}, Tuples[{0, 1}, bits]],
            exactly[jointLaw[#, demSignatures[#], bits] &, a]], _ ? zeroRateQ]
    ]
]
QECDetectorModel[a_Association]["JointProbabilities"] := jointProbabilities[a]


(* ---- the failure rate ---- *)

(* A model read from a circuit written in Stim's format has no code. *)
demCodeFreeQ[a_Association] := ! KeyExistsQ[a, "Code"]

(* The model's own decoder is the default one, the most probable class.  A refusal is not
   remembered, since it depends on the size limits of the moment. *)
demExactReport[a_Association] := demExactReport[a, qecLimits[]]
demExactReport[a_Association, limits_List] := Replace[decisionReport[a, Automatic], r_Association /; ! FailureQ[r["Rate"]] :> (qecMemoKey[demExactReport[a, limits]] = r)]

(* The exact report of a decoder on a model, from its table.  For the maximum-likelihood
   decoder it also counts the syndromes whose two best classes differ by less than machine
   arithmetic can resolve ("NearTies"), if the table of all decisions is small enough. *)
demTableReport[a_Association, table_, dec_, cycles_Integer : 1] := Replace[
    rateReport[demExactFailure[a, table, cycles], None],
    r_Association :> Join[r, nearTieCount[a, dec]]
]
nearTieCount[a_Association, Automatic | "MaximumLikelihood"] := nearTieCount[a, {"MaximumLikelihood", Automatic}]
nearTieCount[a_Association, {"MaximumLikelihood", ref_}] := If[2^demBits[a] > qecLimit["Results"], <||>, KeyTake[demMaximumLikelihoodData[a, ref], "NearTies"]]
(* a decoder that is given was chosen with its own noise and between whole classes, whatever
   readout is scored *)
nearTieCount[_, QECDecoder[d_Association]] /; d["Method"] === "MaximumLikelihood" :=
    nearTieCount[If[KeyExistsQ[d, "Model"], d["Model"], codeDetectorModel[d["Code"], d["Noise"], 1]], "MaximumLikelihood"]
nearTieCount[_, _] := <||>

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

(* The rate of a decision on this model: the default, a QECDecoder, a decoder name as the option
   "Decoder" of QECLogicalErrorRate takes it, or a table from detector patterns to observable flips.
   A pattern the table leaves out is undecodable and counts as a failure. *)
QECDetectorModel[_Association]["LogicalErrorRate", ___, runs_ ? wrongRunsQ, Repeated[All, {0, 1}]] := qecMessageFailure[QECLogicalErrorRate::runs, runs]
QECDetectorModel[a_Association]["LogicalErrorRate", asked___] /; rateCallQ[asked] := askedRate[a, {asked}]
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
            BoxForm`SummaryItem[{"Level: ", noiseLevel[Lookup[a, "Noise", <|"Level" -> If[perfectChecksQ[a], "CodeCapacity", "Circuit"]|>]]}],
            BoxForm`SummaryItem[{"Observables: ", a["Observables"]}],
            BoxForm`SummaryItem[{"Locations: ", Counts[First /@ a["Locations"]]}]
        },
        form,
        "Interpretable" -> False
    ]
