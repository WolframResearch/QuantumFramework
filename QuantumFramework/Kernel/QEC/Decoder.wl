(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECDecoder]

PackageScope[assumedNoise]
PackageScope[decoderDecode]
PackageScope[decoderSyndromeLength]
PackageScope[matchingMethodQ]
PackageScope[matchingQ]


(* THE DECODER AS AN OBJECT.

     QECDecoder[code]          the lightest error, up to the code's reach
     QECDecoder[code, noise]   the most probable class: from one syndrome with perfect checks,
                               from the results of all rounds with noisy ones
     QECDecoder[circuit]       the same for a circuit with its noise, or for its detector model
     QECDecoder[code, f]       f[syndrome] -> correction, any function
     QECDecoder[circuit, f]    f[results] -> logical flips, any function

   What a decoder is made from says what it answers.  Made from a code it turns one syndrome, a 0/1 list in
   the order of code["Syndrome", e], into a Pauli on the code's qubits.  Made from a circuit it turns the
   results of all rounds, a 0/1 list in the order of the detectors, into the logical flips, a 0/1 list with one
   entry for each observable; so it is with perfect checks too.  A Missing gives up.  An external decoder is
   used in this way.

   The most probable class comes from the same calculation as the failure rate, and only the runs
   that are kept count.  With symbols in the rates the answer holds for every value of them: one
   correction, or a Piecewise with one for each range.

   "Decoder" -> dec scores a decoder in QECLogicalErrorRate. *)

QECDecoder::usage = "QECDecoder[code] is the minimum-weight lookup decoder of a stabilizer code, for checks that are read without error.\nQECDecoder[code, noise] is the maximum-likelihood decoder for that noise: it names the most probable class given all the results. If the noise has symbols, the answer holds for every value of them.\nQECDecoder[circuit] is the same for a circuit with its noise, a QECCircuit or its QECDetectorModel: for the results of all rounds it gives the most probable logical flips. The option \"Method\" names another decision, such as \"Matching\".\nQECDecoder[code, f] uses your own function: f takes one syndrome, a list of 0 and 1, and gives the Pauli that corrects it. QECDecoder[circuit, f] uses it for a circuit: f takes the results of all rounds, a list of 0 and 1 in the order of circuit[\"JointProbabilities\"], and gives the logical flips, a list of 0 and 1, also when the checks are perfect. In both, Missing[] means no answer, which counts as a failure.\nA decoder keeps the rates it was made with, dec[\"Noise\"], when it decides for a circuit with other rates. It has to be made for the same code, readout and results, and for the same number of rounds, or for one round of perfect checks, which it then corrects one by one.\nMatching for one readout of a CSS code, \"Basis\" -> \"X\" or \"Z\", reads the checks of one type only. For an error with a Y, or with X and Z together, the other checks can tell more, so the default can fail less often.\ndec[\"Decode\", results] gives the answer. dec[prop] gives a property; dec[\"Properties\"] lists them.";

QECDecoder::badsyn = "The syndrome must be a 0/1 list of length `1`.";
QECDecoder::badcorr = "The decoding function returned `1` for syndrome `2`, which is neither a Pauli on `3` qubits nor a Missing.";
QECDecoder::wrongsyn = "The decoding function returned `1` for syndrome `2`, but `1` has syndrome `3`, so it does not return the state to the code space.";
QECDecoder::neednoise = "The `1` decoder reads the noise; build it with QECDecoder[code, noise, \"Method\" -> \"`1`\"].";
QECDecoder::method = "`1` is not a decoding method; the methods are Automatic, \"MaximumLikelihood\", \"Matching\", {\"Matching\", \"Approximate\" -> True} and \"MinimumWeight\".";
QECDecoder::symbolic = "The answers of this decoder depend on `1`, so it can only be scored on the experiment it was made for, by an exact rate with the same rounds and readout. Put in numbers first, as in decoder /. p -> 1/1000.";
QECDecoder::level = "This decoder turns one syndrome into a correction. With noisy checks there is a syndrome after every round, and the decoder does not say how to use them together. Build one for the experiment, QECDecoder[code, noise, \"Rounds\" -> r], or name a decision, as in \"Decoder\" -> \"Matching\".";
QECDecoder::optx = "Unknown option `1`; the options are `2`.";
QECDecoder::othercode = "The decoder was built for a different code; it can only score the code it decodes.";
QECDecoder::othergens = "The decoder was built for the same code written with other generators, and it reads syndromes against those generators; build it from the code being scored.";
QECDecoder::badflips = "The decoding function returned `1` for the results `2`, which is neither a list of `3` numbers 0 or 1, one for each logical value, nor a Missing.";
QECDecoder::record = "The entries of this decoder are not complete or contradict each other. Make it with QECDecoder[code, noise], or from a circuit or its detector model.";
QECDecoder::nomodel = "This circuit has no noise and no list of results to decide from.";
QECDecoder::detector = "The decoder was made for another experiment. What differs: `1`. With perfect checks it decides for the same code, readout and results: for as many rounds as its table has or, if that is one, for any number, round by round.";

Options[QECDecoder] = {"Method" -> Automatic, "DecoderReach" -> Automatic, "Rounds" -> Automatic, "Extraction" -> "BareAncilla"};


(* ---- construction ---- *)

(* Every method needs its own entries, and the code of a decoder is that of its table or its circuit. *)
QECDecoder[d_Association] /; d =!= <||> && ! decoderEntriesQ[d] := qecMessageFailure[QECDecoder::record]
decoderEntriesQ[d_Association] := With[{method = Lookup[d, "Method"], from = SelectFirst[{"Model", "Circuit"}, KeyExistsQ[d, #] &]},
    (If[MissingQ[from], AssociationQ[Lookup[d, "Code"]] && TrueQ[QECCodeQ[QECCode[d["Code"]]]], AssociationQ[d[from]] && Lookup[d, "Code"] === Lookup[d[from], "Code", Missing["NotApplicable"]]]) &&
        Which[
            method === "Function", KeyExistsQ[d, "Function"] && from =!= "Circuit",
            method === "MinimumWeight", MatchQ[Lookup[d, "Reach"], _Integer ? Positive] && from =!= "Model" &&
                (MissingQ[from] || experimentProblem[Join[d["Circuit"], <|"DetectorMatrix" -> {}, "ObservableMatrix" -> {}, "PerfectChecks" -> True|>]] === None),
            method === "MaximumLikelihood" || matchingQ[method], from === "Model" || MissingQ[from] && AssociationQ[Lookup[d, "Noise"]] && noiseLevel[d["Noise"]] === "CodeCapacity",
            True, False]
]

(* The table of a decoder is checked as every table is (DetectorModel.wl).  A decoder whose rates were made
   impossible by substitution is refused with the reason its model or its noise gives. *)
QECDecoder[d_Association] /; AssociationQ[Lookup[d, "Model"]] && ! (descriptionHoldsQ[d["Model"]] && tableProblem[d["Model"]] === None && ratesValidQ[d["Model"]]) :=
    Replace[QECDetectorModel[d["Model"]], QECDetectorModel[m_Association] :> QECDecoder[Append[d, "Model" -> m]]]
QECDecoder[d_Association] /; ! ratesValidQ[d] := ratesChecked[QECDecoder, d]

(* WHAT A DECODER REFUSES of its options, whatever it is built from: a reach that is not a
   number of errors, or a method that is not one, refused rather than replaced by a default. *)
decoderOptionsRefusal[opts___] := With[
    {reach = OptionValue[QECDecoder, {opts}, "DecoderReach"], method = OptionValue[QECDecoder, {opts}, "Method"]},
    Which[
        ! reachValidQ[reach], reachFailure[reach],
        ! choiceQ[$decoderNames, method] && ! matchingQ[method], qecMessageFailure[QECDecoder::method, method],
        True, None
    ]
]

QECDecoder[QECCode[_Association], opts : OptionsPattern[]] /; ! MatchQ[{opts}, {_ ? noiseQ, ___}] && FilterRules[Flatten[{opts}], Except[Options[QECDecoder]]] =!= {} :=
    With[{other = First[FilterRules[Flatten[{opts}], Except[Options[QECDecoder]]]]},
        If[First[other] === "MeasurementError", noNoise[other], qecMessageFailure[QECDecoder::optx, other, Keys[Options[QECDecoder]]]]]
QECDecoder[QECCode[a_Association], opts : OptionsPattern[]] /; ! MatchQ[{opts}, {_ ? noiseQ, ___}] := Replace[decoderOptionsRefusal[opts], None :> With[
    {method = OptionValue[QECDecoder, {opts}, "Method"]},
    If[ method === "MaximumLikelihood" || matchingQ[method],
        qecMessageFailure[QECDecoder::neednoise, method],
        QECDecoder[<|"Method" -> "MinimumWeight", "Code" -> a, "Reach" -> decoderReachFor[a, OptionValue[QECDecoder, {opts}, "DecoderReach"]]|>]
    ]
]]

QECDecoder[code_QECCode, spec_ ? noiseQ, opts : OptionsPattern[]] := withNoise[First[code], spec,
    Function[noise, Replace[decoderOptionsRefusal[opts], None :> decoderOfNoise[code, noise, opts]]]]

(* With noisy checks it is the decoder of the detector model, over the model's own number of
   rounds unless told otherwise. *)
decoderOfNoise[code_QECCode, noise_Association, opts___] /; noiseLevel[noise] =!= "CodeCapacity" := QECDecoder[
    QECDetectorModel[code, noise, Replace[OptionValue[QECDecoder, {opts}, "Rounds"], Automatic -> Sequence[]],
        "Extraction" -> OptionValue[QECDecoder, {opts}, "Extraction"]],
    "DecoderReach" -> OptionValue[QECDecoder, {opts}, "DecoderReach"], "Method" -> OptionValue[QECDecoder, {opts}, "Method"]
]

decoderOfNoise[QECCode[a_Association], noise_Association, opts___] := Switch[OptionValue[QECDecoder, {opts}, "Method"],
    _ ? matchingQ,
        With[{d = <|"Method" -> OptionValue[QECDecoder, {opts}, "Method"], "Code" -> a, "Noise" -> noise|>}, Replace[decoderMatching[d], _Association :> QECDecoder[d]]],
    "MinimumWeight",
        QECDecoder[QECCode[a], "DecoderReach" -> OptionValue[QECDecoder, {opts}, "DecoderReach"]],
    _,
        Replace[likelihoodRefusal[a, noise], None :> QECDecoder[<|"Method" -> "MaximumLikelihood", "Code" -> a, "Noise" -> noise|>]]
]

(* From a detector model with numbers for its rates the decoder is fixed at them: scored on an
   experiment of the same shape at other rates it keeps its rule (see givenDecision).  With symbols it
   answers for every value of them and is scored on the same experiment only (see bestEverywhereQ). *)
QECDecoder[QECDetectorModel[dem_Association], opts : OptionsPattern[]] := Replace[decoderOptionsRefusal[opts], None :> With[
    {method = OptionValue[QECDecoder, {opts}, "Method"], base = <|"Code" -> Lookup[dem, "Code", Missing["NotApplicable"]], "Model" -> dem|>},
    Which[
        matchingQ[method],
            Replace[demMatching[dem, Last[decoderChoice[method]]], _Association :> QECDecoder[Prepend[base, "Method" -> method]]],
        (* the default is the decoder dem["LogicalErrorRate"] scores *)
        method === "MaximumLikelihood" || method === Automatic,
            Replace[If[2^demBits[dem] > qecLimit["Results"] && recordNumericQ[dem], demMaximumLikelihoodTable[dem], None],
                Except[_ ? FailureQ] :> QECDecoder[Prepend[base, "Method" -> "MaximumLikelihood"]]],
        (* the lightest error that explains one syndrome *)
        KeyExistsQ[dem, "Code"] && perfectChecksQ[dem],
            Replace[QECDecoder[QECCode[dem["Code"]], opts], QECDecoder[d_Association] :> QECDecoder[Append[d,
                "Circuit" -> KeyTake[dem, {"Code", "Rounds", "Basis", "Results", "Detectors", "Observables", "Checks"}]]]],
        True,
            qecMessageFailure[QECLogicalErrorRate::lightest]
    ]
]]

(* From a circuit, through its detector model. *)
QECDecoder[circuit_QECCircuit, rest___] := Replace[circuit["DetectorModel"], {
    m_QECDetectorModel :> QECDecoder[m, rest],
    f_ ? FailureQ :> f,
    _ :> qecMessageFailure[QECDecoder::nomodel]}]

(* a table from results to logical flips is read as everywhere, in lists or integers *)
QECDecoder[QECDetectorModel[dem_Association], table_Association] := Replace[tableDecision[dem, table], answers : Except[_ ? FailureQ] :> With[
    {lists = KeyValueMap[IntegerDigits[#1, 2, dem["Detectors"]] -> IntegerDigits[#2, 2, dem["Observables"]] &, answers]},
    QECDecoder[<|"Method" -> "Function", "Code" -> Lookup[dem, "Code", Missing["NotApplicable"]], "Model" -> dem, "Function" -> Association[lists]|>]]]
QECDecoder[QECDetectorModel[dem_Association], f : Except[_Rule | _RuleDelayed | _String | _Integer | _List]] :=
    QECDecoder[<|"Method" -> "Function", "Code" -> Lookup[dem, "Code", Missing["NotApplicable"]], "Model" -> dem, "Function" -> f|>]

(* an association is a decoding function if it answers to syndromes *)
notDecodingQ[f_Association] := notNoiseQ[f] && ! AllTrue[Keys[f], VectorQ[#, MatchQ[0 | 1]] &]
notDecodingQ[f_] := (NumberQ[f] || ListQ[f] && ! OptionQ[f]) && notNoiseQ[f]
QECDecoder[QECCode[_Association], f_ ? notDecodingQ, ___] := noNoise[f]
QECDecoder[QECCode[a_Association], f : Except[_Rule | _RuleDelayed | _String | _Integer | _List]] /; ! noiseQ[f] :=
    QECDecoder[<|"Method" -> "Function", "Code" -> a, "Function" -> f|>]


(* A constructor whose input already failed has said why; it passes the failure on. *)
QECDecoder[f_ ? FailureQ, ___] := f


(* ---- decoding ---- *)

decoderSyndromeLength[d_Association /; KeyExistsQ[d, "Model"]] := d["Model"]["Detectors"]
decoderSyndromeLength[d_Association /; KeyExistsQ[d, "Circuit"]] := d["Circuit"]["Detectors"]
decoderSyndromeLength[d_Association] := codeStabilizerCount[d["Code"]]

validSyndromeQ[d_Association, syn_] :=
    VectorQ[syn, MatchQ[0 | 1]] && Length[syn] === decoderSyndromeLength[d]

(* Syndrome in, correction out: a Pauli string on the code's qubits, or Missing when
   the decoder has no answer.  The detector-model decoder answers in its own terms, the
   logical observables to flip (a 0/1 list), since a circuit decoder never names a
   data-qubit correction -- it only needs the class. *)
decoderDecode[d_Association, syn_] /; ! validSyndromeQ[d, syn] :=
    qecMessageFailure[QECDecoder::badsyn, decoderSyndromeLength[d]]
decoderDecode[d_Association, syn_] := decodeWith[d["Method"], d, syn]

(* made from a circuit with perfect checks: every round is corrected by itself, and the flips add up mod 2 *)
decodeWith["MinimumWeight", d_ /; KeyExistsQ[d, "Circuit"], syn_] := With[
    {m = d["Circuit"], table = codeMinimumWeightDecoder[d["Code"], d["Reach"]], rounds = FromDigits[#, 2] & /@ Partition[syn, Max[d["Circuit"]["Checks"], 1]]},
    {basis = Lookup[m, "Basis", All]},
    {flips = Lookup[decoderLookup[If[basis === All, table, readoutOf[table, basis, codeLogicalQubits[d["Code"]]]], DeleteDuplicates[rounds]], rounds]},
    If[VectorQ[flips, NonNegative], IntegerDigits[BitXor @@ flips, 2, m["Observables"]], Missing["UndecodableSyndrome", syn]]
]
decodeWith["MinimumWeight", d_, syn_] := Replace[
    Lookup[codeDecoderToWeight[d["Code"], d["Reach"]], Key[syn], Missing["UndecodableSyndrome", syn]],
    v : {__Integer} :> pauliString[v]
]

(* The corrections of a code are found by listing all errors, which the limit of the moment has to allow, also
   for a decoder that was made under another one. *)
unlistedQ[d_Association] := d["Method"] === "MaximumLikelihood" && ! KeyExistsQ[d, "Model"] && ! exactEnumerableQ[d["Code"]]
decodeWith["MaximumLikelihood", d_ ? unlistedQ, _] := likelihoodRefusal[d["Code"], d["Noise"]]

decodeWith["MaximumLikelihood", d_ ? symbolicDecoderQ, syn_] /; KeyExistsQ[d, "Model"] := Replace[
    demBestClasses[d["Model"], FromDigits[syn, 2]],
    {class_} :> onPieces[IntegerDigits[#, 2, d["Model"]["Observables"]] &, class]
]

decodeWith["MaximumLikelihood", d_ /; KeyExistsQ[d, "Model"], syn_] := Replace[
    demMaximumLikelihoodTable[d["Model"]], {
        f_ ? FailureQ :> f,
        table_ :> Replace[
            Lookup[decoderLookup[table, {FromDigits[syn, 2]}], FromDigits[syn, 2], Missing["UndecodableSyndrome", syn]],
            obs_Integer :> IntegerDigits[obs, 2, d["Model"]["Observables"]]]}
]

decodeWith["MaximumLikelihood", d_ ? symbolicDecoderQ, syn_] := With[{r = FromDigits[syn, 2]}, Replace[
    demBestClasses[codeDetectorModel[d["Code"], d["Noise"], 1], r],
    {class_} :> onPieces[pauliString[classRepresentatives[d["Code"]][{r, #}]] &, class]
]]

decodeWith["MaximumLikelihood", d_, syn_] := Replace[codeCosetRepresentatives[d["Code"], d["Noise"]],
    table_Association :> onPieces[pauliString, table[FromDigits[syn, 2]]]
]

(* Matching answers in the decoder's own terms: a correction Pauli at code capacity,
   the observables to flip for a detector model. *)
decoderMatching[d_Association] := demMatching[
    If[KeyExistsQ[d, "Model"], d["Model"], codeDetectorModel[d["Code"], d["Noise"], 1]], Last[decoderChoice[d["Method"]]]]
(* the results that matching reads, by their numbers *)
resultsOfMatching[d_Association] := If[KeyExistsQ[d, "Model"], Lookup[readTable[d["Model"], d["Method"]], "Read", All], All]
matchingQ[method_] := MatchQ[decoderChoice[method], {"Matching", _}]
matchingMethodQ[d_Association] := matchingQ[d["Method"]]

decodeWith[_ ? matchingQ, d_, syn_] := With[
    {r = matchingDecodeIndices[decoderMatching[d], Flatten @ Position[syn[[resultsOfMatching[d]]], 1]]},
    Which[
        MissingQ[r], r,
        KeyExistsQ[d, "Model"], IntegerDigits[First[r], 2, d["Model"]["Observables"]],
        True, With[{n = d["Code"]["Qubits"]},
            pauliString[Append[If[Last[r] === 0, ConstantArray[0, 2 n], Last[r]], 0]]]
    ]
]

decodeWith["Function", d_ /; KeyExistsQ[d, "Model"], syn_] := With[{out = d["Function"][syn], count = d["Model"]["Observables"]},
    If[MissingQ[out] || VectorQ[out, MatchQ[0 | 1]] && Length[out] === count, out, qecMessageFailure[QECDecoder::badflips, out, syn, count]]
]
decodeWith["Function", d_, syn_] := With[{out = d["Function"][syn]},
    Which[
        MissingQ[out], out,
        ! (pauliQ[out] && codePauliQ[d["Code"], pauliVector[out]]),
            qecMessageFailure[QECDecoder::badcorr, out, syn, d["Code"]["Qubits"]],
        (* a code-capacity correction must undo the syndrome it was asked about;
           otherwise the state is left outside the code space and no logical class
           describes the outcome *)
        codeSyndromeVector[d["Code"], pauliVector[out]] =!= syn,
            qecMessageFailure[QECDecoder::wrongsyn, pauliString[out], syn, codeSyndromeVector[d["Code"], pauliVector[out]]],
        True, pauliString[out]
    ]
]


(* ---- the table ---- *)

(* Every syndrome the decoder answers, with its answer.  For a function decoder this
   asks the function once per syndrome, all 2^m of them, which is what scoring it
   exactly needs anyway. *)
decoderTable[d_Association] := withinResults[methodTable[d["Method"], d]]

methodTable["MinimumWeight", d_ /; KeyExistsQ[d, "Circuit"]] := writtenTable[d]
methodTable["MinimumWeight", d_] := pauliString /@ codeDecoderToWeight[d["Code"], d["Reach"]]

methodTable["MaximumLikelihood", d_ ? unlistedQ] := likelihoodRefusal[d["Code"], d["Noise"]]
methodTable["MaximumLikelihood", d_ ? symbolicDecoderQ] /; KeyExistsQ[d, "Model"] := Replace[
    demBestClasses[d["Model"], All],
    classes_List :> AssociationThread[Tuples[{0, 1}, d["Model"]["Detectors"]],
        onPieces[IntegerDigits[#, 2, d["Model"]["Observables"]] &, #] & /@ classes]
]

methodTable["MaximumLikelihood", d_ /; KeyExistsQ[d, "Model"]] := With[
    {nd = d["Model"]["Detectors"], no = d["Model"]["Observables"]},
    Replace[exactDecision[d["Model"], "MaximumLikelihood", Automatic], t : Except[_ ? FailureQ] :>
        AssociationMap[IntegerDigits[decoderLookup[t, {FromDigits[#, 2]}][FromDigits[#, 2]], 2, no] &, Tuples[{0, 1}, nd]]]
]

methodTable["MaximumLikelihood", d_] := With[{m = codeStabilizerCount[d["Code"]]},
    Replace[codeCosetRepresentatives[d["Code"], d["Noise"]],
        table_Association :> KeyMap[IntegerDigits[#, 2, m] &, onPieces[pauliString, #] & /@ table]]
]

(* One refused answer refuses the whole table: a decoder that gives an invalid
   correction for any syndrome cannot be scored. *)
methodTable["Function", d_] := With[{m = decoderSyndromeLength[d]},
    If[ 2^m <= qecLimit["Results"],
        Catch[
            DeleteMissing @ AssociationMap[Replace[decodeWith["Function", d, #], f_ ? FailureQ :> Throw[f, functionDecision]] &, Tuples[{0, 1}, m]],
            functionDecision],
        Missing["TooLarge", 2^m]
    ]
]

(* a matching decoder has no table to read; it is written out only while 2^m is small *)
methodTable[_ ? matchingQ, d_] := writtenTable[d]
writtenTable[d_Association] := With[{m = decoderSyndromeLength[d]},
    If[ m <= 16 && 2^m <= qecLimit["Results"],
        DeleteMissing @ AssociationMap[decodeWith[d["Method"], d, #] &, Tuples[{0, 1}, m]],
        Missing["TooLarge", 2^m]
    ]
]

(* ---- properties ---- *)

$decoderProperties = {"Method", "Code", "Reach", "Noise", "DetectorModel", "ReferenceRates", "Table", "Decode", "Graph", "Properties"};

QECDecoder[_Association]["Properties"] := $decoderProperties
QECDecoder[d_Association]["Method"] := d["Method"]
QECDecoder[d_Association]["Code"] := Replace[d["Code"], c_Association :> QECCode[c]]
QECDecoder[d_Association]["Reach"] := Lookup[d, "Reach", Missing["NotApplicable"]]
(* THE RATES A DECODER ASSUMES, apart from those of the circuit it decides for.  The lightest error and a function
   assume none. *)
QECDecoder[d_Association]["Noise"] := assumedNoise[d]
assumedNoise[d_Association] := Which[
    d["Method"] === "MinimumWeight" || d["Method"] === "Function", Missing["NotApplicable"],
    KeyExistsQ[d, "Model"], d["Model"] // modelNoise,
    KeyExistsQ[d, "Noise"], noiseDescription[d["Noise"]],
    True, Missing["NotApplicable"]]
QECDecoder[d_Association]["DetectorModel"] := Replace[Lookup[d, "Model", Missing["NotApplicable"]], m_Association :> QECDetectorModel[m]]
(* The rates at which the weights of matching were taken: the symbols of the model set to the
   reference point.  There is nothing to set for numeric rates, nor for the most probable class, which
   is found for every value of the symbols. *)
QECDecoder[d_Association]["ReferenceRates"] := Which[
    d["Method"] === "MinimumWeight" || d["Method"] === "Function", Missing["NotApplicable"],
    d["Method"] === "MaximumLikelihood", {},
    KeyExistsQ[d, "Model"], demProbeRules[d["Model"]],
    KeyExistsQ[d, "Noise"], noiseProbeRules[d["Noise"]],
    True, Missing["NotApplicable"]
]
QECDecoder[d_Association]["Table"] := decoderTable[d]
QECDecoder[d_Association]["Decode", syn_] := decoderDecode[d, syn]

(* A decoder is applied to what it decodes, as a QuantumOperator is applied to a state:
   dec[syndrome] is dec["Decode", syndrome]. *)
QECDecoder[d_Association][syn : {(0 | 1) ...}] := decoderDecode[d, syn]
(* The matching graph: detectors as vertices, the boundary as the last one, edges
   weighted by log((1 - p) / p).  Detectors that this matching does not read have no edges. *)
QECDecoder[d_Association]["Graph"] /; matchingMethodQ[d] := With[{graph = decoderMatching[d]["Graph"], read = resultsOfMatching[d]},
    If[read === All, graph, With[{number = Join[read, d["Model"]["Detectors"] + Range[VertexCount[graph] - Length[read]]]},
        Graph[Range[Last[number]], Map[number[[#]] &, EdgeList[graph], {2}], EdgeWeight -> AnnotationValue[graph, EdgeWeight]]]]]
QECDecoder[d_Association]["Graph"] := Missing["NotApplicable"]


(* ---- formatting ---- *)

QECDecoder /: MakeBoxes[obj : QECDecoder[d_Association] /; KeyExistsQ[d, "Method"], form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECDecoder,
        obj,
        None,
        {
            BoxForm`SummaryItem[{"Method: ", d["Method"]}],
            BoxForm`SummaryItem[{"Code: ", Replace[d["Code"], {c_Association :> {c["Qubits"], codeLogicalQubits[c]}, _ -> "-"}]}]
        },
        {
            BoxForm`SummaryItem[{"Reach: ", Lookup[d, "Reach", "-"]}],
            BoxForm`SummaryItem[{"Syndrome bits: ", decoderSyndromeLength[d]}]
        },
        form,
        "Interpretable" -> False
    ]
