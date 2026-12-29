(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECDecoder]

PackageScope[decoderData]
PackageScope[matchingMethodQ]


(* ============================================================================ *)
(* The decoder as an object.                                                    *)
(*                                                                              *)
(* The decisions of the layer are the lightest error (codeDecoderToWeight), the *)
(* most probable class (demMaximumLikelihoodTable) and matching.  QECDecoder    *)
(* gives them one head, so that they can be held, inspected and compared, and   *)
(* the place an external decoder plugs in is a constructor:                     *)
(*                                                                              *)
(*     QECDecoder[code]                 minimum weight, at the code's reach     *)
(*     QECDecoder[code, noise]          maximum likelihood over cosets          *)
(*                                      (perfect checks), or over the whole     *)
(*                                      detector history (noisy checks)         *)
(*     QECDecoder[dem]                  maximum likelihood for that model       *)
(*     QECDecoder[code, f]              f[syndrome] -> correction, any function *)
(*                                                                              *)
(* THE SEAM.  The last form is how PyMatching, BP-OSD or a neural decoder come  *)
(* in: f takes the syndrome as a 0/1 list in the order code["Syndrome", e]      *)
(* reports it, and returns the correction as a Pauli (string or row) on the     *)
(* code's qubits, or a Missing to say it gives up.  The layer does not know     *)
(* what f does; it only asks it for corrections, so f can call out through      *)
(* ExternalEvaluate as easily as it can be a lookup.                            *)
(*                                                                              *)
(* ONE RULE FOR THE BEST DECISION.  With a noise model, or a detector model,    *)
(* the decoder names the most probable class given all the results, by the same *)
(* calculation as the failure rate.  Only the runs that are kept count: a fault *)
(* that trips a verification check is weighted as such (without this the        *)
(* measured exponent of the verified-cat extraction fell from 1.965 to 1.73).    *)
(*                                                                              *)
(* If the rates have symbols, the answer holds for every value of them: it is    *)
(* one correction, or a Piecewise with one for each range of the rates.  A       *)
(* number may be put in before or after.                                         *)
(*                                                                              *)
(* A decoder is passed back to the rate as "Decoder" -> dec at code capacity,   *)
(* so a custom decoder is scored by exactly the machinery the built-ins are.    *)
(* ============================================================================ *)

QECDecoder::usage = "QECDecoder[code] is the minimum-weight lookup decoder of a stabilizer code, for checks that are read without error.\nQECDecoder[code, noise] is the maximum-likelihood decoder for that noise: it names the most probable class given all the results. If the noise has symbols, the answer holds for every value of them.\nQECDecoder[dem] is the maximum-likelihood decoder of a detector error model: for each detector pattern, the most probable logical flip.\nQECDecoder[code, f] wraps a decoding function f, which maps a syndrome (a 0/1 list) to a correction Pauli or Missing[]; this is how an external decoder is plugged in.\ndec[\"Decode\", syndrome] gives the correction. dec[prop] gives a property; dec[\"Properties\"] lists them.";

QECDecoder::badsyn = "The syndrome must be a 0/1 list of length `1`.";
QECDecoder::badcorr = "The decoding function returned `1` for syndrome `2`, which is neither a Pauli on `3` qubits nor a Missing.";
QECDecoder::wrongsyn = "The decoding function returned `1` for syndrome `2`, but `1` has syndrome `3`, so it does not return the state to the code space.";
QECDecoder::neednoise = "The `1` decoder reads the noise; build it with QECDecoder[code, noise, \"Method\" -> \"`1`\"].";
QECDecoder::method = "`1` is not a decoding method; the methods are Automatic, \"MaximumLikelihood\", \"Matching\", {\"Matching\", \"Approximate\" -> True} and \"MinimumWeight\".";
QECDecoder::symbolic = "The answers of this decoder depend on `1`, so it can only be scored on the experiment it was made for, by an exact rate over all logical qubits and one cycle. Put in numbers first, as in decoder /. p -> 1/1000.";
QECDecoder::level = "This decoder turns one syndrome into a correction. With noisy checks there is a syndrome after every round, and the decoder does not say how to use them together. Build one for the experiment, QECDecoder[code, noise, \"Rounds\" -> r], or name a decision, as in \"Decoder\" -> \"Matching\".";
QECDecoder::othercode = "The decoder was built for a different code; it can only score the code it decodes.";
QECDecoder::othergens = "The decoder was built for the same code written with other generators, and it reads syndromes against those generators; build it from the code being scored.";
QECDecoder::detector = "A detector-model decoder reads detector patterns, not code-capacity syndromes. Its rate is QECDetectorModel[code, noise][\"LogicalErrorRate\"].";

Options[QECDecoder] = {"Method" -> Automatic, "DecoderReach" -> Automatic, "Rounds" -> Automatic, "Extraction" -> "BareAncilla"};

decoderData[QECDecoder[d_Association]] := d


(* ---- construction ---- *)

(* A decoder whose rates were made impossible by substitution is refused with the
   reason its model or its noise gives. *)
QECDecoder[d_Association] /; AssociationQ[Lookup[d, "Model"]] && ! ratesValidQ[d["Model"]] :=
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

QECDecoder[QECCode[a_Association], opts : OptionsPattern[]] := Replace[decoderOptionsRefusal[opts], None :> With[
    {method = OptionValue[QECDecoder, {opts}, "Method"]},
    If[ method === "MaximumLikelihood" || matchingQ[method],
        qecMessageFailure[QECDecoder::neednoise, method],
        QECDecoder[<|"Method" -> "MinimumWeight", "Code" -> a, "Reach" -> decoderReachFor[a, OptionValue[QECDecoder, {opts}, "DecoderReach"]]|>]
    ]
]]

QECDecoder[code_QECCode, spec_ ? noiseQ, opts : OptionsPattern[]] := withNoise[spec,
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
            Replace[If[2^demBits[dem] > $QECExactDetectorLimit && recordNumericQ[dem], demMaximumLikelihoodTable[dem], None],
                Except[_ ? FailureQ] :> QECDecoder[Prepend[base, "Method" -> "MaximumLikelihood"]]],
        True,
            qecMessageFailure[QECLogicalErrorRate::lightest]
    ]
]]

QECDecoder[QECCode[a_Association], f : Except[_Rule | _RuleDelayed | _String | _Integer | _List]] /; ! noiseQ[f] :=
    QECDecoder[<|"Method" -> "Function", "Code" -> a, "Function" -> f|>]


(* A constructor whose input already failed has said why; it passes the failure on. *)
QECDecoder[f_ ? FailureQ, ___] := f


(* ---- decoding ---- *)

decoderSyndromeLength[d_Association /; KeyExistsQ[d, "Model"]] := d["Model"]["Detectors"]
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

decodeWith["MinimumWeight", d_, syn_] := Replace[
    Lookup[codeDecoderToWeight[d["Code"], d["Reach"]], Key[syn], Missing["UndecodableSyndrome", syn]],
    v : {__Integer} :> pauliString[v]
]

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
matchingQ[method_] := MatchQ[decoderChoice[method], {"Matching", _}]
matchingMethodQ[d_Association] := matchingQ[d["Method"]]

decodeWith[_ ? matchingQ, d_, syn_] := With[
    {r = matchingDecodeIndices[decoderMatching[d], Flatten @ Position[syn, 1]]},
    Which[
        MissingQ[r], r,
        KeyExistsQ[d, "Model"], IntegerDigits[First[r], 2, d["Model"]["Observables"]],
        True, With[{n = d["Code"]["Qubits"]},
            pauliString[Append[If[Last[r] === 0, ConstantArray[0, 2 n], Last[r]], 0]]]
    ]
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
decoderTable[d_Association] := methodTable[d["Method"], d]

methodTable["MinimumWeight", d_] := pauliString /@ codeDecoderToWeight[d["Code"], d["Reach"]]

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
methodTable["Function", d_] := Catch[
    DeleteMissing @ AssociationMap[
        Replace[decodeWith["Function", d, #], f_ ? FailureQ :> Throw[f, functionDecoderFailure]] &,
        Tuples[{0, 1}, codeStabilizerCount[d["Code"]]]],
    functionDecoderFailure
]

(* a matching decoder has no table to read; it is written out only while 2^m is small *)
methodTable[_ ? matchingQ, d_] := With[{m = decoderSyndromeLength[d]},
    If[ m <= 16,
        DeleteMissing @ AssociationMap[decodeWith[d["Method"], d, #] &, Tuples[{0, 1}, m]],
        Missing["TooLarge", 2^m]
    ]
]

(* The answers of a decoding function as syndrome key -> class key.  A syndrome it does not
   answer is absent, which the rate counts as a failure. *)
functionClasses[d_Association] := With[{table = decoderTable[d]},
    Which[
        FailureQ[table], table,
        table === <||>, <||>,
        True,
        With[{keys = codeLabelKeys[d["Code"], pauliVector /@ Values[table]]},
            AssociationThread[bitRowsToIntegers[Keys[table]] -> Last[keys]]
        ]
    ]
]


(* ---- properties ---- *)

$decoderProperties = {"Method", "Code", "Reach", "Noise", "DetectorModel", "ReferenceRates", "Table", "Decode", "Graph", "Properties"};

QECDecoder[_Association]["Properties"] := $decoderProperties
QECDecoder[d_Association]["Method"] := d["Method"]
QECDecoder[d_Association]["Code"] := Replace[d["Code"], c_Association :> QECCode[c]]
QECDecoder[d_Association]["Reach"] := Lookup[d, "Reach", Missing["NotApplicable"]]
QECDecoder[d_Association]["Noise"] := Replace[Lookup[d, "Noise", Missing["NotApplicable"]], n_Association :> noiseDescription[n]]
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
   weighted by log((1 - p) / p). *)
QECDecoder[d_Association]["Graph"] /; matchingMethodQ[d] := decoderMatching[d]["Graph"]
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
