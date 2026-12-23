(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECDecoder]

PackageScope[decoderData]


(* ============================================================================ *)
(* The decoder as an object.                                                    *)
(*                                                                              *)
(* Three decoders already lived inside the layer, each as a private association *)
(* reached through an option string: the minimum-weight lookup table            *)
(* (codeDecoderToWeight), maximum likelihood over cosets                        *)
(* (codeMaximumLikelihoodDecoder), and the detector model's own rule           *)
(* (demDecoderTable).  None of them could be held, inspected, compared or       *)
(* replaced.  QECDecoder gives them one head, the three become its built-ins,   *)
(* and the place an external decoder plugs in is a constructor rather than a    *)
(* rewrite:                                                                     *)
(*                                                                              *)
(*     QECDecoder[code]                 minimum weight, at the code's reach     *)
(*     QECDecoder[code, noise]          maximum likelihood over cosets          *)
(*                                      (code capacity); at a circuit or        *)
(*                                      phenomenological level, the detector    *)
(*                                      model's decoder for that noise          *)
(*     QECDecoder[dem]                  the detector model's own rule           *)
(*     QECDecoder[code, f]              f[syndrome] -> correction, any function *)
(*                                                                              *)
(* THE SEAM.  The last form is how PyMatching, BP-OSD or a neural decoder come  *)
(* in: f takes the syndrome as a 0/1 list in the order code["Syndrome", e]      *)
(* reports it, and returns the correction as a Pauli (string or row) on the     *)
(* code's qubits, or a Missing to say it gives up.  The layer does not know     *)
(* what f does; it only asks it for corrections, so f can call out through      *)
(* ExternalEvaluate as easily as it can be a lookup.                            *)
(*                                                                              *)
(* NOTHING IS RE-IMPLEMENTED.  Every built-in delegates to the engine function  *)
(* that already computed it, with the same memoisation, so the object and the   *)
(* old option strings answer decision for decision identically -- including the *)
(* detector model's herald filter (rows a verification check rejects are not    *)
(* offered as explanations), which is what moved the measured exponent of the   *)
(* verified-cat extraction from 1.73 to 1.965 and is the easiest thing to lose  *)
(* in a refactor.  The tests compare tables, not rates, for that reason.        *)
(*                                                                              *)
(* A decoder is passed back to the rate as "Decoder" -> dec at code capacity,   *)
(* so a custom decoder is scored by exactly the machinery the built-ins are.    *)
(* ============================================================================ *)

QECDecoder::usage = "QECDecoder[code] is the minimum-weight lookup decoder of a stabilizer code.\nQECDecoder[code, noise] is the maximum-likelihood decoder for code-capacity noise, and the detector-model decoder for circuit-level or phenomenological noise.\nQECDecoder[dem] is the decoder of a detector error model: for each detector pattern, the logical flip made most probable by the fewest faults that produce it.\nQECDecoder[code, f] wraps a decoding function f, which maps a syndrome (a 0/1 list) to a correction Pauli or Missing[]; this is how an external decoder is plugged in.\ndec[\"Decode\", syndrome] gives the correction. dec[prop] gives a property; dec[\"Properties\"] lists them.";

QECDecoder::badsyn = "The syndrome must be a 0/1 list of length `1`.";
QECDecoder::badcorr = "The decoding function returned `1` for syndrome `2`, which is neither a Pauli on `3` qubits nor a Missing.";
QECDecoder::wrongsyn = "The decoding function returned `1` for syndrome `2`, but `1` has syndrome `3`, so it does not return the state to the code space.";
QECDecoder::neednoise = "The `1` decoder reads the noise; build it with QECDecoder[code, noise, \"Method\" -> \"`1`\"].";
QECDecoder::method = "`1` is not a decoding method; the methods are Automatic, \"MaximumLikelihood\", \"Matching\" and \"MinimumWeight\".";
QECDecoder::level = "This decoder was built for code-capacity noise and reads syndromes, not detector patterns; build it from the detector model to score a noisy experiment.";
QECDecoder::othercode = "The decoder was built for a different code; it can only score the code it decodes.";
QECDecoder::othergens = "The decoder was built for the same code written with other generators, and it reads syndromes against those generators; build it from the code being scored.";
QECDecoder::detector = "A detector-model decoder reads detector patterns, not code-capacity syndromes. Its rate is QECDetectorModel[code, noise][\"LogicalErrorRate\"].";

Options[QECDecoder] = {"Method" -> Automatic, "DecoderReach" -> Automatic, "Rounds" -> Automatic, "Extraction" -> "BareAncilla"};

decoderData[QECDecoder[d_Association]] := d


(* ---- construction ---- *)

(* A noise model that failed, as one made invalid by substitution, has said why;
   the failure is passed on. *)
QECDecoder[_QECCode, f_ ? FailureQ, ___] := f

(* A decoder whose rates were made impossible by substitution is refused with the
   reason its model or its noise gives. *)
QECDecoder[d_Association] /; AssociationQ[Lookup[d, "Model"]] && ! ratesValidQ[d["Model"]] := QECDetectorModel[d["Model"]]
QECDecoder[d_Association] /; ! ratesValidQ[d] := ratesFailure[d]

(* so is a reach that is not a number of errors *)
QECDecoder[_QECCode | _QECDetectorModel, opts : OptionsPattern[]] /; ! reachValidQ[OptionValue[QECDecoder, {opts}, "DecoderReach"]] :=
    reachFailure[OptionValue[QECDecoder, {opts}, "DecoderReach"]]
QECDecoder[_QECCode, _QECNoiseModel, opts : OptionsPattern[]] /; ! reachValidQ[OptionValue[QECDecoder, {opts}, "DecoderReach"]] :=
    reachFailure[OptionValue[QECDecoder, {opts}, "DecoderReach"]]

QECDecoder[_QECCode, opts : OptionsPattern[]] /; ! decoderMethodQ[OptionValue[QECDecoder, {opts}, "Method"]] :=
    qecMessageFailure[QECDecoder::method, OptionValue[QECDecoder, {opts}, "Method"]]

QECDecoder[_QECCode, opts : OptionsPattern[]] /; MatchQ[OptionValue[QECDecoder, {opts}, "Method"], "MaximumLikelihood" | "Matching"] :=
    qecMessageFailure[QECDecoder::neednoise, OptionValue[QECDecoder, {opts}, "Method"]]

QECDecoder[QECCode[a_Association], opts : OptionsPattern[]] := With[
    {reach = decoderReachFor[a, OptionValue[QECDecoder, {opts}, "DecoderReach"]]},
    QECDecoder[<|"Method" -> "MinimumWeight", "Code" -> a, "Reach" -> reach|>]
]

(* The methods a decoder can be built with.  Anything else is refused before any
   decoder is built, rather than replaced by a default. *)
decoderMethodQ[m_] := MatchQ[m, Automatic | "MaximumLikelihood" | "Matching" | "MinimumWeight"]

QECDecoder[_QECCode, _QECNoiseModel, opts : OptionsPattern[]] /; ! decoderMethodQ[OptionValue[QECDecoder, {opts}, "Method"]] :=
    qecMessageFailure[QECDecoder::method, OptionValue[QECDecoder, {opts}, "Method"]]

QECDecoder[_QECDetectorModel, opts : OptionsPattern[]] /; ! decoderMethodQ[OptionValue[QECDecoder, {opts}, "Method"]] :=
    qecMessageFailure[QECDecoder::method, OptionValue[QECDecoder, {opts}, "Method"]]

QECDecoder[QECCode[a_Association], QECNoiseModel[noise_Association], opts : OptionsPattern[]] := Which[
    OptionValue[QECDecoder, {opts}, "Method"] === "Matching" && noiseLevel[noise] === "CodeCapacity",
        Replace[codeMatching[a, noise], _Association :> QECDecoder[<|"Method" -> "Matching", "Code" -> a, "Noise" -> noise|>]],
    OptionValue[QECDecoder, {opts}, "Method"] === "MinimumWeight" && noiseLevel[noise] === "CodeCapacity",
        QECDecoder[QECCode[a], "DecoderReach" -> OptionValue[QECDecoder, {opts}, "DecoderReach"]],
    noiseLevel[noise] =!= "CodeCapacity",
        With[{r = OptionValue[QECDecoder, {opts}, "Rounds"], e = OptionValue[QECDecoder, {opts}, "Extraction"]},
            QECDecoder[
                (* Automatic rounds: the model's own default *)
                QECDetectorModel[QECCode[a], QECNoiseModel[noise], Replace[r, Automatic -> Sequence[]], "Extraction" -> e],
                "DecoderReach" -> OptionValue[QECDecoder, {opts}, "DecoderReach"],
                "Method" -> OptionValue[QECDecoder, {opts}, "Method"]
            ]
        ],
    ! exactEnumerableQ[a],
        qecMessageFailure[QECLogicalErrorRate::mlneedsall, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit],
    ! referenceResolvedQ[noise],
        decoderReference[noise],
    True,
        QECDecoder[<|"Method" -> "MaximumLikelihood", "Code" -> a, "Noise" -> noise|>]
]

QECDecoder[code_QECCode, qc_Wolfram`QuantumFramework`QuantumChannel, opts : OptionsPattern[]] :=
    Replace[QECNoiseModel[qc], {noise_QECNoiseModel :> QECDecoder[code, noise, opts], f_ ? FailureQ :> f, _ -> $Failed}]

(* From a detector model the decoder is fixed at that model's rates: scored on an
   experiment of the same shape at other rates it keeps its rule (see demDecoderFor). *)
QECDecoder[QECDetectorModel[dem_Association ? demCodeFreeQ], opts : OptionsPattern[]] := With[
    {method = OptionValue[QECDecoder, {opts}, "Method"], base = <|"Code" -> Missing["NotApplicable"], "Model" -> dem|>},
    Switch[method,
        (* the decoder dem["LogicalErrorRate"] scores *)
        Automatic | "MaximumLikelihood",
            If[ 2^demBits[dem] > $QECExactDetectorLimit,
                qecMessageFailure[QECLogicalErrorRate::detbig, dem["Detectors"], dem["Observables"] + Lookup[dem, "Heralds", 0],
                    2^demBits[dem], $QECExactDetectorLimit],
                QECDecoder[Prepend[base, "Method" -> "MaximumLikelihood"]]
            ],
        "Matching",
            Replace[demMatching[dem], _Association :> QECDecoder[Prepend[base, "Method" -> "Matching"]]],
        _,
            QECDecoder[Join[<|"Method" -> "DetectorModel"|>, base, <|"Reach" -> demReach[dem, OptionValue[QECDecoder, {opts}, "DecoderReach"]]|>]]
    ]
]

QECDecoder[QECDetectorModel[dem_Association], opts : OptionsPattern[]] := Which[
    OptionValue[QECDecoder, {opts}, "Method"] === "MaximumLikelihood" && 2^demBits[dem] > $QECExactDetectorLimit,
        qecMessageFailure[QECLogicalErrorRate::detbig, dem["Detectors"], dem["Observables"] + Lookup[dem, "Heralds", 0],
            2^demBits[dem], $QECExactDetectorLimit],
    OptionValue[QECDecoder, {opts}, "Method"] === "MaximumLikelihood",
        QECDecoder[<|"Method" -> "MaximumLikelihood", "Code" -> dem["Code"], "Model" -> dem|>],
    OptionValue[QECDecoder, {opts}, "Method"] =!= "Matching",
        With[{reach = decoderReachFor[dem["Code"], OptionValue[QECDecoder, {opts}, "DecoderReach"]]},
            QECDecoder[<|"Method" -> "DetectorModel", "Code" -> dem["Code"], "Model" -> dem, "Reach" -> reach|>]
        ],
    codeGraphlikeQ[dem["Code"]],
        QECDecoder[<|"Method" -> "Matching", "Code" -> dem["Code"], "Model" -> dem|>],
    True,
        notGraphlikeFailure[dem["Code"]]
]

QECDecoder[QECCode[a_Association], f : Except[_QECNoiseModel | _Wolfram`QuantumFramework`QuantumChannel | _Rule | _RuleDelayed | _String | _Integer | _List]] :=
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

decodeWith["MaximumLikelihood", d_ /; KeyExistsQ[d, "Model"], syn_] := Replace[
    demMaximumLikelihoodTable[d["Model"]], {
        f_ ? FailureQ :> f,
        table_ :> Replace[
            Lookup[decoderLookup[table, {FromDigits[syn, 2]}], FromDigits[syn, 2], Missing["UndecodableSyndrome", syn]],
            obs_Integer :> IntegerDigits[obs, 2, d["Model"]["Observables"]]]}
]

decodeWith["MaximumLikelihood", d_, syn_] := Replace[
    Lookup[codeCosetRepresentatives[d["Code"], d["Noise"]], FromDigits[syn, 2], Missing["UndecodableSyndrome", syn]],
    v : {__Integer} :> pauliString[v]
]

decodeWith["DetectorModel", d_, syn_] := Replace[demDecoderTable[d["Model"], d["Reach"]], table_Association :> Replace[
    Lookup[table, FromDigits[syn, 2], Missing["UndecodableSyndrome", syn]],
    obs_Integer :> IntegerDigits[obs, 2, d["Model"]["Observables"]]
]]

(* Matching answers in the decoder's own terms: a correction Pauli at code capacity,
   the observables to flip for a detector model. *)
decoderMatching[d_Association /; KeyExistsQ[d, "Model"]] := demMatching[d["Model"]]
decoderMatching[d_Association] := codeMatching[d["Code"], d["Noise"]]

decodeWith["Matching", d_, syn_] := With[
    {r = matchingDecodeIndices[decoderMatching[d], Flatten @ Position[syn, 1]]},
    Which[
        MissingQ[r], r,
        KeyExistsQ[d, "Model"], IntegerDigits[First[r], 2, d["Model"]["Observables"]],
        True, With[{n = d["Code"]["Qubits"]},
            pauliString[Append[If[Last[r] === 0, ConstantArray[0, 2 n], Last[r]], 0]]]
    ]
]

decodeWith["Function", d_, syn_] := With[{n = d["Code"]["Qubits"], out = d["Function"][syn]},
    Which[
        MissingQ[out], out,
        ! (QECPauliQ[out] && pauliQubits[pauliVector[out]] === n),
            qecMessageFailure[QECDecoder::badcorr, out, syn, n],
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

methodTable["MaximumLikelihood", d_ /; KeyExistsQ[d, "Model"]] := With[
    {nd = d["Model"]["Detectors"], no = d["Model"]["Observables"]},
    Replace[demMaximumLikelihoodTable[d["Model"]], t : Except[_ ? FailureQ] :>
        AssociationMap[IntegerDigits[decoderLookup[t, {FromDigits[#, 2]}][FromDigits[#, 2]], 2, no] &, Tuples[{0, 1}, nd]]]
]

methodTable["MaximumLikelihood", d_] := With[{m = codeStabilizerCount[d["Code"]]},
    KeyMap[IntegerDigits[#, 2, m] &, pauliString /@ codeCosetRepresentatives[d["Code"], d["Noise"]]]
]

methodTable["DetectorModel", d_] := With[{nd = d["Model"]["Detectors"], no = d["Model"]["Observables"]},
    Replace[demDecoderTable[d["Model"], d["Reach"]], table_Association :>
        KeyMap[IntegerDigits[#, 2, nd] &, IntegerDigits[#, 2, no] & /@ table]]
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
methodTable["Matching", d_] := With[{m = decoderSyndromeLength[d]},
    If[ m <= 16,
        DeleteMissing @ AssociationMap[decodeWith["Matching", d, #] &, Tuples[{0, 1}, m]],
        Missing["TooLarge", 2^m]
    ]
]

(* syndrome key -> class key, the form the exact and sampled rates consume.  A
   syndrome the decoder does not answer is absent, which the rate counts as a failure,
   exactly as it does for the built-in table. *)
decoderClassTable[d_Association] := methodClassTable[d["Method"], d]

methodClassTable["Matching", d_] := matchingLookup[codeMatching[d["Code"], d["Noise"]]]
methodClassTable["MaximumLikelihood", d_] := codeMaximumLikelihoodDecoder[d["Code"], d["Noise"]]
methodClassTable["MinimumWeight", d_] := codeMinimumWeightDecoder[d["Code"], d["Reach"]]
methodClassTable[_, d_] := With[{table = decoderTable[d]},
    Which[
        FailureQ[table], table,
        table === <||>, <||>,
        True,
        With[{keys = codeLabelKeys[d["Code"], pauliVector /@ Values[table]]},
            AssociationThread[bitRowsToIntegers[Keys[table]] -> Last[keys]]
        ]
    ]
]

(* The rate's "Decoder" option accepts the object.  A detector-model decoder has no
   code-capacity class table -- it decodes detectors, not syndromes -- and a decoder
   built for one code cannot score another.  A code equal to the decoder's but
   written with other generators is the same stabilizer group: minimum weight and
   maximum likelihood choose the correction from the group alone, so they are built
   again on the scored generators; a matching graph or a decoding function reads the
   generators themselves, and is refused. *)
decoderFor[a_Association, noise_Association, QECDecoder[d_Association], reach_] := Which[
    KeyExistsQ[d, "Model"],
        qecMessageFailure[QECDecoder::detector],
    d["Code"] === a,
        decoderClassTable[d],
    ! TrueQ[QECCode[d["Code"]] == QECCode[a]],
        qecMessageFailure[QECDecoder::othercode],
    MemberQ[{"MinimumWeight", "MaximumLikelihood"}, d["Method"]],
        decoderClassTable[Append[d, "Code" -> a]],
    True,
        qecMessageFailure[QECDecoder::othergens]
]


(* ---- properties ---- *)

$decoderProperties = {"Method", "Code", "Reach", "Noise", "DetectorModel", "ReferenceRates", "Table", "Decode", "Graph", "Properties"};

QECDecoder[_Association]["Properties"] := $decoderProperties
QECDecoder[d_Association]["Method"] := d["Method"]
QECDecoder[d_Association]["Code"] := Replace[d["Code"], c_Association :> QECCode[c]]
QECDecoder[d_Association]["Reach"] := Lookup[d, "Reach", Missing["NotApplicable"]]
QECDecoder[d_Association]["Noise"] := Replace[Lookup[d, "Noise", Missing["NotApplicable"]], n_Association :> QECNoiseModel[n]]
QECDecoder[d_Association]["DetectorModel"] := Replace[Lookup[d, "Model", Missing["NotApplicable"]], m_Association :> QECDetectorModel[m]]
(* The rates at which the decoder's weights were taken: a symbolic model's parameters
   set to the reference point, and nothing to set for numeric rates. *)
QECDecoder[d_Association]["ReferenceRates"] := Which[
    d["Method"] === "MinimumWeight" || d["Method"] === "Function", Missing["NotApplicable"],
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
QECDecoder[d_Association]["Graph"] /; d["Method"] === "Matching" := decoderMatching[d]["Graph"]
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
