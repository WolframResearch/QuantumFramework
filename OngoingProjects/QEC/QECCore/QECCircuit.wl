(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECCircuit]


(* ============================================================================ *)
(* The noisy circuit of an error-correction experiment.                         *)
(*                                                                              *)
(* A QEC experiment is a noisy Clifford circuit.  Some parities of its          *)
(* measurement outcomes are fixed when nothing goes wrong (the detectors) and   *)
(* another gives the logical result (the observable).  Noise sits at independent *)
(* locations, each with mutually exclusive Pauli outcomes, and every outcome     *)
(* flips a fixed set of detectors and observables.  The joint law of those bits  *)
(* is the detector model, and every rate is a function of it.                    *)
(*                                                                              *)
(* QECCircuit holds the circuit; circ["DetectorModel"] gives its law through the *)
(* routes that already compute it:                                              *)
(*                                                                              *)
(*   QECCircuit[code, noise, r]        the memory experiment: r rounds of noisy *)
(*                                     syndrome extraction and one noiseless     *)
(*                                     readout, built from the code              *)
(*   QECCircuit[stim, marker -> p]     a circuit in Stim's text format, with its *)
(*                                     own DETECTOR and OBSERVABLE_INCLUDE lines *)
(*                                                                              *)
(* The noise of a memory is given as a description, "Circuit"[p] or a           *)
(* QECNoiseModel (a QuantumChannel through QECNoiseModel); the noise of a Stim circuit is written in the file, every rate *)
(* equal to the marker, which is replaced by p.                                  *)
(*                                                                              *)
(* Data: "Kind" ("Memory" or "Stim"), "Instructions" (the internal tuples),      *)
(* "Qubits", and per kind:                                                       *)
(*   Memory  "Code", "Noise", "Rounds", "Extraction", "Basis"                    *)
(*   Stim    "Parsed" (the reader's record), "Marker", "Rate", "Source"          *)
(* ============================================================================ *)


QECCircuit::usage = "QECCircuit[code, noise, r] represents the memory experiment of a stabilizer code: r rounds of noisy syndrome extraction followed by one noiseless readout, under phenomenological or circuit-level noise given as \"Circuit\"[p] or as a QECNoiseModel; a QuantumChannel enters through QECNoiseModel[channel, \"MeasurementError\" -> q].\nQECCircuit[code, noise] uses as many rounds as the code's distance, or one round when the distance is not a finite positive integer.\nQECCircuit[stim, marker -> p] reads a circuit in Stim's text format, a string or File[path], with every noise rate equal to marker replaced by p; its detectors and observables are the circuit's own.\ncirc[\"DetectorModel\"] gives the exact joint law of the detector and observable bits as a QECDetectorModel. circ[prop] gives a property; circ[\"Properties\"] lists them.";

QECCircuit::rounds = "The number of rounds must be a positive integer; got `1`.";
QECCircuit::level = "A memory experiment needs phenomenological or circuit-level noise; this noise is code-capacity, which has no circuit. Use QECLogicalErrorRate[code, noise] for it, or give \"Circuit\"[p], or a channel with readout errors as QECNoiseModel[channel, \"MeasurementError\" -> q].";
QECCircuit::extraction = "\"Extraction\" -> `1` is not a known syndrome extraction; the choices are `2`.";
QECCircuit::basis = "\"Basis\" -> `1` is not a memory basis; the choices are All, \"X\" and \"Z\".";
QECCircuit::basiscss = "A memory in one basis keeps the checks of one Pauli type, which needs a CSS code; this one is not.";
QECCircuit::optx = "Unknown option `1`; the options are \"Extraction\" and \"Basis\".";
QECCircuit::marker = "A circuit in Stim's text format needs the rule marker -> p that names its noise rate.";
QECCircuit::stimopt = "A circuit in Stim's text format takes nothing after its marker rule; got `1`.";
QECCircuit::stim = "The Stim writer emits the bare-ancilla memory in both bases; this circuit uses `1`.";

Options[QECCircuit] = {"Extraction" -> "BareAncilla", "Basis" -> All};


(* ---- the memory experiment ---- *)

(* The noise as the object the detector-model routes read: a description such as
   "Circuit"[p] or "Depolarizing"[p] goes through QECNoiseModel. *)
circuitNoise[n_QECNoiseModel] := n
circuitNoise[f_ ? FailureQ] := f
circuitNoise[n_] := QECNoiseModel[n]

QECCircuit[code_QECCode, noise : Except[_Rule | _RuleDelayed], opts : (_Rule | _RuleDelayed)...] /; QECCodeQ[code] :=
    QECCircuit[code, noise, defaultRounds[First[code]], opts]

(* An option the memory does not take is refused before any option is read. *)
QECCircuit[code_QECCode, Except[_Rule | _RuleDelayed], Repeated[Except[_Rule | _RuleDelayed], {0, 1}], opts : (_Rule | _RuleDelayed)...] /;
    QECCodeQ[code] && FilterRules[{opts}, Except[Options[QECCircuit]]] =!= {} :=
    qecMessageFailure[QECCircuit::optx, First[FilterRules[{opts}, Except[Options[QECCircuit]]]]]

QECCircuit[code : QECCode[a_Association], noise : Except[_Rule | _RuleDelayed], rounds_, opts : (_Rule | _RuleDelayed)...] /; QECCodeQ[code] := With[
    {n = circuitNoise[noise], mode = OptionValue[QECCircuit, {opts}, "Extraction"], basis = OptionValue[QECCircuit, {opts}, "Basis"]},
    Which[
        FailureQ[n], n,
        ! (IntegerQ[rounds] && rounds > 0),
            qecMessageFailure[QECCircuit::rounds, rounds],
        noiseLevel[n] === "CodeCapacity",
            qecMessageFailure[QECCircuit::level],
        ! MemberQ[$codeExtractions, mode],
            qecMessageFailure[QECCircuit::extraction, mode, $codeExtractions],
        ! MemberQ[{All, "X", "Z"}, basis],
            qecMessageFailure[QECCircuit::basis, basis],
        basis =!= All && ! codeCSSQ[a],
            qecMessageFailure[QECCircuit::basiscss],
        True,
            With[{ex = codeExtraction[a, rounds, mode]},
                QECCircuit[<|
                    "Kind" -> "Memory",
                    "Instructions" -> ex["Instructions"],
                    "Qubits" -> ex["Qubits"],
                    "Code" -> a,
                    "Noise" -> First[n],
                    "Rounds" -> rounds,
                    "Extraction" -> mode,
                    "Basis" -> basis
                |>]
            ]
    ]
]


(* ---- a circuit in Stim's text format ---- *)

(* The reader and the marker check run here, so a circuit that cannot be read, or a
   rate that is not the marker, is refused when the circuit is made. *)
QECCircuit[source : (_String | File[_String]), spec : (marker_ ? (NumericQ[#] && Im[#] === 0 &) -> rate_)] /; 0 <= marker <= 1 := With[
    {exact = stimExactMarker[marker]},
    Replace[stimParse[source], parsed_Association :> Replace[
        stimMechanisms[parsed, exact -> rate],
        _List :> QECCircuit[<|
            "Kind" -> "Stim",
            "Instructions" -> parsed["Instructions"],
            "Qubits" -> parsed["Qubits"],
            "Parsed" -> parsed,
            "Marker" -> exact,
            "Rate" -> rate,
            "Source" -> Replace[source, File[path_] :> ReadString[path]]
        |>]
    ]]
]

QECCircuit[_String | File[_String], spec_] := qecMessageFailure[QECStimDetectorModel::spec, spec]

QECCircuit[_String | File[_String]] := qecMessageFailure[QECCircuit::marker]

QECCircuit[_String | File[_String], _Rule, extra__] := qecMessageFailure[QECCircuit::stimopt, First[{extra}]]

QECCircuit[f_ ? FailureQ, ___] := f


(* ---- the detector model ---- *)

(* Each kind through the route that already builds its law, so the model is the very
   one QECDetectorModel and QECStimDetectorModel give. *)
circuitDetectorModel[a_Association] /; a["Kind"] === "Memory" := QECDetectorModel[
    QECCode[a["Code"]], QECNoiseModel[a["Noise"]], a["Rounds"],
    "Extraction" -> a["Extraction"], "Basis" -> a["Basis"]
]

circuitDetectorModel[a_Association] /; a["Kind"] === "Stim" := Replace[
    stimModel[a["Parsed"], a["Marker"] -> a["Rate"]],
    m_Association :> QECDetectorModel[m]
]


(* ---- properties ---- *)

$qecCircuitProperties = {
    "Kind", "Instructions", "Qubits", "Depth", "InstructionCount", "GateCounts",
    "Measurements", "Heralds", "QuantumCircuitOperator", "Diagram",
    "Code", "Noise", "Rounds", "Extraction", "Basis",
    "Detectors", "Observables", "DetectorModel", "LogicalErrorRate", "Stim", "Properties"
};

QECCircuit[_Association]["Properties"] := $qecCircuitProperties

QECCircuit[a_Association]["Kind"] := a["Kind"]
QECCircuit[a_Association]["Instructions"] := instructionRules[a["Instructions"]]
QECCircuit[a_Association]["Qubits"] := a["Qubits"]
QECCircuit[a_Association]["Depth"] := gadgetDepth[a["Instructions"], a["Qubits"]]
QECCircuit[a_Association]["InstructionCount"] := Length[a["Instructions"]]
QECCircuit[a_Association]["GateCounts"] := gadgetGateCounts[a["Instructions"]]
QECCircuit[a_Association]["Measurements"] := gadgetMeasurements[a["Instructions"]]
QECCircuit[a_Association]["Heralds"] := gadgetHeralds[a["Instructions"]]
QECCircuit[a_Association]["QuantumCircuitOperator"] := gadgetCircuitOperator[a["Instructions"]]
QECCircuit[a_Association]["Diagram", opts___] := gadgetDiagram[a["Instructions"], opts]

QECCircuit[a_Association]["Code"] := If[a["Kind"] === "Memory", QECCode[a["Code"]], Missing["NotApplicable"]]
QECCircuit[a_Association]["Noise"] := Switch[a["Kind"],
    "Memory", QECNoiseModel[a["Noise"]],
    "Stim", a["Marker"] -> a["Rate"]
]
QECCircuit[a_Association]["Rounds"] := Lookup[a, "Rounds", Missing["NotApplicable"]]
QECCircuit[a_Association]["Extraction"] := Lookup[a, "Extraction", Missing["NotApplicable"]]
QECCircuit[a_Association]["Basis"] := Lookup[a, "Basis", Missing["NotApplicable"]]

QECCircuit[a_Association]["DetectorModel"] := circuitDetectorModel[a]
QECCircuit[a_Association]["Detectors"] := Switch[a["Kind"],
    "Stim", Length[a["Parsed"]["Detectors"]],
    _, circuitDetectorModel[a]["Detectors"]
]
QECCircuit[a_Association]["Observables"] := Switch[a["Kind"],
    "Stim", Length[a["Parsed"]["Observables"]],
    _, circuitDetectorModel[a]["Observables"]
]

(* The rate under the model's own decoder, or under the decoder, count and All the
   detector model's own "LogicalErrorRate" takes. *)
QECCircuit[a_Association]["LogicalErrorRate", args___] := circuitDetectorModel[a]["LogicalErrorRate", args]

(* The Stim text of the circuit: the file as it was read, or the memory as the Stim
   writer emits it. *)
QECCircuit[a_Association]["Stim", opts___] := Switch[a["Kind"],
    "Stim", a["Source"],
    _, Which[
        a["Extraction"] =!= "BareAncilla",
            qecMessageFailure[QECCircuit::stim, "\"Extraction\" -> \"" <> a["Extraction"] <> "\""],
        a["Basis"] =!= All,
            qecMessageFailure[QECCircuit::stim, "\"Basis\" -> \"" <> a["Basis"] <> "\""],
        True,
            QECStim[QECCode[a["Code"]], QECNoiseModel[a["Noise"]], a["Rounds"], opts]
    ]
]


(* ---- the rate of a circuit ---- *)

QECLogicalErrorRate[circ_QECCircuit ? QECCircuitQ, args___] := circ["LogicalErrorRate", args]


(* ---- formatting ---- *)

QECCircuit /: MakeBoxes[obj : QECCircuit[a_Association] /; KeyExistsQ[a, "Kind"] && KeyExistsQ[a, "Instructions"],
    form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECCircuit,
        obj,
        None,
        {
            BoxForm`SummaryItem[{"Kind: ", a["Kind"]}],
            BoxForm`SummaryItem[{"Qubits: ", a["Qubits"]}],
            If[a["Kind"] === "Memory",
                BoxForm`SummaryItem[{"Rounds: ", a["Rounds"]}],
                BoxForm`SummaryItem[{"Detectors: ", Length[a["Parsed"]["Detectors"]]}]
            ]
        },
        {
            BoxForm`SummaryItem[{"Instructions: ", Length[a["Instructions"]]}],
            BoxForm`SummaryItem[{"Gate counts: ", gadgetGateCounts[a["Instructions"]]}]
        },
        form,
        "Interpretable" -> False
    ]
