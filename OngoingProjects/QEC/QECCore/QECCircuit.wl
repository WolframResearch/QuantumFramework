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
(* A circuit is also built from a named gadget of the fault-tolerance           *)
(* construction:                                                                *)
(*                                                                              *)
(*   QECCircuit["CatState"[m]]                     a verified m-qubit cat state  *)
(*   QECCircuit[code, "PauliMeasurement"[P]]       a fault-tolerant measurement  *)
(*                                                 of the Pauli P                *)
(*   QECCircuit[code, "SteaneCorrection"]          Steane error correction       *)
(*   QECCircuit[code, "ExtendedRectangle"[loc]]    the extended rectangle of a   *)
(*                                                 location                      *)
(*   QECCircuit[code, "FaultTolerant"[gates]]      FT(C) of a logical circuit    *)
(*   QECCircuit[code, "TransversalGate"[g]]        a gate applied qubit by qubit *)
(*                                                                              *)
(* These have no declared detectors yet, so their detector model is             *)
(* Missing["NotAvailable"].  Their own properties, such as "MalignantPairs",    *)
(* are answered by gadgetProperty, and a property of another kind is            *)
(* Missing["NotApplicable"].                                                    *)
(*                                                                              *)
(* The noise of a memory is given as a description, "Circuit"[p] or a           *)
(* channel with a readout error; the noise of a Stim circuit is written in the   *)
(* file, every rate                                                              *)
(* equal to the marker, which is replaced by p.                                  *)
(*                                                                              *)
(* Data: "Kind" ("Memory", "Stim", or a gadget kind), "Instructions" (the       *)
(* internal tuples), "Qubits", and per kind:                                     *)
(*   Memory  "Code", "Noise", "Rounds", "Extraction", "Basis"                    *)
(*   Stim    "Parsed" (the reader's record), "Marker", "Rate", "Source"          *)
(*   gadget  the gadget's own record, the keys its builder gives                 *)
(* ============================================================================ *)


QECCircuit::usage = "QECCircuit[code, noise, r] represents the memory experiment of a stabilizer code: r rounds of noisy syndrome extraction followed by one noiseless readout, under phenomenological or circuit-level noise given as \"Circuit\"[p] or as {channel, \"MeasurementError\" -> q}, where channel is \"BitFlip\"[p] or any other noise on the data qubits.\nQECCircuit[code, noise] uses as many rounds as the code's distance, or one round when the distance is not a finite positive integer.\nQECCircuit[stim, marker -> p] reads a circuit in Stim's text format, a string or File[path], with every noise rate equal to marker replaced by p; its detectors and observables are the circuit's own, in the order it declares them. Its detector model has no code, so its own decoder is maximum likelihood, the best one at every value of p when p is symbolic.\nQECCircuit[\"CatState\"[m]] gives a verified m-qubit cat state; QECCircuit[\"CatState\"[qubits, check]] places it on given qubits. The options \"Pairs\" and \"Repetitions\" set its checks.\nQECCircuit[code, \"PauliMeasurement\"[P]] gives the fault-tolerant measurement of the Pauli P through verified cat states; QECCircuit[code, \"PauliMeasurement\"[P, r]] uses r repetitions. The options are \"Pairs\", \"CatRepetitions\" and \"ErrorCorrection\".\nQECCircuit[code, \"SteaneCorrection\"] gives the Steane error-correction gadget of a CSS code; QECCircuit[code, \"SteaneCorrection\"[offset]] places its ancilla block after the given qubit. The options are \"Order\" and \"Ancilla\".\nQECCircuit[code, \"ExtendedRectangle\"[location]] gives the extended rectangle of a location: \"Preparation\", \"Measurement\", \"Wait\", a one-qubit Clifford such as \"H\", \"CNOT\", or \"T\", the pi/8 gate by magic-state injection. The options are \"Ancilla\" and \"Order\"; circ[\"BadProbabilityBound\", p] bounds the probability that more locations fault than the code corrects, and circ[\"FaultToleranceCheck\"] reports whether that bounds the failure.\nQECCircuit[code, \"FaultTolerant\"[gates]] gives the fault-tolerant simulation of a logical Clifford circuit written as for QuantumCircuitOperator, such as {\"Reset\" -> 1, \"H\" -> 1, \"Measurement\" -> 1}. The options are \"Order\" and \"Ancilla\".\nQECCircuit[code, \"TransversalGate\"[g]] applies g to every qubit of a block, where g is \"H\", \"S\", \"Sdg\", \"V\", \"Vdg\", \"X\", \"Y\", \"Z\", \"I\", a list of those applied in order, or a two-block gate \"CNOT\", \"CZ\" or \"SWAP\"; g -> blocks says which blocks it acts on, and the option \"Blocks\" how many there are.\ncirc[\"Stim\"] gives the circuit in Stim's text format; for a memory the option \"Observable\" -> \"Z\" or \"X\" chooses the logical operator that is kept.\ncirc[\"DetectorModel\"] gives the exact joint law of the detector and observable bits as a QECDetectorModel. circ[prop] gives a property; circ[\"Properties\"] lists them.";

QECCircuit::rounds = "The number of rounds must be a positive integer; got `1`.";
QECCircuit::level = "A memory experiment needs phenomenological or circuit-level noise; this noise is code-capacity, which has no circuit. Use QECLogicalErrorRate[code, noise] for it, or give \"Circuit\"[p], or a channel with readout errors as {channel, \"MeasurementError\" -> q}.";
QECCircuit::extraction = "\"Extraction\" -> `1` is not a known syndrome extraction; the choices are `2`.";
QECCircuit::basis = "\"Basis\" -> `1` is not a memory basis; the choices are All, \"X\" and \"Z\".";
QECCircuit::basiscss = "\"Results\" -> \"ReadoutChecks\" keeps the checks of one Pauli type, so each measured check has to be made of X only or of Z only; this code has others. With \"Results\" -> \"AllChecks\" one readout of any code can be scored.";
QECCircuit::results = "\"Results\" -> `1` does not say which results the decision uses; the choices are \"AllChecks\" and \"ReadoutChecks\".";
QECCircuit::optx = "Unknown option `1`; the options are \"Extraction\" and \"Basis\".";
QECCircuit::marker = "A circuit in Stim's text format needs the rule marker -> p that names its noise rate.";
QECCircuit::stimopt = "A circuit in Stim's text format takes nothing after its marker rule; got `1`.";

Options[QECCircuit] = {"Extraction" -> "BareAncilla", "Basis" -> All};


(* ---- the memory experiment ---- *)

(* A circuit is checked again whenever it is evaluated, so one whose rates were made
   impossible by substitution, as circ /. p -> 2, is refused. *)
QECCircuit[a_Association] /; ! ratesValidQ[a] := ratesChecked[QECCircuit, a]

(* WHAT A MEMORY EXPERIMENT REFUSES: the failure that says why there is no such experiment, or
   None.  The circuit, its detector model, its logical error rate and a threshold sweep all
   ask here. *)
memoryRefusal[a_Association, noise_Association, rounds_, extraction_, basis_, results_ : "AllChecks"] := Which[
    ! MatchQ[rounds, _Integer ? Positive],
        qecMessageFailure[QECCircuit::rounds, rounds],
    noiseLevel[noise] === "CodeCapacity",
        qecMessageFailure[QECCircuit::level],
    ! choiceQ[$codeExtractions, extraction],
        qecMessageFailure[QECCircuit::extraction, extraction, $codeExtractions],
    True,
        Replace[basisRefusal[basis, results], None :> If[basis =!= All && results === "ReadoutChecks" && ! typedChecksQ[a], qecMessageFailure[QECCircuit::basiscss], None]]
]

(* The readouts a rate can score and the results its decision may use, whatever the noise. *)
basisRefusal[All | "X" | "Z", "AllChecks" | "ReadoutChecks"] := None
basisRefusal[All | "X" | "Z", results_] := qecMessageFailure[QECCircuit::results, results]
basisRefusal[basis_, _] := qecMessageFailure[QECCircuit::basis, basis]

QECCircuit[code_QECCode, noise : Except[_Rule | _RuleDelayed], opts : (_Rule | _RuleDelayed)...] /; QECCodeQ[code] :=
    QECCircuit[code, noise, defaultRounds[First[code]], opts]

(* An option the memory does not take is refused before any option is read. *)
QECCircuit[code_QECCode, Except[_Rule | _RuleDelayed], Repeated[Except[_Rule | _RuleDelayed], {0, 1}], opts : (_Rule | _RuleDelayed)...] /;
    QECCodeQ[code] && FilterRules[{opts}, Except[Options[QECCircuit]]] =!= {} :=
    qecMessageFailure[QECCircuit::optx, First[FilterRules[{opts}, Except[Options[QECCircuit]]]]]

QECCircuit[code : QECCode[a_Association], spec : Except[_Rule | _RuleDelayed], rounds_, opts : (_Rule | _RuleDelayed)...] /; QECCodeQ[code] := With[
    {mode = OptionValue[QECCircuit, {opts}, "Extraction"], basis = OptionValue[QECCircuit, {opts}, "Basis"]},
    withNoise[spec, Function[noise, Replace[memoryRefusal[a, noise, rounds, mode, basis], None :>
        With[{ex = codeExtraction[a, rounds, mode]},
            QECCircuit[<|
                "Kind" -> "Memory",
                "Instructions" -> ex["Instructions"],
                "Qubits" -> ex["Qubits"],
                "Code" -> a,
                "Noise" -> noise,
                "Rounds" -> rounds,
                "Extraction" -> mode,
                "Basis" -> basis
            |>]
        ]
    ]]]
]


(* ---- a circuit in Stim's text format ---- *)

(* The reader and the marker check run here, so a circuit that cannot be read, or a
   rate that is not the marker, is refused when the circuit is made. *)
QECCircuit[source : (_String | File[_String]), spec : (marker_ ? (NumericQ[#] && Im[#] === 0 &) -> rate_)] /; probabilityQ[marker] := With[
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

QECCircuit[_String | File[_String], spec_] := qecMessageFailure[QECCircuit::spec, spec]

QECCircuit[_String | File[_String]] := qecMessageFailure[QECCircuit::marker]

QECCircuit[_String | File[_String], _Rule, extra__] := qecMessageFailure[QECCircuit::stimopt, First[{extra}]]

QECCircuit[f_ ? FailureQ, ___] := f


(* ---- circuits built from a gadget ---- *)

(* kind -> the function that builds its record; the options are that function's own *)
$gadgetBuilders = <|
    "CatState" -> buildCatState,
    "PauliMeasurement" -> buildPauliMeasurement,
    "SteaneCorrection" -> buildErrorCorrection,
    "ExtendedRectangle" -> buildExtendedRectangle,
    "FaultTolerant" -> buildFaultTolerantCircuit,
    "TransversalGate" -> buildTransversalGate
|>;

QECCircuit::gadgetopt = "`1` is not an option of \"`2`\"; the options are `3`.";
QECCircuit::gadget = "`1` is not a gadget this circuit can be built from with these arguments.";

(* The gadget's record with its kind in front; a refusal by the builder is passed on,
   arguments the builder does not take are refused naming the spec as given, and an
   option it does not have is refused before anything is built. *)
gadgetCircuit[kind_String, spec_, args_List, opts_List] := With[
    {build = $gadgetBuilders[kind]},
    {unknown = FilterRules[Flatten[opts], Except[Options[build]]]},
    If[ unknown =!= {},
        qecMessageFailure[QECCircuit::gadgetopt, First[unknown], kind, Keys[Options[build]]],
        Replace[build @@ Join[args, Flatten[opts]], {
            a_Association :> QECCircuit[Prepend[a, "Kind" -> kind]],
            f_ ? FailureQ :> f,
            _ :> gadgetSpecFailure[spec]
        }]
    ]
]

gadgetSpecFailure[spec_] := qecMessageFailure[QECCircuit::gadget, spec]

QECCircuit["CatState"[m_Integer], opts : OptionsPattern[]] :=
    gadgetCircuit["CatState", "CatState"[m], {m}, {opts}]
QECCircuit["CatState"[qubits_List, check_Integer], opts : OptionsPattern[]] :=
    gadgetCircuit["CatState", "CatState"[qubits, check], {qubits, check}, {opts}]

QECCircuit[code_QECCode, "PauliMeasurement"[p_], opts : OptionsPattern[]] :=
    gadgetCircuit["PauliMeasurement", "PauliMeasurement"[p], {code, p}, {opts}]
QECCircuit[code_QECCode, "PauliMeasurement"[p_, reps_], opts : OptionsPattern[]] :=
    gadgetCircuit["PauliMeasurement", "PauliMeasurement"[p, reps], {code, p, reps}, {opts}]

QECCircuit[code_QECCode, "SteaneCorrection", opts : OptionsPattern[]] :=
    gadgetCircuit["SteaneCorrection", "SteaneCorrection", {code}, {opts}]
QECCircuit[code_QECCode, "SteaneCorrection"[offset_Integer], opts : OptionsPattern[]] :=
    gadgetCircuit["SteaneCorrection", "SteaneCorrection"[offset], {code, offset}, {opts}]

QECCircuit[code_QECCode, "ExtendedRectangle"[location_], opts : OptionsPattern[]] :=
    gadgetCircuit["ExtendedRectangle", "ExtendedRectangle"[location], {code, location}, {opts}]

QECCircuit[code_QECCode, "FaultTolerant"[gates_List], opts : OptionsPattern[]] :=
    gadgetCircuit["FaultTolerant", "FaultTolerant"[gates], {gates, code}, {opts}]

QECCircuit[code_QECCode, "TransversalGate"[gate_], opts : OptionsPattern[]] :=
    gadgetCircuit["TransversalGate", "TransversalGate"[gate], {code, gate}, {opts}]

(* A gadget spec with arguments no form above takes. *)
QECCircuit[___, spec : (Alternatives @@ Keys[$gadgetBuilders]) | (Alternatives @@ Keys[$gadgetBuilders])[___], ___] :=
    gadgetSpecFailure[spec]

(* The gadget forms are tried first, then the refusal of a malformed spec, then the
   memory forms, whose noise argument would otherwise take a gadget spec for a noise
   description. *)
gadgetFormQ[rule_] := ! FreeQ[First[rule], Alternatives @@ Keys[$gadgetBuilders]]
gadgetRefusalQ[rule_] := ! FreeQ[rule, gadgetSpecFailure]
DownValues[QECCircuit] = Join[
    Select[DownValues[QECCircuit], gadgetFormQ[#] && ! gadgetRefusalQ[#] &],
    Select[DownValues[QECCircuit], gadgetRefusalQ],
    Select[DownValues[QECCircuit], ! gadgetFormQ[#] &]
];

gadgetKindQ[a_Association] := KeyExistsQ[$gadgetBuilders, a["Kind"]]

$gadgetOnlyProperties := $gadgetOnlyProperties = Complement[
    Union @@ (gadgetPropertyNames /@ Keys[$gadgetBuilders]), $qecCircuitProperties];

$qecCircuitModelProperties = {"DetectorModel", "Detectors", "Observables", "LogicalErrorRate", "Stim"};

(* The malignant-pair count of an extended rectangle, from its circuit. *)
exRecMalignantCounts[QECCircuit[a_Association]] /; a["Kind"] === "ExtendedRectangle" :=
    exRecMalignantCounts[KeyDrop[a, "Kind"]]


(* ---- the detector model ---- *)

(* A memory through the detector model of its code, a Stim circuit through its own parities. *)
circuitDetectorModel[a_Association] /; a["Kind"] === "Memory" := QECDetectorModel[
    QECCode[a["Code"]], a["Noise"], a["Rounds"],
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
    "DataQubits", "Ancillas", "MeasurementLabels", "SyndromeMeasurement",
    "Detectors", "Observables", "DetectorModel", "LogicalErrorRate", "Stim", "Properties"
};

QECCircuit[a_Association]["Properties"] := If[gadgetKindQ[a],
    Append[DeleteDuplicates[Join[Most[$qecCircuitProperties], gadgetPropertyNames[a["Kind"]]]], "Properties"],
    $qecCircuitProperties
]

(* A gadget's own property: gadgetProperty[kind, record, prop], which each gadget's file
   defines for the properties that are its own.  A call no definition takes goes on to the
   rules below. *)
QECCircuit[a_Association][prop_String, args___] /; gadgetKindQ[a] && MemberQ[gadgetPropertyNames[a["Kind"]], prop] := With[
    {value = gadgetProperty[a["Kind"], KeyDrop[a, "Kind"], prop, args]},
    value /; Head[value] =!= gadgetProperty
]

(* Gadget circuits declare no detectors yet. *)
QECCircuit[a_Association][prop_String, ___] /; gadgetKindQ[a] && MemberQ[$qecCircuitModelProperties, prop] :=
    Missing["NotAvailable"]

(* A property of another kind of circuit. *)
QECCircuit[a_Association][prop_String, ___] /; MemberQ[$gadgetOnlyProperties, prop] &&
    ! (gadgetKindQ[a] && MemberQ[gadgetPropertyNames[a["Kind"]], prop]) :=
    Missing["NotApplicable"]

QECCircuit[a_Association]["Kind"] := a["Kind"]
QECCircuit[a_Association]["Instructions"] := instructionRules[a["Instructions"]]
QECCircuit[a_Association]["Qubits"] := a["Qubits"]
QECCircuit[a_Association]["Depth"] := gadgetDepth[a["Instructions"], a["Qubits"], Lookup[a, "After", <||>]]
QECCircuit[a_Association]["InstructionCount"] := Length[a["Instructions"]]
QECCircuit[a_Association]["GateCounts"] := gadgetGateCounts[a["Instructions"]]
QECCircuit[a_Association]["Measurements"] := gadgetMeasurements[a["Instructions"]]
QECCircuit[a_Association]["Heralds"] := gadgetHeralds[a["Instructions"]]
(* The pi/8 rectangle has gates that act on one measurement outcome only. *)
QECCircuit[a_Association]["QuantumCircuitOperator" | "Diagram", ___] /; a["Kind"] === "ExtendedRectangle" && MatchQ[a["Location"], "T"] :=
    qecMessageFailure[QECCircuit::conditional]
(* A gate between blocks acts on the register of all of them. *)
QECCircuit[a_Association]["QuantumCircuitOperator"] /; a["Kind"] === "TransversalGate" := gadgetCircuitOperator[a["Instructions"], a["Qubits"]]
QECCircuit[a_Association]["QuantumCircuitOperator"] := gadgetCircuitOperator[a["Instructions"]]
(* The drawing is the circuit object's own; options pass through. *)
circ_QECCircuit["Diagram", opts___] := circ["QuantumCircuitOperator"]["Diagram", opts]

QECCircuit[a_Association]["Code"] := If[KeyExistsQ[a, "Code"], QECCode[a["Code"]], Missing["NotApplicable"]]
QECCircuit[a_Association]["Noise"] := Switch[a["Kind"],
    "Memory", noiseDescription[a["Noise"]],
    "Stim", a["Marker"] -> a["Rate"],
    _, Missing["NotApplicable"]
]
QECCircuit[a_Association]["Rounds"] := Lookup[a, "Rounds", Missing["NotApplicable"]]
QECCircuit[a_Association]["Extraction"] := Lookup[a, "Extraction", Missing["NotApplicable"]]
QECCircuit[a_Association]["Basis"] := Lookup[a, "Basis", Missing["NotApplicable"]]

(* The syndrome extraction of a memory: the data qubits come first, the ancillas after
   them, and every measurement belongs to a generator of a round. *)
QECCircuit[a_Association][prop : "DataQubits" | "Ancillas" | "MeasurementLabels" | "SyndromeMeasurement"] :=
    If[a["Kind"] === "Memory", memoryExtraction[a, prop], Missing["NotApplicable"]]

memoryExtraction[a_Association, "DataQubits"] := a["Code"]["Qubits"]
memoryExtraction[a_Association, "Ancillas"] := a["Qubits"] - a["Code"]["Qubits"]
(* {round, generator} of each measurement, in the order they are made *)
memoryExtraction[a_Association, "MeasurementLabels"] := With[
    {blocks = codeExtraction[a["Code"], a["Rounds"], a["Extraction"]]["BlockSizes"]},
    Flatten[Table[ConstantArray[{r, j}, blocks[[j]]], {r, a["Rounds"]}, {j, Length[blocks]}], 2]
]
(* What the circuit implements: one projector on the data per syndrome. *)
memoryExtraction[a_Association, "SyndromeMeasurement"] := QECCode[a["Code"]]["SyndromeMeasurement"]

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
    _, memoryStimText[a, opts]
]


(* ---- the rate of a circuit ---- *)

QECLogicalErrorRate[circ_QECCircuit ? QECCircuitQ, args___] := circ["LogicalErrorRate", args]


(* The rules for gadget circuits are tried before the rules every kind shares. *)
gadgetPropertyRuleQ[rule_] := ! FreeQ[rule, gadgetKindQ]
SubValues[QECCircuit] = Join[Select[SubValues[QECCircuit], gadgetPropertyRuleQ], Select[SubValues[QECCircuit], ! gadgetPropertyRuleQ[#] &]];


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
            Switch[a["Kind"],
                "Memory", BoxForm`SummaryItem[{"Rounds: ", a["Rounds"]}],
                "Stim", BoxForm`SummaryItem[{"Detectors: ", Length[a["Parsed"]["Detectors"]]}],
                _, BoxForm`SummaryItem[{"Code: ", If[KeyExistsQ[a, "Code"], QECCode[a["Code"]]["Parameters"], None]}]
            ]
        },
        {
            BoxForm`SummaryItem[{"Instructions: ", Length[a["Instructions"]]}],
            BoxForm`SummaryItem[{"Gate counts: ", gadgetGateCounts[a["Instructions"]]}]
        },
        form,
        "Interpretable" -> False
    ]
