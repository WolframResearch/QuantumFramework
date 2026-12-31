(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECCircuit]
PackageScope[parsedText]


(* THE NOISY CIRCUIT OF AN ERROR-CORRECTION EXPERIMENT.  Some parities of its measurement
   outcomes are fixed when nothing goes wrong (the detectors), and another gives the logical
   result (the observable).  Noise sits at independent locations whose Pauli outcomes exclude
   each other, and each outcome flips fixed detectors and observables.  circ["DetectorModel"] is
   the joint law of these bits.

     QECCircuit[code, noise, r]                      a memory: r noisy rounds and a readout without error
     QECCircuit[stim, marker -> p]                   a circuit in Stim's text format with its own detectors;
                                                     every rate equal to the marker is replaced by p
     QECCircuit["CatState"[m]]                       a verified m-qubit cat state
     QECCircuit[code, "PauliMeasurement"[P]]         a measurement of the Pauli P with cat states
     QECCircuit[code, "SteaneCorrection"]            Steane error correction
     QECCircuit[code, "ExtendedRectangle"[loc]]      the extended rectangle of a location
     QECCircuit[code, "FaultTolerant"[gates]]        FT(C) of a logical circuit
     QECCircuit[code, "TransversalGate"[g]]          a gate applied qubit by qubit

   The last six have no declared detectors, so their detector model is Missing["NotAvailable"].
   Their own properties are answered by gadgetProperty.

   Data: "Kind" ("Memory", "Stim", or a gadget kind), "Instructions" (the internal tuples),
   "Qubits", and per kind:
     Memory   "Code", "Noise", "Rounds", "Extraction", "Basis", "Results"
     Stim     "Parsed" (the reader's record), "Marker", "Rate", "Source"
     gadget   the keys its builder gives *)


QECCircuit::usage = "QECCircuit[code, noise, r] represents the memory experiment of a stabilizer code: r rounds of syndrome extraction followed by one noiseless readout. The noise is \"BitFlip\"[p] or any other noise on the data qubits, with perfect checks; {noise, \"MeasurementError\" -> q}, with wrong check results; or \"Circuit\"[p], with noise at every place of the circuit.\nNoise is written as follows. \"Depolarizing\"[p], \"BitFlip\"[p], \"PhaseFlip\"[p] and \"BitPhaseFlip\"[p] are independent identical Pauli errors on the data qubits, with perfect checks (code-capacity level); a bare name takes p = 1/100.\n<|\"X\" -> px, \"Y\" -> py, \"Z\" -> pz|> gives the three probabilities, and a one-qubit Pauli QuantumChannel gives its own.\n\"Depolarizing\"[p] gives X, Y and Z the probability p/3 each; a QuantumChannel keeps its own probabilities, and QuantumChannel[\"Depolarizing\"[p]] gives them p/4 each.\n{channel -> qubits, ...} states the noise of the data qubits one by one, as {\"BitFlip\"[p1] -> 1, \"Depolarizing\"[p2] -> {2, 3}}: a one-qubit channel acts independently on each qubit that is listed, and a qubit that is not listed has no errors. <|\"XX\" -> p, ...|> -> {i, j} is one error on several qubits together, with one letter I, X, Y or Z for each qubit; the errors of one such channel exclude each other. Different channels are independent.\n{noise, \"MeasurementError\" -> q} adds check outcomes that are misreported with probability q (phenomenological level).\n\"Circuit\"[p] puts noise at every place of the syndrome-extraction circuit at rate p: depolarizing noise after every gate, and a bit flip after every reset and before every measurement; \"Circuit\"[<|\"OneQubit\" -> p1, ...|>] sets the locations separately (circuit level).\nThe rates may be symbolic, in which case the results are exact expressions in them.\nQECCircuit[code, noise] uses one round for perfect checks. For other noise it uses as many rounds as the code's distance, or one round when the distance is not a finite positive integer.\nQECCircuit[stim, marker -> p] reads a circuit in Stim's text format, a string or File[path], with every noise rate equal to marker replaced by p; its detectors and observables are the circuit's own, in the order it declares them. Its detector model has no code, so its own decoder is maximum likelihood, the best one at every value of p when p is symbolic.\nQECCircuit[\"CatState\"[m]] gives a verified m-qubit cat state; QECCircuit[\"CatState\"[qubits, check]] places it on given qubits. The options \"Pairs\" and \"Repetitions\" set its checks.\nQECCircuit[code, \"PauliMeasurement\"[P]] measures the Pauli P through verified cat states; QECCircuit[code, \"PauliMeasurement\"[P, r]] uses r repetitions. The checks of the cat states and the repetitions, if there are enough of them, protect only against faults of the ancillas: an error of the data that anticommutes with P changes every repetition alike. For a CSS code, \"ErrorCorrection\" -> \"Steane\" corrects the data after each repetition. circ[\"OpenAssumptions\"] lists the conditions for fault tolerance that do not hold or are not checked. The other options are \"Pairs\" and \"CatRepetitions\".\nQECCircuit[code, \"SteaneCorrection\"] gives the Steane error-correction gadget of a CSS code; QECCircuit[code, \"SteaneCorrection\"[offset]] places its ancilla block after the given qubit. The options are \"Order\" and \"Ancilla\".\nQECCircuit[code, \"ExtendedRectangle\"[location]] gives the extended rectangle of a location: \"Preparation\", \"Measurement\", \"Wait\", a one-qubit Clifford such as \"H\", \"CNOT\", or \"T\", the pi/8 gate by magic-state injection. The options are \"Ancilla\" and \"Order\"; circ[\"BadProbabilityBound\", p] bounds the probability that more locations fault than the code corrects, and circ[\"FaultToleranceCheck\"] reports whether that bounds the failure.\nQECCircuit[code, \"FaultTolerant\"[gates]] gives the fault-tolerant simulation of a logical Clifford circuit written as for QuantumCircuitOperator, such as {\"Reset\" -> 1, \"H\" -> 1, \"Measurement\" -> 1}. The options are \"Order\" and \"Ancilla\".\nQECCircuit[code, \"TransversalGate\"[g]] applies g to every qubit of a block, where g is \"H\", \"S\", \"Sdg\", \"V\", \"Vdg\", \"X\", \"Y\", \"Z\", \"I\", a list of those applied in order, or a two-block gate \"CNOT\", \"CZ\" or \"SWAP\"; g -> blocks says which blocks it acts on, and the option \"Blocks\" how many there are.\ncirc[\"Stim\"] gives a memory in Stim's text format, or the text that a circuit was read from. The memory needs numerical rates, the default \"Extraction\" and \"Basis\", and a logical qubit; the option \"Observable\" -> \"Z\" or \"X\" chooses the logical operator that is kept.\ncirc[\"DetectorModel\"] gives the table of what each fault does to the results and logical values of such a circuit, as a QECDetectorModel; the other circuits have none.\ncirc[\"JointProbabilities\"] gives {results, flips} -> probability for all results and logical flips together, with symbols if the rates have them. The results are the checks of the first round, then what changed from each round to the next, then, if readings can be wrong, what changed at a last reading without error; for a circuit in Stim's format they are its detectors. The flips are those of the logical X operators, then of the logical Z operators, or of the readout that \"Basis\" names. If checks can reject a run, their results are a third list, and rejected runs are included.\ncirc[\"NoisyInstructions\"] gives the one list of gates, resets, measurements and noise; circ[\"Instructions\"] leaves the noise out.\nThe options \"Extraction\", \"Basis\" and \"Results\" say how the checks are measured, which logical readout is scored, and which checks a decision may use. circ[prop] gives a property; circ[\"Properties\"] lists them.";

QECCircuit::rounds = "The number of rounds must be a positive integer; got `1`.";
QECCircuit::extraction = "\"Extraction\" -> `1` is not a known syndrome extraction; the choices are `2`.";
QECCircuit::basis = "\"Basis\" -> `1` is not a memory basis; the choices are All, \"X\" and \"Z\".";
QECCircuit::basiscss = "\"Results\" -> \"ReadoutChecks\" keeps the checks of one Pauli type, so each measured check has to be made of X only or of Z only; this code has others. With \"Results\" -> \"AllChecks\" one readout of any code can be scored.";
QECCircuit::results = "\"Results\" -> `1` does not say which results the decision uses; the choices are \"AllChecks\" and \"ReadoutChecks\".";
QECCircuit::optx = "Unknown option `1`; the options are \"Extraction\", \"Basis\" and \"Results\".";
QECCircuit::marker = "A circuit in Stim's text format needs the rule marker -> p that names its noise rate.";
QECCircuit::entries = "This circuit is not complete: its entry `1` is missing, or is not what stands there in a circuit of this kind. Make the circuit again from what it should describe.";
QECCircuit::gates = "The gates in this circuit are not those of `1`, which give its error rates. Make the circuit again from what it should describe.";
QECCircuit::name = "`1` is neither a circuit that can be built for a code nor a kind of noise. The circuits are `2`; the kinds of noise are `3`.";
QECCircuit::norate = "There is no failure rate for this circuit, since it does not say which measurement results are compared with each other and which logical value is read out. QECCircuit[code, noise, rounds] and a circuit in Stim's text format say it.";
QECCircuit::stimopt = "A circuit in Stim's text format takes nothing after its marker rule; got `1`.";

Options[QECCircuit] = {"Extraction" -> "BareAncilla", "Basis" -> All, "Results" -> "AllChecks"};


(* ---- the memory experiment ---- *)

(* the first entry that a circuit of its kind needs and does not have; None if there is none *)
missingEntry[a_Association] := Which[
    ! gadgetKindQ[a] && ! MemberQ[{"Memory", "Stim"}, a["Kind"]], "Kind",
    gadgetKindQ[a], SelectFirst[{"Instructions", "Qubits"}, ! KeyExistsQ[a, #] &, None],
    a["Kind"] === "Memory" && ! AssociationQ[Lookup[a, "Noise"]], "Noise",
    a["Kind"] === "Memory" && ! (AssociationQ[Lookup[a, "Code"]] && TrueQ[QECCodeQ[QECCode[a["Code"]]]]), "Code",
    True, SelectFirst[$statedBy[a["Kind"]], ! KeyExistsQ[a, #] &, None]]
QECCircuit[a_Association] /; a =!= <||> && missingEntry[a] =!= None := qecMessageFailure[QECCircuit::entries, missingEntry[a]]

(* A circuit is checked again whenever it is evaluated, so one whose rates were made
   impossible by substitution, as circ /. p -> 2, is refused. *)
QECCircuit[a_Association] /; ! ratesValidQ[a] := ratesChecked[QECCircuit, a]

(* The error rates come from the code, the noise and the rounds, or from the text of a circuit read from Stim.  So a
   record whose gates were changed by hand, and do not follow from these, is refused. *)
QECCircuit[a_Association] /; qecObjectDataQ[QECCircuit[a], $statedBy[Lookup[a, "Kind"]]] && ! gatesFollowQ[a] := Replace[
    If[a["Kind"] === "Memory", memoryRefusal[a["Code"], a["Noise"], a["Rounds"], a["Extraction"], a["Basis"], a["Results"]], None],
    None :> qecMessageFailure[QECCircuit::gates, If[a["Kind"] === "Memory", "its code, its rounds and its extraction", "the text it was read from"]]]
$statedBy["Memory"] = {"Code", "Noise", "Rounds", "Extraction", "Basis", "Results", "Instructions", "Qubits"};
$statedBy["Stim"] = {"Source", "Parsed", "Instructions", "Qubits"};
$statedBy[_] = {"Stated"};
gatesFollowQ[a_Association] /; a["Kind"] === "Stim" := a["Parsed"] === parsedText[a["Source"]] && SameQ @@ (Lookup[#, {"Instructions", "Qubits"}] & /@ {a, a["Parsed"]})
gatesFollowQ[a_Association] := MatchQ[a["Rounds"], _Integer ? Positive] && choiceQ[$codeExtractions, a["Extraction"]] &&
    MatchQ[Lookup[a, {"Basis", "Results"}], {All | "X" | "Z", "AllChecks" | "ReadoutChecks"}] &&
    SameQ @@ (Lookup[#, {"Instructions", "Qubits"}] & /@ {a, codeExtraction[a["Code"], a["Rounds"], a["Extraction"]]})
(* read once; a text that cannot be read gives its reason every time *)
parsedText[text_] := Replace[stimParse[text], parsed_Association :> (qecMemoKey[parsedText[text]] = parsed)]

(* WHAT A MEMORY EXPERIMENT REFUSES: the failure that says why there is no such experiment, or
   None.  The circuit, its detector model, its logical error rate and a threshold sweep all
   ask here. *)
memoryRefusal[a_Association, noise_Association, rounds_, extraction_, basis_, results_ : "AllChecks"] := Which[
    ! MatchQ[rounds, _Integer ? Positive],
        qecMessageFailure[QECCircuit::rounds, rounds],
    noiseLevel[noise] === "CodeCapacity" && results === "ReadoutChecks" && basis =!= All,
        qecMessageFailure[QECLogicalErrorRate::perfectchecks],
    ! choiceQ[$codeExtractions, extraction],
        qecMessageFailure[QECCircuit::extraction, extraction, $codeExtractions],
    True,
        Replace[basisRefusal[basis, results], None :> If[basis =!= All && results === "ReadoutChecks" && ! typedChecksQ[a], qecMessageFailure[QECCircuit::basiscss], None]]
]

(* The readouts a rate can score and the results its decision may use, whatever the noise. *)
basisRefusal[All | "X" | "Z", "AllChecks" | "ReadoutChecks"] := None
basisRefusal[All | "X" | "Z", results_] := qecMessageFailure[QECCircuit::results, results]
basisRefusal[basis_, _] := qecMessageFailure[QECCircuit::basis, basis]

(* a name that is neither *)
QECCircuit[code_QECCode, spec : name_String | name_String[___], ___] /; QECCodeQ[code] && ! MemberQ[Join[$QECNoiseNames, Keys[$gadgetBuilders]], name] :=
    qecMessageFailure[QECCircuit::name, spec, StringRiffle[DeleteCases[Keys[$gadgetBuilders], "CatState"], ", "], StringRiffle[$QECNoiseNames, ", "]]

QECCircuit[code_QECCode, noise : Except[_Rule | _RuleDelayed] | _ ? noiseQ, opts : (_Rule | _RuleDelayed)...] /; QECCodeQ[code] :=
    QECCircuit[code, noise, Automatic, opts]

(* An option the memory does not take is refused before any option is read. *)
QECCircuit[code_QECCode, Except[_Rule | _RuleDelayed] | _ ? noiseQ, Repeated[Except[_Rule | _RuleDelayed], {0, 1}], opts : (_Rule | _RuleDelayed)...] /;
    QECCodeQ[code] && FilterRules[{opts}, Except[Options[QECCircuit]]] =!= {} :=
    qecMessageFailure[QECCircuit::optx, First[FilterRules[{opts}, Except[Options[QECCircuit]]]]]

QECCircuit[code : QECCode[a_Association], spec : Except[_Rule | _RuleDelayed] | _ ? noiseQ, given : Except[_Rule | _RuleDelayed], opts : (_Rule | _RuleDelayed)...] /; QECCodeQ[code] := With[
    {stated = OptionValue[QECCircuit, {opts}, #] & /@ {"Extraction", "Basis", "Results"}},
    withNoise[a, spec, Function[noise, Replace[codeExperiment[a, noise, given, Sequence @@ stated], e : Except[_ ? FailureQ] :>
        With[{ex = codeExtraction[a, e["Rounds"], e["Extraction"]]},
            QECCircuit[Join[<|"Kind" -> "Memory", "Instructions" -> ex["Instructions"], "Qubits" -> ex["Qubits"]|>, e]]
        ]
    ]]]
]


(* ---- a circuit in Stim's text format ---- *)

(* The reader and the marker check run here, so a circuit that cannot be read, or a
   rate that is not the marker, is refused when the circuit is made. *)
QECCircuit[source : (_String | File[_String]), marker_ -> rate_] /; plainRate[rate] =!= rate := QECCircuit[source, marker -> plainRate[rate]]
QECCircuit[source : (_String | File[_String]), spec : (marker_ ? (NumericQ[#] && Im[#] === 0 &) -> rate_)] /; probabilityQ[marker] := With[
    {exact = stimExactMarker[marker]},
    Replace[parsedText[Replace[source, File[path_ ? FileExistsQ] :> ReadString[path]]], parsed_Association :> Replace[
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

$qecCircuitModelProperties = {"DetectorModel", "Detectors", "Observables", "JointProbabilities", "Stim", "NoisyInstructions"};

(* The malignant-pair count of an extended rectangle, from its circuit. *)
exRecMalignantCounts[QECCircuit[a_Association]] /; a["Kind"] === "ExtendedRectangle" :=
    exRecMalignantCounts[KeyDrop[a, "Kind"]]


(* ---- the detector model ---- *)

(* A memory through the detector model of its code, a Stim circuit through its own parities. *)
circuitDetectorModel[a_Association] /; a["Kind"] === "Memory" := QECDetectorModel[experimentTableOf[a]]

circuitDetectorModel[a_Association] /; a["Kind"] === "Stim" := Replace[
    stimModel[a["Parsed"], a["Marker"] -> a["Rate"]],
    m_Association :> QECDetectorModel[m]
]


(* ---- properties ---- *)

$qecCircuitProperties = {
    "Kind", "Instructions", "NoisyInstructions", "Qubits", "Depth", "InstructionCount", "GateCounts",
    "Measurements", "Heralds", "QuantumCircuitOperator", "Diagram",
    "Code", "Noise", "Rounds", "Extraction", "Basis", "Results",
    "DataQubits", "Ancillas", "MeasurementLabels", "SyndromeMeasurement",
    "Detectors", "Observables", "DetectorModel", "JointProbabilities", "LogicalErrorRate", "Stim", "Properties"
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

QECCircuit[a_Association]["LogicalErrorRate", ___] /; gadgetKindQ[a] := qecMessageFailure[QECCircuit::norate]

(* A property of another kind of circuit. *)
QECCircuit[a_Association][prop_String, ___] /; MemberQ[$gadgetOnlyProperties, prop] &&
    ! (gadgetKindQ[a] && MemberQ[gadgetPropertyNames[a["Kind"]], prop]) :=
    Missing["NotApplicable"]

QECCircuit[a_Association]["Kind"] := a["Kind"]
QECCircuit[a_Association]["Instructions"] := instructionRules[a["Instructions"]]
(* THE CIRCUIT WITH ITS NOISE, one list in time order: the gates, resets and measurements as in "Instructions", and
   {"Noise", label, qubits, channel} for each random choice of errors (CircuitNoise.wl).  Elements with the same
   label are one choice.  A channel is written with its letters, one for each qubit in the order listed,
   <|"XX" -> p|>, or as "Depolarizing"[p], which on two qubits is one choice among
   the 15 pairs of letters. *)
QECCircuit[a_Association]["NoisyInstructions"] := Replace[
    If[a["Kind"] === "Stim", stimNoisyCircuit[a["Parsed"], a["Marker"] -> a["Rate"]],
        noisyCircuit[a["Code"], a["Noise"], a["Rounds"], codeExtraction[a["Code"], a["Rounds"], a["Extraction"]]]],
    circuit_List :> Map[If[First[#] === "Noise", MapAt[writtenChannel, #, 4], First[instructionRules[{#}]]] &, circuit]]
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
QECCircuit[a_Association]["Results"] := Lookup[a, "Results", Missing["NotApplicable"]]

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

QECCircuit[a_Association]["JointProbabilities"] := Replace[circuitDetectorModel[a], m_QECDetectorModel :> m["JointProbabilities"]]

(* The rate of a decision for this circuit, from the experiment that it states. *)
QECCircuit[_Association]["LogicalErrorRate", ___, runs_ ? wrongRunsQ, Repeated[All, {0, 1}]] := qecMessageFailure[QECLogicalErrorRate::runs, runs]
QECCircuit[a_Association]["LogicalErrorRate", asked___] /; rateCallQ[asked] := Replace[
    If[a["Kind"] === "Memory", KeyTake[a, $experimentKeys], Replace[circuitDetectorModel[a], QECDetectorModel[m_] :> m]],
    e_Association :> askedRate[e, {asked}]]

(* The Stim text of the circuit: the file as it was read, or the memory as the Stim
   writer emits it. *)
QECCircuit[a_Association]["Stim", opts : OptionsPattern[]] := Switch[a["Kind"],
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
