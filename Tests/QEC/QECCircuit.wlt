(* ::Package:: *)

(* ============================================================================
   Tests/QECCircuit.wlt

   QECCircuit: the noisy circuit of an error-correction experiment, made either
   as the memory experiment of a code or by reading a Stim circuit.  Its detector
   model is the one the existing routes give, so these tests tie every property
   to a result the other test files already pin.

   The Stim circuit is memory-d3-r2.stim beside this file, Stim's generated
   distance-3 rotated surface-code Z memory over two rounds with every noise rate
   0.003, checked against Stim by OngoingProjects/QEC/StimCrossCheck/import/check.py.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

circScope[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

circStimFile = File[FileNameJoin[{DirectoryName[FindFile["Wolfram`QuantumFramework`"], 3], "Tests", "QEC", "memory-d3-r2.stim"}]];
circSteane = QECCode["SteaneCode"];
circHash[text_String] := Hash[text, "SHA256", "HexString"];
(* a Stim text without its comment lines *)
circLines[text_String] := StringDelete[text, StartOfLine ~~ "#" ~~ Shortest[___] ~~ "\n"];
circMemory = QECCircuit[circSteane, "Circuit"[circP], 2];
circStim = QECCircuit[circStimFile, 3/1000 -> circP];


(* ============================================================================
   The memory experiment
   ============================================================================ *)

VerificationTest[
    {circMemory["ValidQ"], circMemory["Kind"], circMemory["Qubits"], circMemory["Rounds"], circMemory["Extraction"], circMemory["Basis"]},
    {True, "Memory", 13, 2, "BareAncilla", All},
    TestID -> "QEC-Circuit-memory-shape"
]

(* Its law is the detector model QECDetectorModel builds from the same code, noise
   and rounds. *)
VerificationTest[
    circMemory["DetectorModel"] === QECDetectorModel[circSteane, "Circuit"[circP], 2],
    True,
    TestID -> "QEC-Circuit-memory-model-is-the-detector-model"
]

(* One detector per check per round and one for the noiseless readout; one X and one
   Z observable for the one logical qubit. *)
VerificationTest[
    {circMemory["Detectors"], circMemory["Observables"], circMemory["Measurements"]},
    {18, 2, 12},
    TestID -> "QEC-Circuit-memory-detector-count"
]

(* The bare-ancilla memory runs the syndrome-extraction circuit of the code, round
   after round. *)
VerificationTest[
    {circHash[ToString[circMemory["Instructions"], InputForm]], circMemory["Instructions"] === circSteane["SyndromeCircuit", 2]["Instructions"]},
    {"bcb1cbdaeb6960f730cf3151345c03a9efa4ef9cb60d8401e1a6b7c21f75eccd", True},
    TestID -> "QEC-Circuit-memory-is-the-syndrome-circuit"
]

(* The rate of a circuit is the rate of every place in it, given together or one by one, and
   the circuit answers with the description it was given. *)
VerificationTest[
    {circMemory === QECCircuit[circSteane, "Circuit"[<|"OneQubit" -> circP, "TwoQubit" -> circP, "Measurement" -> circP, "Reset" -> circP|>], 2],
     circMemory["Rounds"], Length[circMemory["Instructions"]], circMemory["Noise"]},
    {True, 2, 120, "Circuit"[circP]},
    TestID -> "QEC-Circuit-noise-description"
]

(* Without rounds, as many as the code's distance. *)
VerificationTest[
    QECCircuit[circSteane, "Circuit"[circP]]["Rounds"],
    3,
    TestID -> "QEC-Circuit-default-rounds"
]

(* The extraction and the basis reach the detector model. *)
VerificationTest[
    {QECCircuit[circSteane, "Circuit"[circP], 1, "Extraction" -> "Transversal"]["DetectorModel"] ===
        QECDetectorModel[circSteane, "Circuit"[circP], 1, "Extraction" -> "Transversal"],
     QECCircuit[circSteane, "Circuit"[circP], 2, "Basis" -> "Z"]["DetectorModel"] ===
        QECDetectorModel[circSteane, "Circuit"[circP], 2, "Basis" -> "Z"]},
    {True, True},
    TestID -> "QEC-Circuit-memory-options"
]

VerificationTest[
    {circMemory["Code"] === circSteane, circMemory["Noise"] === "Circuit"[circP]},
    {True, True},
    TestID -> "QEC-Circuit-memory-code-and-noise"
]

VerificationTest[
    circHash[circLines[QECCircuit[circSteane, "Circuit"[1/100], 2]["Stim"]]],
    "99bdfa0775009d8dd222bf01fa98f7bc9a98a2d5e5604448824a860fdd0069a5",
    TestID -> "QEC-Circuit-memory-stim-text"
]


(* ============================================================================
   A Stim circuit
   ============================================================================ *)

VerificationTest[
    {circStim["ValidQ"], circStim["Kind"], circStim["Detectors"], circStim["Observables"], circStim["Noise"], circStim["Code"]},
    {True, "Stim", 16, 1, 3/1000 -> circP, Missing["NotApplicable"]},
    TestID -> "QEC-Circuit-stim-shape"
]

VerificationTest[
    circHash[ToString[(circStim["DetectorModel"] /@ {"DetectorMatrix", "ObservableMatrix", "Probabilities", "Locations"}) /. circP -> 1/7, InputForm]],
    "2b11d65c0c9d491b900acfdfd006923e8a12dd26c52c88a6b659eaa29e515fdc",
    TestID -> "QEC-Circuit-stim-model-is-the-detector-model"
]

VerificationTest[
    circStim["Stim"] === ReadString[First[circStimFile]],
    True,
    TestID -> "QEC-Circuit-stim-text-is-the-file"
]

(* The best two-round failure probability any decoder can reach from these detector
   bits at p = 3/1000: for each detector pattern, the less probable observable value,
   summed over patterns. *)
VerificationTest[
    With[{law = circScope["demJointLaw"][First[circStim["DetectorModel"]], {circP -> 3/1000}]},
        {Total[law], Round[10^15 Total[Min /@ Partition[law, 2]]]}
    ],
    {1, 3989776346887},
    TestID -> "QEC-Circuit-stim-two-round-optimum"
]


(* ============================================================================
   The rate
   ============================================================================ *)

VerificationTest[
    {QECLogicalErrorRate[circStim, {"Matching", "Approximate" -> True}] === circStim["DetectorModel"]["LogicalErrorRate", {"Matching", "Approximate" -> True}],
     QECLogicalErrorRate[circMemory, {"MaximumLikelihood", 1/1000}, All] === circMemory["DetectorModel"]["LogicalErrorRate", {"MaximumLikelihood", 1/1000}, All]},
    {True, True},
    TestID -> "QEC-Circuit-rate-is-the-model-rate"
]

VerificationTest[
    QECLogicalErrorRate[circStim, {"MaximumLikelihood", 1/1000}, All] === circStim["DetectorModel"]["LogicalErrorRate", {"MaximumLikelihood", 1/1000}, All],
    True,
    TestID -> "QEC-Circuit-rate-with-decoder"
]


(* ============================================================================
   The bridge to QuantumCircuitOperator
   ============================================================================ *)

(* Per round: 6 resets, 6 measurements, 24 CNOTs, and 24 Hadamards around the three
   X checks. *)
VerificationTest[
    {Head[circMemory["QuantumCircuitOperator"]], circMemory["InstructionCount"], circMemory["Depth"]},
    {Wolfram`QuantumFramework`QuantumCircuitOperator, 120, 28},
    TestID -> "QEC-Circuit-circuit-operator"
]


(* ============================================================================
   Refusals
   ============================================================================ *)

VerificationTest[
    QECCircuit[circSteane, "Depolarizing"[circP], 2] /@ {"Kind", "Rounds", "Noise", "Detectors"},
    {"Memory", 2, "Depolarizing"[circP], 12},
    TestID -> "QEC-Circuit-takes-code-capacity"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], 0]],
    True,
    {QECCircuit::rounds},
    TestID -> "QEC-Circuit-refuses-zero-rounds"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], 2, "Extraction" -> "Shor"]],
    True,
    {QECCircuit::extraction},
    TestID -> "QEC-Circuit-refuses-unknown-extraction"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], 2, "Basis" -> "Y"]],
    True,
    {QECCircuit::basis},
    TestID -> "QEC-Circuit-refuses-unknown-basis"
]

(* One readout of any code can be scored, since the decision uses all checks. *)
VerificationTest[
    With[{dem = QECCircuit[QECCode["5QubitCode"], "Circuit"[circP], 2, "Basis" -> "Z"]["DetectorModel"]},
        dem /@ {"Detectors", "Observables", "Results"}],
    {12, 1, "AllChecks"},
    TestID -> "QEC-Circuit-one-readout-of-a-code-that-is-not-css"
]

VerificationTest[
    FailureQ[QECCircuit[circStimFile, 1/1000 -> circP]],
    True,
    {QECCircuit::othermarker},
    TestID -> "QEC-Circuit-refuses-wrong-marker"
]

VerificationTest[
    FailureQ[QECCircuit[circStimFile, 2 -> circP]],
    True,
    {QECCircuit::spec},
    TestID -> "QEC-Circuit-refuses-marker-not-probability"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], 1, "Extraction" -> "Transversal"]["Stim"]],
    True,
    {QECCircuit::stim},
    TestID -> "QEC-Circuit-stim-text-needs-bare-ancilla"
]

VerificationTest[
    {QECCircuit[3]["ValidQ"], Wolfram`QuantumFramework`QEC`PackageScope`QECCircuitQ[circSteane]},
    {False, False},
    TestID -> "QEC-Circuit-predicate"
]

VerificationTest[
    MatchQ[circMemory["NotAProperty"], HoldPattern[QECCircuit[_Association]["NotAProperty"]]],
    True,
    {QECCircuit::undefprop},
    TestID -> "QEC-Circuit-unknown-property"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], 2, "Bogus" -> 1]],
    True,
    {QECCircuit::optx},
    TestID -> "QEC-Circuit-refuses-unknown-option"
]

VerificationTest[
    MatchQ[QECCircuit[QECCode[<|"Foo" -> 1|>], "Circuit"[circP], 1], HoldPattern[QECCircuit[_QECCode, _, _]]],
    True,
    TestID -> "QEC-Circuit-invalid-code-unevaluated"
]

VerificationTest[
    FailureQ[QECCircuit[ReadString[First[circStimFile]]]],
    True,
    {QECCircuit::marker},
    TestID -> "QEC-Circuit-stim-needs-marker"
]

VerificationTest[
    QECDetectorModel[circSteane, QuantumChannel["BitFlip"[circP]], 2]["Detectors"],
    12,
    TestID -> "QEC-Circuit-bare-channel-is-code-capacity"
]

VerificationTest[
    With[{nm = qecNoise[{QuantumChannel["BitFlip"[circP]], "MeasurementError" -> circQ}]},
        QECCircuit[circSteane, nm, 2]["DetectorModel"] === QECDetectorModel[circSteane, nm, 2]
    ],
    True,
    TestID -> "QEC-Circuit-channel-with-readout-matches-detector-model"
]

VerificationTest[
    QECCircuit[ReadString[First[circStimFile]], 3/1000 -> circP]["DetectorModel"] === circStim["DetectorModel"],
    True,
    TestID -> "QEC-Circuit-stim-string-equals-file"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], 1, "Basis" -> "Z"]["Stim"]],
    True,
    {QECCircuit::stim},
    TestID -> "QEC-Circuit-stim-text-needs-both-bases"
]

VerificationTest[
    QECCircuit[QECCode["Repetition"[5]], "Circuit"[circP]]["DetectorModel"] ===
        QECDetectorModel[QECCode["Repetition"[5]], "Circuit"[circP]],
    True,
    TestID -> "QEC-Circuit-default-rounds-match-detector-model"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], {}]],
    True,
    {QECCircuit::rounds},
    TestID -> "QEC-Circuit-refuses-list-as-rounds"
]

VerificationTest[
    FailureQ[QECCircuit[circStimFile, I -> circP]],
    True,
    {QECCircuit::spec},
    TestID -> "QEC-Circuit-refuses-complex-marker"
]

VerificationTest[
    FailureQ[QECCircuit[circStimFile, 3/1000 -> circP, "Bogus" -> 1]],
    True,
    {QECCircuit::stimopt},
    TestID -> "QEC-Circuit-stim-refuses-options"
]

VerificationTest[
    MatchQ[QECCircuit[QECCode[<|"Foo" -> 1|>], "Circuit"[circP], 1, "Bogus" -> 1], HoldPattern[QECCircuit[_QECCode, _, _, _]]],
    True,
    TestID -> "QEC-Circuit-invalid-code-with-option-unevaluated"
]

VerificationTest[
    FailureQ[QECCircuit[circStimFile, Complex[0.003, 0.] -> circP]],
    True,
    {QECCircuit::spec},
    TestID -> "QEC-Circuit-refuses-complex-marker-with-zero-imaginary-part"
]

VerificationTest[
    QECCircuit[QECCode[{"XX", "ZZ"}], "Circuit"[circP]]["Rounds"],
    1,
    TestID -> "QEC-Circuit-default-rounds-without-finite-distance"
]


(* Rates made impossible by substitution are refused in the circuit, its detector model
   and a decoder built from it, as they are in the noise model. *)
VerificationTest[
    FailureQ /@ {circMemory /. circP -> 2, circMemory["DetectorModel"] /. circP -> 2},
    {True, True},
    {QECCode::circuitprob, QECCode::circuitprob},
    TestID -> "QEC-Circuit-impossible-rate-refused-after-substitution"
]

VerificationTest[
    FailureQ[QECDecoder[circMemory["DetectorModel"], "Method" -> "MaximumLikelihood"] /. circP -> 2],
    True,
    {QECCode::circuitprob},
    TestID -> "QEC-Circuit-impossible-rate-refused-in-a-decoder"
]

VerificationTest[
    {(circMemory /. circP -> 1/50)["ValidQ"], FailureQ[circStim /. circP -> 2], FailureQ[QECLogicalErrorRate[circStim /. circP -> 2]]},
    {True, True, True},
    {QECCircuit::rate, QECCircuit::rate},
    TestID -> "QEC-Circuit-stim-impossible-rate-refused-after-substitution"
]


(* The syndrome extraction of a memory: qubits, and the generator each measurement belongs
   to.  Read through cat states a generator of weight w has w measurements in a round. *)
VerificationTest[
    With[{c = QECCircuit[QECCode[{"XXI", "ZZI"}], "Circuit"[circP], 2, "Extraction" -> #]},
        {c["DataQubits"], c["Ancillas"], c["DataQubits"] + c["Ancillas"] === c["Qubits"], c["MeasurementLabels"], c["Measurements"]}
    ] & /@ {"BareAncilla", "Transversal"},
    {
        {3, 2, True, {{1, 1}, {1, 2}, {2, 1}, {2, 2}}, 4},
        {3, 3, True, {{1, 1}, {1, 1}, {1, 2}, {1, 2}, {2, 1}, {2, 1}, {2, 2}, {2, 2}}, 8}
    },
    TestID -> "QEC-Circuit-memory-measurement-labels"
]

VerificationTest[
    {circStim["DataQubits"], QECCircuit["CatState"[3]]["MeasurementLabels"]},
    {Missing["NotApplicable"], Missing["NotApplicable"]},
    TestID -> "QEC-Circuit-syndrome-properties-belong-to-memories"
]

(* A detector model read from a circuit has no text of its own. *)
VerificationTest[
    circStim["DetectorModel"]["Stim"],
    Missing["NotApplicable"],
    TestID -> "QEC-Circuit-stim-model-has-no-memory-text"
]


(* An option in the place of the number of rounds is refused, not read as an option. *)
VerificationTest[
    FailureQ[QECCode["SteaneCode"]["SyndromeCircuit", "Extraction" -> "Transversal"]],
    True,
    {QECCircuit::rounds},
    TestID -> "QEC-QECCircuit-syndrome-circuit-needs-a-number-of-rounds"
]

(* Options may come one by one or in a list; the texts without their comment lines, against
   stored ones. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], n = qecNoise["Circuit"[1/100]],
        digest = Hash[StringDelete[#, StartOfLine ~~ "#" ~~ Shortest[___] ~~ "\n"], "SHA256", "HexString"] &},
        Map[digest, {
            {c["Stim", n, {"Observable" -> "X"}], c["Stim", n, "Observable" -> "X"]},
            {c["Stim", n, 2, {"Observable" -> "X"}], c["Stim", n, 2, "Observable" -> "X"]},
            {c["Stim", {"Observable" -> "X"}], c["Stim", "Observable" -> "X"]}
        }, {2}]
    ],
    ConstantArray[#, 2] & /@ {
        "c2c7387f20acfec0c1d2b922835eca7d2e0ae1787f254a0ba572a02ba437b5de",
        "8c901ad792993bc20b0a6b5dea9e6d5e4ccef6933f77280ff81e1c538c3413c6",
        "d72dfdf822e19fc1a0e64a43e8e2cf4bc11a9e13af0371f00b1e84f26e1e45a7"},
    TestID -> "QEC-QECCircuit-Stim-options-in-a-list"
]


(* The syndrome circuit has one ancilla for each check whatever options circuits have been
   given as their defaults. *)
VerificationTest[
    WithCleanup[
        SetOptions[QECCircuit, "Extraction" -> "Transversal", "Basis" -> "Z"],
        With[{s = QECCode["BitFlipCode"]["SyndromeCircuit", 1]},
            {s["Qubits"], s["Ancillas"], s["InstructionCount"], StringQ[QECCode["BitFlipCode"]["Stim", "Circuit"[1/100], 1]]}],
        SetOptions[QECCircuit, "Extraction" -> "BareAncilla", "Basis" -> All]
    ],
    {5, 2, 8, True},
    TestID -> "QEC-QECCircuit-syndrome-circuit-whatever-the-default-options"
]


(* ============================================================================
   Refusals that say what is missing
   ============================================================================ *)

VerificationTest[
    First /@ {QECCircuit[QECCode["SteaneCode"], "LatticeSurgery"["XX"]], QECCircuit[QECCode["SteaneCode"], "LatticeSurgery", 2]},
    {"name", "name"},
    {QECCircuit::name, QECCircuit::name},
    TestID -> "QEC-Circuit-a-name-that-is-not-there"
]

(* a logical circuit of two blocks declares no checks and no logical readout *)
VerificationTest[
    With[{circuit = QECCircuit[QECCode["SteaneCode"], "FaultTolerant"[{"Reset" -> 1, "Reset" -> 2, "H" -> 1, "CNOT" -> {1, 2}}]]},
        {circuit["ValidQ"], First[circuit["LogicalErrorRate"]], First[QECLogicalErrorRate[circuit]], circuit["DetectorModel"]}],
    {True, "norate", "norate", Missing["NotAvailable"]},
    {QECCircuit::norate, QECCircuit::norate},
    TestID -> "QEC-Circuit-no-failure-rate-for-a-logical-circuit"
]
