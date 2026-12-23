(* ::Package:: *)

(* ============================================================================
   Tests/QECCircuit.wlt

   QECCircuit: the noisy circuit of an error-correction experiment, made either
   as the memory experiment of a code or by reading a Stim circuit.  Its detector
   model is the one the existing routes give, so these tests tie every property
   to a result the other test files already pin.

   The Stim circuit is StimCrossCheck/import/memory-d3-r2.stim, Stim's generated
   distance-3 rotated surface-code Z memory over two rounds with every noise rate
   0.003, checked against Stim by StimCrossCheck/import/check.py.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

$qecProject = FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC"
}];

Get[FileNameJoin[{$qecProject, "QECCore", "QECCore.wl"}]];

QECClearCache[];

circScope[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

circStimFile = File[FileNameJoin[{$qecProject, "StimCrossCheck", "import", "memory-d3-r2.stim"}]];
circSteane = QECCode["SteaneCode"];
circMemory = QECCircuit[circSteane, "Circuit"[circP], 2];
circStim = QECCircuit[circStimFile, 3/1000 -> circP];


(* ============================================================================
   The memory experiment
   ============================================================================ *)

VerificationTest[
    {QECCircuitQ[circMemory], circMemory["Kind"], circMemory["Qubits"], circMemory["Rounds"], circMemory["Extraction"], circMemory["Basis"]},
    {True, "Memory", 13, 2, "BareAncilla", All},
    TestID -> "QEC-Circuit-memory-shape"
]

(* Its law is the detector model QECDetectorModel builds from the same code, noise
   and rounds. *)
VerificationTest[
    circMemory["DetectorModel"] === QECDetectorModel[circSteane, QECNoiseModel["Circuit"[circP]], 2],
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
    circMemory["Instructions"] === QECSyndromeCircuit[circSteane, 2]["Instructions"],
    True,
    TestID -> "QEC-Circuit-memory-is-the-syndrome-circuit"
]

(* A description of the noise and the noise model it describes give the same circuit. *)
VerificationTest[
    circMemory === QECCircuit[circSteane, QECNoiseModel["Circuit"[circP]], 2],
    True,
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
        QECDetectorModel[circSteane, QECNoiseModel["Circuit"[circP]], 1, "Extraction" -> "Transversal"],
     QECCircuit[circSteane, "Circuit"[circP], 2, "Basis" -> "Z"]["DetectorModel"] ===
        QECDetectorModel[circSteane, QECNoiseModel["Circuit"[circP]], 2, "Basis" -> "Z"]},
    {True, True},
    TestID -> "QEC-Circuit-memory-options"
]

VerificationTest[
    {circMemory["Code"] === circSteane, circMemory["Noise"] === QECNoiseModel["Circuit"[circP]]},
    {True, True},
    TestID -> "QEC-Circuit-memory-code-and-noise"
]

VerificationTest[
    With[{noise = QECNoiseModel["Circuit"[1/100]]}, QECCircuit[circSteane, noise, 2]["Stim"] === QECStim[circSteane, noise, 2]],
    True,
    TestID -> "QEC-Circuit-memory-stim-text"
]


(* ============================================================================
   A Stim circuit
   ============================================================================ *)

VerificationTest[
    {QECCircuitQ[circStim], circStim["Kind"], circStim["Detectors"], circStim["Observables"], circStim["Noise"], circStim["Code"]},
    {True, "Stim", 16, 1, 3/1000 -> circP, Missing["NotApplicable"]},
    TestID -> "QEC-Circuit-stim-shape"
]

VerificationTest[
    circStim["DetectorModel"] === QECStimDetectorModel[circStimFile, 3/1000 -> circP],
    True,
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
    {QECLogicalErrorRate[circStim] === circStim["DetectorModel"]["LogicalErrorRate"],
     QECLogicalErrorRate[circMemory, All] === circMemory["DetectorModel"]["LogicalErrorRate", All]},
    {True, True},
    TestID -> "QEC-Circuit-rate-is-the-model-rate"
]

VerificationTest[
    QECLogicalErrorRate[circStim, "MaximumLikelihood", All] === circStim["DetectorModel"]["LogicalErrorRate", "MaximumLikelihood", All],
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
    FailureQ[QECCircuit[circSteane, "Depolarizing"[circP], 2]],
    True,
    {QECCircuit::level},
    TestID -> "QEC-Circuit-refuses-code-capacity"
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

VerificationTest[
    FailureQ[QECCircuit[QECCode["5QubitCode"], "Circuit"[circP], 2, "Basis" -> "Z"]],
    True,
    {QECCircuit::basiscss},
    TestID -> "QEC-Circuit-refuses-one-basis-on-non-css"
]

VerificationTest[
    FailureQ[QECCircuit[circStimFile, 1/1000 -> circP]],
    True,
    {QECStimDetectorModel::marker},
    TestID -> "QEC-Circuit-refuses-wrong-marker"
]

VerificationTest[
    FailureQ[QECCircuit[circStimFile, 2 -> circP]],
    True,
    {QECStimDetectorModel::spec},
    TestID -> "QEC-Circuit-refuses-marker-not-probability"
]

VerificationTest[
    FailureQ[QECCircuit[circSteane, "Circuit"[circP], 1, "Extraction" -> "Transversal"]["Stim"]],
    True,
    {QECCircuit::stim},
    TestID -> "QEC-Circuit-stim-text-needs-bare-ancilla"
]

VerificationTest[
    {QECCircuitQ[QECCircuit[3]], QECCircuitQ[circSteane]},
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
    FailureQ[QECCircuit[circSteane, QuantumChannel["BitFlip"[circP]], 2]],
    True,
    {QECCircuit::level},
    TestID -> "QEC-Circuit-bare-channel-is-code-capacity"
]

VerificationTest[
    With[{nm = QECNoiseModel[QuantumChannel["BitFlip"[circP]], "MeasurementError" -> circQ]},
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
        QECDetectorModel[QECCode["Repetition"[5]], QECNoiseModel["Circuit"[circP]]],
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
    {QECStimDetectorModel::spec},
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
    {QECStimDetectorModel::spec},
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
    {QECNoiseModel::circuitprob, QECNoiseModel::circuitprob},
    TestID -> "QEC-Circuit-impossible-rate-refused-after-substitution"
]

VerificationTest[
    FailureQ[QECDecoder[circMemory["DetectorModel"], "Method" -> "MaximumLikelihood"] /. circP -> 2],
    True,
    {QECNoiseModel::circuitprob},
    TestID -> "QEC-Circuit-impossible-rate-refused-in-a-decoder"
]

VerificationTest[
    {QECCircuitQ[circMemory /. circP -> 1/50], FailureQ[circStim /. circP -> 2], FailureQ[QECLogicalErrorRate[circStim /. circP -> 2]]},
    {True, True, True},
    {QECStimDetectorModel::rate, QECStimDetectorModel::rate},
    TestID -> "QEC-Circuit-stim-impossible-rate-refused-after-substitution"
]
