(* ::Package:: *)

(* ============================================================================
   Tests/GadgetCircuit.wlt

   The five gadgets of the fault-tolerance construction, built as QECCircuit:

     QECCircuit["CatState"[m]]
     QECCircuit[code, "PauliMeasurement"[P]]
     QECCircuit[code, "SteaneCorrection"]
     QECCircuit[code, "ExtendedRectangle"[location]]
     QECCircuit[code, "FaultTolerant"[gates]]

   Each must give the instructions and every property value the gadget's own type
   gives.  The old constructors return the objects of the old types and warn once
   per session.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

$qecProject = FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC"
}];

Get[FileNameJoin[{$qecProject, "QECCore", "QECCore.wl"}]];

QECClearCache[];

gcScope[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];

gcSteane = QECCode["SteaneCode"];
gcFive = QECCode["5QubitCode"];
gcGates = {"Reset" -> 1, "Reset" -> 2, "H" -> 1, "CNOT" -> {1, 2}, "Measurement" -> 1, "Measurement" -> 2};

gcCircuits = <|
    "CatState" -> QECCircuit["CatState"[6], "Repetitions" -> 2],
    "PauliMeasurement" -> QECCircuit[gcSteane, "PauliMeasurement"[First[gcSteane["LogicalZ"]]], "ErrorCorrection" -> "Steane"],
    "SteaneCorrection" -> QECCircuit[gcSteane, "SteaneCorrection"[7], "Order" -> "PhaseFirst", "Ancilla" -> "Verified"],
    "ExtendedRectangle" -> QECCircuit[gcSteane, "ExtendedRectangle"["Measurement"]],
    "FaultTolerant" -> QECCircuit[gcSteane, "FaultTolerant"[gcGates]]
|>;

gcValues[kind_, props_] := gcCircuits[kind] /@ props


(* ============================================================================
   The circuits and their properties
   ============================================================================ *)

VerificationTest[
    {#["Kind"], QECCircuitQ[#]} & /@ gcCircuits,
    AssociationMap[{#, True} &, Keys[gcCircuits]],
    TestID -> "QEC-GadgetCircuit-kinds"
]

VerificationTest[
    Function[c, c /@ {"Qubits", "InstructionCount", "Depth", "Measurements", "Heralds"}] /@ gcCircuits,
    <|
        "CatState" -> {7, 36, 27, 0, 6},
        "PauliMeasurement" -> {18, 345, 77, 51, 0},
        "SteaneCorrection" -> {35, 146, 11, 14, 14},
        "ExtendedRectangle" -> {63, 153, 13, 21, 14},
        "FaultTolerant" -> {28, 692, 77, 98, 0}
    |>,
    TestID -> "QEC-GadgetCircuit-sizes"
]

VerificationTest[
    gcValues["CatState", {"Size", "Pairs", "Repetitions", "CheckQubit", "ChecksCoverQ", "DangerousPatterns"}],
    {6, {{2, 3}, {3, 4}, {4, 5}}, 2, 7, True, {{1, 1, 0, 0, 0, 0}, {0, 0, 0, 1, 1, 1}, {0, 0, 0, 0, 1, 1}}},
    TestID -> "QEC-GadgetCircuit-cat-state"
]

VerificationTest[
    gcValues["PauliMeasurement", {"Weight", "Repetitions", "CheckQubit", "DataWeights", "TransversalQ", "MeasurementCorrectQ"}],
    {3, 3, 11, {0, 1}, True, True},
    TestID -> "QEC-GadgetCircuit-pauli-measurement"
]

VerificationTest[
    gcValues["SteaneCorrection", {"AncillaQubits", "Order", "Ancilla", "Verifications", "DataWeights", "PreparationDataWeights", "ResidualWeights"}],
    {Range[8, 35], "PhaseFirst", "Verified", 2, {0, 1}, {0, 1, 2, 3, 4},
     <|"Preparation" -> {0, 1}, "Verification" -> {0, 1}, "Interaction" -> {0, 1}, "Waits" -> {0, 1}|>},
    TestID -> "QEC-GadgetCircuit-steane-correction"
]

VerificationTest[
    gcValues["ExtendedRectangle", {"Parts", "Locations", "LocationCounts", "Verifications", "PreparationLocations", "RectangleLocations", "MalignantSingles"}],
    {<|"LeadingEC" -> 146, "Measurement" -> 7|>, 179,
     <|"Measurement" -> 35, "OneQubitGate" -> 26, "Preparation" -> 28, "TwoQubitGate" -> 64, "Wait" -> 26|>, 2, 58, 7, 0},
    TestID -> "QEC-GadgetCircuit-extended-rectangle"
]

VerificationTest[
    gcValues["FaultTolerant", {"Blocks", "Readouts", "GadgetCounts", "Locations", "CircuitLocations", "Overheads"}],
    {2, {1 -> {86, 88, 90}, 2 -> {93, 95, 97}},
     <|"Preparation" -> 2, "ErrorCorrection" -> 6, "Gate" -> 2, "Storage" -> 1, "Measurement" -> 2|>, 1841, 7,
     <|"Size" -> 263, "Qubits" -> 14, "Depth" -> 77/4|>},
    TestID -> "QEC-GadgetCircuit-fault-tolerant-circuit"
]

(* The Steane correction and the preparation in a larger circuit are the same ones,
   on other qubits: the correction of the second of two blocks is the correction of one
   block with its data on qubits 8 to 14 and its ancillas on 22 to 28. *)
VerificationTest[
    With[{ft = QECCircuit[gcSteane, "FaultTolerant"[{"Reset" -> 1, "Reset" -> 2}]], one = QECCircuit[gcSteane, "SteaneCorrection"]},
        Take[ft["Instructions"], -one["InstructionCount"]] ===
            (one["Instructions"] /. q_Integer :> If[q <= 7, q + 7, q + 14])],
    True,
    TestID -> "QEC-GadgetCircuit-correction-on-another-block"
]

(* The verified Steane measurement extended rectangle keeps its 583 malignant pairs. *)
VerificationTest[
    gcCircuits["ExtendedRectangle"]["MalignantPairs"],
    583,
    TestID -> "QEC-GadgetCircuit-steane-measurement-583"
]

(* A property that returned a gadget returns it as a circuit. *)
VerificationTest[
    With[{cat = gcCircuits["PauliMeasurement"]["Cat"]},
        {cat["Kind"], cat["Instructions"] === Take[gcCircuits["PauliMeasurement"]["Instructions"], cat["InstructionCount"]]}
    ],
    {"CatState", True},
    TestID -> "QEC-GadgetCircuit-cat-of-measurement-is-a-circuit"
]

(* The malignant-pair counter reads an extended rectangle given as a circuit. *)
VerificationTest[
    gcScope["exRecMalignantCounts"][gcCircuits["ExtendedRectangle"]]["Pairs"],
    583,
    TestID -> "QEC-GadgetCircuit-malignant-counts-of-a-circuit"
]


(* ============================================================================
   What does not apply, and what is not yet available
   ============================================================================ *)

VerificationTest[
    #["DetectorModel"] & /@ gcCircuits,
    AssociationMap[Missing["NotAvailable"] &, Keys[gcCircuits]],
    TestID -> "QEC-GadgetCircuit-detector-model-not-available"
]

VerificationTest[
    With[{memory = QECCircuit[gcSteane, "Circuit"[p], 1], cat = gcCircuits["CatState"]},
        {memory["MalignantPairs"], memory["Overheads"], cat["Code"], cat["Noise"], cat["Rounds"],
         gcCircuits["SteaneCorrection"]["Overheads"]}
    ],
    ConstantArray[Missing["NotApplicable"], 6],
    TestID -> "QEC-GadgetCircuit-not-applicable"
]

VerificationTest[
    With[{rect = gcCircuits["ExtendedRectangle"]},
        {MemberQ[rect["Properties"], "MalignantPairs"], MemberQ[rect["Properties"], "Kind"],
         MemberQ[QECCircuit[gcSteane, "Circuit"[p], 1]["Properties"], "MalignantPairs"]}
    ],
    {True, True, False},
    TestID -> "QEC-GadgetCircuit-properties-list"
]

VerificationTest[
    FailureQ[QECCircuit[gcSteane, "ExtendedRectangle"["CNOT", 3]]],
    True,
    {QECCircuit::gadget},
    TestID -> "QEC-GadgetCircuit-bad-gadget-arguments"
]

(* A malformed spec is refused naming the spec as it was given. *)
VerificationTest[
    QECCircuit[gcSteane, "FaultTolerant"[{1, 2}]]["MessageParameters"],
    {"FaultTolerant"[{1, 2}]},
    {QECCircuit::gadget},
    TestID -> "QEC-GadgetCircuit-malformed-ft-spec"
]

VerificationTest[
    QECCircuit[gcSteane, "ExtendedRectangle"["H"], 3]["MessageParameters"],
    {"ExtendedRectangle"["H"]},
    {QECCircuit::gadget},
    TestID -> "QEC-GadgetCircuit-spec-with-extra-argument"
]

VerificationTest[
    QECCircuit[gcSteane, "SteaneCorrection", 3]["MessageParameters"],
    {"SteaneCorrection"},
    {QECCircuit::gadget},
    TestID -> "QEC-GadgetCircuit-bare-spec-with-extra-argument"
]

VerificationTest[
    {MatchQ[gcCircuits["ExtendedRectangle"]["MalignantPairs", 3], _QECCircuit["MalignantPairs", 3]],
     MatchQ[gcCircuits["CatState"]["Heralds", 1], _QECCircuit["Heralds", 1]]},
    {True, True},
    {QECCircuit::propargs, QECCircuit::propargs},
    TestID -> "QEC-GadgetCircuit-gadget-property-extra-arguments"
]


(* An option the gadget does not have is refused by name. *)
VerificationTest[
    QECCircuit["CatState"[4], "Order" -> "PhaseFirst"]["MessageParameters"],
    {"Order" -> "PhaseFirst", "CatState", {"Pairs", "Repetitions"}},
    {QECCircuit::gadgetopt},
    TestID -> "QEC-GadgetCircuit-unknown-option"
]

(* A code with no logical qubit has no finite distance, so the number of repetitions has
   to be given. *)
VerificationTest[
    With[{bell = QECCode[{"XX", "ZZ"}]},
        {First[QECCircuit[bell, "PauliMeasurement"["XX"]]], QECCircuit[bell, "PauliMeasurement"["XX", 3]]["Repetitions"]}],
    {"repetitions", 3},
    {QECCircuit::repetitions},
    TestID -> "QEC-GadgetCircuit-measurement-on-a-code-without-logical-qubits"
]

(* A gadget circuit's summary box is made without messages. *)
VerificationTest[
    Head[ToBoxes[#]] & /@ Values[gcCircuits],
    ConstantArray[TagBox, 5],
    TestID -> "QEC-GadgetCircuit-summary-boxes"
]
