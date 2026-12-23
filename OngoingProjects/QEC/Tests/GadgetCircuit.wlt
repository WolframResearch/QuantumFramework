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

(* new circuit -> the old object, built by the function the old name calls *)
gcPairs = <|
    "CatState" -> {QECCircuit["CatState"[6], "Repetitions" -> 2], gcScope["buildCatState"][6, "Repetitions" -> 2]},
    "PauliMeasurement" -> {QECCircuit[gcSteane, "PauliMeasurement"[First[gcSteane["LogicalZ"]]], "ErrorCorrection" -> "Steane"],
        gcScope["buildPauliMeasurement"][gcSteane, First[gcSteane["LogicalZ"]], "ErrorCorrection" -> "Steane"]},
    "SteaneCorrection" -> {QECCircuit[gcSteane, "SteaneCorrection"[7], "Order" -> "PhaseFirst", "Ancilla" -> "Verified"],
        gcScope["buildErrorCorrection"][gcSteane, 7, "Order" -> "PhaseFirst", "Ancilla" -> "Verified"]},
    "ExtendedRectangle" -> {QECCircuit[gcSteane, "ExtendedRectangle"["Measurement"]],
        gcScope["buildExtendedRectangle"][gcSteane, "Measurement"]},
    "FaultTolerant" -> {QECCircuit[gcSteane, "FaultTolerant"[gcGates]],
        gcScope["buildFaultTolerantCircuit"][gcGates, gcSteane]}
|>;

(* Two values agree when they are identical, or when the old one is a gadget and the
   new one is the circuit holding the same record. *)
gcSameQ[new_QECCircuit, old_] := KeyDrop[First[new], "Kind"] === First[old]
gcSameQ[new_, old_] := new === old

(* The old type's properties, without the ones that take arguments, whose values differ *)
gcDifferences[{new_, old_}] := Select[
    Complement[old["Properties"], {"Properties", "BadProbabilityBound", "MalignantProbabilityBound", "GadgetInstructions", "InjectionOutcome"}],
    ! gcSameQ[new[#], old[#]] &
]


(* ============================================================================
   The same circuit and the same properties
   ============================================================================ *)

VerificationTest[
    {#[[1]]["Kind"], QECCircuitQ[#[[1]]]} & /@ gcPairs,
    AssociationMap[{#, True} &, Keys[gcPairs]],
    TestID -> "QEC-GadgetCircuit-kinds"
]

VerificationTest[
    (#[[1]]["Instructions"] === #[[2]]["Instructions"] && #[[1]]["Qubits"] === #[[2]]["Qubits"]) & /@ gcPairs,
    AssociationMap[True &, Keys[gcPairs]],
    TestID -> "QEC-GadgetCircuit-same-instructions"
]

VerificationTest[
    gcDifferences /@ gcPairs,
    AssociationMap[{} &, Keys[gcPairs]],
    TestID -> "QEC-GadgetCircuit-same-property-values"
]

VerificationTest[
    With[{rect = gcPairs["ExtendedRectangle"]},
        {rect[[1]]["BadProbabilityBound", p] === rect[[2]]["BadProbabilityBound", p],
         rect[[1]]["MalignantProbabilityBound", p] === rect[[2]]["MalignantProbabilityBound", p]}
    ],
    {True, True},
    TestID -> "QEC-GadgetCircuit-exrec-bounds-same"
]

VerificationTest[
    With[{ft = gcPairs["FaultTolerant"]},
        AllTrue[Keys[ft[[2]]["GadgetCounts"]], ft[[1]]["GadgetInstructions", #] === ft[[2]]["GadgetInstructions", #] &]
    ],
    True,
    TestID -> "QEC-GadgetCircuit-ft-gadget-instructions-same"
]

(* The verified Steane measurement extended rectangle keeps its 583 malignant pairs. *)
VerificationTest[
    gcPairs["ExtendedRectangle"][[1]]["MalignantPairs"],
    583,
    TestID -> "QEC-GadgetCircuit-steane-measurement-583"
]

(* The properties named by the design: the overheads and assumptions of FT(C), the
   data weights of the measurement and the heralds of the cat state. *)
VerificationTest[
    {gcPairs["FaultTolerant"][[1]]["Overheads"] === gcPairs["FaultTolerant"][[2]]["Overheads"],
     gcPairs["FaultTolerant"][[1]]["OpenAssumptions"] === gcPairs["FaultTolerant"][[2]]["OpenAssumptions"],
     gcPairs["PauliMeasurement"][[1]]["DataWeights"] === gcPairs["PauliMeasurement"][[2]]["DataWeights"],
     gcPairs["CatState"][[1]]["Heralds"] === gcPairs["CatState"][[2]]["Heralds"]},
    {True, True, True, True},
    TestID -> "QEC-GadgetCircuit-named-properties"
]

(* A property that returned a gadget returns it as a circuit. *)
VerificationTest[
    With[{cat = gcPairs["PauliMeasurement"][[1]]["Cat"]},
        {cat["Kind"], cat["Instructions"] === gcPairs["PauliMeasurement"][[2]]["Cat"]["Instructions"]}
    ],
    {"CatState", True},
    TestID -> "QEC-GadgetCircuit-cat-of-measurement-is-a-circuit"
]

(* The malignant-pair counter reads an extended rectangle given as a circuit. *)
VerificationTest[
    gcScope["exRecMalignantCounts"][gcPairs["ExtendedRectangle"][[1]]]["Pairs"],
    583,
    TestID -> "QEC-GadgetCircuit-malignant-counts-of-a-circuit"
]


(* ============================================================================
   What does not apply, and what is not yet available
   ============================================================================ *)

VerificationTest[
    #[[1]]["DetectorModel"] & /@ gcPairs,
    AssociationMap[Missing["NotAvailable"] &, Keys[gcPairs]],
    TestID -> "QEC-GadgetCircuit-detector-model-not-available"
]

VerificationTest[
    With[{memory = QECCircuit[gcSteane, "Circuit"[p], 1], cat = gcPairs["CatState"][[1]]},
        {memory["MalignantPairs"], memory["Overheads"], cat["Code"], cat["Noise"], cat["Rounds"],
         gcPairs["SteaneCorrection"][[1]]["Overheads"]}
    ],
    ConstantArray[Missing["NotApplicable"], 6],
    TestID -> "QEC-GadgetCircuit-not-applicable"
]

VerificationTest[
    With[{rect = gcPairs["ExtendedRectangle"][[1]]},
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
    {MatchQ[gcPairs["ExtendedRectangle"][[1]]["MalignantPairs", 3], _QECCircuit["MalignantPairs", 3]],
     MatchQ[gcPairs["CatState"][[1]]["Heralds", 1], _QECCircuit["Heralds", 1]]},
    {True, True},
    {QECCircuit::propargs, QECCircuit::propargs},
    TestID -> "QEC-GadgetCircuit-gadget-property-extra-arguments"
]


(* ============================================================================
   The old names
   ============================================================================ *)

(* Each old name returns the object it returned before and warns on first use only. *)
VerificationTest[
    QECCatState[6, "Repetitions" -> 2] === gcPairs["CatState"][[2]],
    True,
    {QECCatState::qecdeprecated},
    TestID -> "QEC-GadgetCircuit-old-cat-warns"
]

VerificationTest[
    QECCatState[6, "Repetitions" -> 2] === gcPairs["CatState"][[2]],
    True,
    TestID -> "QEC-GadgetCircuit-old-cat-warns-once"
]

VerificationTest[
    {QECPauliMeasurement[gcSteane, First[gcSteane["LogicalZ"]], "ErrorCorrection" -> "Steane"] === gcPairs["PauliMeasurement"][[2]],
     QECErrorCorrection[gcSteane, 7, "Order" -> "PhaseFirst", "Ancilla" -> "Verified"] === gcPairs["SteaneCorrection"][[2]],
     QECExtendedRectangle[gcSteane, "Measurement"] === gcPairs["ExtendedRectangle"][[2]],
     QECFaultTolerantCircuit[gcGates, gcSteane] === gcPairs["FaultTolerant"][[2]]},
    {True, True, True, True},
    {QECPauliMeasurement::qecdeprecated, QECErrorCorrection::qecdeprecated,
     QECExtendedRectangle::qecdeprecated, QECFaultTolerantCircuit::qecdeprecated},
    TestID -> "QEC-GadgetCircuit-old-names-same-objects"
]


(* A gadget circuit's summary box is made without messages. *)
VerificationTest[
    Head[ToBoxes[#[[1]]]] & /@ Values[gcPairs],
    ConstantArray[TagBox, 5],
    TestID -> "QEC-GadgetCircuit-summary-boxes"
]
