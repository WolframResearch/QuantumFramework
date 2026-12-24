(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Circuit.wlt

   The syndrome-extraction circuit and the Pauli frame propagator.

   The oracle here is codeSyndrome, which computes a syndrome by matrix product
   and knows nothing about circuits.  Emitting a circuit, pushing a Pauli frame
   through it, and reading the ancilla measurements has to reproduce that answer
   for every error -- including on the 5-qubit code, whose generators carry Y and
   so exercise the sqrt(X) basis change.

   The second oracle is the engine itself: the same circuit, run as an actual
   stabilizer state on n + m qubits, with the checks read off by expectation.

   Note on reading a deterministic outcome from the engine: this file uses
   (1 - ps["Expectation", p]) / 2 and never ps["M", q].  See
   OngoingProjects/QEC/EngineMeasurementBug.md -- ["M", q] returns an outcome that
   depends on which generating set the state was built from, and syndrome
   extraction builds states from generators.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

(* The row functions and helpers that the public QECPauli and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliVector = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliVector"];
qecPauliString = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];
qecPauliWeight = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliWeight"];
qecPauliProduct = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliProduct"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";

qecFrame = Symbol[qecScope <> "framePropagate"];
qecWeightK = Symbol[qecScope <> "weightKVectors"];
qecCompleted = Symbol[qecScope <> "codeCompletedGenerators"];
qecCodeData = Symbol[qecScope <> "codeData"];
qecEngineGates = Symbol[qecScope <> "instructionEngineGates"];
qecSchedule = Symbol[qecScope <> "circuitSchedule"];

qecNamed = {"BitFlipCode", "PhaseFlipCode", "ShorCode", "5QubitCode", "SteaneCode"};

(* The syndrome as the circuit sees it: put the error in as a frame before the
   circuit starts and read the measurement record. *)
qecFrameSyndrome[code_, v_List] := Module[{n = code["Qubits"], circ = code["SyndromeCircuit"]},
    qecFrame[
        circ["Instructions"], circ["Qubits"],
        Table[If[v[[q]] == 0 && v[[n + q]] == 0, Nothing, {0, q, {v[[q]], v[[n + q]]}}], {q, n}]
    ]["Record"]
];

qecFrameAgrees[code_] := With[
    {vs = Join @@ Table[qecWeightK[code["Qubits"], w], {w, 1, 2}]},
    AllTrue[vs, qecFrameSyndrome[code, #] === code["Syndrome", qecPauliString[#]] &]
];

(* The same circuit run on a real state through the engine. *)
qecPad[s_String, m_] := s <> StringRepeat["I", m];
qecAncZ[n_, m_, j_] := StringJoin[Table[If[k == n + j, "Z", "I"], {k, n + m}]];

qecEngineSyndrome[code_, err_String] := Module[
    {n = code["Qubits"], m = code["StabilizerCount"], base, ps},
    base = Join[
        qecPad[#, m] & /@ (qecPauliString /@ qecCompleted[qecCodeData[code]]),
        Table[qecAncZ[n, m, j], {j, m}]
    ];
    ps = Fold[
        Function[{s, qp}, If[qp[[2]] === "I", s, s[qp[[2]], qp[[1]]]]],
        PauliStabilizer[base],
        Table[{k, StringTake[qecPad[err, m], {k}]}, {k, n + m}]
    ];
    ps = ps["ApplyCircuit", qecEngineGates[code["SyndromeCircuit"]["Instructions"]]];
    Table[(1 - ps["Expectation", qecAncZ[n, m, j]]) / 2, {j, m}]
];

qecEngineAgrees[code_] := Module[{n = code["Qubits"], ref},
    ref = qecEngineSyndrome[code, StringRepeat["I", n]];
    AllTrue[
        Join @@ Table[qecWeightK[n, w], {w, 1, 2}],
        BitXor[ref, qecEngineSyndrome[code, qecPauliString[#]]] === code["Syndrome", qecPauliString[#]] &
    ]
];


(* ============================================================================
   Shape of the emitted circuit
   ============================================================================ *)

VerificationTest[
    Head[QECCode["BitFlipCode"]["SyndromeCircuit"]],
    QECSyndromeCircuit,
    TestID -> "QEC-Circuit-head"
]

(* ZZI needs no rotation at all: two CNOTs into the ancilla and a measurement. *)
VerificationTest[
    QECCode["BitFlipCode"]["SyndromeCircuit"]["Instructions"],
    {"Reset" -> 4, "CNOT" -> {1, 4}, "CNOT" -> {2, 4}, "Measurement" -> 4,
     "Reset" -> 5, "CNOT" -> {2, 5}, "CNOT" -> {3, 5}, "Measurement" -> 5},
    TestID -> "QEC-Circuit-bitflip-instructions"
]

(* An X-type generator rotates its data qubits with H and back again. *)
VerificationTest[
    QECCode[{"XXI"}]["SyndromeCircuit"]["Instructions"],
    {"Reset" -> 4, "H" -> 1, "H" -> 2, "CNOT" -> {1, 4}, "CNOT" -> {2, 4}, "H" -> 1, "H" -> 2, "Measurement" -> 4},
    TestID -> "QEC-Circuit-x-type-rotations"
]

(* A Y-type generator uses the engine's sqrt(X), which sends Y to Z, and undoes it. *)
VerificationTest[
    QECCode[{"YY"}]["SyndromeCircuit"]["Instructions"],
    {"Reset" -> 3, "V" -> 1, "V" -> 2, "CNOT" -> {1, 3}, "CNOT" -> {2, 3}, SuperDagger["V"] -> 1, SuperDagger["V"] -> 2, "Measurement" -> 3},
    TestID -> "QEC-Circuit-y-type-rotations"
]

VerificationTest[
    QECCode["SteaneCode"]["SyndromeCircuit"]["Qubits"],
    13,
    TestID -> "QEC-Circuit-qubit-count"
]

(* The ancillas are reset and reused, so r rounds do not need r m of them. *)
VerificationTest[
    QECCode["SteaneCode"]["SyndromeCircuit", 5]["Qubits"],
    13,
    TestID -> "QEC-Circuit-ancillas-reused"
]

VerificationTest[
    QECCode["SteaneCode"]["SyndromeCircuit", 4]["MeasurementCount"],
    24,
    TestID -> "QEC-Circuit-measurement-count"
]

VerificationTest[
    Length[QECCode["ShorCode"]["SyndromeCircuit", 3]["Instructions"]],
    3 Length[QECCode["ShorCode"]["SyndromeCircuit", 1]["Instructions"]],
    TestID -> "QEC-Circuit-rounds-repeat"
]

VerificationTest[
    QECCode["BitFlipCode"]["SyndromeCircuit", 2]["MeasurementLabels"],
    {{1, 1}, {1, 2}, {2, 1}, {2, 2}},
    TestID -> "QEC-Circuit-measurement-labels"
]

VerificationTest[
    QECCode["BitFlipCode"]["SyndromeCircuit"]["GateCounts"],
    <|"Reset" -> 2, "CNOT" -> 4, "Measurement" -> 2|>,
    TestID -> "QEC-Circuit-gate-counts"
]

VerificationTest[
    FailureQ[QECSyndromeCircuit[QECCode["BitFlipCode"], 0]],
    True,
    {QECSyndromeCircuit::rounds},
    TestID -> "QEC-Circuit-bad-rounds"
]

VerificationTest[
    MatchQ[QECCode["BitFlipCode"]["SyndromeCircuit"]["Nonsense"], _[_]["Nonsense"]],
    True,
    {QECSyndromeCircuit::undefprop},
    TestID -> "QEC-Circuit-bad-property"
]


(* ============================================================================
   The frame propagator against codeSyndrome
   ============================================================================ *)

Table[
    VerificationTest[
        qecFrameAgrees[QECCode[name]],
        True,
        TestID -> "QEC-Circuit-frame-matches-syndrome-" <> name
    ],
    {name, qecNamed}
]

(* An error and a stabilizer differ by nothing a check can see. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"]},
        qecFrameSyndrome[c, qecPauliVector["XII"]] ===
            qecFrameSyndrome[c, qecPauliProduct["XII", "ZZI"]]
    ],
    True,
    TestID -> "QEC-Circuit-frame-stabilizer-invariance"
]

(* Frames add: the record of a product is the XOR of the records. *)
VerificationTest[
    With[{c = QECCode["5QubitCode"], u = qecPauliVector["XIYIZ"], v = qecPauliVector["IZZXI"]},
        qecFrameSyndrome[c, qecPauliVector[qecPauliProduct[u, v]]] ===
            BitXor[qecFrameSyndrome[c, u], qecFrameSyndrome[c, v]]
    ],
    True,
    TestID -> "QEC-Circuit-frame-linearity"
]

(* The ancilla is reset between rounds, so a frame injected before the circuit is
   seen identically in every round. *)
VerificationTest[
    With[{c = QECCode["SteaneCode"], circ = QECCode["SteaneCode"]["SyndromeCircuit", 3]},
        With[{rec = qecFrame[circ["Instructions"], circ["Qubits"], {{0, 1, {1, 0}}}]["Record"]},
            rec === Join[#, #, #] & @ c["Syndrome", "XIIIIII"]
        ]
    ],
    True,
    TestID -> "QEC-Circuit-frame-repeats-across-rounds"
]


(* ============================================================================
   The circuit against the engine
   ============================================================================ *)

Table[
    VerificationTest[
        qecEngineAgrees[QECCode[name]],
        True,
        TestID -> "QEC-Circuit-engine-matches-syndrome-" <> name
    ],
    {name, qecNamed}
]


(* ============================================================================
   How a single ancilla fault spreads

   These lock in a mechanism that is easy to get backwards, and that the file
   headers and the tech note now assert precisely.  Gottesman's figure 12.1b has
   the ancilla as the *control*, where an X on it halfway through the ladder
   corrupts several data qubits.  Here the ancilla is the target, so the roles of
   X and Z are exchanged, and transcribing the book would be wrong.
   ============================================================================ *)

(* The Pauli left on the data, and the measurement record, when a single fault
   strikes the ancilla just after instruction i. *)
qecAncillaFault[code_, i_, ancilla_, pauli_] := Module[{n = code["Qubits"], circ, run, data},
    circ = code["SyndromeCircuit"];
    run = qecFrame[circ["Instructions"], circ["Qubits"], {{i, ancilla, pauli}}];
    data = Join[run["Frame"][[1, 1 ;; n]], run["Frame"][[2, 1 ;; n]], {0}];
    <|"Data" -> qecPauliString[data], "Record" -> run["Record"],
      "StabilizerQ" -> code["StabilizerMemberQ", data]|>
];

(* An X on the ancilla reaches no data qubit: CNOT carries X only from control to
   target, so it sits on the ancilla and flips one readout.  A pure measurement
   error, whatever point of the ladder it strikes. *)
VerificationTest[
    With[{bf = QECCode["BitFlipCode"]},
        Table[qecAncillaFault[bf, i, 4, {1, 0}], {i, {1, 2, 3}}]
    ],
    Table[<|"Data" -> "III", "Record" -> {1, 0}, "StabilizerQ" -> True|>, 3],
    TestID -> "QEC-Circuit-ancilla-X-is-readout-error"
]

(* A Z on the ancilla is the one that spreads: CNOT carries Z from target back to
   control, and the ancilla keeps its own Z, so it lands on the data qubits the
   ladder has still to touch. *)
VerificationTest[
    With[{bf = QECCode["BitFlipCode"]},
        #["Data"] & /@ Table[qecAncillaFault[bf, i, 4, {0, 1}], {i, {1, 2, 3}}]
    ],
    {"ZZI", "IZI", "III"},
    TestID -> "QEC-Circuit-ancilla-Z-spreads-to-the-tail"
]

(* Before the first CNOT it leaves the whole generator, which is a stabilizer and
   harmless; after the last it leaves nothing.  Only mid-ladder hurts. *)
VerificationTest[
    With[{bf = QECCode["BitFlipCode"]},
        #["StabilizerQ"] & /@ Table[qecAncillaFault[bf, i, 4, {0, 1}], {i, {1, 2, 3}}]
    ],
    {True, False, True},
    TestID -> "QEC-Circuit-only-mid-ladder-hurts"
]

(* And it does not fire its own generator's check in the round it happened: the
   residual is a sub-product of that generator, so it commutes with it. *)
VerificationTest[
    With[{bf = QECCode["BitFlipCode"]},
        First[qecAncillaFault[bf, 2, 4, {0, 1}]["Record"]]
    ],
    0,
    TestID -> "QEC-Circuit-hook-invisible-to-its-own-check"
]

(* On a non-CSS generator the un-rotation sends the residual Z back to whatever
   letter the generator carried, so what is left is literally the un-extracted
   tail of XZZXI. *)
VerificationTest[
    With[{c5 = QECCode["5QubitCode"]},
        #["Data"] & /@ Table[qecAncillaFault[c5, i, 6, {0, 1}], {i, {1, 4, 5, 6, 7}}]
    ],
    {"XZZXI", "IZZXI", "IIZXI", "IIIXI", "IIIII"},
    TestID -> "QEC-Circuit-hook-leaves-the-generator-tail"
]

(* The whole point of the above: one fault, a multi-qubit data error. *)
VerificationTest[
    qecPauliWeight[qecAncillaFault[QECCode["5QubitCode"], 4, 6, {0, 1}]["Data"]],
    3,
    TestID -> "QEC-Circuit-one-fault-many-errors"
]


(* ============================================================================
   Depth is time, not instruction count
   ============================================================================ *)

(* "Depth" counts time steps from the ASAP schedule, and "InstructionCount" counts
   instructions.  They are different numbers and used to be the same one under the
   wrong name: the repetition circuit issues 8 instructions but only needs 6 steps,
   because the second ancilla resets while the first is still being read. *)
VerificationTest[
    With[{c = QECSyndromeCircuit[QECCode["Repetition"[3]]]},
        {c["Depth"], c["InstructionCount"]}
    ],
    {6, 8},
    TestID -> "QEC-Circuit-depth-is-not-the-instruction-count"
]

(* Rounds pipeline, so depth grows by less than one round's worth: 6, 10, 14 and
   not 6, 12, 18.  The instruction count is what grows linearly. *)
VerificationTest[
    With[{c = QECCode["Repetition"[3]]},
        {#["Depth"], #["InstructionCount"]} & /@
            Table[QECSyndromeCircuit[c, r], {r, 3}]
    ],
    {{6, 8}, {10, 16}, {14, 24}},
    TestID -> "QEC-Circuit-rounds-pipeline-in-depth"
]

(* The gap is wide once the X checks bring their Hadamards: Steane runs 60
   instructions in 16 steps, because most of those Hadamards are parallel. *)
VerificationTest[
    With[{c = QECSyndromeCircuit[QECCode["SteaneCode"]]},
        {c["Depth"], c["InstructionCount"], Total[c["GateCounts"]]}
    ],
    {16, 60, 60},
    TestID -> "QEC-Circuit-depth-beats-gate-count-on-Steane"
]

(* Depth has to agree with the schedule that idle noise is charged against, or the
   exported circuit and the model would be counting different time. *)
VerificationTest[
    With[{c = QECSyndromeCircuit[QECCode["SteaneCode"], 2]},
        c["Depth"] === Length[qecSchedule[c["Instructions"], c["Qubits"]]]
    ],
    True,
    TestID -> "QEC-Circuit-depth-agrees-with-the-schedule"
]


(* ---- the exported memory experiment ----

   A memory experiment in a basis starts in a +1 eigenstate of that basis's
   logical operator, so that with no noise every detector and the logical readout
   are deterministic.  The X memory must therefore prepare logical |+>, not the
   logical |0> the Z memory prepares. *)
qecStimEncoding = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`stimEncodingGates"];
qecLogicals = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`codeLogicalVectors"];
qecPauliStr = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];

VerificationTest[
    Table[
        With[{a = First[code]},
            With[{state = Wolfram`QuantumFramework`PauliStabilizer[a["Qubits"]]["ApplyCircuit", qecStimEncoding[a, basis]]},
                AllTrue[
                    Join[qecPauliStr /@ MapThread[Append, {a["CheckMatrix"], a["Phases"]}], qecPauliStr /@ qecLogicals[a][basis]],
                    state["Expectation", #] === 1 &]]],
        {code, {QECCode["Surface"[3]], QECCode["SteaneCode"], QECCode["BitFlipCode"]}}, {basis, {"X", "Z"}}],
    {{True, True}, {True, True}, {True, True}},
    TestID -> "QEC-13-memory-prepares-the-basis-eigenstate"
]

(* Rates are written as decimals Stim reads, 1.e-8 rather than 1.*^-8. *)
VerificationTest[
    With[{s = QECStim[QECCode["Surface"[3]], QECNoiseModel["Circuit"[1/10^8]], 1]},
        {StringContainsQ[s, "*^"], StringContainsQ[s, "(1.e-8)"]}],
    {False, True},
    TestID -> "QEC-13-small-rate-written-as-a-decimal"
]

(* A failed noise model is passed on by the Stim writer. *)
VerificationTest[
    FailureQ[QECStim[QECCode["BitFlipCode"], QECNoiseModel["Circuit"[qecP]] /. qecP -> 2, 1]],
    True,
    {QECNoiseModel::circuitprob},
    TestID -> "QEC-10-stim-passes-on-a-failed-model"
]


(* Two rounds of syndrome measurement on an encoded state with no faults, followed on the
   stabilizer state itself, since faults carried as frames have no signs.  Each round has
   its own ancillas, which stand for the reset ones.  Every ancilla ends in the state its
   generator's sign says, Z = -1 for a negative generator, in both rounds alike, and the
   encoded state is left as it was. *)
qecSignedMemory[code_] := With[
    {n = code["Qubits"], m = code["StabilizerCount"], gates = qecEngineGates[code["SyndromeCircuit"]["Instructions"]]},
    {nq = n + 2 m, second = gates /. (op_ -> q_) :> (op -> (q /. i_Integer /; i > n :> i + m))},
    {state = Symbol[qecScope <> "applyGates"][PauliStabilizer[nq], Join[
        qecEngineGates[Symbol[qecScope <> "codeEncodedZeroInstructions"][First[code], 0]], gates, second]]},
    {
        Table[state["Expectation", StringInsert[StringRepeat["I", nq - 1], "Z", n + i]], {i, 2 m}] === Join[code["Signs"], code["Signs"]],
        AllTrue[code["Generators"], state["Expectation", # <> StringRepeat["I", 2 m]] === 1 &],
        Union[code["Signs"]]
    }
]

VerificationTest[
    qecSignedMemory /@ {
        QECCode[{"-ZZI", "IZZ"}], QECCode[{"-XXI", "-IXX"}], QECCode[{"XZZXI", "-IXZZX", "XIXZZ", "-ZXIXZ"}],
        QECCode[MapAt["-" <> # &, QECCode["SteaneCode"]["Generators"], {{1}, {5}}]], QECCode["SteaneCode"]},
    {{True, True, {-1, 1}}, {True, True, {-1}}, {True, True, {-1, 1}}, {True, True, {-1, 1}}, {True, True, {1}}},
    TestID -> "QEC-Circuit-memory-with-negative-generators"
]
