BeginTestSection["Circuit methods agree"]

$ProgressReporting = False;

cmcMany = Flatten @ Table[
    {QuantumChannel["AmplitudeDamping"[0.01] -> {Mod[i, 3] + 1}], "H" -> Mod[i + 1, 3] + 1, QuantumChannel["PhaseDamping"[0.02] -> {Mod[i + 2, 3] + 1}]},
    {i, 17}
];

(* Compiling element by element ("Schrodinger") gives the superoperator the tensor network
   contracts in one go. Each channel's environment is traced as soon as the channel acts, so
   the next channel can reuse its wire; 51 elements on three qubits compile in seconds. *)
VerificationTest[
    With[{qc = QuantumCircuitOperator[cmcMany]},
        With[{s = qc["QuantumOperator", Method -> "Schrodinger"], t = qc["QuantumOperator", Method -> "TensorNetwork"]},
            {s["Order"] === t["Order"], s["StateType"], Max[Abs[Normal[s["Sort"]["Matrix"]] - Normal[t["Sort"]["Matrix"]]]] < 10 ^ -12}
        ]
    ],
    {True, "Matrix", True},
    TestID -> "Compile-Schrodinger-many-channels-equals-TensorNetwork"
]

(* H, a measurement, amplitude damping by 3/10 and a second measurement: outcome 1 then 1 with
   probability 1/2 (7/10), 1 then 0 with 1/2 (3/10), 0 then 0 with 1/2. The compiled operator
   keeps its two measurement records on wires -1 and 0 on both methods, with no traced wire
   left between them. *)
VerificationTest[
    With[{qc = QuantumCircuitOperator[{"H" -> 1, {1}, QuantumChannel["AmplitudeDamping"[3 / 10] -> {1}], {1}}]},
        Map[
            With[{op = qc["QuantumOperator", Method -> #]}, {op["Order"], Values[op[QuantumState["0"]]["Probabilities"]]}] &,
            {"TensorNetwork", "Schrodinger"}
        ]
    ],
    Table[{{{-1, 0, 1}, {1}}, {1 / 2, 0, 3 / 20, 7 / 20}}, 2],
    TestID -> "Compile-measurement-channel-measurement"
]

(* Composing with a density-matrix operator labels the result as composing two operators
   does, one term per step: ten H gates on a mixed state leave a label of ten H's. *)
VerificationTest[
    LeafCount[Nest[QuantumOperator["H"], QuantumOperator[QuantumState["RandomMixed"[1]]], 10]["Label"]] < 40,
    True,
    TestID -> "Density-matrix-composition-label-linear"
]

(* a gate or channel on a state gives the same state on every method: an equal basis, the same
   label and the same amplitudes *)
VerificationTest[
    SeedRandom[3];
    Map[
        Function[c, With[{direct = c[[1]][c[[2]]], tn = c[[1]][c[[2]], Method -> "TensorNetwork"]},
            {direct["Basis"] == tn["Basis"], direct["Label"] === tn["Label"], Max[Abs[Normal[direct["State"]] - Normal[tn["State"]]]] < 10 ^ -12}
        ]],
        {
            {QuantumOperator["CNOT", {3, 1}], QuantumState["RandomPure"[3]]},
            {QuantumOperator["H", {2}], QuantumState["RandomMixed"[2]]},
            {QuantumChannel["AmplitudeDamping"[0.2], {2}], QuantumState["RandomPure"[2]]},
            {QuantumOperator["X"], QuantumState[{0.6, 0.8}, "X"]}
        }
    ],
    Table[{True, True, True}, 4],
    TestID -> "Element-on-state-same-on-every-method"
]

(* A gate or channel on a state in the computational basis changes only its amplitudes, so the
   "Schrodinger" route, one element at a time, is not slower than one tensor network for the
   whole noisy circuit, and each element costs a fraction of its own one-element network. *)
VerificationTest[
    SeedRandom[21];
    With[{qc = QuantumCircuitOperator[Flatten @ Table[{"CNOT" -> {i, Mod[i, 5] + 1}, QuantumChannel["Depolarizing"[0.01] -> {i}]}, {i, 5}]], qs = QuantumState["RandomPure"[5]]},
        qc[qs, Method -> "Schrodinger"]; qc[qs, Method -> "TensorNetwork"];
        {
            Max[Abs[Normal[qc[qs, Method -> "Schrodinger"]["DensityMatrix"]] - Normal[qc[qs, Method -> "TensorNetwork"]["DensityMatrix"]]]] < 10 ^ -12,
            Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[qc[qs, Method -> "Schrodinger"]], 3] /
                Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[qc[qs, Method -> "TensorNetwork"]], 3] < 1.5
        }
    ],
    {True, True},
    TestID -> "Schrodinger-route-cost"
]

(* the Kraus operators of every kind of channel act as the tensor network has them act: one
   Kraus operator (no environment), several environment qudits from two channels side by
   side, a two-qubit channel, a channel on wires out of order *)
VerificationTest[
    SeedRandom[23];
    With[{rho = QuantumState["RandomMixed"[3]]},
        Map[
            Max[Abs[Normal[#[rho]["DensityMatrix"]] - Normal[#[rho, Method -> "TensorNetwork"]["DensityMatrix"]]]] < 10 ^ -12 &,
            {
                QuantumChannel[{KroneckerProduct[PauliMatrix[1], PauliMatrix[3]]}, {2, 3}],
                QuantumTensorProduct[QuantumChannel["BitFlip"[0.2], {1}], QuantumChannel["AmplitudeDamping"[0.3], {3}]],
                QuantumChannel["Depolarizing"[0.1], {1, 2}],
                QuantumChannel[{Sqrt[0.6] IdentityMatrix[4], Sqrt[0.4] KroneckerProduct[PauliMatrix[3], PauliMatrix[1]]}, {3, 1}]
            }
        ]
    ],
    {True, True, True, True},
    TestID -> "Channel-Kraus-shapes-on-every-method"
]

(* a global phase acts on no wires: on a state of several qudits it multiplies it on every method *)
VerificationTest[
    SeedRandom[22];
    With[{qs = QuantumState["RandomPure"[3]]},
        Max[Abs[Normal[QuantumOperator["GlobalPhase"[0.7]][qs, Method -> #]["StateVector"]] - Exp[0.7 I] Normal[qs["StateVector"]]]] < 10 ^ -12 & /@
            {Automatic, "TensorNetwork", "Schrodinger"}
    ],
    {True, True, True},
    TestID -> "Global-phase-on-several-qudits-every-method"
]

(* an operator that adds a wire or changes a qudit's dimension acts by composition: the
   state gains the qudit, as on the tensor network *)
VerificationTest[
    With[{qs = QuantumState[{0.6, 0.8}]},
        Map[
            With[{a = #[qs], b = #[qs, Method -> "TensorNetwork"]}, {a["OutputDimensions"], Normal[a["StateVector"]] == Normal[b["StateVector"]]}] &,
            {QuantumOperator[SparseArray[{{1, 1} -> 1, {4, 2} -> 1}, {4, 2}], {{0, 1}, {1}}], QuantumOperator[{{1, 0}, {0, 1}, {0, 0}}]}
        ]
    ],
    {{{2, 2}, True}, {{3}, True}},
    TestID -> "Element-changing-qudits-composes"
]

(* a method that cannot carry the circuit says why *)
VerificationTest[
    QuantumCircuitOperator[{QuantumChannel["BitFlip"[0.1] -> {1}]}][QuantumState["0"], Method -> "Qiskit"],
    _Failure,
    {QuantumCircuitOperator::qiskit},
    SameTest -> MatchQ,
    TestID -> "Qiskit-channel-message"
]

VerificationTest[
    QuantumCircuitOperator[{"H" -> 1}][QuantumState["RandomMixed"[1]], Method -> "Stabilizer"],
    $Failed,
    {PauliStabilizer::state},
    TestID -> "Stabilizer-mixed-state-message"
]

VerificationTest[
    SeedRandom[24];
    QuantumCircuitOperator[{"H" -> 1}][QuantumState["RandomPure"[1]], Method -> "Stabilizer"],
    $Failed,
    {PauliStabilizer::nonstabilizer},
    TestID -> "Stabilizer-non-stabilizer-state-message"
]

EndTestSection[]
