BeginTestSection["QuantumCircuitOperator - constructors"]

VerificationTest[QuantumCircuitOperator["GHZ"[3]]["Arity"], 3, TestID -> "GHZ-3"]

VerificationTest[QuantumCircuitOperator["Bell"]["Arity"], 2, TestID -> "Bell-bare"]

VerificationTest[QuantumCircuitOperator["Toffoli"]["Arity"], 3, TestID -> "Toffoli-bare"]

VerificationTest[QuantumCircuitOperator["Fredkin"]["Arity"], 3, TestID -> "Fredkin-bare"]

VerificationTest[QuantumCircuitOperator["Fourier"[3]]["Arity"], 3, TestID -> "Fourier-3"]

VerificationTest[QuantumCircuitOperator["InverseFourier"[3]]["Arity"], 3, TestID -> "InverseFourier-3"]

(* sequence-of-gates list (semantic composition - kept as List) *)
VerificationTest[
    QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}}]["Arity"],
    2,
    TestID -> "Sequence-of-gates-list"
]

(* Pauli-string circuit shortcut *)
VerificationTest[QuantumCircuitOperator["XYZ"]["Arity"], 3, TestID -> "PauliString-XYZ"]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - basic action"]

(* Bell circuit takes |00> -> Bell pair *)
VerificationTest[
    Chop @ Norm[QuantumCircuitOperator["Bell"][QuantumState["00"]]["StateVector"] - QuantumState["Bell"]["StateVector"]],
    0,
    TestID -> "Bell-circuit-on-00"
]

VerificationTest[Length @ QuantumCircuitOperator["GHZ"[3]]["Elements"], 3, TestID -> "GHZ-gate-count"]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - named circuit fidelity"]

(* These cover the class of v2.0 list-form regressions where a named circuit
   silently built a wrong operator: the Multiplexer collapsed every input list
   to arity 1, the Fourier circuit used a legacy {"PhaseShift", k} arg that
   v2.0 interprets as a tensor product, and the Graph circuit defaulted to
   the legacy {"C", "1"} controlled-gate spec. The fixes are observable as
   non-trivial arity and as matrix equivalence with the corresponding
   QuantumOperator. *)

(* Fourier circuit must match QuantumOperator["Fourier"[d]] *)
fourierMatDiff[n_] := Chop @ Norm @ Flatten[
    N @ (QuantumOperator @ QuantumCircuitOperator["Fourier"[n]])["Sort"]["Matrix"]
    - N @ QuantumOperator["Fourier"[2^n]]["Matrix"]
]

VerificationTest[fourierMatDiff[2], 0, TestID -> "Fourier-2-matches-QO"]
VerificationTest[fourierMatDiff[3], 0, TestID -> "Fourier-3-matches-QO"]
VerificationTest[fourierMatDiff[4], 0, TestID -> "Fourier-4-matches-QO"]

(* Multiplexer arity scales with the number of ops *)
VerificationTest[QuantumCircuitOperator["Multiplexer"["X", "Y"]]["Arity"], 2, TestID -> "Multiplexer-2-arity"]
VerificationTest[QuantumCircuitOperator["Multiplexer"["X", "Y", "Z"]]["Arity"], 3, TestID -> "Multiplexer-3-arity"]
VerificationTest[QuantumCircuitOperator["Multiplexer"["X", "Y", "Z", "H"]]["Arity"], 3, TestID -> "Multiplexer-4-arity"]
VerificationTest[QuantumCircuitOperator["Multiplexer"["X", "Y", "Z", "H", "S"]]["Arity"], 4, TestID -> "Multiplexer-5-arity"]
VerificationTest[QuantumCircuitOperator["Multiplexer"["I", "X"]]["Arity"], 2, TestID -> "Multiplexer-with-I"]

(* Multiplexer must produce a unitary *)
VerificationTest[
    (QuantumOperator @ QuantumCircuitOperator["Multiplexer"["X", "Y", "Z", "H"]])["UnitaryQ"],
    True,
    TestID -> "Multiplexer-unitary"
]

(* The matrix is block diagonal in the select qubits, also for gates that have controls of their own on the select wires *)
multiplexerBlocksQ[gates__] := With[{
    blocks = Normal[QuantumOperator[#]["Sort"]["Matrix"]] & /@ {gates},
    m = Normal[QuantumOperator[QuantumCircuitOperator["Multiplexer"[gates]]]["Sort"]["Matrix"]]
},
    With[{blockDiagonal = Normal[BlockDiagonalMatrix[blocks]]},
        Dimensions[m] === Dimensions[blockDiagonal] && Max[Abs[N[m - blockDiagonal]]] < 10 ^ -10
    ]
]

VerificationTest[multiplexerBlocksQ["X", "Z"], True, TestID -> "Multiplexer-blocks-one-qubit"]
VerificationTest[multiplexerBlocksQ["CNOT", "SWAP"], True, TestID -> "Multiplexer-blocks-CNOT-SWAP"]
VerificationTest[multiplexerBlocksQ["C0NOT", "CNOT"], True, TestID -> "Multiplexer-blocks-control-on-zero"]
VerificationTest[multiplexerBlocksQ["CNOT" -> {2, 1}, "SWAP"], True, TestID -> "Multiplexer-blocks-reversed-CNOT"]
VerificationTest[multiplexerBlocksQ["CNOT", "CZ", "CH", "SWAP"], True, TestID -> "Multiplexer-blocks-two-select-qubits"]
VerificationTest[multiplexerBlocksQ["Toffoli", "XYZ"], True, TestID -> "Multiplexer-blocks-Toffoli"]

VerificationTest[
    #["InputOrder"] & /@ QuantumCircuitOperator["Multiplexer"["CNOT" -> {2, 3}, "SWAP" -> {2, 3}]]["Operators"],
    {{1, 2, 3}, {1, 2, 3}},
    TestID -> "Multiplexer-keeps-wires-that-are-free"
]

(* with the select qubit on wire 2, a gate goes to the same wires whether it has controls or not *)
VerificationTest[
    {#["ControlOrder"], #["TargetOrder"]} & /@ QuantumCircuitOperator["Multiplexer"["CNOT", "SWAP"] -> 1]["Operators"],
    {{{1, 2}, {3}}, {{2}, {1, 3}}},
    TestID -> "Multiplexer-select-on-the-second-wire"
]

(* Graph circuit arity tracks vertex count *)
VerificationTest[QuantumCircuitOperator["Graph"[CompleteGraph[5]]]["Arity"], 5, TestID -> "Graph-K5-arity"]
VerificationTest[QuantumCircuitOperator["Graph"[PathGraph[Range[4]]]]["Arity"], 4, TestID -> "Graph-P4-arity"]
VerificationTest[QuantumCircuitOperator["Graph"[CycleGraph[3]]]["Arity"], 3, TestID -> "Graph-C3-arity"]
VerificationTest[QuantumCircuitOperator["Graph"[CompleteGraph[3], 2]]["Arity"], 5, TestID -> "Graph-K3-offset-2"]

(* Graph element count: 1 H per vertex + 1 CNOT per edge.
   K5 has 5 vertices, 10 edges -> 15 elements. *)
VerificationTest[Length @ QuantumCircuitOperator["Graph"[CompleteGraph[5]]]["Elements"], 15, TestID -> "Graph-K5-element-count"]

(* Constructing every named circuit emits no QF-level messages (no failprop,
   undefprop, or InvalidName from the construction itself). *)
quietBuild[expr_] := Module[{r, msgs = {}},
    Internal`HandlerBlock[
        {"Message", Function[m,
            With[{s = ToString[InputForm[m]]},
                If[ StringContainsQ[s, "failprop" | "undefprop" | "InvalidName"],
                    AppendTo[msgs, m]
                ]
            ]
        ]},
        r = expr
    ];
    {Head[r], Length[msgs]}
]

VerificationTest[quietBuild[QuantumCircuitOperator["Graph"[CompleteGraph[5]]]], {QuantumCircuitOperator, 0}, TestID -> "Graph-K5-quiet-build"]
VerificationTest[quietBuild[QuantumCircuitOperator["Fourier"[3]]], {QuantumCircuitOperator, 0}, TestID -> "Fourier-3-quiet-build"]
VerificationTest[quietBuild[QuantumCircuitOperator["Multiplexer"["X", "Y", "Z", "H", "S"]]], {QuantumCircuitOperator, 0}, TestID -> "Multiplexer-quiet-build"]


shouldBeUnitary[circuit_] := MatchQ[QuantumOperator @ circuit, _QuantumOperator] && Chop @ QuantumOperator[circuit]["UnitaryQ"]
SetAttributes[shouldBeUnitary, HoldFirst]

VerificationTest[shouldBeUnitary[QuantumCircuitOperator["GrayOracle"[# &]]], True, TestID -> "Unitary-GrayOracle-default"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["GrayOracle"[# &, 3, Automatic, "RX"]]], True, TestID -> "Unitary-GrayOracle-RX"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["GrayOracle"[# &, 3, Automatic, "RY"]]], True, TestID -> "Unitary-GrayOracle-RY"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["GrayOracle"[# &, 3, Automatic, "RZ"]]], True, TestID -> "Unitary-GrayOracle-RZ"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["BooleanOracleR"[BooleanFunction[1, 3]]]], True, TestID -> "Unitary-BooleanOracleR"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["BooleanOracle"[BooleanFunction[1, 3]]]], True, TestID -> "Unitary-BooleanOracle"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["PhaseOracle"[BooleanFunction[1, 3]]]], True, TestID -> "Unitary-PhaseOracle"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["BernsteinVaziraniOracle"[]]], True, TestID -> "Unitary-BernsteinVaziraniOracle"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["GroverDiffusion"[{1, 2, 3}]]], True, TestID -> "Unitary-GroverDiffusion"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["GroverPhaseDiffusion"[{1, 2, 3}]]], True, TestID -> "Unitary-GroverPhaseDiffusion"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["Toffoli"]], True, TestID -> "Unitary-Toffoli"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["Fredkin"]], True, TestID -> "Unitary-Fredkin"]
VerificationTest[shouldBeUnitary[QuantumCircuitOperator["Magic"[]]], True, TestID -> "Unitary-Magic"]

(* The Grover formula-default rule used to feed Nothing as the third positional
   arg of "PhaseOracle"[formula, varSpec, Nothing], which doesn't vanish in
   function-call arg position and missed every PhaseOracle dispatch pattern -
   the call fell back to the Grover rule itself and recursed to the depth
   limit. With the recursion fixed and an invalidArgs catch-all in place, each
   of these constructions must return a QuantumCircuitOperator. *)

VerificationTest[Head @ QuantumCircuitOperator["Grover"[]], QuantumCircuitOperator, TestID -> "Grover-bare"]
VerificationTest[Head @ QuantumCircuitOperator["GroverPhase"[]], QuantumCircuitOperator, TestID -> "GroverPhase-bare"]
VerificationTest[Head @ QuantumCircuitOperator["Grover0"[]], QuantumCircuitOperator, TestID -> "Grover0-bare"]
VerificationTest[Head @ QuantumCircuitOperator["GroverPhase0"[]], QuantumCircuitOperator, TestID -> "GroverPhase0-bare"]

(* Grover with an explicit oracle / formula goes through the QuantumFrameworkOperatorQ
   dispatcher (line 121), whose RHS previously used a {nameString, order, gate}
   list interpreted post-v2.0 as a sequence-of-gates rather than the intended
   single-gate call. *)

VerificationTest[
    Head @ QuantumCircuitOperator["Grover"[QuantumOperator["X", {1}]]],
    QuantumCircuitOperator,
    TestID -> "Grover-with-op"
]

VerificationTest[
    Head @ QuantumCircuitOperator["GroverPhase"[BooleanFunction[2^6, 3]]],
    QuantumCircuitOperator,
    TestID -> "GroverPhase-with-formula"
]

(* DeutschJozsa[Phase]Oracle previously used the same {nameString, formula}
   list-form post-stripping "DeutschJozsa". The resulting circuit was dispatched
   as two separate gates and the downstream DeutschJozsa[] / Deutsch[] circuits
   inherited the broken width. *)

VerificationTest[
    Head @ QuantumCircuitOperator["DeutschJozsaPhaseOracle"[]],
    QuantumCircuitOperator,
    TestID -> "DeutschJozsaPhaseOracle-bare"
]

VerificationTest[
    Head @ QuantumCircuitOperator["DeutschJozsaBooleanOracle"[]],
    QuantumCircuitOperator,
    TestID -> "DeutschJozsaBooleanOracle-bare"
]

VerificationTest[
    Head @ QuantumCircuitOperator["DeutschJozsa"[]],
    QuantumCircuitOperator,
    TestID -> "DeutschJozsa-bare"
]

VerificationTest[
    Head @ QuantumCircuitOperator["DeutschPhase"[]],
    QuantumCircuitOperator,
    TestID -> "DeutschPhase-bare"
]

VerificationTest[
    Head @ QuantumCircuitOperator["Deutsch"[]],
    QuantumCircuitOperator,
    TestID -> "Deutsch-bare"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - shortcut roundtrip"]

(* QuantumShortcut compresses a circuit to its named-shorthand form;
   re-feeding it through the QuantumCircuitOperator constructor reconstructs
   an equivalent circuit. *)

VerificationTest[
    QuantumCircuitOperator @ QuantumShortcut[QuantumCircuitOperator["Bell"]] == QuantumCircuitOperator["Bell"],
    True,
    TestID -> "Roundtrip-Bell"
]

VerificationTest[
    QuantumCircuitOperator @ QuantumShortcut[QuantumCircuitOperator["GHZ"[3]]] == QuantumCircuitOperator["GHZ"[3]],
    True,
    TestID -> "Roundtrip-GHZ-3"
]

VerificationTest[
    QuantumCircuitOperator @ QuantumShortcut[QuantumCircuitOperator["Toffoli"]] == QuantumCircuitOperator["Toffoli"],
    True,
    TestID -> "Roundtrip-Toffoli"
]

VerificationTest[
    QuantumCircuitOperator @ QuantumShortcut[QuantumCircuitOperator["Fredkin"]] == QuantumCircuitOperator["Fredkin"],
    True,
    TestID -> "Roundtrip-Fredkin"
]

(* hand-built circuit *)
VerificationTest[
    With[{qc = QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}, "Phase"[Pi/4] -> 2}]},
        QuantumCircuitOperator @ QuantumShortcut[qc] == qc
    ],
    True,
    TestID -> "Roundtrip-handbuilt"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - Qiskit export"]

(* Qiskit export must hand Python a tuple (name, args), not a WL function call.
   The bug surfaced as `'Measure'[(1,)]` on the Python side; lock it down. Each test
   matches the whole result, so a failed export reports its Failure and messages. *)

VerificationTest[
    QuantumCircuitOperator[{{1}}]["Qiskit"],
    QiskitCircuit[_ByteArray],
    SameTest -> MatchQ,
    TestID -> "Qiskit-measurement-from-list"
]

VerificationTest[
    QuantumCircuitOperator["Bell"]["Qiskit"],
    QiskitCircuit[_ByteArray],
    SameTest -> MatchQ,
    TestID -> "Qiskit-Bell"
]

VerificationTest[
    QuantumCircuitOperator[{"U"[Pi/3, Pi/4, Pi/5] -> 1}]["Qiskit"],
    QiskitCircuit[_ByteArray],
    SameTest -> MatchQ,
    TestID -> "Qiskit-U3"
]

(* Last-resort invalidArgs catch-all: a known name with unmatched call shape
   returns Failure["InvalidArguments"] rather than recursing or falling
   through unevaluated. This is the safety net that would have turned the
   GroverPhase[] recursion-limit hang into a clear failure. *)

VerificationTest[
    Quiet @ QuantumCircuitOperator["Fourier"[-1]],
    Failure["InvalidArguments", _],
    SameTest -> MatchQ,
    TestID -> "InvalidArgs-Fourier"
]

VerificationTest[
    Quiet @ QuantumCircuitOperator["GHZ"["not-an-integer"]],
    Failure["InvalidArguments", _],
    SameTest -> MatchQ,
    TestID -> "InvalidArgs-GHZ"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - failure"]

VerificationTest[
    Quiet @ QuantumCircuitOperator["NotACircuit"[2]],
    Failure["InvalidName", _],
    SameTest -> MatchQ,
    TestID -> "InvalidName-call-form"
]

VerificationTest[
    Quiet @ QuantumCircuitOperator["NotACircuit"],
    Failure["InvalidName", _],
    SameTest -> MatchQ,
    TestID -> "InvalidName-bare"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - state preparation round-trip"]

(* QuantumCircuitOperator["QuantumState"[qs]][] must reproduce qs (the |0...0> -> qs
   map). Guards the multiplexer-dagger angle negation: a state with any nonzero
   RY/RZ angle is wrong if the dagger is not applied. Exact-equality round-trips
   first (including global phase), then fidelity for numeric / random states. *)

(* exact-equality round-trips: Norm of the state-vector difference is exactly 0 *)
VerificationTest[
    Chop @ Norm[QuantumCircuitOperator["QuantumState"[QuantumState["1"]]][]["StateVector"] - QuantumState["1"]["StateVector"]],
    0,
    TestID -> "StatePreparation-roundtrip-ket1"
]

VerificationTest[
    Chop @ Norm[QuantumCircuitOperator["QuantumState"[QuantumState["010"]]][]["StateVector"] - QuantumState["010"]["StateVector"]],
    0,
    TestID -> "StatePreparation-roundtrip-ket010"
]

VerificationTest[
    Chop @ Norm[QuantumCircuitOperator["QuantumState"[QuantumState["GHZ"[3]]]][]["StateVector"] - QuantumState["GHZ"[3]]["StateVector"]],
    0,
    TestID -> "StatePreparation-roundtrip-GHZ3"
]

(* The multiplexer's RY factors carry off-diagonal entries in radical spellings
   that are equal and opposite without being syntactically so,
   (-1 + Sqrt[2])/Sqrt[6] against -(1/Sqrt[3]) + 1/Sqrt[6], so Plus need not
   collapse the residual to literal zeros. RootReduce decides zero for
   algebraic numbers in any spelling, keeping the assertion exact. *)
VerificationTest[
    RootReduce[
        Normal[QuantumCircuitOperator["QuantumState"[QuantumState["W"[3]]]][]["StateVector"]] -
        Normal[QuantumState["W"[3]]["StateVector"]]
    ],
    ConstantArray[0, 8],
    TestID -> "StatePreparation-roundtrip-W3"
]

(* global phase is preserved, not just the ray *)
VerificationTest[
    With[{qs = Exp[I 6/5] QuantumState["+"]},
        Chop @ Norm[N @ QuantumCircuitOperator["QuantumState"[qs]][]["StateVector"] - N @ qs["StateVector"]]
    ],
    0,
    TestID -> "StatePreparation-roundtrip-global-phase"
]

(* fidelity round-trips for numeric / random states across dimensions *)
VerificationTest[
    Block[{qs = QuantumState[Normalize[{1, 2 I, -3, 0, 0.5, -1.5 I, 2, 1 + I}]]},
        Chop[1 - QuantumDistance[QuantumCircuitOperator["QuantumState"[qs]][], qs, "Fidelity"]]
    ],
    1,
    SameTest -> (Abs[#1 - #2] < 10^-8 &),
    TestID -> "StatePreparation-roundtrip-explicit-vector"
]

VerificationTest[
    Table[
        With[{qs = (SeedRandom[n]; QuantumState["RandomPure"[n]])},
            Chop[1 - QuantumDistance[QuantumCircuitOperator["QuantumState"[qs]][], qs, "Fidelity"]]
        ],
        {n, 1, 5}
    ],
    {1, 1, 1, 1, 1},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-8 &),
    TestID -> "StatePreparation-roundtrip-random-1to5"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - StatePreparation block-diagonal (heterogeneous qudits)"]

(* The block-diagonal algorithm (Method -> "BlockDiagonal") prepares an arbitrary pure
   state on a register whose qudits may have different dimensions. Workflow under test:
   generate a random state vector for a dimension profile, build the circuit, run qc[]
   (no input -> |0...0>), and compare with the original vector (norm, exact amplitudes,
   fidelity). prepCirc forces "BlockDiagonal" so every profile, including all-qubit ones,
   exercises this algorithm rather than the Automatic multiplexer route. *)

heteroDims = {{2, 3, 2}, {4, 2, 3}, {3, 3, 3}, {5, 3}, {2, 2, 2, 2}, {2, 5}, {7}};

svGen[dims_, seed_] := (SeedRandom[seed]; Normalize[RandomComplex[{-1 - I, 1 + I}, Times @@ dims]]);

prepCirc[dims_, seed_] := QuantumCircuitOperator["StatePreparation"[QuantumState[svGen[dims, seed], QuantumBasis[dims]], Method -> "BlockDiagonal"]];

(* qc[] preserves the norm *)
VerificationTest[
    Table[Chop[Norm[prepCirc[d, 11][]["StateVector"]] - 1], {d, heteroDims}],
    ConstantArray[0, Length[heteroDims]],
    SameTest -> (Max[Abs[#1 - #2]] < 10^-8 &),
    TestID -> "StatePreparation-blockdiag-norm"
]

(* qc[] reproduces the original amplitude vector exactly *)
VerificationTest[
    Table[Chop[Norm[prepCirc[d, 11][]["StateVector"] - svGen[d, 11]]], {d, heteroDims}],
    ConstantArray[0, Length[heteroDims]],
    SameTest -> (Max[Abs[#1 - #2]] < 10^-8 &),
    TestID -> "StatePreparation-blockdiag-vector-roundtrip"
]

(* fidelity with the target is 1 (QuantumDistance "Fidelity" returns a distance, 0 when identical) *)
VerificationTest[
    Table[Chop[1 - QuantumDistance[prepCirc[d, 11][], QuantumState[svGen[d, 11], QuantumBasis[d]], "Fidelity"]], {d, heteroDims}],
    ConstantArray[1, Length[heteroDims]],
    SameTest -> (Max[Abs[#1 - #2]] < 10^-8 &),
    TestID -> "StatePreparation-blockdiag-fidelity"
]

(* the prepared state keeps the requested per-qudit dimensions *)
VerificationTest[
    Table[prepCirc[d, 11][]["Dimensions"], {d, heteroDims}],
    heteroDims,
    TestID -> "StatePreparation-blockdiag-dims-preserved"
]

(* the compiled circuit operator is unitary *)
VerificationTest[
    Table[(QuantumOperator @ prepCirc[d, 11])["UnitaryQ"], {d, heteroDims}],
    ConstantArray[True, Length[heteroDims]],
    TestID -> "StatePreparation-blockdiag-unitary"
]

(* one block-diagonal gate per qudit (count the flattened operators) *)
VerificationTest[
    Table[Length[prepCirc[d, 11]["Flatten"]["Operators"]], {d, heteroDims}],
    Length /@ heteroDims,
    TestID -> "StatePreparation-blockdiag-gate-count"
]

(* explicit |0...0> input matches the qc[] form *)
VerificationTest[
    With[{d = {2, 3, 2}},
        Chop @ Norm[
            prepCirc[d, 11][QuantumState[SparseArray[{1 -> 1}, Times @@ d], QuantumBasis[d]]]["StateVector"]
            - prepCirc[d, 11][]["StateVector"]
        ]
    ],
    0,
    SameTest -> (Abs[#1 - #2] < 10^-8 &),
    TestID -> "StatePreparation-blockdiag-explicit-input-matches"
]

(* a state given in a non-computational basis is prepared via its Computational form *)
VerificationTest[
    With[{qs = QuantumState["+", QuantumBasis["X"]]},
        QuantumCircuitOperator["StatePreparation"[qs, Method -> "BlockDiagonal"]][] == qs["Computational"]
    ],
    True,
    TestID -> "StatePreparation-blockdiag-noncomputational-basis"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - StatePreparation method routing"]

(* Automatic routes all-qubit states through the multiplexer and any qudit state through
   the block-diagonal algorithm, with no explicit Method. "QuantumState" and
   "StatePreparation" are the same entry point; "StatePrep" has been removed. *)

(* single qudit (dim != 2) round-trips under Automatic *)
VerificationTest[
    With[{qs = QuantumState[svGen[{5}, 3], QuantumBasis[{5}]]},
        Chop @ Norm[QuantumCircuitOperator["StatePreparation"[qs]][]["StateVector"] - svGen[{5}, 3]]
    ],
    0,
    SameTest -> (Abs[#1 - #2] < 10^-8 &),
    TestID -> "StatePreparation-automatic-single-qudit"
]

(* heterogeneous multi-qudit round-trips under Automatic (no Method) *)
VerificationTest[
    Table[
        With[{qs = QuantumState[svGen[d, 4], QuantumBasis[d]]},
            Chop @ Norm[QuantumCircuitOperator["StatePreparation"[qs]][]["StateVector"] - svGen[d, 4]]
        ],
        {d, {{3, 2}, {2, 3, 2}, {3, 3, 3}}}
    ],
    {0, 0, 0},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-8 &),
    TestID -> "StatePreparation-automatic-heterogeneous"
]

(* "QuantumState" and "StatePreparation" name the same entry point *)
VerificationTest[
    With[{qs = QuantumState["GHZ"[3]]},
        InputForm[QuantumCircuitOperator["QuantumState"[qs]]] === InputForm[QuantumCircuitOperator["StatePreparation"[qs]]]
    ],
    True,
    TestID -> "StatePreparation-QuantumState-alias"
]

(* Automatic on an all-qubit state uses the multiplexer: more gates than block-diagonal *)
VerificationTest[
    With[{qs = QuantumState[svGen[{2, 2, 2}, 9], QuantumBasis[{2, 2, 2}]]},
        Length[QuantumCircuitOperator["StatePreparation"[qs]]["Flatten"]["Operators"]] >
            Length[QuantumCircuitOperator["StatePreparation"[qs, Method -> "BlockDiagonal"]]["Flatten"]["Operators"]]
    ],
    True,
    TestID -> "StatePreparation-multiplexer-vs-blockdiagonal-gatecount"
]

(* "Multiplexer" forced on a qudit is qubit-only: returns a Failure with ::qubitonly *)
VerificationTest[
    FailureQ @ QuantumCircuitOperator["StatePreparation"[QuantumState[svGen[{3}, 1], QuantumBasis[{3}]], Method -> "Multiplexer"]],
    True,
    {QuantumCircuitOperator::qubitonly},
    TestID -> "StatePreparation-multiplexer-qudit-failure"
]

(* an unrecognized Method returns a Failure with ::badmethod *)
VerificationTest[
    FailureQ @ QuantumCircuitOperator["StatePreparation"[QuantumState["GHZ"[2]], Method -> "Nonsense"]],
    True,
    {QuantumCircuitOperator::badmethod},
    TestID -> "StatePreparation-badmethod-failure"
]

(* a mixed state returns a Failure and emits QuantumCircuitOperator::nonpure *)
VerificationTest[
    FailureQ @ QuantumCircuitOperator["StatePreparation"[QuantumState["RandomMixed", {2, 3}]]],
    True,
    {QuantumCircuitOperator::nonpure},
    TestID -> "StatePreparation-nonpure-failure"
]

(* the no-argument forms build a circuit (3-qubit uniform superposition) *)
VerificationTest[Head @ QuantumCircuitOperator["StatePreparation"[]], QuantumCircuitOperator, TestID -> "StatePreparation-noarg"]

VerificationTest[Head @ QuantumCircuitOperator["QuantumState"[]], QuantumCircuitOperator, TestID -> "QuantumState-noarg"]

(* "StatePrep" has been removed: it no longer matches a constructor rule *)
VerificationTest[
    FailureQ @ QuantumCircuitOperator["StatePrep"[QuantumState["GHZ"[3]]]],
    True,
    {QuantumCircuitOperator::invalidName},
    TestID -> "StatePrep-removed"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - Graph constructor"]

(* gh#2: QuantumCircuitOperator[g_Graph] used to call the now-removed
   GraphTensorNetwork and return an inert TensorNetworkQuantumCircuit[...].
   It must evaluate to a real QuantumCircuitOperator after the rename to
   ToTensorNetworkGraph. *)
VerificationTest[
    Head @ QuantumCircuitOperator[CycleGraph[4]],
    QuantumCircuitOperator,
    TestID -> "Graph-CycleGraph-head"
]

VerificationTest[
    QuantumCircuitOperator[CycleGraph[4]]["GateCount"],
    4,
    TestID -> "Graph-CycleGraph-gateCount"
]

VerificationTest[
    Head @ QuantumCircuitOperator[PathGraph[Range[3]]],
    QuantumCircuitOperator,
    TestID -> "Graph-PathGraph-head"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - contraction path"]

(* gh#4: TensorNetworkCompile now exposes the contraction-path argument
   through the "Path" option, reachable via
   Method -> {"TensorNetwork", "Path" -> spec}. Greedy and Optimal paths
   must produce results numerically equal to the Automatic default. *)
With[{
    qc = QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}, "H" -> 2}],
    psi0 = QuantumState["00"]
},
    VerificationTest[
        Chop @ Normal @ qc[psi0, Method -> {"TensorNetwork", "Path" -> "Greedy"}]["StateVector"],
        Chop @ Normal @ qc[psi0]["StateVector"],
        TestID -> "ContractionPath-Greedy-eq-default"
    ];

    VerificationTest[
        Chop @ Normal @ qc[psi0, Method -> {"TensorNetwork", "Path" -> "Optimal"}]["StateVector"],
        Chop @ Normal @ qc[psi0]["StateVector"],
        TestID -> "ContractionPath-Optimal-eq-default"
    ];

    VerificationTest[
        Head @ qc[psi0, Method -> {"TensorNetwork", "Path" -> "Greedy"}],
        QuantumState,
        TestID -> "ContractionPath-Greedy-returns-state"
    ]
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - Schrodinger method"]

(* Method -> "Schrodinger" folds gates one at a time; each per-gate apply
   re-enters quantumCircuitApply, so its options must travel inside the
   Method spec. VerificationTest fails on any emitted message, so these
   also guard against OptionValue::nodef from a stray top-level option. *)
With[{
    qc = QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}}],
    psi0 = QuantumState["Register"[2]]
},
    VerificationTest[
        Normal @ qc[psi0, Method -> "Schrodinger"]["StateVector"],
        {1/Sqrt[2], 0, 0, 1/Sqrt[2]},
        TestID -> "Schrodinger-Bell-stateVector"
    ];

    VerificationTest[
        Head @ qc[psi0, Method -> "Schrodinger"],
        QuantumState,
        TestID -> "Schrodinger-returns-state"
    ];

    VerificationTest[
        Normal @ qc[psi0, Method -> "Schrodinger"]["StateVector"],
        Normal @ qc[psi0]["StateVector"],
        TestID -> "Schrodinger-eq-TensorNetwork-default"
    ]
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - operator placement"]

(* An operator rule `op -> order` must mean the same whether written bare or
   inside the operator list. For a permutation (a swap, whose output and input
   orders differ) the two forms used to diverge: the bare rule reordered the
   circuit correctly while the list form collapsed the swap to the identity. *)

VerificationTest[
    QuantumCircuitOperator[QuantumOperator["Permutation" -> {2, 1}] -> {2, 3}] ==
        QuantumCircuitOperator[{QuantumOperator["Permutation" -> {2, 1}] -> {2, 3}}],
    True,
    TestID -> "Placement-rule-vs-list-permutation"
]

VerificationTest[
    QuantumCircuitOperator[QuantumOperator["CNOT"] -> {2, 3}] ==
        QuantumCircuitOperator[{QuantumOperator["CNOT"] -> {2, 3}}],
    True,
    TestID -> "Placement-rule-vs-list-CNOT"
]

(* The placed permutation is a genuine SWAP on the target qudits, not identity. *)
VerificationTest[
    Normal @ QuantumCircuitOperator[{QuantumOperator["Permutation" -> {2, 1}] -> {2, 3}}][
            "CircuitOperator"]["OrderedMatrixRepresentation"],
    {{1, 0, 0, 0}, {0, 0, 1, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}},
    TestID -> "Placement-permutation-is-SWAP"
]

(* Acting on |0,1,0>, a swap on qudits {2, 3} yields |0,0,1> for both forms. *)
With[{
    in = QuantumTensorProduct[QuantumState["0"], QuantumState["1"], QuantumState["0"]],
    out = QuantumTensorProduct[QuantumState["0"], QuantumState["0"], QuantumState["1"]]
},
    VerificationTest[
        QuantumCircuitOperator[QuantumOperator["Permutation" -> {2, 1}] -> {2, 3}][in] == out,
        True,
        TestID -> "Placement-swap-action-rule"
    ];
    VerificationTest[
        QuantumCircuitOperator[{QuantumOperator["Permutation" -> {2, 1}] -> {2, 3}}][in] == out,
        True,
        TestID -> "Placement-swap-action-list"
    ]
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - Exp shorthand element"]

(* Exp[I p gen] degrades to Power[E, Times[I, gen, p]] before the parser sees
   it: the string lifts to an operator, p stays a scalar coefficient, and the
   scalar-base power is the matrix exponential. *)
shorthandElement[gen_, p_] := Normal[First[QuantumCircuitOperator[{Exp[I p gen]}, "Parameters" -> {p}]["Operators"]]["Matrix"]]

(* The independent closed form follows from X^2 = 1. *)
VerificationTest[
    Simplify[shorthandElement["PauliX", \[FormalPhi]] - (Cos[\[FormalPhi]] IdentityMatrix[2] + I Sin[\[FormalPhi]] PauliMatrix[1])],
    {{0, 0}, {0, 0}},
    TestID -> "Exp-string-shorthand-element"
]

(* The series at vanishing angle recovers identity plus I phi times the
   generator: the element is regular there with the right first order. *)
VerificationTest[
    Normal[Series[Simplify[shorthandElement["PauliX", \[FormalPhi]]], {\[FormalPhi], 0, 1}]],
    IdentityMatrix[2] + I \[FormalPhi] Normal[PauliMatrix[1]],
    TestID -> "Exp-string-shorthand-generator-series"
]

(* Exact at a rational angle, and numerically matched against an independent
   truncated exponential series rather than MatrixExp itself. *)
VerificationTest[
    With[{m = Simplify[shorthandElement["PauliZ", \[FormalTheta]]]},
        {
            Simplify[(m /. \[FormalTheta] -> 7/10) - MatrixExp[(7/10) I PauliMatrix[3]]],
            Norm[(m /. \[FormalTheta] -> 0.7) - Sum[MatrixPower[0.7 I Normal[PauliMatrix[3]], k]/k!, {k, 0, 40}]] < 1*^-12
        }
    ],
    {{{0, 0}, {0, 0}}, True},
    TestID -> "Exp-string-shorthand-exact-and-reference"
]

(* The entangling generator Z ox Z: the element is the diagonal one-parameter
   group, and at phi = Pi/4 it takes the product state |++> to a maximally
   entangled state (reduced purity 1/2). *)
VerificationTest[
    With[{qc = QuantumCircuitOperator[{Exp[I \[FormalPhi] "ZZ"]}, "Parameters" -> {\[FormalPhi]}]},
        {
            Simplify[shorthandElement["ZZ", \[FormalPhi]] - DiagonalMatrix[Exp[I \[FormalPhi] {1, -1, -1, 1}]]],
            Simplify[QuantumPartialTrace[qc[<|\[FormalPhi] -> Pi/4|>][QuantumState["++"]], {2}]["Purity"]]
        }
    ],
    {ConstantArray[0, {4, 4}], 1/2},
    TestID -> "Exp-string-shorthand-entangling"
]

(* Both spellings of the operator exponential, Exp[op] and E^op, are one
   object, regular at exactly phi = 0 where an eigendecomposition closed form
   would divide by vanishing eigenvalue differences, with the right first
   order in the angle. X^2 = 1 gives the independent closed form, and the
   numeric reference is a truncated exponential series, not MatrixExp. *)
VerificationTest[
    With[{m = Normal[QuantumOperator[Exp[I \[FormalPhi] QuantumOperator["PauliX"]]]["Matrix"]]},
        {
            m === Normal[QuantumOperator[E^(I \[FormalPhi] QuantumOperator["PauliX"])]["Matrix"]],
            m /. \[FormalPhi] -> 0,
            Normal[Series[m, {\[FormalPhi], 0, 1}]],
            FullSimplify[m - (Cos[\[FormalPhi]] IdentityMatrix[2] + I Sin[\[FormalPhi]] PauliMatrix[1])],
            Norm[(m /. \[FormalPhi] -> 0.7) - Sum[MatrixPower[0.7 I PauliMatrix[1], k]/k!, {k, 0, 40}]] < 1*^-12
        }
    ],
    {True, IdentityMatrix[2], IdentityMatrix[2] + I \[FormalPhi] PauliMatrix[1], {{0, 0}, {0, 0}}, True},
    TestID -> "Exp-operator-route-regular-at-zero"
]

(* The exponential of I phi X is the one-parameter unitary group generated by
   X: unitary at real angle, multiplicative along the fixed generator, and
   factorizing over commuting single-qubit generators. *)
VerificationTest[
    With[{u = Exp[I \[FormalPhi] QuantumOperator["PauliX"]], v = Exp[I \[FormalTheta] QuantumOperator["PauliX"]]},
        {
            FullSimplify[Normal[u["Matrix"] . ConjugateTranspose[u["Matrix"]]], Assumptions -> Element[\[FormalPhi], Reals]],
            FullSimplify[Normal[u[v]["Matrix"]] - Normal[Exp[I (\[FormalPhi] + \[FormalTheta]) QuantumOperator["PauliX"]]["Matrix"]]],
            FullSimplify[
                Normal[Exp[I \[FormalT] QuantumOperator["Z" -> {1}]][Exp[I \[FormalT] QuantumOperator["Z" -> {2}]]]["Matrix"]] -
                Normal[Exp[I \[FormalT] (QuantumOperator[{"Z" -> {1}, "I" -> {2}}] + QuantumOperator[{"I" -> {1}, "Z" -> {2}}])]["Matrix"]]
            ]
        }
    ],
    {IdentityMatrix[2], {{0, 0}, {0, 0}}, ConstantArray[0, {4, 4}]},
    TestID -> "Exp-operator-route-group-law-and-unitarity"
]

(* An arbitrary qubit generator a X + b Y + c Z exponentiates to the closed
   form in r = Sqrt[a^2 + b^2 + c^2]; Cos[phi r] and Sin[phi r]/r are even in
   r, so no square-root branch enters. The exponential is unitary at real
   parameters and commutes with its own generator. *)
VerificationTest[
    With[{
        m = Normal[Exp[I \[FormalPhi] QuantumOperator[\[FormalA] PauliMatrix[1] + \[FormalB] PauliMatrix[2] + \[FormalC] PauliMatrix[3]]]["Matrix"]],
        gen = \[FormalA] PauliMatrix[1] + \[FormalB] PauliMatrix[2] + \[FormalC] PauliMatrix[3],
        r = Sqrt[\[FormalA]^2 + \[FormalB]^2 + \[FormalC]^2]
    },
        {
            FullSimplify[m - (Cos[\[FormalPhi] r] IdentityMatrix[2] + I Sin[\[FormalPhi] r]/r gen)],
            FullSimplify[m . ConjugateTranspose[m], Assumptions -> {\[FormalPhi], \[FormalA], \[FormalB], \[FormalC]} \[Element] Reals],
            FullSimplify[gen . m - m . gen]
        }
    ],
    {{{0, 0}, {0, 0}}, IdentityMatrix[2], {{0, 0}, {0, 0}}},
    TestID -> "Exp-operator-general-generator-closed-form"
]

(* A wire-permuted generator exponentiates through the sorted operator: Z on
   wire 3 with X on wire 1 lands on order {1, 3} carrying X ox Z. *)
VerificationTest[
    With[{w = Exp[I \[FormalPhi] QuantumOperator["ZX", {3, 1}]]},
        {
            w["Order"],
            FullSimplify[Normal[w["Matrix"]] - (Cos[\[FormalPhi]] IdentityMatrix[4] + I Sin[\[FormalPhi]] KroneckerProduct[PauliMatrix[1], PauliMatrix[3]])]
        }
    ],
    {{{1, 3}, {1, 3}}, ConstantArray[0, {4, 4}]},
    TestID -> "Exp-operator-wire-permuted-generator"
]

(* A defective (nilpotent) generator has no eigendecomposition, and a
   degenerate diagonalizable spectrum has vanishing eigenvalue differences;
   the exponential is exact on both, the finite polynomial in the nilpotent
   powers and E^t on the repeated eigenvalue. *)
VerificationTest[
    {
        Normal[Exp[\[FormalT] QuantumOperator[{{0, 1}, {0, 0}}]]["Matrix"]],
        Normal[Exp[\[FormalT] QuantumOperator[{{0, 1, 0}, {0, 0, 1}, {0, 0, 0}}, QuantumBasis[3]]]["Matrix"]],
        Normal[Exp[\[FormalT] QuantumOperator[DiagonalMatrix[{1, 1, 0}], QuantumBasis[3]]]["Matrix"]]
    },
    {
        {{1, \[FormalT]}, {0, 1}},
        {{1, \[FormalT], \[FormalT]^2/2}, {0, 1, \[FormalT]}, {0, 0, 1}},
        {{E^\[FormalT], 0, 0}, {0, E^\[FormalT], 0}, {0, 0, 1}}
    },
    TestID -> "Exp-operator-nilpotent-generator"
]

(* A non-square operator has no exponential; both spellings fail loudly
   through the same matrix-first Power fall-through. *)
VerificationTest[
    With[{qo = QuantumOperator[{{1, 2, 0, 0}, {0, 1, 1, 0}}]},
        With[{expForm = Exp[qo], powerForm = E^qo},
            {FailureQ[expForm], FailureQ[powerForm], expForm === powerForm}
        ]
    ],
    {True, True, True},
    {MatrixPower::matsq, MatrixPower::matsq},
    TestID -> "Exp-operator-non-square-fails-loudly"
]

(* A square operator carrying different frames on its two sides is read as the
   exponential of its stored matrix under every spelling; exp of the stored
   sigma_x gives the independent Cosh/Sinh reference. *)
VerificationTest[
    With[{qo = QuantumOperator[{{0, 1}, {1, 0}}, QuantumBasis[QuditBasis["PauliZ"], QuditBasis["PauliX"]]]},
        {
            Normal[Exp[qo]["Matrix"]] === Normal[MatrixExp[qo]["Matrix"]],
            Exp[qo] === E^qo,
            FullSimplify[Normal[Exp[qo]["Matrix"]] - {{Cosh[1], Sinh[1]}, {Sinh[1], Cosh[1]}}]
        }
    ],
    {True, True, {{0, 0}, {0, 0}}},
    TestID -> "Exp-operator-non-endomorphism-keeps-matrix-exponential"
]

(* Lie-Trotter: the step products converge to the exponential of the sum at
   first order, so raising the step count from 2 to 16 must cut the error by
   better than four. *)
VerificationTest[
    With[{
        exact = MatrixExp[-I 0.7 (PauliMatrix[1] + PauliMatrix[3])],
        trot = Normal[QuantumCircuitOperator["Trotterization"[{"X", "Z"}, 1, #, 0.7]]["QuantumOperator"]["MatrixRepresentation"]] &
    },
        Norm[trot[16] - exact] < Norm[trot[2] - exact]/4 < 1
    ],
    True,
    TestID -> "Exp-operator-trotter-first-order-convergence"
]

(* An element neither evaluation nor a shorthand pass can reduce fails loudly
   instead of hitting $RecursionLimit; the circuit wraps the inner
   InvalidArguments failure through its own Confirm layers, and the failure is
   not memoized, so the cache never swallows the message on a repeat (the
   kernel's usual three-print repeat limit still applies). *)
VerificationTest[
    FailureQ[QuantumCircuitOperator[{Power[QuantumOperator["H"], QuantumOperator["T"]]}]],
    True,
    {QuantumOperator::invalidArgs},
    TestID -> "Irreducible-element-fails"
]

VerificationTest[
    FailureQ /@ {
        QuantumCircuitOperator[{Power[QuantumOperator["S"], QuantumOperator["V"]]}],
        QuantumCircuitOperator[{Power[QuantumOperator["S"], QuantumOperator["V"]]}]
    },
    {True, True},
    {QuantumOperator::invalidArgs, QuantumOperator::invalidArgs},
    TestID -> "Irreducible-element-failure-not-memoized"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - phase estimation"]

(* T has the eigenvalue e^(2 pi i / 8) on |1>, which the circuit prepares, so three
   counting qubits read 1/8 = 0.001 in binary with certainty. The counting register sits
   on qubits m + 1 to m + 3 and the unitary after it, wherever the register starts and
   whether the unitary is an operator or a circuit. *)
VerificationTest[
    Table[
        Simplify[QuantumCircuitOperator["PhaseEstimation"[u, 3, m]][]["ProbabilitiesList"]] === UnitVector[8, 2],
        {u, {QuantumOperator["T"], QuantumCircuitOperator[{QuantumOperator["T"]}]}},
        {m, {0, 1, 2}}
    ],
    {{True, True, True}, {True, True, True}},
    TestID -> "PhaseEstimation-reads-the-phase-at-any-offset"
]

EndTestSection[]


BeginTestSection["QuantumCircuitOperator - circuits that close into a single number"]

(* One QAOA layer for MaxCut on the complete graph K_n, closed into the bra-ket
   <psi| H_C |psi>, so the contraction leaves no open index. *)
closedQAOA[n_, gm_, th_] := Block[{graph = CompleteGraph[n], hcost, layer},
    hcost = QuantumOperator[Total[With[{id = QuantumOperator[StringJoin[ConstantArray["I", n]]] / 2},
        (id - QuantumOperator["ZZ" / 2, #] &) /@ (List @@@ EdgeList[graph])]]];
    layer = QuantumCircuitOperator[{
        QuantumCircuitOperator[{StringJoin[ConstantArray["0", n]], "H" -> Range[n]}],
        QuantumCircuitOperator[("R"[gm, "ZZ"] -> # &) /@ (List @@@ EdgeList[graph])],
        QuantumCircuitOperator[{"RX"[th] -> Range[n]}]
    }];
    {layer /* hcost /* layer["Dagger"], layer, hcost}
]

(* The closed circuit returns a one-amplitude state equal to <psi| H_C |psi> taken from
   the open circuit's state vector, for symbolic and exact numeric angles. Every angle is
   real, so ComplexExpand removes the conjugates exactly before the zero test. *)
VerificationTest[
    Table[
        With[{c = closedQAOA[2, gm, th]},
            With[{scalar = c[[1]][], psi = Normal[c[[2]][]["StateVector"]], h = Normal[c[[3]]["Matrix"]]},
                {scalar["Dimension"], Simplify[ComplexExpand[scalar["Scalar"] - Conjugate[psi] . h . psi]] === 0}
            ]
        ],
        {gm, {\[FormalG], Pi / 5}}, {th, {\[FormalT], Pi / 7}}
    ],
    ConstantArray[{1, True}, {2, 2}],
    TestID -> "Closed-circuit-scalar-equals-expectation"
]

(* A closed qutrit circuit <0| X |psi> picks out the last amplitude of psi. *)
VerificationTest[
    QuantumCircuitOperator[{QuantumState[{\[FormalA], \[FormalB], \[FormalC]}, 3], QuantumOperator["X"[3]], QuantumState[{1, 0, 0}, 3]["Dagger"]}][]["Scalar"],
    \[FormalC],
    TestID -> "Closed-qutrit-circuit-scalar"
]

(* The symbolic three-qubit landscape is one formula of a few thousand leaves; wrapping it
   as a state must not inspect that formula for array structure. Generous limit: the
   contraction itself takes well under a second. *)
VerificationTest[
    TimeConstrained[closedQAOA[3, \[FormalG], \[FormalT]][[1]][]["Dimension"], 20, $Aborted],
    1,
    TestID -> "Closed-symbolic-circuit-scalar-is-fast"
]

EndTestSection[]

BeginTestSection["Schrodinger route on wires of different dimensions"]

(* The Schrodinger route applies one gate at a time. On a qubit next to a qutrit it must give
   the product of the gate matrices, here built by hand with the qubit as the first factor. *)
VerificationTest[
    With[{
        shift = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}},
        h = {{1, 1}, {1, -1}} / Sqrt[2],
        psi = Array[\[FormalA], 6]
    },
        With[{
            circuit = QuantumCircuitOperator[{"H" -> 1, QuantumOperator[shift, {2}], QuantumOperator["Controlled"[QuantumOperator[shift, {2}], {1}]]}],
            byHand = (KroneckerProduct[{{1, 0}, {0, 0}}, IdentityMatrix[3]] + KroneckerProduct[{{0, 0}, {0, 1}}, shift]) .
                KroneckerProduct[IdentityMatrix[2], shift] . KroneckerProduct[h, IdentityMatrix[3]] . psi
        },
            Simplify[Normal[circuit[QuantumState[psi, {2, 3}], Method -> "Schrodinger"]["Computational"]["StateVector"]] - byHand]
        ]
    ],
    ConstantArray[0, 6],
    TestID -> "Schrodinger-qubit-and-qutrit-matches-matrix-product"
]

(* The same with the qutrit first and a gate on each wire. *)
VerificationTest[
    With[{
        f3 = Table[Exp[2 Pi I j k / 3], {j, 0, 2}, {k, 0, 2}] / Sqrt[3],
        h = {{1, 1}, {1, -1}} / Sqrt[2],
        psi = Array[\[FormalB], 6]
    },
        Simplify[
            Normal[QuantumCircuitOperator[{QuantumOperator[f3, {1}], "H" -> 2}][QuantumState[psi, {3, 2}], Method -> "Schrodinger"]["Computational"]["StateVector"]] -
                KroneckerProduct[f3, h] . psi
        ]
    ],
    ConstantArray[0, 6],
    TestID -> "Schrodinger-qutrit-and-qubit-matches-matrix-product"
]

(* A gate written in another basis is the same physical gate: the Z written in the X basis
   still acts as Z, and the qutrit shift written in the Fourier basis still acts as the shift.
   Next to a gate in the computational basis the route has to convert between the two bases. *)
VerificationTest[
    With[{
        shift = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}},
        h = {{1, 1}, {1, -1}} / Sqrt[2],
        psi = Array[\[FormalC], 6]
    },
        Simplify[
            Normal[QuantumCircuitOperator[{
                "H" -> 1,
                QuantumOperator[QuantumOperator[QuantumOperator["Z"], QuantumBasis["X"]], {1}],
                QuantumOperator[shift, {2}]
            }][QuantumState[psi, {2, 3}], Method -> "Schrodinger"]["Computational"]["StateVector"]] -
                KroneckerProduct[DiagonalMatrix[{1, -1}] . h, shift] . psi
        ]
    ],
    ConstantArray[0, 6],
    TestID -> "Schrodinger-X-basis-gate-next-to-qutrit"
]

VerificationTest[
    With[{
        shift = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}},
        h = {{1, 1}, {1, -1}} / Sqrt[2],
        f3 = Table[Exp[2 Pi I j k / 3], {j, 0, 2}, {k, 0, 2}] / Sqrt[3],
        psi = Array[\[FormalD], 6]
    },
        Simplify[
            Normal[QuantumCircuitOperator[{
                "H" -> 1,
                QuantumOperator[QuantumOperator[QuantumOperator[shift, {1}], QuantumBasis[QuditBasis[Transpose[f3]]]], {2}],
                QuantumOperator["Controlled"[QuantumOperator[shift, {2}], {1}]]
            }][QuantumState[psi, {2, 3}], Method -> "Schrodinger"]["Computational"]["StateVector"]] -
                (KroneckerProduct[{{1, 0}, {0, 0}}, IdentityMatrix[3]] + KroneckerProduct[{{0, 0}, {0, 1}}, shift]) . KroneckerProduct[h, shift] . psi
        ]
    ],
    ConstantArray[0, 6],
    TestID -> "Schrodinger-Fourier-basis-qutrit-gate"
]

(* Qubits only. The Bell state has YY = -1; RY on wire 2 commutes with Y and Z on wire 1
   anticommutes with it, so after both the two Y outcomes always agree, with probability 1/2
   each, for every angle. *)
VerificationTest[
    Simplify[
        QuantumCircuitOperator[{
            "H" -> 1, "CNOT" -> {1, 2}, "RY"[\[FormalTheta]] -> 2, "Z" -> 1,
            QuantumMeasurementOperator["Y", {1}], QuantumMeasurementOperator["Y", {2}]
        }][QuantumState["00"], Method -> "Schrodinger"]["ProbabilitiesList"],
        \[FormalTheta] \[Element] Reals
    ],
    {1/2, 0, 0, 1/2},
    TestID -> "Schrodinger-Y-measurements-on-entangled-qubits"
]

(* The Z written in a basis rotated by a symbolic angle is still Z. Whether that basis equals
   the computational one cannot be decided for a symbolic angle, so the route must convert. *)
VerificationTest[
    With[{
        shift = {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}},
        h = {{1, 1}, {1, -1}} / Sqrt[2],
        rotated = QuditBasis[<|"a" -> {Cos[\[FormalT]], Sin[\[FormalT]]}, "b" -> {-Sin[\[FormalT]], Cos[\[FormalT]]}|>],
        psi = Array[\[FormalE], 6]
    },
        Simplify[
            Normal[QuantumCircuitOperator[{
                "H" -> 1,
                QuantumOperator[QuantumOperator[QuantumOperator["Z"], QuantumBasis[rotated]], {1}],
                QuantumOperator[shift, {2}]
            }][QuantumState[psi, {2, 3}], Method -> "Schrodinger"]["Computational"]["StateVector"]] -
                KroneckerProduct[DiagonalMatrix[{1, -1}] . h, shift] . psi,
            \[FormalT] \[Element] Reals
        ]
    ],
    ConstantArray[0, 6],
    TestID -> "Schrodinger-symbolic-basis-gate-next-to-qutrit"
]

EndTestSection[]
