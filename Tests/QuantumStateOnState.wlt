BeginTestSection["QuantumState - a state applied to a state"]

With[{x = QuantumState[{a, b}], y = QuantumState[{c, d, e}], z = QuantumState[{f, g}], cnot = QuantumOperator["CNOT"]["State"], bell = QuantumState["PhiPlus"]},

    (* the qudits come in the order the brackets are written, qutrit and qubit alike *)
    VerificationTest[
        {x[y]["OutputDimensions"], Normal[x[y]["StateVector"]]},
        {{2, 3}, {a c, a d, a e, b c, b d, b e}},
        TestID -> "ket-on-ket-is-tensor-product"
    ];

    (* the same product as the operator that prepares x, applied to y *)
    VerificationTest[
        Normal[x[y]["StateVector"]],
        Normal[QuantumOperator[x][y]["StateVector"]],
        TestID -> "ket-on-ket-agrees-with-operator-on-ket"
    ];

    VerificationTest[
        Normal[#["StateVector"]] & /@ {x[y[z]], x[y][z]},
        ConstantArray[Flatten[KroneckerProduct[{a, b}, {c, d, e}, {f, g}]], 2],
        TestID -> "ket-on-ket-is-associative"
    ];

    (* filling the inputs of CNOT one at a time or both at once is the same *)
    VerificationTest[
        Normal[#["StateVector"]] & /@ {cnot[x][z], cnot[x[z]]},
        {{a f, a g, b g, b f}, {a f, a g, b g, b f}},
        TestID -> "ket-on-ket-associative-with-a-gate"
    ];

    (* an entangled state keeps its qudits together *)
    VerificationTest[
        Normal[#["StateVector"]] & /@ {x[bell], bell[x]},
        {{a, 0, 0, a, b, 0, 0, b}, {a, b, 0, 0, 0, 0, a, b}} / Sqrt[2],
        TestID -> "ket-on-entangled-state"
    ]
]

VerificationTest[
    With[{r = QuantumState[{{p, 0}, {0, 1 - p}}][QuantumState["+"]]}, {r["OutputDimensions"], Simplify[Normal[r["DensityMatrix"]]]}],
    {{2, 2}, KroneckerProduct[{{p, 0}, {0, 1 - p}}, ConstantArray[1/2, {2, 2}]]},
    SameTest -> (#1[[1]] === #2[[1]] && Simplify[Flatten[#1[[2]] - #2[[2]]]] === ConstantArray[0, 16] &),
    TestID -> "mixed-state-on-ket"
]

(* every way of bracketing a chain of states, of any length and dimensions, gives the Kronecker
   product of their amplitudes in the order written *)
bracketings[{s_}] := {s}
bracketings[l_List] := Catenate @ Table[
    Catenate @ Outer[#1[#2] &, bracketings[l[[;; k]]], bracketings[l[[k + 1 ;;]]], 1],
    {k, Length[l] - 1}
]

VerificationTest[
    Table[
        With[{vectors = MapIndexed[Array[Subscript[v, First[#2]], #1] &, dims]},
            AllTrue[
                bracketings[MapThread[QuantumState, {vectors, dims}]],
                #["OutputDimensions"] === dims && Normal[#["StateVector"]] === Flatten[KroneckerProduct @@ vectors] &
            ]
        ],
        {dims, {{2, 2, 2, 2}, {2, 3, 2, 4}, {7, 2, 5}, {2, 2, 2, 2, 2}, {11, 13}}}
    ],
    ConstantArray[True, 5],
    TestID -> "chains-of-kets-any-bracketing-and-dimensions"
]

VerificationTest[
    With[{matrices = {{{2, 1}, {1, 1}} / 3, DiagonalMatrix[{1, 2, 3}] / 6, {{1, I}, {-I, 1}} / 2, DiagonalMatrix[{1, 1, 1, 1, 2}] / 6}},
        AllTrue[
            bracketings[QuantumState[#, Length[#]] & /@ matrices],
            #["OutputDimensions"] === {2, 3, 2, 5} && Normal[#["DensityMatrix"]] === Normal[KroneckerProduct @@ matrices] &
        ]
    ],
    True,
    TestID -> "chain-of-mixed-states-any-bracketing"
]

(* a ket applied to a gate leaves the gate's output in place, so a ket, a gate and a ket give the
   same state however they are bracketed *)
VerificationTest[
    With[{x = QuantumState[{a, b}], h = QuantumOperator["H"]["State"], z = QuantumState[{c, d}]},
        {x[h]["OutputDimensions"], x[h]["InputDimensions"], Simplify[Normal[#["StateVector"]] & /@ {x[h][z], x[h[z]]}]}
    ],
    {{2, 2}, {2}, Simplify @ ConstantArray[Flatten[KroneckerProduct[{a, b}, {c + d, c - d}]] / Sqrt[2], 2]},
    TestID -> "ket-on-gate-is-associative"
]

(* the inputs of CNOT filled one at a time, the first by a density matrix p |0><0| + (1 - p) |1><1| *)
VerificationTest[
    With[{rho = QuantumState[{{p, 0}, {0, 1 - p}}], z = QuantumState[{1, 2}], cnot = QuantumOperator["CNOT"]["State"]},
        Simplify[Normal[#["DensityMatrix"]]] & /@ {cnot[rho][z], cnot[rho[z]]}
    ],
    ConstantArray[{{p, 2 p, 0, 0}, {2 p, 4 p, 0, 0}, {0, 0, 4 (1 - p), 2 (1 - p)}, {0, 0, 2 (1 - p), 1 - p}}, 2],
    SameTest -> (Simplify[Flatten[#1 - #2]] === ConstantArray[0, 32] &),
    TestID -> "density-matrix-in-first-input-of-cnot"
]

(* A[B] = (A (x) I) . (B (x) I) for A and B with up to two output and two input qudits each,
   as vectors and as density matrices, against products of plain matrices. The identities act
   on the outputs of B that A leaves alone and on the inputs of A that B leaves open. *)
compositionCase[{outA_, inA_, outB_, inB_}] := Block[{k = Min[Length[inA], Length[outB]], A, B, state, expected, a, b},
    {A, B} = MapThread[
        RandomInteger[{-3, 3}, {Times @@ #1, Times @@ #2}] + I RandomInteger[{-3, 3}, {Times @@ #1, Times @@ #2}] &,
        {{outA, outB}, {inA, inB}}
    ];
    expected = Flatten[
        KroneckerProduct[A, IdentityMatrix[Times @@ Drop[outB, k]]] . KroneckerProduct[B, IdentityMatrix[Times @@ Drop[inA, k]]]
    ];
    state[m_, out_, in_] := QuantumState[Flatten[m], QuantumBasis[out, in]];
    a = state[A, outA, inA]; b = state[B, outB, inB];
    AllTrue[
        {a[b], a["MatrixState"][b], a[b["MatrixState"]], a["MatrixState"][b["MatrixState"]]},
        {#["OutputDimensions"], #["InputDimensions"]} === {Join[outA, Drop[outB, k]], Join[inB, Drop[inA, k]]} &&
            Normal[#["DensityMatrix"]] === KroneckerProduct[expected, Conjugate[expected]] &
    ]
]

VerificationTest[
    BlockRandom[
        Select[Tuples[{{{}, {3}, {3, 2}}, {{}, {2}, {2, 3}}, {{}, {2}, {2, 3}}, {{}, {2}, {2, 2}}}], ! compositionCase[#] &],
        RandomSeeding -> 11
    ],
    {},
    TestID -> "composition-of-every-shape-against-matrix-products"
]

(* the same with three qudits on a side, where the qudits left alone cannot all sit beside the
   contracted ones: a map with more outputs than inputs on a state with fewer outputs, and a map
   on one with more inputs than outputs *)
VerificationTest[
    BlockRandom[
        Select[Map[ConstantArray[2, #] &, {{3, 2, 1, 0}, {3, 2, 1, 1}, {0, 1, 2, 3}, {1, 1, 2, 3}}, {2}], ! compositionCase[#] &],
        RandomSeeding -> 12
    ],
    {},
    TestID -> "composition-with-three-qudits-on-a-side"
]

(* the picture is a label on the same amplitudes, so it does not change which qudits are
   contracted: a two-output map on a two-qudit state, and a one-output on a two-input map *)
VerificationTest[
    With[{
        copy = {{1, 0, 0, 0, 0, 0, 0, 1}, QuantumBasis[{2, 2}, {2}]}, ket = {{1, 2, 3, 4}, QuantumBasis[{2, 2}]},
        a = {{1, 2, 3, 4, 5, 6, 7, 8}, QuantumBasis[{2}, {2, 2}]}, b = {{1, 0, 2, 1, 3, 1, 0, 1}, QuantumBasis[{2}, {2, 2}]}
    },
        Table[
            With[{amplitudes = Normal[QuantumState[#1, #2, "Picture" -> p][QuantumState[#3, #4, "Picture" -> p]]["DensityMatrix"]] &},
                {amplitudes @@ Join[copy, ket], amplitudes @@ Join[a, b]}
            ],
            {p, {"Schrodinger", "Heisenberg"}}
        ] // Apply[SameQ]
    ],
    True,
    TestID -> "composition-does-not-depend-on-picture"
]

(* in phase space, composing the Wigner transforms gives the Wigner transform of the composition *)
VerificationTest[
    With[{copy = QuantumState[{1, 0, 0, 0, 0, 0, 0, 1}, QuantumBasis[{2, 2}, {2}]], ket = QuantumState[{1, 2, 3, 4}, QuantumBasis[{2, 2}]]},
        Max[Abs[N[Normal[QuantumWignerTransform[copy][QuantumWignerTransform[ket]]["Computational"]["DensityMatrix"]] -
            Normal[QuantumWignerTransform[copy[ket]]["Computational"]["DensityMatrix"]]]]] < 10 ^ -8
    ],
    True,
    TestID -> "composition-in-phase-space-with-an-extra-output"
]

(* the Wigner basis is not orthonormal; there too a chain of vectors and density matrices gives the
   Wigner transform of the composition, however it is bracketed. The gate applies the identity or X
   with equal probability. *)
VerificationTest[
    With[{
        w = QuantumWignerTransform, k = QuantumState[{3, 4 I} / 5], h = QuantumOperator["H"]["State"],
        flip = QuantumState[{{1, 0, 0, 1}, {0, 1, 1, 0}, {0, 1, 1, 0}, {1, 0, 0, 1}} / 2, QuantumBasis[{2}, {2}]],
        distance = Max[Abs[N[Normal[#1["Computational"]["DensityMatrix"]] - Normal[#2["Computational"]["DensityMatrix"]]]]] &
    },
        Max[
            distance[#, w[k[h[k]]]] & /@ {w[k][w[h][w[k]]], w[k][w[h]][w[k]]},
            distance[#, w[flip[k[k]]]] & /@ {w[flip][w[k][w[k]]], w[flip][w[k]][w[k]]}
        ] < 10 ^ -8
    ],
    True,
    TestID -> "wigner-transforms-of-vectors-and-density-matrices"
]

(* QuantumTensorProduct of a state vector and a density matrix, in either order, in a basis that is
   not orthonormal: the Wigner transform of a product state, and a ket with components in {1, 0} and
   {1, 2 I} *)
VerificationTest[
    With[{
        w = QuantumWignerTransform, k = QuantumState[{3, 4 I} / 5], rho = QuantumState[{{3/4, I/4}, {-I/4, 1/4}}],
        skew = QuantumState[{a, b}, QuantumBasis[QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 2 I}|>]]],
        matrix = Normal[#["Computational"]["DensityMatrix"]] &
    },
        {
            Max[Abs[N[matrix[QuantumTensorProduct[w[k], w[rho]]] - matrix[w[QuantumTensorProduct[k, rho]]]]]] < 10 ^ -8,
            Max[Abs[N[matrix[QuantumTensorProduct[w[rho], w[k]]] - matrix[w[QuantumTensorProduct[rho, k]]]]]] < 10 ^ -8,
            Simplify[matrix[QuantumTensorProduct[skew, rho]] -
                KroneckerProduct[Outer[Times, {a + b, 2 I b}, Conjugate[{a + b, 2 I b}]], matrix[rho]], Element[a | b, Reals]]
        }
    ],
    {True, True, ConstantArray[0, {4, 4}]},
    TestID -> "tensor-product-of-vector-and-density-matrix-in-a-basis-not-orthonormal"
]

(* the picture the two states share and both labels in the order of application, also when the
   qudit counts differ and the smaller state is extended by an identity *)
VerificationTest[
    With[{
        copy = QuantumState[{1, 0, 0, 0, 0, 0, 0, 1}, QuantumBasis[{2, 2}, {2}, "Label" -> "copy"]],
        pair = QuantumState[{1, 2, 3, 4}, QuantumBasis[{2, 2}, "Label" -> "pair"]]
    },
        Table[
            With[{r = QuantumState[copy, "Picture" -> p][QuantumState[pair, "Picture" -> p]]}, {r["Picture"], r["Label"]}],
            {p, {"Schrodinger", "Heisenberg", "PhaseSpace"}}
        ]
    ],
    {#, "copy" @* "pair"} & /@ {"Schrodinger", "Heisenberg", "PhaseSpace"},
    TestID -> "picture-and-label-with-unequal-qudit-counts"
]

(* the input basis of a composition is the same for vectors and for density matrices *)
VerificationTest[
    With[{
        a = QuantumState[Range[8], QuantumBasis[QuditBasis[{2}], QuditBasis[{2, 2}]["Dual"]]],
        b = QuantumState[Range[8], QuantumBasis[QuditBasis[{2}], QuditBasis[{2, 2}]["Dual"]]]
    },
        SameQ @@ (#["Input"] & /@ {a[b], a["MatrixState"][b], a[b["MatrixState"]], a["MatrixState"][b["MatrixState"]]})
    ],
    True,
    TestID -> "input-basis-is-the-same-for-density-matrices"
]

(* the parameters of a composition are listed with those of the state applied last first, so values
   given by position reach the state they belong to *)
VerificationTest[
    With[{a = QuantumState[{Cos[u], Sin[u]}, "Parameters" -> u], b = QuantumState[{Cos[v], Sin[v]}, "Parameters" -> v]},
        {#["Parameters"], Simplify[Normal[#[s, t]["StateVector"]]]} & /@ {a[b], a[b["Dagger"]]}
    ],
    With[{product = Simplify @ Flatten[KroneckerProduct[{Cos[s], Sin[s]}, {Cos[t], Sin[t]}]]}, {{{u, v}, product}, {{u, v}, product}}],
    SameTest -> (#1[[All, 1]] === #2[[All, 1]] && And @@ Thread[Simplify[Flatten[#1[[All, 2]] - #2[[All, 2]]], Element[s | t, Reals]] == 0] &),
    TestID -> "parameters-by-position"
]

(* composing states of eight qubits in the Y basis takes a fraction of a second; the limit stops a
   route that inverts the full change of basis exactly *)
VerificationTest[
    TimeConstrained[
        With[{k = QuantumState[Range[2 ^ 8], QuantumBasis["Y", 8]]},
            Max[Abs[N[Normal[k[k["Dagger"]]["StateMatrix"]] - KroneckerProduct[Range[2 ^ 8], Range[2 ^ 8]]]]] < 10 ^ -8
        ],
        20
    ],
    True,
    TestID -> "ket-on-bra-in-a-named-basis"
]

(* density matrices in phase space whose contracted qudits carry different bases *)
VerificationTest[
    With[{
        a = QuantumState[{1, 2, 3, 4}, QuantumBasis["Output" -> QuditBasis[2], "Input" -> QuditBasis["X"]["Dual"], "Picture" -> "PhaseSpace"]],
        b = QuantumState[{1, 2, 3, 4}, QuantumBasis[{2, 2}, "Picture" -> "PhaseSpace"]]
    },
        With[{expected = Normal[a["Computational"]["StateMatrix"]] . {{1, 2}, {3, 4}}},
            {#["OutputDimensions"], Max[Abs[N[Normal[#["Computational"]["DensityMatrix"]] - KroneckerProduct[Flatten[expected], Flatten[expected]]]]] < 10 ^ -8} & @
                a["MatrixState"][b["MatrixState"]]
        ]
    ],
    {{2, 2}, True},
    TestID -> "phase-space-density-matrices-with-different-bases"
]

(* a zero-dimensional state gives a zero-dimensional product, for vectors and density matrices *)
VerificationTest[
    With[{rho = QuantumState[{{3/4, I/4}, {-I/4, 1/4}}], empty = QuantumState[{}, QuantumBasis[0]]},
        #["Dimension"] & /@ {rho[empty], empty[rho], QuantumState["0"][empty]}
    ],
    {0, 0, 0},
    TestID -> "zero-dimensional-state"
]

(* the state an operator is stored in: for operators on the same wires in increasing order,
   composing the stored states gives the stored state of the composed operators, for gates,
   resets and noise alike *)
VerificationTest[
    With[{ops = {
        QuantumOperator["H"], QuantumOperator["RX"[3/10]]["ToMatrix"], QuantumOperator["Reset"[QuantumState["+"]], {1}],
        QuantumOperator["Channel"["AmplitudeDamping"[3/10]]]
    }},
        Select[
            Join[Tuples[ops, 2], Tuples[{QuantumOperator["CNOT"], QuantumOperator["Reset"["0"], {1, 2}]}, 2]],
            Max[Abs[N[Normal[#1["State"][#2["State"]]["DensityMatrix"]] - Normal[(#1 @ #2)["Sort"]["State"]["DensityMatrix"]]]]] > 10 ^ -10 & @@ # &
        ]
    ],
    {},
    TestID -> "stored-operator-states-compose-as-the-operators"
]

(* on a named wire in use the new state still replaces the qudit there *)
VerificationTest[
    (QuantumOperator[QuantumState["0"], {{1}, {}}] @ QuantumOperator[QuantumState["+"], {{1}, {}}])["OutputDimensions"],
    {2},
    TestID -> "preparations-on-one-wire-still-replace"
]

EndTestSection[]
