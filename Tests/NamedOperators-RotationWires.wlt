(* The rotation gates R_k(theta) = exp(-i theta/2 sigma_k) built in one step on the wire
   they are asked for, and a single-qudit gate on an integer wire n built there, as on
   {n}.

   References are independent of the route under test: MatrixExp of the Pauli matrix
   written out by hand for a qubit, and MatrixExp of the generalized Pauli matrix for a
   qutrit and a ququart.

   Regimes covered:
     general symbolic     R_X, R_Y, R_Z of a symbol theta, on wires 1 and 3
     exactly solvable     theta = Pi/7, Pi/2, 0; R_Z diagonal e^(-+i theta/2);
                          R(theta1) R(theta2) = R(theta1 + theta2)
     numerical reference  theta = 0.3 and 1.5 + 0.5 i against MatrixExp
     qudit                R_X, R_Y, R_Z of theta in dimensions 3 and 4
     wires                n and {n} agree for every single-qudit gate name; gates on
                          more than one wire keep their meaning for an integer n (the
                          first wire moved to n)
     scaling              a distinct symbolic rotation costs less than one general
                          2x2 operator *)

cm[qo_] := Normal[qo["Computational"]["Matrix"]]

zeroQ[m_] := AllTrue[Flatten[FullSimplify[m]], # === 0 &]

numZeroQ[m_] := Max[Abs[N[Flatten[m]]]] < 10^-12

$pauli = <|"RX" -> PauliMatrix[1], "RY" -> PauliMatrix[2], "RZ" -> PauliMatrix[3]|>;

$generator = <|"RX" -> "PauliX", "RY" -> "PauliY", "RZ" -> "PauliZ"|>;

KeyValueMap[
    Function[{gate, sigma},
        Scan[
            Function[angle,
                VerificationTest[
                    With[{d = cm[QuantumOperator[gate[angle], {3}]] - MatrixExp[- I angle / 2 sigma]},
                        If[MachineNumberQ[angle] || MachineNumberQ[Re[angle]], numZeroQ[d], zeroQ[d]]
                    ],
                    True,
                    TestID -> "RotationWires-" <> gate <> "-matrix-" <> ToString[angle, InputForm]
                ]
            ],
            {\[Theta], Pi / 7, Pi / 2, 0, 0.3, 1.5 + 0.5 I}
        ]
    ],
    $pauli
];

KeyValueMap[
    Function[{gate, sigma},
        VerificationTest[
            zeroQ[cm[QuantumOperator[gate[a]] @ QuantumOperator[gate[b]]] - MatrixExp[- I (a + b) / 2 sigma]],
            True,
            TestID -> "RotationWires-" <> gate <> "-group-law"
        ]
    ],
    $pauli
];

Scan[
    Function[{gd},
        (* the symbolic entries are compared at several angles: FullSimplify does not
           reduce every difference of the two closed forms to 0 in dimension 4 *)
        VerificationTest[
            With[{d = cm[QuantumOperator[gd[[1]][\[Theta], gd[[2]]], {2}]] -
                    MatrixExp[- I \[Theta] / 2 cm[QuantumOperator[$generator[gd[[1]]][gd[[2]]]]]]},
                AllTrue[{1 / 3, 7 / 5, -2, 11}, numZeroQ[d /. \[Theta] -> #] &]
            ],
            True,
            TestID -> "RotationWires-" <> gd[[1]] <> "-qudit-" <> ToString[gd[[2]]]
        ]
    ],
    Tuples[{Keys[$pauli], {3, 4}}]
];

(* a qudit rotation is stored as FullSimplify returns the operator exponential
   exp(-i theta/2 sigma_k), and is the same object whether it is built on {2}, placed on {2}
   after being built without a wire, or given as name -> 2 in a circuit. FullSimplify of the
   d = 4 R_Y has more than one form, and which it returns depends on what the kernel has
   simplified before: in a fresh kernel it is a RootSum, which re-expanding the matrix would
   change, but after the tests above it is already expanded. So these checks hold the three
   routes to one object in any kernel, and the fresh-kernel form was checked against the
   code before the rotation rules, one kernel per case. *)
Scan[
    Function[{gd},
        VerificationTest[
            With[{
                op = gd[[1]][\[Theta], gd[[2]]],
                exp = FullSimplify[QuantumOperator[Exp[- I \[Theta] / 2 QuantumOperator[$generator[gd[[1]]][gd[[2]]]]]]]
            },
                With[{qo = QuantumOperator[op, {2}]},
                    {
                        Normal[qo["State"]["StateVector"]] === Normal[exp["State"]["StateVector"]],
                        qo === QuantumOperator[QuantumOperator[op], {2}],
                        qo === QuantumCircuitOperator[{op -> 2}]["Elements"][[1]]
                    }
                ]
            ],
            {True, True, True},
            TestID -> "RotationWires-" <> gd[[1]] <> "-qudit-form-" <> ToString[gd[[2]]]
        ]
    ],
    Tuples[{Keys[$pauli], {3, 4}}]
];

VerificationTest[
    With[{qo = QuantumOperator["RZ"[\[Theta]], {3}]},
        {qo["Order"], qo["Label"], zeroQ[cm[qo] - DiagonalMatrix[{Exp[- I \[Theta] / 2], Exp[I \[Theta] / 2]}]]}
    ],
    {{{3}, {3}}, Subscript["R", "Z"][\[Theta]], True},
    TestID -> "RotationWires-RZ-order-label-diagonal"
]

(* every gate built on wire n by name is the gate built on {n} *)
Scan[
    Function[g,
        VerificationTest[
            With[{q = QuantumCircuitOperator[{g -> 3}]["Elements"][[1]], l = QuantumCircuitOperator[{g -> {3}}]["Elements"][[1]]},
                {q === l, q["Order"]}
            ],
            {True, {{3}, {3}}},
            TestID -> "RotationWires-integer-wire-" <> ToString[g, InputForm]
        ]
    ],
    {"X", "Y", "Z", "H", "S", "T", "P"[\[Phi]], "PhaseShift"[2], "RX"[\[Theta]], "RY"[0.3], "RZ"[Pi / 5],
        "RX"[\[Theta], 3], "X"[3], "H"[3], "P"[\[Phi], 3], "XRotation"[\[Theta]], "ZRotation"[\[Theta]]}
]

VerificationTest[
    {
        QuantumCircuitOperator[{"SWAP" -> 3}]["Elements"][[1]]["Order"],
        QuantumCircuitOperator[{"CNOT" -> 3}]["Elements"][[1]]["Order"],
        Head[FromOperatorShorthand["RandomHermitian" -> 3]]
    },
    {{{3, 2}, {3, 2}}, {{3, 2}, {3, 2}}, QuantumMeasurementOperator},
    TestID -> "RotationWires-integer-wire-multi-qudit-meaning"
]

(* A distinct symbolic rotation is one 2x2 matrix placed on one wire, so it costs less than
   a general 2x2 operator built through the generic constructor. Built through the operator
   exponential and moved to its wire it cost about twice as much. *)
VerificationTest[
    With[{k = 300},
        With[
            {
                general = Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[Table[QuantumOperator[{{Cos[Unique[]], 0}, {0, 1}}], k]], 3],
                rotation = Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[QuantumCircuitOperator[Table["RX"[Unique[]] -> Mod[j, 10] + 1, {j, k}]]], 3]
            },
            rotation / general < 1
        ]
    ],
    True,
    TestID -> "RotationWires-distinct-rotation-cost"
]


(* A named two-qubit rotation is exp(-i theta/2 P) for its Pauli string P, on any two wires
   in either order: the first letter acts on the first wire given. On sorted wires {3, 5},
   "XY" on {5, 3} is Y on wire 3 and X on wire 5. *)
VerificationTest[
    Table[
        Simplify[ExpToTrig[
            Normal[QuantumOperator["R"[\[Theta], p], w]["Sort"]["Matrix"]] -
                MatrixExp[- I \[Theta] / 2 KroneckerProduct @@ (PauliMatrix[<|"X" -> 1, "Y" -> 2, "Z" -> 3|>[#]] & /@ If[OrderedQ[w], #, Reverse[#]] &[Characters[p]])]
        ]] === ConstantArray[0, {4, 4}],
        {p, {"ZZ", "XY", "ZX"}}, {w, {{1, 2}, {3, 5}, {5, 3}, {2, 1}}}
    ],
    ConstantArray[True, {3, 4}],
    TestID -> "RotationWires-R-Pauli-string-is-matrix-exponential"
]

(* built on its wires with a label, it is the very object built on {1, 2} and then placed *)
VerificationTest[
    With[{g = QuantumOperator["R"[Subscript[\[Gamma], 1], "ZZ"], {1, 2}, "Label" -> "c"]},
        {
            QuantumOperator["R"[Subscript[\[Gamma], 1], "ZZ"], {4, 2}, "Label" -> "c"] === QuantumOperator[g, {4, 2}],
            QuantumOperator["R"[Subscript[\[Gamma], 1], "ZZ"], {4, 2}, "Label" -> "c"] === Block[{Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache = False}, QuantumOperator["R"[Subscript[\[Gamma], 1], "ZZ"], {4, 2}, "Label" -> "c"]],
            QuantumOperator["R"[0.4, "XY"], {3, 1}] === Block[{Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache = False}, QuantumOperator["R"[0.4, "XY"], {3, 1}]],
            QuantumOperator["R"[\[Theta], "ZZ"], {1, 2, 3}] === Block[{Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache = False}, QuantumOperator["R"[\[Theta], "ZZ"], {1, 2, 3}]],
            Block[{$Assumptions = \[Theta] \[Element] Reals}, QuantumOperator["R"[\[Theta], "ZZ"], {2, 3}]] === Block[{$Assumptions = \[Theta] \[Element] Reals, Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache = False}, QuantumOperator["R"[\[Theta], "ZZ"], {2, 3}]]
        }
    ],
    {True, True, True, True, True},
    TestID -> "RotationWires-R-placed-equals-built"
]

(* Several generators given by bare names act on successive wires, so "R"[t, "X", "Y"] is
   exp(-i t/2 X(x)Y), the same gate as "R"[t, "XY"], and unitary. All on wire 1 they multiplied
   to Y.X = -i Z and gave exp(-t/2 Z), which is not unitary. *)
VerificationTest[
    With[{u = Normal[QuantumOperator["R"[\[Theta], "X", "Y"]]["Sort"]["Matrix"]]},
        {
            Simplify[ExpToTrig[u - MatrixExp[- I \[Theta] / 2 KroneckerProduct[PauliMatrix[1], PauliMatrix[2]]]]] === ConstantArray[0, {4, 4}],
            Simplify[u . ConjugateTranspose[u] - IdentityMatrix[4], \[Theta] \[Element] Reals] === ConstantArray[0, {4, 4}],
            Normal[QuantumOperator["R"[\[Theta], "Z", "Z", "Z"]]["Sort"]["Matrix"]] === Normal[QuantumOperator["R"[\[Theta], "ZZ", "Z"]]["Sort"]["Matrix"]] === Normal[QuantumOperator["R"[\[Theta], "ZZZ"]]["Sort"]["Matrix"]],
            QuantumOperator["R"[\[Theta], "YY" -> {2, 3}, "X"]]["Order"]
        }
    ],
    {True, True, True, {{2, 3, 4}, {2, 3, 4}}},
    TestID -> "RotationWires-R-bare-names-on-successive-wires"
]

(* a name or a matrix without wires is a bare generator too: X then Z is X(x)Z, whichever way Z is given *)
VerificationTest[
    SameQ @@ (Normal[QuantumOperator["R"[\[Theta], "X", #]]["Sort"]["Matrix"]] & /@ {"Z", "Diagonal"[{1, -1}], PauliMatrix[3]}) &&
        QuantumOperator["R"[\[Theta], "X", "Diagonal"[{1, -1}]]]["Order"] === {{1, 2}, {1, 2}},
    True,
    TestID -> "RotationWires-R-bare-name-or-matrix"
]

(* a controlled name without wires is bare as well: X then controlled Z covers wires 1 to 3 *)
VerificationTest[
    QuantumOperator["R"[\[Theta], "X", "C"["Z"]]]["Order"],
    {{1, 2, 3}, {1, 2, 3}},
    TestID -> "RotationWires-R-bare-controlled-name"
]

(* a name that gives its own wires keeps them: Z controlled by wire 1 on 1 and wire 2 on 0
   stays on wires 1, 2 and 3 after a Z on wire 1, rather than moving past it *)
VerificationTest[
    QuantumOperator["R"[\[Theta], "Z", "C"["Z", {1}, {2}]]]["Order"],
    {{1, 2, 3}, {1, 2, 3}},
    TestID -> "RotationWires-R-name-with-wires-keeps-them"
]

(* Hermitian generators placed on a shared wire whose product is not Hermitian give no rotation *)
VerificationTest[
    QuantumOperator["R"[\[Theta], "X" -> 1, "Y" -> 1]],
    Failure["NonHermitianGenerator", _],
    {QuantumOperator::rgen},
    SameTest -> MatchQ,
    TestID -> "RotationWires-R-non-hermitian-generator-message"
]

(* a rotation built under assumptions is not reused without them, and a generator that draws a
   random operator is drawn anew on every build *)
VerificationTest[
    {
        Block[{$Assumptions = b > 0}, QuantumOperator["R"[t, "RZ"[Sqrt[b ^ 2]]]]];
        QuantumOperator["R"[t, "RZ"[Sqrt[b ^ 2]]]] === Block[{Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache = False}, QuantumOperator["R"[t, "RZ"[Sqrt[b ^ 2]]]]],
        SeedRandom[1]; QuantumOperator["R"[0.5, "C"["RandomUnitary"]]] =!= QuantumOperator["R"[0.5, "C"["RandomUnitary"]]]
    },
    {True, True},
    TestID -> "RotationWires-R-cache-assumptions-and-random-names"
]

(* Building the gate for every edge of a graph rebuilt the generator and its exponential each
   time, about seven times the cost of placing one built gate on the edge's wires with its label. *)
VerificationTest[
    With[{edges = Subsets[Range[8], {2}], lab = "cost"},
        QuantumOperator["R"[Subscript[\[Gamma], 7], "ZZ"], {1, 2}, "Label" -> lab];
        With[{
            named = Min @ Table[First @ AbsoluteTiming[QuantumOperator["R"[Subscript[\[Gamma], 7], "ZZ"], #, "Label" -> lab] & /@ edges], 3],
            placed = With[{g = QuantumOperator["R"[Subscript[\[Gamma], 7], "ZZ"], {1, 2}, "Label" -> lab]},
                Min @ Table[First @ AbsoluteTiming[QuantumOperator[g, #, "Label" -> lab] & /@ edges], 3]
            ]
        },
            named / placed < 2
        ]
    ],
    True,
    TestID -> "RotationWires-R-per-edge-cost"
]
