(* Density matrices held in a basis whose elements are independent but not orthonormal. The matrix a state stores there
   is W^-1.rho.W, for the matrix W whose columns are the basis elements. Gates, channels, measurements, products, traces,
   sums, powers and evolution must return the state they return in the computational basis, and their reference values are
   matrix products of the computational matrices. The adjoint and the transpose of an operator act on its stored
   components instead: the test "matrix-operator-follows-its-ket-form" compares a matrix-type operator with the ket-type
   one, and "probabilities-agree-with-ket" compares a matrix state with its ket. *)

BeginTestSection["NonOrthonormalDensityMatrix"]

(* a calculation with 50 digits does not take up what is remembered of the same one with machine numbers. This is the first
   test, before anything else is remembered, as DownValues would mix up the two only while they are few. *)
VerificationTest[
    Map[
        x |-> Tr[QuantumState[IdentityMatrix[2] / 2, QuantumBasis[{{1, 0}, {1, x}}]]["Split", 0]["Split", 1]["DensityMatrix"]],
        {0.0001, N[1 / 10000, 50]}
    ][[2]],
    1,
    SameTest -> (Abs[#1 - #2] < 10 ^ -25 &),
    TestID -> "remembered-machine-results-and-50-digits"
]

nodmSkew = QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 1}|>];
nodmComplex = QuditBasis[<|"p" -> {1, I}, "q" -> {1, 2 - I}|>];
nodmKet = QuantumState[{3, 4 I} / 5];
nodmRho = {{2, 1 - I}, {1 + I, 3}} / 5;
nodmPure = KroneckerProduct[{3, 4 I}, {3, -4 I}] / 25;
nodmPair = QuantumBasis[QuantumTensorProduct[nodmSkew, nodmComplex]];
nodmRho2 = With[{m = {{1, I, 0, 2}, {0, 1, 1, 0}, {1, 0, 2, I}, {0, 1, 0, 1}}}, # / Tr[#] &[m . ConjugateTranspose[m]]];
nodmMatrix[s_] := Simplify @ Normal[s["Computational"]["DensityMatrix"]];
nodmState[m_, b_] := QuantumState[QuantumState[m], b];
nodmH = {{1, 1}, {1, -1}} / Sqrt[2];

(* the matrix state of a ket *)

VerificationTest[
    Table[nodmMatrix[QuantumState[nodmKet, b]["MatrixState"]] === nodmPure, {b, {nodmSkew, nodmComplex, QuditBasis["X"], QuditBasis["Y"]}}],
    {True, True, True, True},
    TestID -> "ket-to-matrix-state"
]

VerificationTest[
    With[{s = QuantumState[nodmKet, nodmSkew]["MatrixState"]}, {Tr[s], Sort[s["Eigenvalues"]], s["PureStateQ"], s == nodmKet, s == nodmKet["MatrixState"]}],
    {1, {0, 1}, True, True, True},
    TestID -> "ket-to-matrix-state-properties"
]

VerificationTest[
    Normal[QuantumState[nodmKet, QuditBasis["X"]]["MatrixState"]["State"]] === Normal[QuantumState[nodmKet, QuditBasis["X"]]["DensityMatrix"]],
    True,
    TestID -> "orthonormal-basis-keeps-outer-product"
]

VerificationTest[
    With[{rot = QuditBasis[<|"u" -> {Cos[t], Sin[t]}, "v" -> {-Sin[t], Cos[t]}|>]},
        Assuming[Element[t, Reals], Normal[QuantumState[{a, b}, rot]["MatrixState"]["State"]]]
    ],
    KroneckerProduct[{a, b}, Conjugate[{a, b}]],
    TestID -> "symbolic-orthonormal-basis-keeps-outer-product"
]

(* gates, circuits, channels, measurements *)

VerificationTest[
    Table[nodmMatrix[QuantumOperator["H"][nodmState[nodmRho, b]]], {b, {nodmSkew, nodmComplex}}],
    With[{m = Simplify[nodmH . nodmRho . nodmH]}, {m, m}],
    TestID -> "gate"
]

VerificationTest[
    With[{s = nodmState[nodmRho, nodmSkew]}, nodmMatrix /@ {QuantumCircuitOperator[{"H"}][s], QuantumCircuitOperator[{"H"}][s, Method -> "Schrodinger"], QuantumOperator["H"]["ToMatrix"][s]}],
    ConstantArray[Simplify[nodmH . nodmRho . nodmH], 3],
    TestID -> "circuit-and-matrix-operator"
]

VerificationTest[
    nodmMatrix[QuantumOperator[QuantumOperator["H"], QuantumBasis[nodmComplex, nodmSkew]]["ToMatrix"][nodmState[nodmRho, nodmSkew]]],
    Simplify[nodmH . nodmRho . nodmH],
    TestID -> "matrix-operator-in-non-orthonormal-bases"
]

VerificationTest[
    nodmMatrix[QuantumChannel["AmplitudeDamping"[1/4]][nodmState[nodmRho, nodmSkew]]],
    Simplify[Total[# . nodmRho . ConjugateTranspose[#] & /@ {{{1, 0}, {0, Sqrt[3]/2}}, {{0, 1/2}, {0, 0}}}]],
    TestID -> "channel"
]

VerificationTest[
    Simplify @ Values @ QuantumMeasurementOperator["Z"][nodmState[nodmRho, nodmSkew]]["Probabilities"],
    {2, 3} / 5,
    TestID -> "measurement-probabilities"
]

(* the states after measuring one qudit: P.rho.P for the projector P of each outcome *)
VerificationTest[
    Table[
        With[{s = nodmState[nodmRho2, QuantumBasis[QuantumTensorProduct @@ b]], projector = If[target == 1, KroneckerProduct[#, IdentityMatrix[2]] &, KroneckerProduct[IdentityMatrix[2], #] &]},
            Simplify[Normal[#["Computational"]["DensityMatrix"]] & /@ QuantumMeasurementOperator["Z", {target}][s]["States"]] ===
                Simplify[With[{m = projector[DiagonalMatrix[#]]}, m . nodmRho2 . m] & /@ {{1, 0}, {0, 1}}]
        ],
        {b, {{QuditBasis[2], nodmSkew}, {nodmSkew, QuditBasis[2]}, {nodmSkew, nodmComplex}}}, {target, 2}
    ],
    ConstantArray[True, {3, 2}],
    TestID -> "post-measurement-states"
]

VerificationTest[
    nodmMatrix[QuantumOperator["CNOT"][nodmState[nodmRho2, nodmPair]]],
    With[{c = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}}}, c . nodmRho2 . c],
    TestID -> "two-qubit-gate"
]

(* products and traces *)

VerificationTest[
    With[{p = QuantumTensorProduct[QuantumState[nodmKet, nodmSkew], nodmState[nodmRho, nodmComplex]]},
        {nodmMatrix[p], nodmMatrix[QuantumOperator["H", {1}][p]], nodmMatrix[QuantumOperator["H", {2}][p]]}
    ],
    Simplify @ {KroneckerProduct[nodmPure, nodmRho], KroneckerProduct[nodmH . nodmPure . nodmH, nodmRho], KroneckerProduct[nodmPure, nodmH . nodmRho . nodmH]},
    TestID -> "tensor-product-then-gate"
]

VerificationTest[
    With[{k = QuantumState[{1, 2, 3 I, 4} / Sqrt[30]]}, nodmMatrix[QuantumPartialTrace[#, {2}]] & /@ {QuantumState[k, nodmPair], QuantumState[k, nodmPair]["MatrixState"]}],
    ConstantArray[{{5, 8 - 3 I}, {8 + 3 I, 25}} / 30, 2],
    TestID -> "partial-trace"
]

(* conversions between a density matrix and its vector *)

VerificationTest[
    With[{s = nodmState[nodmRho2, nodmPair]}, nodmMatrix /@ {s["Bend"]["Unbend"], s["Double"]["Undouble"], QuantumState[nodmState[nodmRho2, nodmPair]["Bend"], {2, 2, 2, 2}]["Unbend"]}],
    ConstantArray[nodmRho2, 3],
    TestID -> "bend-and-double-round-trips"
]

VerificationTest[
    Simplify @ Normal @ nodmState[nodmRho, nodmSkew]["Bend"]["Computational"]["StateVector"],
    Flatten[nodmRho],
    TestID -> "bend-is-the-vectorized-matrix"
]

VerificationTest[
    nodmMatrix[QuantumWeylTransform[QuantumWignerTransform[nodmState[nodmRho, nodmSkew]]]],
    nodmRho,
    TestID -> "wigner-round-trip"
]

VerificationTest[
    Simplify @ Tr[QuantumWignerTransform[nodmKet]["MatrixState"]["DensityMatrix"]],
    1,
    TestID -> "wigner-matrix-state-trace"
]

(* conjugate, transpose, sums, functions *)

VerificationTest[
    With[{s = nodmState[nodmRho2, nodmPair]}, nodmMatrix /@ {s["Conjugate"], s["Transpose", {1}], s["Transpose", {2}]}],
    With[{t = ArrayReshape[nodmRho2, {2, 2, 2, 2}]}, {Conjugate[nodmRho2], ArrayReshape[Transpose[t, 1 <-> 3], {4, 4}], ArrayReshape[Transpose[t, 2 <-> 4], {4, 4}]}],
    TestID -> "conjugate-and-partial-transpose"
]

VerificationTest[
    With[{o = QuantumOperator[QuantumOperator[{{1, 2 I}, {3, 4}}], QuantumBasis[nodmSkew, nodmComplex]]},
        Table[Simplify[Normal[f[o]["ToMatrix"]["MatrixRepresentation"]] - Normal[f[o["ToMatrix"]]["MatrixRepresentation"]]] === ConstantArray[0, {4, 4}],
            {f, {#["Dagger"] &, #["Transpose"] &, #["Conjugate"] &, #^2 &}}]
    ],
    {True, True, True, True},
    TestID -> "matrix-operator-follows-its-ket-form"
]

VerificationTest[
    With[{s = nodmState[nodmRho, nodmSkew]}, nodmMatrix /@ {s + QuantumState[nodmKet, nodmSkew], QuantumState[nodmKet, nodmSkew] + s, s ^ 2}],
    {nodmRho + nodmPure, nodmRho + nodmPure, nodmRho . nodmRho},
    TestID -> "sum-with-ket-and-square"
]

VerificationTest[
    With[{s = nodmState[nodmRho, nodmSkew]}, {s["Type"], s["MixedStateQ"], Simplify[s["Purity"]], Simplify[s["TraceNorm"]], nodmMatrix[s["Physical"]]}],
    {"Mixed", True, 17 / 25, 1, nodmRho},
    TestID -> "type-purity-trace-norm"
]

VerificationTest[
    Max[Abs[N[Normal[QuantumState[nodmKet, nodmComplex]["MatrixState"]["VectorState"]["MatrixState"]["Computational"]["DensityMatrix"]] - nodmPure]]] < 10 ^ -10,
    True,
    TestID -> "vector-state-of-pure-matrix-state"
]

VerificationTest[
    Normal[QuantumState[nodmKet, nodmSkew]["ProbabilitiesList"] - QuantumState[nodmKet, nodmSkew]["MatrixState"]["ProbabilitiesList"]] // Simplify,
    {0, 0},
    TestID -> "probabilities-agree-with-ket"
]

(* evolution *)

(* the density matrix at time 1/2 under the Hamiltonian nodmHam and the jump operator nodmJump, from the exponential of
   the Liouvillian acting on the rows of the density matrix *)
nodmHam = N[{{1, 2 - I}, {2 + I, -1}} / 2];
nodmJump = {{0, .8}, {0, 0}};
nodmDecayed = With[{id = IdentityMatrix[2], n = ConjugateTranspose[nodmJump] . nodmJump},
    ArrayReshape[
        MatrixExp[(-I (KroneckerProduct[nodmHam, id] - KroneckerProduct[id, Transpose[nodmHam]]) + KroneckerProduct[nodmJump, Conjugate[nodmJump]] -
            (KroneckerProduct[n, id] + KroneckerProduct[id, Transpose[n]]) / 2) / 2] . Flatten[N[nodmRho]],
        {2, 2}
    ]
];
nodmDistance[s_, m_] := Max[Abs[Normal[s["Computational"]["DensityMatrix"]] - m]];

VerificationTest[
    With[{h = QuantumOperator[nodmHam], l = {QuantumOperator[nodmJump]}, r = QuantumState[N[nodmRho]], skew = QuantumBasis[nodmSkew, nodmSkew]},
        nodmDistance[#, nodmDecayed] < 10 ^ -5 & /@ {
            QuantumEvolve[h, l, r, {t, 0, 1}][.5],
            QuantumEvolve[h, l, QuantumState[r, nodmSkew], {t, 0, 1}][.5],
            QuantumEvolve[QuantumOperator[h, skew], l, r, {t, 0, 1}][.5],
            QuantumEvolve[QuantumOperator[h, skew], l, None, {t, 0, 1}][.5][r]
        }
    ],
    {True, True, True, True},
    TestID -> "evolution-with-decay"
]

VerificationTest[
    With[{u = MatrixExp[-I nodmHam / 2], r = QuantumState[N[nodmRho]]},
        Table[
            With[{h = QuantumOperator[QuantumOperator[nodmHam], QuantumBasis @@ b]},
                {
                    nodmDistance[QuantumEvolve[h, QuantumState[N[nodmKet]], {t, 0, 1}][.5], u . nodmPure . ConjugateTranspose[u]] < 10 ^ -5,
                    nodmDistance[QuantumEvolve[h, r, {t, 0, 1}][.5], u . nodmRho . ConjugateTranspose[u]] < 10 ^ -5,
                    Max[Abs[Normal[QuantumEvolve[h, None, {t, 0, 1}][.5]["MatrixRepresentation"]] - u]] < 10 ^ -5
                }
            ],
            {b, {{nodmSkew, nodmComplex}, {nodmSkew, QuditBasis[2]}, {QuditBasis["X"], QuditBasis[2]}, {QuditBasis["Y"], QuditBasis["X"]}}}
        ]
    ],
    ConstantArray[True, {4, 3}],
    TestID -> "evolution-with-different-output-and-input-bases"
]

VerificationTest[
    Chop[Normal[MatrixExp[-I .3 QuantumOperator["X"], QuantumState[QuantumState[N[nodmRho]], nodmSkew]]["Computational"]["DensityMatrix"]] -
        MatrixExp[-I .3 PauliMatrix[1]] . nodmRho . MatrixExp[I .3 PauliMatrix[1]]],
    {{0, 0}, {0, 0}},
    TestID -> "matrix-exponential-on-state"
]

(* symbolic bases *)

VerificationTest[
    Table[
        nodmMatrix[QuantumOperator["H"][nodmState[nodmRho, QuditBasis[<|"u" -> {1, 0}, "v" -> {z, 1}|>]]]] /. z -> 2,
        {z, {x, x[1], g[x], Subscript[x, 1]}}
    ],
    ConstantArray[Simplify[nodmH . nodmRho . nodmH], 4],
    TestID -> "symbolic-basis-variables"
]

(* elements that are orthonormal for all real values of variables known to be real leave the ket alone, also with approximate coefficients *)
VerificationTest[
    Assuming[Element[n | t | t[1] | x, Reals], Table[
        Chop[Normal[QuantumState[{3, 4 I} / 5, QuditBasis[<|"u" -> u, "v" -> {-Last[u], First[u]}|>]]["MatrixState"]["State"]] - nodmPure],
        {u, {{1, n} / Sqrt[1 + n ^ 2], {Cos[t[1]], Sin[t[1]]}, {Sech[x], Tanh[x]}, {Cos[.31234567891 t], Sin[.31234567891 t]}, {1., x} / Sqrt[1. + x ^ 2]}}
    ]],
    ConstantArray[{{0, 0}, {0, 0}}, 5],
    TestID -> "symbolic-orthonormal-basis"
]

(* Traces before and after a value is put in: a coefficient that is small and a variable that is large, overlaps that decay
   or have a narrow support, radicals that cancel on a part of the line, a phase that becomes a decay, and the entries of a
   unit vector for 0 < p < 1 *)
nodmTraces[v_, u_ : {1, 0}] := With[{q = QuantumState[{0, 1}, QuditBasis[<|"u" -> u, "v" -> v|>]]},
    {Tr[q["MatrixState"]], Tr[QuantumTensorProduct[q, QuantumState[DiagonalMatrix[{1, 0}]]]]}
]

VerificationTest[
    Module[{f}, MapApply[
        {elements, rule} |-> Max[Abs[N[(nodmTraces @@ elements /. rule) - nodmTraces @@ (elements /. rule)]]] < 10 ^ -9 &&
            Max[Abs[N[(nodmTraces @@ elements /. rule) - Total[Abs[First[elements] /. rule] ^ 2]]]] < 10 ^ -9,
        {
            {{{1.*^-12 x, -1}}, x -> 10 ^ 12},
            {{{Exp[-x], 1}}, x -> Log[2]},
            {{{Sqrt[x - 5] Sqrt[6 - x], 1}}, x -> 11 / 2},
            {{{(Sqrt[(1 - 100 (x - 1) ^ 2) (1 - 25 (x - 1) ^ 2)] + (1 - 100 (x - 1) ^ 2) Sqrt[(1 - 25 (x - 1) ^ 2) / (1 - 100 (x - 1) ^ 2)]) / 2, 1}}, x -> 1},
            {{{0, Exp[I Sqrt[1 - x ^ 2]]}}, x -> Sqrt[2]},
            {{{-Sqrt[1 - p], Sqrt[p]}, {Sqrt[p], Sqrt[1 - p]}}, p -> 1 / 3},
            {{{-Sqrt[1 - p], Sqrt[p]}, {Sqrt[p], Sqrt[1 - p]}}, p -> 2},
            {{{-Sin[f[t]], Cos[f[t]]}, {Cos[f[t]], Sin[f[t]]}}, f[t] -> 1 / 3},
            {{{0, Exp[I (1. + 5.*^-17 I) x]}}, x -> 2 10 ^ 16}
        }
    ]],
    ConstantArray[True, 9],
    TestID -> "symbolic-basis-before-and-after-substitution"
]

(* a function can get a definition with complex values after a trace has been computed, and another one after that *)
VerificationTest[
    Module[{h},
        {
            nodmTraces[{0, Exp[I h[x]]}];
            h[y_ ? NumericQ] := I Log[2] y;
            nodmTraces[{0, Exp[I h[x]]}] /. x -> 1,
            h[y_ ? NumericQ] := y;
            nodmTraces[{0, Exp[I h[x]]}] /. x -> 1
        }
    ],
    {{1 / 4, 1 / 4}, {1, 1}},
    TestID -> "symbolic-basis-with-a-function-defined-later"
]

(* the type of numbers in a symbolic basis, and that of a symbolic matrix whose entries are roots of a cubic *)
VerificationTest[
    {
        Table[QuantumState[0.5 IdentityMatrix[2], QuditBasis[<|"u" -> {1, 0}, "v" -> {z, 1}|>]]["Type"], {z, {x, Sin[x]}}],
        TimeConstrained[
            QuantumState[{1, 2, 2} / 3, QuditBasis[AssociationThread[{"1", "2", "3"} -> (# / Sqrt[# . #] & /@ Eigenvectors[{{a, 1, 0}, {1, 2, 1}, {0, 1, 3}}])]]]["MatrixState"]["Type"],
            20
        ]
    },
    {{"Mixed", "Mixed"}, "Unknown"},
    TestID -> "type-in-a-symbolic-basis"
]

(* a resolved mixture is not pure at any separation of the elements, and a pure state with roundoff is *)
VerificationTest[
    {
        Table[
            With[{s = QuantumState[QuantumState[{{.5, .5 - q}, {.5 - q, .5}}], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, r}|>]]},
                {s["Type"], Abs[s["Entropy", 2] / QuantumState[{{.5, .5 - q}, {.5 - q, .5}}]["Entropy", 2] - 1] < 10 ^ -3}
            ],
            {r, 2 ^ -{12, 13, 14, 15}}, {q, 2 ^ -{22, 24}}
        ],
        Table[
            QuantumState[QuantumState[N[{Cos[z], Exp[I z] Sin[z]}]], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, r}|>]]["MatrixState"]["Type"],
            {r, 2 ^ -{4, 8, 12, 14}}, {z, .3, 1.4, .2}
        ]
    },
    {ConstantArray[{"Mixed", True}, {4, 2}], ConstantArray["Pure", {4, 6}]},
    TestID -> "type-of-a-weak-mixture-and-of-a-pure-state-with-roundoff"
]

(* the eigenvectors of the equations of motion of an oscillator, whose entries are not real for any real frequencies *)
VerificationTest[
    With[{b = QuditBasis[AssociationThread[{"+", "-"} -> Eigenvectors[{{0, 1}, {- w ^ 2 - k ^ 2, 0}}]]]},
        Simplify[{
            nodmMatrix[QuantumOperator["H"][nodmState[nodmRho, b]]],
            QuantumMeasurementOperator["Z"][nodmState[nodmRho, b]]["ProbabilitiesList"],
            Tr[QuantumState[nodmKet, b]["MatrixState"]]
        } /. {w -> 1, k -> 1}]
    ],
    {Simplify[nodmH . nodmRho . nodmH], {2, 3} / 5, 1},
    TestID -> "symbolic-basis-with-no-real-entries"
]

(* a rotation by an angle that grows fast with its variable, and a unit vector that Simplify does not find to be real *)
VerificationTest[
    Assuming[Element[a | b | x, Reals], {
        Normal[QuantumState[{3, 4 I} / 5, QuditBasis[<|"u" -> {Cos[a Exp[b x]], Sin[a Exp[b x]]}, "v" -> {-Sin[a Exp[b x]], Cos[a Exp[b x]]}|>]]["MatrixState"]["State"]] === nodmPure,
        With[{c = Cosh[x ^ 2] - Sinh[x ^ 2]},
            Chop[N[Normal[QuantumState[{3, 4 I} / 5, QuditBasis[<|"u" -> {c, Sqrt[1 - c ^ 2]}, "v" -> {-Sqrt[1 - c ^ 2], c}|>]]["MatrixState"]["State"]] /. x -> 2, 30] - nodmPure, 10 ^ -20]
        ]
    }],
    {True, {{0, 0}, {0, 0}}},
    TestID -> "symbolic-orthonormal-basis-with-cancelling-digits"
]

(* a machine-precision state in exact elements that are nearly parallel *)
VerificationTest[
    Max[Abs[Normal[QuantumOperator["H"][nodmState[N[nodmRho], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 10 ^ -4}|>]]]["Computational"]["DensityMatrix"]] - nodmH . nodmRho . nodmH]] < 10 ^ -7,
    True,
    TestID -> "machine-state-in-nearly-parallel-exact-elements"
]

(* the type does not depend on the size of the trace or on the angle between the elements, and a small weight counts *)
VerificationTest[
    {
        nodmState[10 ^ 40 nodmPure, QuditBasis[<|"u" -> {Sqrt[2], 2 ^ (1 / 3)}, "v" -> {Sqrt[3], 1}|>]]["Type"],
        nodmState[KroneckerProduct[#, #] & @ {Cos[1], Sin[1]}, QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 10 ^ -20}|>]]["Type"],
        nodmState[nodmPure + 10 ^ -40 IdentityMatrix[2], nodmSkew]["Type"]
    },
    {"Pure", "Pure", "Mixed"},
    TestID -> "type-of-a-large-or-ill-conditioned-exact-state"
]

(* The normalized eigenvectors of a symmetric matrix with a symbol in it. Those written with the roots of a cubic are not
   proven to be real, and keep their inner products. The symbols are known to be real. *)
VerificationTest[
    Assuming[Element[a | g, Reals], {
        With[{vectors = # / Sqrt[# . #] & /@ Eigenvectors[{{a, g, 0}, {g, 0, g}, {0, g, -a}}]},
            With[{s = QuantumState[{1, 2, 2} / 3, QuditBasis[AssociationThread[{"1", "2", "3"} -> vectors]]]["MatrixState"]}, {Normal[s["State"]], s["Type"]}]
        ],
        With[{vectors = # / Sqrt[# . #] & /@ Eigenvectors[{{a, 1, 0}, {1, 2, 1}, {0, 1, 3}}]},
            With[{s = QuantumState[{1, 2, 2} / 3, QuditBasis[AssociationThread[{"1", "2", "3"} -> vectors]]]["MatrixState"]},
                Chop[N[Normal[s["State"]] /. a -> 1 / 3, 30] - KroneckerProduct[{1, 2, 2}, {1, 2, 2}] / 9, 10 ^ -20]
            ]
        ]
    }],
    {{KroneckerProduct[{1, 2, 2}, {1, 2, 2}] / 9, "Pure"}, ConstantArray[0, {3, 3}]},
    TimeConstraint -> 20,
    TestID -> "symbolic-eigenvector-basis"
]

VerificationTest[
    QuantumState[Array[r, {4, 4}], QuantumBasis[QuantumTensorProduct[nodmSkew, nodmSkew]]]["Type"],
    "Unknown",
    TimeConstraint -> 20,
    TestID -> "type-of-a-symbolic-two-qubit-matrix"
]

(* the exact branches of a measurement in the Y basis stay short *)
VerificationTest[
    With[{states = QuantumMeasurementOperator["X", {2}][nodmState[KroneckerProduct[nodmRho, nodmRho], QuantumBasis[QuantumTensorProduct[nodmSkew, QuditBasis["Y"]]]]]["States"]},
        {Max[LeafCount[Normal[#["DensityMatrix"]]] & /@ states] < 1000, Sort[Simplify[Tr /@ nodmMatrix /@ states]]}
    ],
    {True, {3, 7} / 10},
    TimeConstraint -> 20,
    TestID -> "exact-branches-of-a-mixed-basis-stay-short"
]

(* an exact state with one qudit in the Y basis, whose entries hold products of radicals *)
VerificationTest[
    With[{b = QuantumBasis[QuantumTensorProduct[nodmComplex, QuditBasis["Y"]]]},
        {QuantumState[QuantumState[{9, 12 I, 12 I, -16} / 25, {2, 2}], b]["MatrixState"]["Type"], nodmState[KroneckerProduct[nodmRho, nodmRho], b]["Type"]}
    ],
    {"Pure", "Mixed"},
    TimeConstraint -> 20,
    TestID -> "type-of-an-exact-state-in-a-mixed-basis"
]

(* nearly parallel elements *)

VerificationTest[
    With[{b = QuditBasis[<|"u" -> {1, 0}, "v" -> {1, .01}|>], k = {.5, .5 I, -.1, .7}, r = N[nodmRho], cnot = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}}},
        With[{ket = QuantumState[QuantumState[k, {2, 2}], QuantumBasis[QuantumTensorProduct[b, b]]], one = nodmState[r, b], product = KroneckerProduct[r, r]}, {
            ket["MatrixState"]["Type"],
            nodmDistance[ket["MatrixState"], KroneckerProduct[k, Conjugate[k]]] < 10 ^ -6,
            nodmDistance[QuantumTensorProduct[one, one], product] < 10 ^ -6,
            nodmDistance[QuantumOperator["CNOT"][QuantumTensorProduct[one, one]], cnot . product . cnot] < 10 ^ -6
        }]
    ],
    {"Pure", True, True, True},
    TestID -> "two-qubits-in-a-nearly-parallel-basis"
]

VerificationTest[
    Table[
        With[{b = QuditBasis[<|"u" -> {1, 0}, "v" -> {1, v}|>]}, {
            QuantumState[nodmKet, b]["MatrixState"]["Type"],
            nodmDistance[QuantumState[nodmKet, b]["MatrixState"]["VectorState"], nodmPure] < 10 ^ -5,
            nodmState[N[nodmRho], b]["Type"],
            nodmState[{{1.001, 0}, {0, -.001}}, b]["Type"]
        }],
        {v, {1., .03, .001}}
    ],
    ConstantArray[{"Pure", True, "Mixed", "Unknown"}, 3],
    TestID -> "type-in-a-nearly-parallel-basis"
]

VerificationTest[
    QuantumWignerTransform[QuantumState[{{2, 1 - I, 0}, {1 + I, 3, I}, {0, -I, 2}} / 7, 3]]["MatrixState"]["TraceNorm"],
    23 / 49,
    TimeConstraint -> 20,
    TestID -> "trace-norm-of-an-exact-wigner-matrix-state"
]

VerificationTest[
    nodmState[{{3 / 2, 0}, {0, -1 / 2}}, nodmSkew]["TraceNorm"],
    2,
    SameTest -> Equal,
    TestID -> "trace-norm-of-a-matrix-that-is-not-positive"
]

VerificationTest[
    With[{s = nodmState[{{1.2, .3}, {.3, -.2}}, nodmSkew]}, Max[Abs[s["ProbabilitiesList"] - s["Physical"]["ProbabilitiesList"]]] < 10 ^ -10],
    True,
    TestID -> "probabilities-of-a-matrix-that-is-not-positive"
]

(* functions of a parametric matrix-type operator, also where its eigenvalues collide *)

VerificationTest[
    With[{o = QuantumOperator[QuantumOperator[{{0, a}, {b, 0}}], QuantumBasis[nodmSkew, nodmSkew], "ParameterSpec" -> {{a, 0, 1}, {b, 0, 1}}]["ToMatrix"]},
        Table[
            nodmDistance[
                Exp[o][Sequence @@ v][QuantumState[nodmRho]],
                With[{m = {{0, v[[1]]}, {v[[2]], 0}}}, ArrayReshape[MatrixExp[KroneckerProduct[m, m]] . Flatten[N[nodmRho]], {2, 2}]]
            ] < 10 ^ -10,
            {v, {{0, 0}, {.3, 0}, {.3, .2}}}
        ]
    ],
    {True, True, True},
    TestID -> "exponential-of-a-parametric-matrix-operator"
]

(* a named trace, and a state with an input qudit *)

VerificationTest[
    With[{trace = QuantumOperator["Trace"[nodmSkew]]},
        {Normal[trace["MatrixRepresentation"]], trace["State"][nodmState[nodmRho, nodmSkew]]["Scalar"], trace["State"][nodmState[nodmRho, nodmComplex]]["Scalar"]}
    ] // Simplify,
    {{{1, 0, 0, 1}}, 1, 1},
    TestID -> "named-trace"
]

(* the maximally entangled state of an output and an input qudit, for elements of the input that are skew or complex *)
VerificationTest[
    Table[
        With[{s = QuantumState[QuantumState[KroneckerProduct[#, #] & @ {1, 0, 0, 1} / 2, QuantumBasis[QuditBasis[2], QuditBasis[2]]], QuantumBasis[QuditBasis[2], b]]},
            Simplify @ {
                Tr[s["Bipartition", {1}]],
                QuantumEntanglementMonotone[s, {1}, "Negativity"],
                QuantumEntanglementMonotone[s, Automatic, "Negativity"],
                Normal[s["Projector"]["Matrix"] - s["Computational"]["Projector"]["Matrix"]] === ConstantArray[0, {4, 4}]
            }
        ],
        {b, {nodmSkew, nodmComplex, QuditBasis["Y"]}}
    ],
    ConstantArray[{1, 1 / 2, 1 / 2, True}, 3],
    TestID -> "partition-and-projector-with-an-input-qudit"
]

(* a measurement in the computational basis leaves a qudit it does not measure in its state, for a ket and a density
   matrix, in an orthonormal basis and in one that is not *)
VerificationTest[
    Table[
        With[{b = QuantumBasis[QuantumTensorProduct[QuditBasis[2], e]]}, Table[
            nodmMatrix[First[QuantumMeasurementOperator["Computational", {1}][QuantumState[s, b]]["States"]]],
            {s, {QuantumState[Flatten[KroneckerProduct[{1, 0}, {3, 4 I} / 5]]], QuantumState[KroneckerProduct[DiagonalMatrix[{1, 0}], nodmRho]]}}
        ]],
        {e, {QuditBasis["X"], nodmSkew}}
    ],
    ConstantArray[{KroneckerProduct[DiagonalMatrix[{1, 0}], nodmPure], KroneckerProduct[DiagonalMatrix[{1, 0}], nodmRho]}, 2],
    TestID -> "computational-measurement-of-one-qudit"
]

VerificationTest[
    Values @ QuantumMeasurementSimulation[#, {QuantumMeasurementOperator["Z"]}, 10] & /@ {
        nodmState[DiagonalMatrix[{1, 0}], QuditBasis[<|"u" -> {1, 1}, "v" -> {1, 0}|>]],
        QuantumState[QuantumState[{1, 0}], QuditBasis["X"]]
    },
    {{{10, 0}}, {{10, 0}}},
    TestID -> "measurement-simulation"
]

(* a gate on one qudit keeps the numbers that the state stores for the others *)
VerificationTest[
    With[{s = QuantumState[QuantumState[KroneckerProduct[DiagonalMatrix[{1, 0}], nodmRho]], QuantumBasis[QuantumTensorProduct[QuditBasis[2], nodmComplex]]]},
        With[{r = QuantumOperator["X", {1}][s]}, {
            r["Output"]["Decompose"][[2]] === nodmComplex,
            Normal[r["DensityMatrix"]][[3 ;; 4, 3 ;; 4]] === Normal[s["DensityMatrix"]][[1 ;; 2, 1 ;; 2]]
        }]
    ],
    {True, True},
    TestID -> "gate-keeps-the-other-qudits"
]

VerificationTest[
    Simplify @ Tr[nodmState[DiagonalMatrix[{1 / 2, 0}], nodmSkew]["VectorState"]["MatrixState"]],
    1 / 2,
    TestID -> "vector-state-keeps-the-trace"
]

VerificationTest[
    With[{h = QuantumOperator[QuantumOperator["X"], QuantumBasis[nodmSkew, nodmSkew]]},
        Max[Abs[N[nodmMatrix[MatrixExp[- I / 3 h, nodmState[nodmRho, nodmSkew]]] - MatrixExp[- I / 3 PauliMatrix[1]] . nodmRho . MatrixExp[I / 3 PauliMatrix[1]]]]] < 10 ^ -10
    ],
    True,
    TestID -> "matrix-exponential-of-an-operator-in-the-same-basis"
]

(* a symbolic overlap that is tiny except near one point, and an exact one of 10^-12 *)
VerificationTest[
    {
        Tr[QuantumState[{0, 1}, QuditBasis[<|"u" -> {1, 0}, "v" -> {Exp[-100 (x - 5) ^ 2], 1}|>]]["MatrixState"]] /. x -> 5,
        Tr[QuantumState[{1, 1}, QuditBasis[<|"u" -> {1, 0}, "v" -> {10 ^ -12, 1}|>]]["MatrixState"]]
    },
    {2, 1 + 1 + 2 10 ^ -12 + 10 ^ -24},
    TestID -> "small-overlaps-count"
]

(* a user function counts as a variable, whatever value it has at the time *)
VerificationTest[
    Block[{nodmGain = 0, nodmOverlap},
        nodmOverlap[t_ ? NumericQ] := nodmGain t;
        With[{trace = Tr[QuantumState[{0, 1}, QuditBasis[<|"u" -> {1, 0}, "v" -> {nodmOverlap[x], 1}|>]]["MatrixState"]] &},
            {trace[] /. x -> 1, nodmGain = 1; trace[] /. x -> 1}
        ]
    ],
    {1, 2},
    TestID -> "overlap-given-by-a-user-function"
]

(* half the identity in elements that are 10^-8 apart *)
VerificationTest[
    With[{s = QuantumState[0.5 IdentityMatrix[2], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 10 ^ -8}|>]]},
        Tr /@ {s, s["Split", 1], s["Conjugate"], QuantumEvolve[QuantumOperator["Z"], s, {t, 0, 1}][0.]}
    ],
    {1, 1, 1, 1},
    SameTest -> Equal,
    TestID -> "trace-in-almost-parallel-elements"
]

(* a small weight in elements of very different lengths *)
VerificationTest[
    With[{s = QuantumState[DiagonalMatrix[{1. - 10 ^ -7, 10. ^ -7}], QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 10 ^ -5}|>]]}, {s["Type"], s["Entropy", 2] > 10 ^ -6}],
    {"Mixed", True},
    TestID -> "type-with-a-small-weight"
]

(* a channel in a circuit, and on a state with an input qudit, leaves the qudits it does not act on as they are *)
VerificationTest[
    With[{
        rho = KroneckerProduct[nodmRho, nodmRho, nodmPure],
        kraus = KroneckerProduct[IdentityMatrix[2], #, IdentityMatrix[2]] & /@ {DiagonalMatrix[{1, Sqrt[2 / 3]}], DiagonalMatrix[{0, Sqrt[1 / 3]}]},
        channel = QuantumChannel["PhaseDamping"[1 / 3], {2}]
    },
        Table[
            Max @ Abs @ N[nodmMatrix[act[QuantumState[QuantumState[rho, QuantumBasis[b["OutputDimensions"], b["InputDimensions"]]], b]]] - Total[# . rho . ConjugateTranspose[#] & /@ kraus]] < 10 ^ -10,
            {act, {channel, QuantumCircuitOperator[{channel}], QuantumCircuitOperator[{QuantumOperator["X", {2}], QuantumOperator["X", {2}], channel}]}},
            {b, {QuantumBasis[QuantumTensorProduct[nodmSkew, nodmComplex, QuditBasis["Y"]]], QuantumBasis[QuantumTensorProduct[nodmSkew, nodmComplex], nodmSkew]}}
        ]
    ],
    ConstantArray[True, {3, 2}],
    TestID -> "channel-next-to-other-qudits"
]

VerificationTest[
    With[{rho = KroneckerProduct[DiagonalMatrix[{1, 0}], DiagonalMatrix[{0, 1}]]},
        With[{q = QuantumMeasurementOperator["Computational", {1}][QuantumState[rho, QuantumBasis[QuditBasis[2], QuditBasis[2]]]]},
            {q["ProbabilitiesList"], Tr /@ q["States"]}
        ]
    ],
    {{0, 1, 0, 0}, {0, 1, 0, 0}},
    TestID -> "computational-measurement-of-a-matrix-state-with-an-input"
]

(* the transpose on the first qudit of |0>|1>, held as a ket and as a density matrix *)
VerificationTest[
    With[{s = nodmState[{0, 1, 0, 0}, QuantumTensorProduct[QuditBasis[2], nodmSkew]]},
        nodmMatrix[QuantumPartialTranspose[#, {1}]] & /@ {s, s["MatrixState"]}
    ],
    ConstantArray[DiagonalMatrix[{0, 1, 0, 0}], 2],
    TestID -> "partial-transpose-of-a-ket"
]

VerificationTest[
    Table[
        Max @ Abs[Normal[QuantumEvolve[QuantumOperator["Z"], QuantumState[QuantumState[nodmRho], QuantumBasis[{}, b]], {t, 0, 1}][0.]["Computational"]["DensityMatrix"]] - nodmRho] < 10 ^ -8,
        {b, {nodmSkew, nodmComplex, QuditBasis["Y"]}}
    ],
    {True, True, True},
    TestID -> "evolution-starts-from-a-state-with-an-input"
]

(* an overlap that is 0 except on a short interval, and a narrow one with an approximate coefficient *)
VerificationTest[
    With[{trace = Tr[QuantumState[{0, 1}, QuditBasis[<|"u" -> {1, 0}, "v" -> {#, 1}|>]]["MatrixState"]] &, u = 1 - 100 (x - 1) ^ 2},
        {trace[(u + Sqrt[u ^ 2]) / 2] /. x -> 1, trace[Exp[-100. (x - 5) ^ 2]] /. x -> 5}
    ],
    {2, 2},
    SameTest -> Equal,
    TestID -> "narrow-overlaps-count"
]

(* a population of 2^-24 that the stored numbers resolve *)
VerificationTest[
    With[{s = nodmState[{{0.5, 0.5 - 2 ^ -24}, {0.5 - 2 ^ -24, 0.5}}, QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 2 ^ -13}|>]]}, {s["Type"], s["Entropy", 2] > 10 ^ -6}],
    {"Mixed", True},
    TestID -> "type-with-a-resolved-small-population"
]

VerificationTest[
    With[{v = nodmState[{{9, 12}, {12, 16}} / 25, QuditBasis[<|"u" -> {1, 0}, "v" -> {Sqrt[2], 10 ^ -7}|>]]["VectorState"]},
        Simplify[{Normal[v["Computational"]["StateVector"]], Tr[v["MatrixState"]]}]
    ],
    {{3 / 5, 4 / 5}, 1},
    TestID -> "ket-of-an-exact-pure-matrix-state"
]

VerificationTest[
    Tr[QuantumPartialTranspose[QuantumState[0.5 IdentityMatrix[2], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 10 ^ -8}|>]], {1}]],
    1,
    SameTest -> Equal,
    TestID -> "transpose-in-almost-parallel-elements"
]

(* The branches and the probabilities of a density matrix with an input qudit: its input index in the computational basis is
   a part of the record, and the input of a branch is in its first element. *)
VerificationTest[
    With[{
        ket = {1, 2 I, 3, -1} / Sqrt[15],
        z = {DiagonalMatrix[{1, 0}], DiagonalMatrix[{0, 1}]},
        x = {{{1, 1}, {1, 1}}, {{1, -1}, {-1, 1}}} / 2
    },
        Table[
            With[{
                q = QuantumMeasurementOperator[First[m], {1}][QuantumState[QuantumState[ket, QuantumBasis[QuditBasis[2], QuditBasis[2]]]["MatrixState"], b]],
                expected = Catenate @ Table[With[{v = p . ket[[{i, i + 2}]]}, KroneckerProduct[v, Conjugate[v], DiagonalMatrix[{1, 0}]]], {p, Last[m]}, {i, 2}]
            },
                Max[Abs[N[(nodmMatrix /@ q["States"]) - expected]]] < 10 ^ -10 && Max[Abs[N[q["ProbabilitiesList"] - Map[Tr, expected]]]] < 10 ^ -10
            ],
            {m, {{"Computational", z}, {"Z", z}, {"X", x}}},
            {b, {
                QuantumBasis[QuditBasis[2], QuditBasis[2]],
                QuantumBasis[QuditBasis["X"], QuditBasis[2]],
                QuantumBasis[QuditBasis[2], nodmSkew],
                QuantumBasis[nodmSkew, nodmSkew],
                QuantumBasis[nodmComplex, nodmComplex["Dual"]]
            }}
        ]
    ],
    ConstantArray[True, {3, 5}],
    TestID -> "branches-of-a-matrix-state-with-an-input"
]

(* a qudit that is left alone while a measured one is removed, or while the environment of a channel is kept *)
VerificationTest[
    With[{s = QuantumState[QuantumState[KroneckerProduct[DiagonalMatrix[{1, 0}], nodmRho]], QuantumBasis[QuantumTensorProduct[QuditBasis[2], nodmSkew]]]},
        {
            nodmMatrix[QuantumPartialTrace[QuantumCircuitOperator[{QuantumMeasurementOperator["Computational", {1}], QuantumOperator["Trace"[2], {1}]}][s]["State"], {1}]],
            nodmMatrix[QuantumPartialTrace[QuantumCircuitOperator[{QuantumChannel["AmplitudeDamping"[1 / 4]]}][s, Method -> {"TensorNetwork", "Trace" -> False}]["State"], {1, 2}]]
        }
    ],
    {nodmRho, nodmRho},
    TestID -> "spectator-of-a-removed-measured-wire"
]

(* the projector of a state whose input elements are orthonormal and complex without an explicit imaginary unit *)
VerificationTest[
    With[{f = QuditBasis[<|"u" -> {Cos[x], Sin[x]}, "v" -> (-1) ^ (1 / 3) {-Sin[x], Cos[x]}|>]},
        FullSimplify[Normal[QuantumState[QuantumState[ConstantArray[1 / 2, {2, 2}]], QuantumBasis[{}, f]]["Projector"]["Matrix"]] /. x -> 0]
    ],
    ConstantArray[1 / 2, {2, 2}],
    TestID -> "projector-of-a-state-with-a-symbolic-complex-input"
]

(* the same with the qudit that is left alone among the inputs *)
VerificationTest[
    With[{s = QuantumState[QuantumState[KroneckerProduct[DiagonalMatrix[{1, 0}], DiagonalMatrix[{1, 0}]]], QuantumBasis[QuditBasis[2], nodmSkew]]},
        {
            nodmMatrix[QuantumPartialTrace[QuantumCircuitOperator[{QuantumMeasurementOperator["Computational", {1}], QuantumOperator["Trace"[2], {1}]}][s]["State"], {1}]],
            nodmMatrix[QuantumPartialTrace[QuantumCircuitOperator[{QuantumChannel["AmplitudeDamping"[1 / 4]]}][s, Method -> {"TensorNetwork", "Trace" -> False}]["State"], {1, 2}]]
        }
    ],
    {{{1, 0}, {0, 0}}, {{1, 0}, {0, 0}}},
    TestID -> "input-spectator-of-a-removed-measured-wire"
]

(* a gate with rescaled output elements after a measurement, and a measurement of one qubit of a Bell pair whose other
   qubit is held in another basis, as a ket and as a density matrix *)
VerificationTest[
    {
        With[{h = QuantumOperator[QuantumOperator["H"], QuantumBasis[QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 2}|>], QuditBasis[2]]]},
            Table[
                With[{m = QuantumCircuitOperator[{QuantumMeasurementOperator["Z"], g}][s]}, Simplify[{m["ProbabilitiesList"], Tr /@ nodmMatrix /@ m["States"]}]],
                {g, {h, h["ToMatrix"]}},
                {s, {QuantumState[IdentityMatrix[2] / 2], QuantumState[{1, I} / Sqrt[2]], QuantumState[{1, 0, 0, 1} / Sqrt[2], {2, 2}]}}
            ]
        ],
        With[{s = QuantumState[QuantumState[{1, 0, 0, 1} / Sqrt[2], {2, 2}], QuantumBasis[QuantumTensorProduct[QuditBasis[2], nodmSkew]]]},
            Table[Simplify[QuantumMeasurementOperator[l, {1}][q]["ProbabilitiesList"]], {l, {"Z", "X", "Computational"}}, {q, {s, s["MatrixState"]}}]
        ]
    },
    {ConstantArray[1 / 2, {2, 3, 2, 2}], ConstantArray[1 / 2, {3, 2, 2}]},
    TestID -> "outcome-probabilities-beside-a-non-orthonormal-basis"
]

(* a weak mixture of one qubit beside a pure one in nearly parallel elements *)
VerificationTest[
    With[{
        a = QuantumState[QuantumState[{{.5, .5}, {.5, .5}}], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 1 / 20000}|>]],
        d = QuantumState[DiagonalMatrix[{1. - 2. ^ -24, 2. ^ -24}]]
    },
        With[{s = QuantumTensorProduct[a, d]},
            {a["Type"], s["Type"], s["Entropy", 2] > 10 ^ -6, Abs[nodmMatrix[QuantumPartialTrace[s, {1}]][[2, 2]] / 2. ^ -24 - 1] < 10 ^ -6}
        ]
    ],
    {"Pure", "Mixed", True, True},
    TestID -> "type-of-a-weak-mixture-beside-a-pure-state"
]

(* a weak mixture in orthogonal elements of different lengths *)
VerificationTest[
    With[{p = 2. ^ -24},
        MapApply[
            {n, r} |-> With[{
                m = Normal[SparseArray[{{1, 1} -> .5, {2 ^ n, 2 ^ n} -> .5, {1, 2 ^ n} -> .5 - p, {2 ^ n, 1} -> .5 - p}, {2 ^ n, 2 ^ n}]],
                f = QuditBasis[<|"u" -> {1, 0}, "v" -> {0, r}|>]
            },
                With[{s = QuantumState[QuantumState[m, Table[2, n]], QuantumBasis[If[n == 1, f, QuantumTensorProduct @@ Table[f, n]]]]},
                    {s["Type"], Abs[s["Entropy", 2] / QuantumState[{{.5, .5 - p}, {.5 - p, .5}}]["Entropy", 2] - 1] < 10 ^ -3}
                ]
            ],
            {{1, 2 ^ -25}, {2, 1 / 4096}, {4, 1 / 64}}
        ]
    ],
    ConstantArray[{"Mixed", True}, 3],
    TestID -> "type-of-a-weak-mixture-in-rescaled-elements"
]

(* the inverse of an operator stored as a ket and as a density matrix *)
VerificationTest[
    Table[
        With[{o = QuantumOperator[QuantumOperator[{{1, 2}, {I, 1}}], QuantumBasis @@ b]},
            Simplify[nodmMatrix[o["ToMatrix"]["Inverse"][QuantumState[nodmRho]]] - nodmMatrix[o["Inverse"][QuantumState[nodmRho]]]]
        ],
        {b, {{QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 2}|>], QuditBasis[2]}, {nodmSkew, nodmComplex}, {QuditBasis[2], nodmSkew}, {QuditBasis["X"], QuditBasis["Y"]}}}
    ],
    ConstantArray[0, {4, 2, 2}],
    TestID -> "inverse-of-a-matrix-operator"
]

(* the exact outcomes of a four-outcome measurement of a qubit that is followed by a gate, beside a qubit in another basis *)
VerificationTest[
    With[{
        ket = QuantumState[{1, 2 I, 3, 4} / Sqrt[30], {2, 2}],
        m = QuantumMeasurementOperator["TetrahedronSICPOVM"]
    },
        With[{r = QuantumCircuitOperator[{m, QuantumOperator[QuantumOperator["H"], QuantumBasis[nodmComplex, nodmSkew]]}][
            QuantumState[QuantumState[ket], QuantumBasis[QuantumTensorProduct[QuditBasis[2], nodmSkew]]]
        ]},
            Max[Abs[N[r["ProbabilitiesList"]] - N[m[N[ket]]["ProbabilitiesList"]]]] < 10 ^ -10
        ]
    ],
    True,
    TimeConstraint -> 30,
    TestID -> "exact-povm-beside-a-non-orthonormal-basis"
]

(* a weak mixture of n qubits that the stored matrix represents exactly, in elements that are neither orthogonal nor of one length *)
VerificationTest[
    MapApply[
        {n, element, p} |-> With[{
            m = Normal[SparseArray[{{1, 1} -> .5, {2 ^ n, 2 ^ n} -> .5, {1, 2 ^ n} -> .5 - p, {2 ^ n, 1} -> .5 - p}, {2 ^ n, 2 ^ n}]],
            f = QuditBasis[<|"u" -> {1, 0}, "v" -> element|>]
        },
            With[{s = QuantumState[QuantumState[m, Table[2, n]], QuantumBasis[If[n == 1, f, QuantumTensorProduct @@ Table[f, n]]]]},
                {
                    Normal[s["Computational"]["DensityMatrix"]] == m,
                    s["Type"],
                    Abs[s["Entropy", 2] / QuantumState[{{.5, .5 - p}, {.5 - p, .5}}]["Entropy", 2] - 1] < 10 ^ -3
                }
            ]
        ],
        {{1, {2 ^ -11, 2 ^ -25}, 2. ^ -24}, {2, {1 / 32, 1 / 4096}, 2. ^ -24}, {4, {1 / 2, 1 / 16}, 2. ^ -28}, {7, {1, 1 / 4}, 2. ^ -24}}
    ],
    ConstantArray[{True, "Mixed", True}, 4],
    TestID -> "type-of-a-weak-mixture-in-skew-rescaled-elements"
]

(* a coefficient with more digits than a machine number keeps them *)
VerificationTest[
    Assuming[Element[\[FormalX], Reals], With[{a = N[1 + 10 ^ -18, 50], z = 10 ^ 18 Pi / 2},
        With[{q = QuantumState[{1, 0}, QuditBasis[<|"u" -> {Cos[\[FormalX]], Sin[a \[FormalX]]}, "v" -> {- Sin[a \[FormalX]], Cos[\[FormalX]]}|>]]},
            Abs[Tr[q["MatrixState"]] - 2 /. \[FormalX] -> z] < 10 ^ -10
        ]
    ]],
    True,
    TestID -> "digits-of-a-symbolic-coefficient"
]

(* a pure state whose matrix in the computational basis carries roundoff: the properties that need a state vector *)
VerificationTest[
    With[{
        s = QuantumState[QuantumState[{{.5, -.5 I}, {.5 I, .5}}], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, .03}|>]],
        distance = Max[Abs[#1 - #2]] < 10 ^ -8 &
    },
        With[{v = s["VectorRepresentation"], c = QuantumCircuitOperator[s]},
            {
                distance[s["BlochSphericalCoordinates"], {1, Pi / 2, Pi / 2}],
                Length[v],
                distance[KroneckerProduct[v, Conjugate[v]], nodmMatrix[s]],
                {c["InputDimensions"], c["OutputDimensions"]},
                distance[nodmMatrix[c[]], nodmMatrix[s]],
                distance[nodmMatrix[PauliStabilizer[s]["State"]], nodmMatrix[s]]
            }
        ]
    ],
    {True, 2, True, {{}, {2}}, True, True},
    TestID -> "state-vector-consumers-of-a-noisy-pure-matrix"
]

(* the same for the Schmidt basis of two qubits *)
VerificationTest[
    With[{f = QuditBasis[<|"u" -> {1, 0}, "v" -> {1, .03}|>], m = N[Outer[Times, #, Conjugate[#]]] & [{1, 2 I, 3, 4} / Sqrt[30]]},
        With[{s = QuantumState[QuantumState[m, {2, 2}], QuantumBasis[QuantumTensorProduct[f, f]]]},
            Max[Abs[nodmMatrix[s["SchmidtBasis"]] - m]] < 10 ^ -8
        ]
    ],
    True,
    TestID -> "schmidt-basis-of-a-noisy-pure-matrix"
]

(* the purity of kets of n qubits that the stored matrix represents exactly *)
VerificationTest[
    MapApply[
        {n, r, positions} |-> With[{
            v = SparseArray[Thread[positions -> .5], 2 ^ n],
            b = QuantumBasis[QuantumTensorProduct @@ Table[QuditBasis[<|"u" -> {1, 0}, "v" -> {1, r}|>], n]]
        },
            With[{s = QuantumState[QuantumState[v, Table[2, n]], b]["MatrixState"]},
                {
                    nodmMatrix[s] == Normal[KroneckerProduct[v, v]],
                    Abs[s["Purity"] - 1] < 10 ^ -12,
                    Abs[s["LogicalEntropy"]] < 10 ^ -12
                }
            ]
        ],
        {{5, 1 / 32, {1, 2, 31, 32}}, {5, 1 / 32, {1, 2, 3, 32}}, {6, 1 / 16, {1, 2, 63, 64}}, {6, 1 / 16, {1, 32, 33, 64}}}
    ],
    ConstantArray[{True, True, True}, 4],
    TestID -> "purity-in-a-skew-product-basis"
]

(* the transpose and the adjoint of the maximally entangled state between two outputs and two inputs, taken twice *)
VerificationTest[
    With[{
        g = QuantumTensorProduct[#, #] & @ QuditBasis[<|"u" -> {1, 1}, "v" -> {1, 103 / 100}|>],
        d = .25 KroneckerProduct[#, #] & @ Flatten[IdentityMatrix[4]]
    },
        With[{s = QuantumState[d, QuantumBasis[g, g]]},
            Table[
                With[{r = s[prop][prop]}, {Max[Abs[Normal[r["DensityMatrix"]] - d]] < 10 ^ -12, s[prop]["Type"], r["Type"]}],
                {prop, {"Transpose", "Dagger"}}
            ]
        ]
    ],
    {{True, "Pure", "Pure"}, {True, "Pure", "Pure"}},
    TestID -> "transpose-and-dagger-twice"
]

(* the purity of an exact state of ten qubits, seven of them in a basis that is not orthonormal *)
VerificationTest[
    With[{
        f = QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 1 / 12}|>],
        v = SparseArray[Thread[{1, 9, 1009, 1017} -> 1 / 2], 1024]
    },
        With[{s = QuantumState[QuantumState[v, Table[2, 10]], QuantumBasis[QuantumTensorProduct @@ Join[Table[f, 7], Table[QuditBasis[2], 3]]]]["MatrixState"]},
            {Precision[s["DensityMatrix"]], Abs[s["Purity"] - 1] < 10 ^ -10}
        ]
    ],
    {Infinity, True},
    TestID -> "purity-of-an-exact-state-of-ten-qubits"
]

(* the same with elements that are machine numbers *)
VerificationTest[
    Table[
        With[{
            g = QuantumTensorProduct[#, #] & @ QuditBasis[<|"u" -> {1, 1}, "v" -> {1, x}|>],
            d = .25 KroneckerProduct[#, #] & @ Flatten[IdentityMatrix[4]]
        },
            With[{t = QuantumState[d, QuantumBasis[g, g]][prop]},
                Table[Max[Abs[Normal[r["DensityMatrix"]] - d]] < 10 ^ -12, {r, {t, t[prop]}}]
            ]
        ],
        {x, {1.03, 1.01}}, {prop, {"Transpose", "Dagger"}}
    ],
    ConstantArray[True, {2, 2, 2}],
    TestID -> "transpose-and-dagger-twice-machine-elements"
]

(* the partial transpose of the maximally mixed state of many qubits is the same state *)
VerificationTest[
    MapApply[
        {n, x} |-> With[{
            d = N[IdentityMatrix[2 ^ n, SparseArray] / 2 ^ n],
            b = QuantumBasis[QuantumTensorProduct @@ Append[Table[QuditBasis[<|"u" -> {1, 1}, "v" -> {1, x}|>], n - 1], QuditBasis[2]]]
        },
            With[{t = QuantumPartialTranspose[QuantumState[d, b], Range[n - 1]]}, {Max[Abs[t["DensityMatrix"] - d]] < 10 ^ -12, t["Type"]}]
        ],
        {{7, 33 / 32}, {8, 11 / 10}}
    ],
    {{True, "Mixed"}, {True, "Mixed"}},
    TestID -> "partial-transpose-of-the-maximally-mixed-state"
]

(* a purity whose sum cancels more than 60 digits *)
VerificationTest[
    With[{k = 512},
        With[{s = QuantumState[
            Flatten[KroneckerProduct @@ Table[{k + 1, -k}, 10]],
            QuantumBasis[QuantumTensorProduct @@ Table[QuditBasis[<|"u" -> {1, 1}, "v" -> {1, 1 + 1 / k}|>], 10]]
        ]["MatrixState"]},
            {Abs[s["Purity"] - 1] < 10 ^ -10, s["LogicalEntropy"]}
        ]
    ],
    {True, 0},
    TestID -> "purity-with-many-cancelled-digits"
]

(* the entropies of a diagonal exact state of ten qubits are exact *)
VerificationTest[
    With[{
        b = QuantumBasis[QuantumTensorProduct @@ Prepend[Table[QuditBasis[2], 9], QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 2}|>]]],
        p = 10 ^ -12
    },
        With[{s = QuantumState[SparseArray[{{1, 1} -> 1 - p, {1024, 1024} -> p}, {1024, 1024}], b]},
            {s["Type"], Abs[N[s["Entropy", 2], 30] - N[- (1 - p) Log2[1 - p] - p Log2[p], 30]] < 10 ^ -25, s["LogicalEntropy"] == 2 p (1 - p)}
        ]
    ],
    {"Mixed", True, True},
    TestID -> "entropies-of-a-large-diagonal-state"
]

(* a physical state is its own physical state, also in nearly parallel elements *)
VerificationTest[
    With[{s = QuantumState[
        N[IdentityMatrix[16] / 16],
        QuantumBasis[QuantumTensorProduct @@ Table[QuditBasis[<|"u" -> {1, 1}, "v" -> {1, 103 / 100}|>], 4]]
    ]},
        {s["PhysicalQ"], s["Physical"]["DensityMatrix"] == s["DensityMatrix"]}
    ],
    {True, True},
    TestID -> "physical-state-is-unchanged"
]

(* the matrix state of a vectorized identity, given as a ket, and its transposes *)
VerificationTest[
    Table[
        With[{
            g = QuantumTensorProduct[#, #] & @ QuditBasis[<|"u" -> {1, 1}, "v" -> {1, x}|>],
            v = .5 Flatten[IdentityMatrix[4]]
        },
            With[{s = QuantumState[v, QuantumBasis[g, g]]["MatrixState"]},
                Max[Abs[Normal[#["DensityMatrix"]] - KroneckerProduct[v, v]]] < 10 ^ -12 & /@ {s, s["Transpose"], s["Transpose"]["Transpose"], s["Dagger"]}
            ]
        ],
        {x, {1.03, 103 / 100}}
    ],
    ConstantArray[True, {2, 4}],
    TestID -> "vectorized-identity-from-a-ket"
]

(* the same matrix of three inputs and three outputs, bent into a vector and back *)
VerificationTest[
    With[{
        g = QuantumTensorProduct @@ Table[QuditBasis[<|"u" -> {1, 1}, "v" -> {1, 1.03}|>], 3],
        d = N[KroneckerProduct[#, #] / 8] & @ Flatten[IdentityMatrix[8]]
    },
        With[{s = QuantumState[d, QuantumBasis[g, g]]},
            Max[Abs[Normal[#]]] < 10 ^ -12 & /@ {
                s["DensityVectorMatrix"] - IdentityMatrix[64] / 8,
                s["Bend"]["Unbend"]["DensityMatrix"] - d,
                s["Double"]["Undouble"]["DensityMatrix"] - d
            }
        ]
    ],
    {True, True, True},
    TestID -> "bend-and-unbend-in-nearly-parallel-elements"
]

(* the trace over the environment of a channel does not depend on the basis of the environment *)
VerificationTest[
    Table[
        With[{
            channel = QuantumChannel[QuantumOperator[
                QuantumChannel["AmplitudeDamping"[1 / 2]]["QuantumOperator"][form],
                QuantumBasis[QuantumTensorProduct[environment, QuditBasis[2]], QuditBasis[2]]
            ]],
            state = QuantumState["1"]
        },
            Simplify @ Normal[#["Computational"]["DensityMatrix"]] & /@ {
                channel[state],
                QuantumCircuitOperator[{channel}][state],
                QuantumCircuitOperator[{channel}][state, Method -> "Schrodinger"],
                QuantumCircuitOperator[{channel}][state["MatrixState"]]
            }
        ],
        {form, {"ToMatrix", "ToVector"}},
        {environment, {
            QuditBasis["Y"], QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 2}|>],
            QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 1}|>], QuditBasis[<|"u" -> {1, I}, "v" -> {1, 2}|>]
        }}
    ],
    ConstantArray[IdentityMatrix[2] / 2, {2, 4, 4}],
    TestID -> "channel-environment-basis"
]

(* the logical entropy of an exact state is exact, also for populations that are not rational *)
VerificationTest[
    With[{
        b = QuantumBasis[QuantumTensorProduct @@ Prepend[Table[QuditBasis[2], 9], QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 2}|>]]],
        p = 1 / Sqrt[2]
    },
        With[{e = QuantumState[SparseArray[{{1, 1} -> 1 - p, {1024, 1024} -> p}, {1024, 1024}], b]["LogicalEntropy"]},
            {Precision[e], Simplify[e]}
        ]
    ],
    {Infinity, Sqrt[2] - 1},
    TestID -> "exact-logical-entropy"
]

(* a gate on a qudit with nearly parallel, or very different, elements and one with orthonormal elements *)
VerificationTest[
    Table[
        With[{
            s = QuantumState[{1., 0., 0., 0.}, QuantumBasis[QuantumTensorProduct[b, QuditBasis["Y"]]]]["MatrixState"],
            op = QuantumOperator["CNOT"]
        },
            Max[Abs[Normal[#["Computational"]["DensityMatrix"] - s["Computational"]["DensityMatrix"]]]] < 10 ^ -12 & /@ {
                op[s], op["ToMatrix"][s], QuantumCircuitOperator[{op}][s], QuantumCircuitOperator[{op}][s, Method -> "Schrodinger"]
            }
        ],
        {b, {QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 1 / 1024}|>], QuditBasis[<|"u" -> {1, 0}, "v" -> {1, 1 / 1024}|>]}}
    ],
    ConstantArray[True, {2, 4}],
    TestID -> "gate-on-nearly-parallel-and-orthonormal-qudits"
]

(* two channels side by side, each with its own environment qudit, stored as one matrix *)
VerificationTest[
    With[{
        channel = QuantumTensorProduct[QuantumChannel["AmplitudeDamping"[1 / 2]], QuantumChannel["PhaseDamping"[1 / 2]]],
        rho = DiagonalMatrix[{0, 0, 1, 0}]
    },
        Table[
            With[{s = QuantumState[rho, QuantumBasis[b]], matrixChannel = QuantumChannel[channel["QuantumOperator"]["ToMatrix"]]},
                Normal[#["Computational"]["DensityMatrix"]] & /@ {
                    matrixChannel[s], QuantumCircuitOperator[{matrixChannel}][s],
                    QuantumCircuitOperator[{matrixChannel}][s, Method -> "Schrodinger"], channel[s]
                }
            ],
            {b, {QuantumTensorProduct[QuditBasis[2], QuditBasis[<|"u" -> {1, 0}, "v" -> {0, 2}|>]], QuditBasis[{2, 2}]}}
        ]
    ],
    ConstantArray[DiagonalMatrix[{1 / 2, 0, 1 / 2, 0}], {2, 4}],
    TestID -> "matrix-channel-with-two-environment-qudits"
]

(* the type, the state vector and the probabilities of a vectorized identity of three inputs and three outputs *)
VerificationTest[
    Table[
        With[{
            g = QuantumTensorProduct @@ Table[QuditBasis[<|"u" -> {1, 1}, "v" -> {1, x}|>], 3],
            v = N[Flatten[IdentityMatrix[8]]]
        },
            With[{s = QuantumState[KroneckerProduct[v, v] / 8, QuantumBasis[g, g]]},
                With[{k = s["VectorState"]},
                    {
                        s["Type"],
                        Max[Abs[s["ProbabilitiesList"] - v / 8]] < 10 ^ -12,
                        Max[Abs[Normal[k["MatrixState"]["DensityMatrix"] - s["DensityMatrix"]]]] < 10 ^ -12,
                        Abs[Tr[k["Transpose"]["MatrixState"]] - 1] < 10 ^ -12
                    }
                ]
            ]
        ],
        {x, {1.03, 1.02, 103 / 100}}
    ],
    ConstantArray[{"Pure", True, True, True}, 3],
    TestID -> "state-vector-in-nearly-parallel-elements"
]

(* the projector of the maximally mixed state of an output and an input, in nearly parallel elements *)
VerificationTest[
    With[{g = QuditBasis[<|"u" -> {1, 1}, "v" -> {1, 1.001}|>]},
        With[{p = QuantumState[N[IdentityMatrix[4] / 4], QuantumBasis[g, g]]["Projector"]},
            Max[Abs[Normal[p["Computational"]["Matrix"]] - IdentityMatrix[4] / 4]] < 10 ^ -6
        ]
    ],
    True,
    TestID -> "projector-in-nearly-parallel-elements"
]

(* an exact basis with a small phase is not taken as real *)
VerificationTest[
    With[{k = 10 ^ 11},
        With[{s = QuantumState[{1, 1} / Sqrt[2], QuantumBasis[{}, QuditBasis[<|"u" -> {1, 1} / Sqrt[2], "v" -> (k + I) / (k - I) {1, -1} / Sqrt[2]|>]]]},
            Simplify[s["Projector"]["Matrix"][[1, 2]] - s["Computational"]["Projector"]["Matrix"][[1, 2]]]
        ]
    ],
    0,
    TestID -> "projector-with-a-small-exact-phase"
]

(* a machine ket in elements that differ by less than 60 digits show, in the computational basis and as a matrix *)
VerificationTest[
    With[{s = QuantumState[{1., 0, 0, 1.}, QuantumTensorProduct[QuantumBasis[{{1, 0}, {1, 10 ^ -100}}], QuantumBasis[2]]]},
        {
            Max[Abs[Normal[s["Computational"]["StateVector"]] - {1, 1, 0, 0}]] < 10 ^ -12,
            Max[Abs[Normal[s["MatrixState"]["DensityMatrix"]] - {{1, 1, 1, 1}, {0, 0, 0, 0}, {0, 0, 0, 0}, {1, 1, 1, 1}}]] < 10 ^ -12
        }
    ],
    {True, True},
    TestID -> "elements-equal-to-60-digits"
]

(* an operation on exact qudits is exact beside a qudit with elements that are machine numbers *)
VerificationTest[
    With[{x = QuantumBasis[N[{{1, 1}, {1, -1}} / Sqrt[2]]], a = QuantumBasis[{{1, 0}, {1, 1 / 10000}}], b = QuantumBasis[{{1, 1}, {1, 103 / 100}}]},
        {
            Normal[QuantumState[IdentityMatrix[4] / 4, QuantumTensorProduct[x, a]]["Split", 1]["Split", 2]["DensityMatrix"]],
            Normal[QuantumState[IdentityMatrix[8] / 8, QuantumTensorProduct[x, b, b]]["Split", 1]["Split", 3]["DensityMatrix"]]
        }
    ],
    {IdentityMatrix[4] / 4, IdentityMatrix[8] / 8},
    TestID -> "exact-qudits-beside-machine-elements"
]

(* elements of very large length, whose coefficients are close to the smallest machine number *)
VerificationTest[
    With[{s = QuantumState[QuantumState[{0., 1.}], QuantumBasis[{{10 ^ 299, 0}, {0, 10 ^ 305}}]]},
        {Normal[s["StateVector"]] 10 ^ 305, Normal[s["Computational"]["StateVector"]]}
    ],
    {{0., 1.}, {0., 1.}},
    SameTest -> (Max[Abs[Flatten[#1 - #2]]] < 10 ^ -12 &),
    TestID -> "coefficients-near-the-smallest-machine-number"
]

(* a transpose of a sparse density matrix, of many qubits or of one large qudit, stays sparse. No result is kept from the
   first transpose, which loads what is needed. *)
VerificationTest[
    Block[{Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache = False},
        Map[
            dimensions |-> With[{s = QuantumState[SparseArray[{{1, 1} -> 1}, {2 ^ 11, 2 ^ 11}], dimensions, "Label" -> Unique[]]},
                s["Transpose", {1}];
                MaxMemoryUsed[s["Transpose", {1}]] < 10 ^ 7
            ],
            {ConstantArray[2, 11], {2 ^ 11}}
        ]
    ],
    {True, True},
    TestID -> "sparse-transpose-memory"
]

(* exact elements below the range of machine numbers give an exact matrix, without a warning. The elements are new ones in
   every run, as what is found for them is remembered. *)
VerificationTest[
    Module[{t = 10 ^ -400 / $ModuleNumber},
        {
            Normal[QuantumState[{0, 1}, QuantumBasis[{{1, 0}, {1, t}}]]["MatrixState"]["DensityMatrix"]] === {{0, 0}, {1, 1 + t ^ 2}},
            Normal[QuantumState[{1, 0}, QuantumBasis[{{0, (1 + I t) / (1 - I t)}, {1, 0}}]]["MatrixState"]["DensityMatrix"]] === {{1, 0}, {0, 0}},
            Tr[QuantumState[IdentityMatrix[2] / 2, QuantumBasis[{{0, 1 + I t}, {1, 1}}]]["Split", 0]["Split", 1]["DensityMatrix"]]
        }
    ],
    {True, True, 1},
    TestID -> "exact-elements-below-the-machine-range"
]

(* a calculation with 50 digits does not take up what is remembered of the same one with machine numbers, whether these
   are in the elements or in the state, nor one with 100 digits what is remembered of the one with 50. The accuracy is
   the number of decimals of the matrix that comes back. *)
VerificationTest[
    Module[{x = 1 / (10000 + $ModuleNumber), decimals},
        decimals[matrix_, element_] := Min @ Map[
            f |-> With[{d = Normal[f[QuantumState[matrix, QuantumBasis[{{1, 0}, {1, element}}]]]["DensityMatrix"]]},
                If[Max[Abs[d - IdentityMatrix[2] / 2]] < 10 ^ -12, Accuracy[d], 0]
            ],
            {#["Split", 0]["Split", 1] &, #["Transpose"]["Transpose"] &, #["Bend"]["Unbend"] &}
        ];
        decimals[IdentityMatrix[2] / 2, N[x]];
        decimals[N[IdentityMatrix[2] / 2], x];
        {
            decimals[IdentityMatrix[2] / 2, N[x, 50]],
            decimals[N[IdentityMatrix[2] / 2, 50], x],
            decimals[IdentityMatrix[2] / 2, N[x, 100]]
        }
    ],
    {25, 25, 75},
    SameTest -> (AllTrue[#1 - #2, Positive] &),
    TestID -> "remembered-results-and-precision"
]

(* 1/2 with 16 and with 25 digits is the same number to SameQ and to Hash, and so is 2^-14 with 16 and with 24. After a
   calculation with 16 digits, a state with more keeps its digits and comes back as the mixed state it is, whether these
   are in its matrix, in a structured or deferred matrix, or in the elements. *)
VerificationTest[
    Module[{skew = QuantumBasis[{{1, 0}, {1, 1 / 10000}}], half = digits |-> N[1 / 2, digits], small = digits |-> {{1, 0}, {1, N[2 ^ -14, digits]}}, matrices, bases},
        matrices = {
            digits |-> N[IdentityMatrix[2] / 2, digits],
            digits |-> DiagonalMatrix[{half[digits], half[digits]}, TargetStructure -> "Structured"],
            digits |-> SymmetrizedArray[{{1, 1} -> half[digits], {2, 2} -> half[digits]}, {2, 2}, Symmetric[{1, 2}]],
            digits |-> Inactive[Dot][N[IdentityMatrix[2] / 2, digits], IdentityMatrix[2]]
        };
        bases = {
            digits |-> QuantumBasis[small[digits]],
            digits |-> QuantumBasis[LowerTriangularize[small[digits], TargetStructure -> "Structured"]]
        };
        Map[
            Apply[{state, kept, digits} |-> (
                kept[state[16]];
                state[16]["Split", 0]["Split", 1]["Type"];
                With[{s = state[digits], r = state[digits]["Split", 0]["Split", 1]},
                    {Precision[kept[s]] > digits - 1, r["Type"], Abs[Tr[r["DensityMatrix"]] - 1] < 10 ^ -4, Abs[r["Purity"] - 1 / 2] < 10 ^ -4}
                ]
            )],
            Join[
                Map[matrix |-> {digits |-> QuantumState[matrix[digits], skew], Normal[#["DensityMatrix"]] &, 25}, matrices],
                Map[basis |-> {digits |-> QuantumState[IdentityMatrix[2] / 2, basis[digits]], Normal[#["Output"]["ReducedMatrix"]] &, 24}, bases]
            ]
        ]
    ],
    ConstantArray[{True, "Mixed", True, True}, 6],
    TestID -> "remembered-results-with-16-and-25-digits"
]

(* the same for a gate given as a structured matrix, for the exponential of an operator with a parameter, and for numbers
   that are the names of basis elements or stand in the head of a label or in a graph *)
VerificationTest[
    Module[{gate, phases, exponential, names, label, graph, a, f},
        gate[digits_] := First[QuantumCircuitOperator[{DiagonalMatrix[{N[1 / 2, digits], 1}, TargetStructure -> "Structured"]}]["Operators"]]["Matrix"];
        phases[digits_] := {
            First[QuantumCircuitOperator[{DiagonalMatrix[{1, N[1 / 2, digits] I}]}]["Operators"]]["Matrix"],
            QuantumState[{1 / 2, N[1 / 2, digits] I}]["Conjugate"]["StateVector"]
        };
        exponential[digits_] := MatrixExp[QuantumOperator[{{0, N[1 / 2, digits] a}, {0, 0}}, "ParameterSpec" -> {{a, 0, 1}}]]["Matrix"];
        names[digits_] := QuditBasis[<|N[1 / 2, digits] -> {1, 0}, N[-1 / 2, digits] -> {0, 1}|>]["Names"];
        label[digits_] := Head[QuantumCircuitOperator[{"H"}, "Label" -> f[N[1 / 2, digits]][1]]["Label"]];
        graph[digits_] := AnnotationValue[{QuantumCircuitOperator[{"H"}, "Label" -> Graph[{1, 2}, {1 -> 2}, AnnotationRules -> {1 -> {"Tensor" -> N[1 / 2, digits]}}]]["Label"], 1}, "Tensor"];
        Map[
            read |-> (read[16]; MatchQ[Cases[{read[25]} /. a_SparseArray :> Normal[a], x : _Real | _Complex /; Abs[x] == 1 / 2 :> Precision[x], {0, Infinity}, Heads -> True], {__ ? (# > 23 &)}]),
            {gate, phases, exponential, names, label, graph}
        ]
    ],
    {True, True, True, True, True, True},
    TestID -> "remembered-gates-names-and-labels"
]

(* the same for a number in a table of coefficients that an entry of the matrix takes a value from by a symbolic index *)
VerificationTest[
    Module[{k, matrix, deferred},
        matrix[digits_] := With[{a = Indexed[SparseArray[{N[1 / 2, digits], 1 / 4}], k]}, DiagonalMatrix[{a, 1 - a}]];
        deferred[digits_] := With[{a = Indexed[SparseArray[{N[1 / 2, digits], 1 / 4}], k]}, Inactive[ArrayReshape][SparseArray[{a, 0, 0, 1 - a}], {2, 2}]];
        Map[
            f |-> With[{d = digits |-> Normal[QuantumState[f[digits]]["DensityMatrix"]] /. k -> 1},
                d[16];
                With[{r = QuantumState[d[25], QuantumBasis[{{1, 0}, {1, 1 / 10000}}]]["Split", 0]["Split", 1]},
                    {Precision[d[25]] > 24, r["Type"], Abs[r["Purity"] - 1 / 2] < 10 ^ -4}
                ]
            ],
            {matrix, deferred}
        ]
    ],
    {{True, "Mixed", True}, {True, "Mixed", True}},
    TestID -> "remembered-indexed-coefficients"
]

(* Asking for a property evaluates neither the body of a function that gives the amplitudes nor a held label, whatever
   they are made of. In the last label a symbol gets its value after it has become the entry of an array. *)
VerificationTest[
    Module[{n = 0, count, f, x, label},
        count[body_] := (Wolfram`Arrays`ArrayDeclareShape[body, {2}]; QuantumState[body][#] & /@ {"StateType", "VectorQ"});
        label[held_] := QuantumCircuitOperator[{"H"}, "Label" -> held]["Label"];
        With[{array = SparseArray[{x, 0}], background = SparseArray[{}, {2}, x]},
            f = HoldComplete[array, background]
        ];
        x := (n++; 1);
        {
            count[Function[{t}, SparseArray[(n++; {Cos[t], Sin[t]})]]],
            count[Function[{z}, {Complex[z[[1]], n++], 0}]],
            label[HoldComplete[SparseArray[(n++; {1, 0})], QuantumBasis[(n++; 2)], Evaluate[n++]]];
            label[f];
            n
        }
    ],
    {{"Vector", True}, {"Vector", True}, 0},
    TestID -> "properties-evaluate-nothing-held"
]

(* nor does it use up random numbers *)
VerificationTest[
    Module[{f = Function[{t}, {Complex[RandomReal[], RandomReal[]], t}], s},
        Wolfram`Arrays`ArrayDeclareShape[f, {2}];
        s = QuantumState[f];
        BlockRandom[f[1], RandomSeeding -> 77] === BlockRandom[s["VectorQ"]; f[1], RandomSeeding -> 77]
    ],
    True,
    TestID -> "properties-use-no-random-numbers"
]

(* a property whose value is Nothing or a Splice has that value every time *)
VerificationTest[
    Map[
        label |-> With[{c = QuantumCircuitOperator[{"H"}, "Label" -> label]}, {{c["Label"]}, {c["Label"]}}],
        Unevaluated[{Nothing, Splice[{"a", "b"}]}]
    ],
    {{{}, {}}, {{"a", "b"}, {"a", "b"}}},
    TestID -> "remembered-nothing-and-splice"
]

(* a TimeSeries, which hides its numbers from a search, as the source of an amplitude, a basis element, a gate and a
   deferred matrix *)
VerificationTest[
    Module[{t, entry, reads},
        entry[digits_] := TimeSeries[{N[1 / 2, digits], 1 / 4}][t];
        reads = {
            digits |-> With[{a = entry[digits]}, QuantumState[DiagonalMatrix[{a, 1 - a}]]]["DensityMatrix"],
            digits |-> With[{a = entry[digits]}, QuantumState[Inactive[ArrayReshape][SparseArray[{a, 0, 0, 1 - a}], {2, 2}]]]["DensityMatrix"],
            digits |-> QuditBasis[<|"u" -> {1, 0}, "v" -> {1, entry[digits]}|>]["Matrix"],
            digits |-> First[QuantumCircuitOperator[{SparseArray[DiagonalMatrix[{entry[digits], 1}]]}]["Operators"]]["Matrix"]
        };
        Map[read |-> (read[16]; Precision[Normal[read[25]] /. t -> 0] > 24), reads]
    ],
    {True, True, True, True},
    TestID -> "remembered-values-of-a-time-series"
]

(* whether a symbolic basis is orthonormal is decided anew for a coefficient with more digits: 1/3 and a number that differs
   from it by 2^-54/3 are the same with 16 digits and not with 25 *)
VerificationTest[
    Module[{x, trace, r = Round[2 ^ 54 / 3] / 2 ^ 54},
        trace[digits_] := With[{c = Cos[N[r, digits] x], s = Sin[x / 3]},
            Assuming[Element[x, Reals], Tr[QuantumState[{1, 0}, QuditBasis[<|"u" -> {c, s}, "v" -> {-s, c}|>]]["MatrixState"]]]
        ];
        trace[16];
        trace[25] /. x -> 3 Pi 2 ^ 52
    ],
    1 / 2,
    SameTest -> (Abs[#1 - #2] < 10 ^ -6 &),
    TestID -> "remembered-proof-of-orthonormality"
]

(* nor is a symbol evaluated that got its value after it became a part of a graph, a tensor network or a sparse array, and
   the background of a sparse array keeps its digits when no entry shows it *)
VerificationTest[
    Module[{x, y, count, background},
        count[part_] := With[{c = QuantumCircuitOperator[{"H"}, "Label" -> HoldComplete[part]]},
            Block[{x, n = 0}, x := (n++; 1); c["Label"]; n]
        ];
        background[digits_] := Precision[QuantumCircuitOperator[{"X"}, "Label" -> SparseArray[{y, 1}, Automatic, N[1 / 2, digits]]]["Label"]["Background"]];
        background[16];
        {
            count[Graph[{x, 2}, {x -> 2}]],
            count[Wolfram`TensorNetworks`TensorNetwork[{{x, 1}}, {{1}}, {1}]],
            count[SparseArray[{1, 2}, Automatic, x]],
            background[25] > 24
        }
    ],
    {0, 0, 0, True},
    TestID -> "contents-of-objects-are-not-evaluated"
]

(* A symbol is complex unless it is known to be real, by the bounds of a parameter or by assumptions. A value that depends on
   assumptions is not given back without them. *)
VerificationTest[
    Module[{z, ket, trace},
        ket[spec_] := QuantumState[{0, 1}, QuantumBasis[QuditBasis[<|"u" -> {1, 0}, "v" -> {0, Exp[I z]}|>], "ParameterSpec" -> spec]];
        trace[spec_] := Tr[ket[spec]["MatrixState"]];
        {
            Assuming[Element[z, Reals], trace[{}]],
            trace[{}] /. z -> I Log[2],
            trace[{{z, - I, I}}] /. z -> I Log[2],
            ket[{{z, - I, I}}]["MatrixState"][I Log[2]] // Tr,
            trace[{{z, 0, 1}}],
            Assuming[z > 0, trace[{}]]
        }
    ],
    {1, 1 / 4, 1 / 4, 1 / 4, 1, 1},
    TestID -> "real-and-complex-symbols"
]

(* an overlap far below machine precision counts for elements with more digits, in the matrix, the partial trace and the projector *)
VerificationTest[
    With[{s = QuantumState[{1, 1}, QuditBasis[<|"u" -> {0, 1}, "v" -> {1, SetPrecision[10 ^ -12, 50]}|>]]},
        With[{exact = 2 + 2 10 ^ -12 + 10 ^ -24}, Abs[{Tr[s["MatrixState"]], Tr[s["Computational"]["MatrixState"]]} - exact] < 10 ^ -40 // Thread]
    ],
    {True, True},
    TestID -> "small-overlap-with-many-digits"
]

(* In nearly parallel elements a split, a transpose or a bend gives entries that machine numbers do not hold the state in.
   The operation that leads back returns the state all the same, however often the two are repeated, and also in elements
   that are far from parallel on each one of several qudits. *)
nodmNear[d_] := QuditBasis[<|"u" -> {1, 0}, "v" -> {1, d}|>];
nodmMachineRho = {{.7, .2 + .1 I}, {.2 - .1 I, .3}};
nodmError[s_, rho_] := Max[Abs[Normal[s["Computational"]["DensityMatrix"]] - rho]];

VerificationTest[
    Outer[
        {f, d} |-> With[{s = QuantumState[.5 IdentityMatrix[2], nodmNear[d]]}, Max[Abs[Normal[f[s]["DensityMatrix"]] - IdentityMatrix[2] / 2]] < 10 ^ -10],
        {#["Split", 0]["Split", 1] &, #["SplitDual", 0]["SplitDual", 1] &, #["Transpose"]["Transpose"] &, #["Dagger"]["Dagger"] &, #["Bend"]["Unbend"] &},
        {1 / 100, 1 / 1000, 1 / 10000, 10 ^ -6, 10 ^ -8},
        1
    ],
    ConstantArray[True, {5, 5}],
    TestID -> "there-and-back-with-machine-numbers"
]

VerificationTest[
    Map[
        n |-> With[{s = QuantumState[IdentityMatrix[2 ^ n] / 2. ^ n, QuantumTensorProduct @@ ConstantArray[nodmNear[1 / 10], n]]},
            Max[Abs[Normal[s["Split", 0]["Split", n]["DensityMatrix"]] - IdentityMatrix[2 ^ n] / 2 ^ n]] < 10 ^ -10
        ],
        {3, 4, 5}
    ],
    {True, True, True},
    TestID -> "there-and-back-on-several-qudits"
]

VerificationTest[
    Map[
        d |-> With[{s = QuantumState[QuantumState[nodmMachineRho], nodmNear[d]]},
            {
                nodmError[Nest[#["Split", 0]["Split", 1] &, s, 20], nodmMachineRho] < 10 ^ -8,
                nodmError[Nest[QuantumState[QuantumOperator["H"][#], nodmNear[d]] &, s, 20], nodmMachineRho] < 10 ^ -8
            }
        ],
        {1 / 80, 1 / 900, 10 ^ -4, 10 ^ -7}
    ],
    ConstantArray[True, {4, 2}],
    TestID -> "many-operations-do-not-use-up-the-digits"
]

(* a multiple, a sum and a product with machine numbers keep the digits as well *)
VerificationTest[
    With[{s = QuantumState[QuantumState[nodmMachineRho], nodmNear[10 ^ -4]]["Split", 0], other = QuantumState[DiagonalMatrix[{.6, .4}], nodmSkew]},
        {
            nodmError[(.5 s)["Split", 1], nodmMachineRho / 2],
            nodmError[(s + .5 s)["Split", 1], 1.5 nodmMachineRho],
            nodmError[QuantumPartialTrace[QuantumTensorProduct[s, other]["Split", 2], {1}], nodmMachineRho]
        }
    ],
    {0, 0, 0},
    SameTest -> (Max[Abs[#1 - #2]] < 10 ^ -8 &),
    TestID -> "digits-kept-with-machine-numbers"
]

(* Gates and channels with machine numbers on one qudit keep what the others hold, and a bend after a gate that leaves mildly
   skew elements does not use the digits up. *)
VerificationTest[
    With[{
        s = QuantumState[QuantumState[KroneckerProduct[nodmMachineRho, nodmMachineRho], {2, 2}], QuantumTensorProduct[nodmNear[10 ^ -4], nodmNear[1 / 10]]],
        plain = QuantumState[KroneckerProduct[nodmMachineRho, nodmMachineRho], {2, 2}],
        act = state |-> Nest[
            x |-> QuantumOperator["RX"[.4], {2}][QuantumChannel["PhaseDamping"[.3], {2}][x["Transpose"]["Transpose"]]]["Bend"]["Unbend"],
            QuantumOperator["H", {1}][state["Split", 0]["Split", 2]],
            4
        ]
    },
        nodmError[act[s], Normal[act[plain]["Computational"]["DensityMatrix"]]]
    ],
    0,
    SameTest -> (Abs[#1 - #2] < 10 ^ -7 &),
    TestID -> "machine-gates-on-a-state-with-more-digits"
]

(* An operator that is written in nearly parallel elements acts on a plain and on a skew state as it does in the computational
   basis, and leaves its output elements on the qudits it acts on. *)
VerificationTest[
    With[{u = MatrixExp[.3 I {{1, 1 - I}, {1 + I, 2}}]}, {
        reference = u . nodmMachineRho . ConjugateTranspose[u],
        gate = QuantumOperator[QuantumOperator[u, {1}], QuantumBasis[nodmNear[10 ^ -6], nodmNear[10 ^ -6]]]
    },
        {
            nodmError[gate[QuantumState[nodmMachineRho]], reference] < 10 ^ -7,
            nodmError[gate[QuantumState[QuantumState[nodmMachineRho], nodmNear[10 ^ -6]]], reference] < 10 ^ -7,
            gate[QuantumState[nodmMachineRho]]["Output"] == nodmNear[10 ^ -6]
        }
    ],
    {True, True, True},
    TestID -> "operator-in-nearly-parallel-elements"
]

(* machine numbers hold each of two states, and not their product *)
VerificationTest[
    With[{s = QuantumState[QuantumState[nodmMachineRho], nodmNear[10 ^ -4]]},
        {
            Precision[s["State"]] === MachinePrecision,
            nodmError[QuantumTensorProduct[s, s], KroneckerProduct[nodmMachineRho, nodmMachineRho]] < 10 ^ -7,
            nodmError[
                QuantumTensorProduct[QuantumState[QuantumState[{{2, 1}, {1, 1}} / 3], nodmNear[10 ^ -4]], s],
                KroneckerProduct[{{2, 1}, {1, 1}} / 3, nodmMachineRho]
            ] < 10 ^ -7
        }
    ],
    {True, True, True},
    TestID -> "product-in-nearly-parallel-elements"
]

(* the matrix of a machine ket in nearly parallel elements is that of the ket, and is pure *)
VerificationTest[
    With[{s = QuantumState[QuantumState[{1, 1} / Sqrt[2.]], nodmNear[10 ^ -8]]["MatrixState"]},
        {nodmError[s, ConstantArray[1 / 2, {2, 2}]] < 10 ^ -7, s["Type"], s["Split", 0]["Split", 1]["Type"]}
    ],
    {True, "Pure", "Pure"},
    TestID -> "matrix-of-a-ket-in-nearly-parallel-elements"
]

(* machine numbers come back where they hold the state *)
VerificationTest[
    With[{s = QuantumState[QuantumState[nodmMachineRho], nodmNear[1 / 10]]}, Precision[#["State"]] & /@ {s, s["Transpose"], s["Split", 0], s["Bend"], QuantumOperator["H"][s]}],
    ConstantArray[MachinePrecision, 5],
    TestID -> "machine-numbers-where-they-hold-the-state"
]

(* an overlap of 10^-12 that is known to 50 digits counts next to a symbol: the trace of a ket's matrix is its squared norm *)
VerificationTest[
    With[{e = N[10 ^ -12, 50]},
        Chop[
            Tr[QuantumState[{1, 1}, QuantumBasis[QuditBasis[<|"u" -> {1, 0}, "v" -> {e, Exp[I t]}|>], "ParameterSpec" -> {{t, 0, 1}}]]["MatrixState"]["DensityMatrix"]] /. t -> 1 / 3,
            10 ^ -45
        ] - (2 + 2 10 ^ -12 + 10 ^ -24)
    ],
    0,
    SameTest -> (Abs[#1 - #2] < 10 ^ -40 &),
    TestID -> "small-overlap-with-many-digits-and-a-symbol"
]

(* the conjugate of an evolution with a pulse is the conjugate of its value at every time, also next to the edge of the pulse *)
VerificationTest[
    Map[
        basis |-> With[{s = QuantumEvolve[
                (Piecewise[{{0, t < 100}, {0, t > 600}}, 2 Pi 0.002] / 2) QuantumOperator[QuantumOperator["X"], QuantumBasis[basis, basis]],
                QuantumState[{{1, 0}, {0, 0}}], {t, 0, 700}
            ]},
            Max @ Table[
                Abs[Normal[s[prop][time]["Computational"]["DensityMatrix"]] - Normal[s[time][prop]["Computational"]["DensityMatrix"]]],
                {prop, {"Conjugate", "Dual"}}, {time, {50., 99.5, 100.3, 350., 595., 601.}}
            ] < 10 ^ -6
        ],
        {QuditBasis[2], nodmSkew}
    ],
    {True, True},
    TestID -> "conjugate-of-an-evolution-with-a-pulse"
]

VerificationTest[
    With[{basis = d |-> QuditBasis[<|"u" -> {1, 0}, "v" -> {1, d}|>]},
        {
            Normal[QuantumState[IdentityMatrix[2] / 2, basis[10 ^ -8]]["Bend"]["Unbend"]["State"]] == IdentityMatrix[2] / 2,
            Max[Abs[Normal[QuantumState[{{.3, .1}, {.1, .7}}, basis[10 ^ -4]]["Bend"]["Unbend"]["State"]] - {{.3, .1}, {.1, .7}}]] < 10 ^ -6
        }
    ],
    {True, True},
    TestID -> "no-message-when-the-digits-are-kept"
]

(* a matrix that is a function not yet evaluated stays one where no number changes *)
VerificationTest[
    With[{
        s = QuantumState[
            QuantumEvolve[QuantumOperator["Z"], QuantumState[{{1 / 2, 0}, {0, 1 / 2}}], {\[FormalT], 0, 1}]["State"],
            QuantumBasis[nodmSkew, "ParameterSpec" -> {{\[FormalT], 0, 1}}]
        ]
    },
        MatchQ[Head[First[#]], _InterpolatingFunction] & /@ {s, s["Split", 1], s["Conjugate"]}
    ],
    {True, True, True},
    TestID -> "unevaluated-matrix-is-kept"
]

(* a symbolic phase with 25 digits after the same one with 16, and both in one circuit, in the stabilizer simulator *)
VerificationTest[
    Module[{t, vector, reduced},
        vector[digits_] := Normal[QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}, "P"[N[1 / 2, digits] t] -> 1}][Method -> "Stabilizer"]["State"]["StateVector"]];
        vector[16];
        reduced = QuantumPartialTrace[QuantumState[vector[25] /. t -> 1, {2, 2}], {2}]["DensityMatrix"];
        With[{s = QuantumState[reduced, QuantumBasis[{{1, 0}, {1, 1 / 10000}}]]["Split", 0]["Split", 1]},
            {
                Precision[vector[25]] > 24,
                s["Type"],
                Abs[s["Purity"] - 1 / 2] < 10 ^ -5,
                Round[Precision /@ Cases[
                    Wolfram`QuantumFramework`PackageScope`stabilizerExecutionPlan[
                        QuantumCircuitOperator[{"H" -> {1, 2}, "P"[N[1 / 2, 16] t] -> 1, "P"[N[1 / 2, 25] t] -> 2}]
                    ]["Specs"], _Real, Infinity]]
            }
        ]
    ],
    {True, "Mixed", True, {16, 25}},
    TestID -> "digits-of-a-phase-in-the-stabilizer-simulator"
]

EndTestSection[]
