(* A QuantumState holds its amplitudes in any array container that
   Wolfram/Arrays recognizes, not only in a SparseArray.  These tests pin the
   three things that has to mean: the container that arrives is the container
   that is stored, every property answers the same regardless of which one it
   is, and the tiers that carry no elements still report their shape. *)

BeginTestSection["QuantumState containers - storage"]

(* A list of amplitudes still normalizes to a SparseArray on intake; that is
   the one coercion the constructor performs, and every internal producer
   depends on it. *)
VerificationTest[
    Head @ QuantumState[{1, 0, 0, 1} / Sqrt[2], QuantumBasis[2]]["State"],
    SparseArray,
    TestID -> "Container-list-normalizes-to-SparseArray"
]

VerificationTest[
    Head @ QuantumState[Developer`ToPackedArray[{1., 0., 0., 1.} / Sqrt[2]], QuantumBasis[2]]["State"],
    SparseArray,
    TestID -> "Container-packed-list-normalizes-to-SparseArray"
]

(* Every other container is stored exactly as it arrived. *)
VerificationTest[
    Head @ QuantumState[NumericArray[{1., 0., 0., 1.} / Sqrt[2], "ComplexReal64"], QuantumBasis[2]]["State"],
    NumericArray,
    TestID -> "Container-NumericArray-preserved"
]

VerificationTest[
    Head @ QuantumState[QuantityArray[{1., 0., 0., 1.} / Sqrt[2], "Meters"], QuantumBasis[2]]["State"],
    QuantityArray,
    TestID -> "Container-QuantityArray-preserved"
]

VerificationTest[
    Head @ QuantumState[SparseArray[{1., 0., 0., 1.} / Sqrt[2]], QuantumBasis[2]]["State"],
    SparseArray,
    TestID -> "Container-SparseArray-preserved"
]

EndTestSection[]


BeginTestSection["QuantumState containers - property agreement"]

(* The same amplitudes in three containers must answer identically across the
   property surface.  Each test compares every container in one shot, so a
   container that diverges names itself.  QuantityArray is deliberately not in
   this fixture: its elements are numbers with a unit, a different
   mathematical object, and it gets its own tests below. *)

$containerStates := Block[{amps = {1., 0., 0., 1.} / Sqrt[2]},
    QuantumState[#, QuantumBasis[2]] & /@ {
        amps,
        SparseArray[amps],
        NumericArray[amps, "ComplexReal64"]
    }
]

VerificationTest[
    Equal @@ Through[$containerStates["StateType"]],
    True,
    TestID -> "Agree-StateType"
]

VerificationTest[
    Equal @@ Through[$containerStates["Dimension"]],
    True,
    TestID -> "Agree-Dimension"
]

VerificationTest[
    Equal @@ Through[$containerStates["NumericQ"]],
    True,
    TestID -> "Agree-NumericQ"
]

VerificationTest[
    Chop[# - {0.5, 0., 0., 0.5}] & /@ Through[$containerStates["ProbabilitiesList"]],
    ConstantArray[{0, 0, 0, 0}, 3],
    TestID -> "Agree-ProbabilitiesList"
]

VerificationTest[
    With[{control = Normal @ First @ Through[$containerStates["DensityMatrix"]]},
        Chop[Normal[#] - control] & /@ Through[$containerStates["DensityMatrix"]]
    ],
    ConstantArray[ConstantArray[0, {4, 4}], 3],
    TestID -> "Agree-DensityMatrix"
]

VerificationTest[
    Equal @@ Through[$containerStates["Type"]],
    True,
    TestID -> "Agree-Type"
]

VerificationTest[
    Chop[# - 1] & /@ Through[$containerStates["Purity"]],
    {0, 0, 0},
    TestID -> "Agree-Purity"
]

VerificationTest[
    Equal @@ Through[$containerStates["Amplitude"]],
    True,
    TestID -> "Agree-Amplitude"
]

(* Operations, not only readouts: applying a gate, tensoring and tracing must
   all give the same numbers whatever the input container was. *)

VerificationTest[
    Chop[(QuantumOperator["H", {1}] @ #)["ProbabilitiesList"] - {0.25, 0.25, 0.25, 0.25}] & /@ $containerStates,
    ConstantArray[{0, 0, 0, 0}, 3],
    TestID -> "Agree-apply-Hadamard"
]

VerificationTest[
    Chop[QuantumPartialTrace[#, {1}]["ProbabilitiesList"] - {0.5, 0.5}] & /@ $containerStates,
    ConstantArray[{0, 0}, 3],
    TestID -> "Agree-partial-trace"
]

VerificationTest[
    Through[(QuantumTensorProduct[#, #] & /@ $containerStates)["Dimension"]],
    {16, 16, 16},
    TestID -> "Agree-tensor-product-dimension"
]

VerificationTest[
    Chop[#["Conjugate"]["ProbabilitiesList"] - {0.5, 0., 0., 0.5}] & /@ $containerStates,
    ConstantArray[{0, 0, 0, 0}, 3],
    TestID -> "Agree-Conjugate"
]

(* A QuantityArray computes natively, so its unit survives every operation
   that keeps the amplitudes and is normalized away by every operation that
   forms a ratio.  Both halves of that are worth pinning. *)

VerificationTest[
    Chop[QuantumState[QuantityArray[{1., 0., 0., 1.} / Sqrt[2], "Meters"], QuantumBasis[2]]["ProbabilitiesList"] - {0.5, 0., 0., 0.5}],
    {0, 0, 0, 0},
    TestID -> "QuantityArray-probabilities-are-unit-free"
]

VerificationTest[
    QuantityUnit @ QuantumState[QuantityArray[{1., 0., 0., 1.} / Sqrt[2], "Meters"], QuantumBasis[2]]["Norm"],
    "Meters",
    TestID -> "QuantityArray-Norm-carries-the-unit"
]

(* Formatting reaches the amplitudes through the same route, so a container
   that formats must not emit messages doing it. *)
VerificationTest[
    Head @ ToBoxes @ QuantumState[NumericArray[{1., 0., 0., 1.} / Sqrt[2], "ComplexReal64"], QuantumBasis[2]],
    InterpretationBox,
    TestID -> "Agree-NumericArray-formats"
]

EndTestSection[]


BeginTestSection["QuantumState containers - shape-only tiers"]

(* A lazy container carries no addressable elements, so validity has to come
   from its declared shape.  An unapplied Function of the right arity is the
   cheapest lazy container to build without solving anything. *)

VerificationTest[
    stateQ[Function[{t}, {t, 1 - t, 0, 0}]],
    True,
    TestID -> "Shape-lazy-Function-passes-rank-contract"
]

VerificationTest[
    stateQ[MatrixSymbol["M", {4, 4}]],
    True,
    TestID -> "Shape-symbolic-square-passes-rank-contract"
]

(* A non-square symbolic matrix is neither a vector of amplitudes nor a density
   matrix, so the rank contract rejects it as it always did for explicit ones. *)
VerificationTest[
    stateQ[MatrixSymbol["M", {2, 3}]],
    False,
    TestID -> "Shape-symbolic-nonsquare-rejected"
]

VerificationTest[
    stateQ[{{1, 2, 3}, {4, 5, 6}}],
    False,
    TestID -> "Shape-explicit-nonsquare-rejected"
]

(* A ragged list has no shape at all and must not be mistaken for a vector of
   two elements, which is what Dimensions alone would report. *)
VerificationTest[
    stateQ[{{1, 2}, {3}}],
    False,
    TestID -> "Shape-ragged-list-rejected"
]

VerificationTest[
    stateQ["Register"[3]],
    False,
    TestID -> "Shape-constructor-name-rejected"
]


(* Classifying a state asks whether its amplitudes are all zero and whether they
   are numbers. ArrayAllZeroQ and ArrayNumericQ answer False for a lazy
   container by contract - it has no elements to inspect - so asking them
   directly classified an all-zero net as a pure state, and "Formula" then
   rendered an empty box instead of 0. That is what
   QuantumState[NetInitialize[NetArrayLayer["Output" -> 3]]]["Formula"] hit,
   NetInitialize leaving a bare array layer at zero. The zeros are set
   explicitly here so the test does not rest on that default. *)

zeroNet = NetReplacePart[NetArrayLayer["Output" -> 3], "Array" -> {0., 0., 0.}];

liveNet = NetReplacePart[NetArrayLayer["Output" -> 3], "Array" -> {0.6, 0., 0.8}];

VerificationTest[
    QuantumState[zeroNet]["Formula"],
    RawBoxes[0],
    TestID -> "Container-lazy-zero-formula-is-zero"
]

VerificationTest[
    {QuantumState[zeroNet]["Type"], QuantumState[SparseArray[{0., 0., 0.}]]["Type"]},
    {"Degenerate", "Degenerate"},
    TestID -> "Container-lazy-zero-classifies-as-degenerate"
]

VerificationTest[
    QuantumState[zeroNet]["PureStateQ"],
    False,
    TestID -> "Container-lazy-zero-is-not-pure"
]

(* A net holds Real32 numbers, so the state is numeric whichever container
   carries it. *)
VerificationTest[
    {QuantumState[liveNet]["NumericQ"], QuantumState[liveNet]["NumberQ"]},
    {True, True},
    TestID -> "Container-lazy-numeric-state-is-numeric"
]

(* A non-zero lazy container still renders its terms rather than collapsing. *)
VerificationTest[
    MatchQ[QuantumState[liveNet]["Formula"], RawBoxes[RowBox[{_, _}]]],
    True,
    TestID -> "Container-lazy-nonzero-formula-keeps-its-terms"
]

(* The contract itself is unchanged: a symbolic container cannot be shown to be
   numeric, and must not be materialized into claiming otherwise. *)
VerificationTest[
    QuantumState[{\[FormalA], \[FormalB]}]["NumericQ"],
    False,
    TestID -> "Container-symbolic-is-not-numeric"
]

EndTestSection[]


(* === tier mixing through operations ===

   Applying an operator or a circuit contracts the state tensor against the
   gate tensors, and raw TensorProduct treats a non-explicit container as a
   SCALAR: the unevaluated product then reads downstream as one amplitude of a
   state with the right dimension and wrong contents. Non-explicit operands now
   go through the ArrayContract mixing point, and a non-explicit state folds
   through direct operator composition rather than the tensor network. *)

BeginTestSection["TierMixing"]

$symState = QuantumState[VectorSymbol["mixv", 2]]

VerificationTest[
    With[{r = QuantumOperator["H"][$symState]},
        {
            ArraySymbolicQ[r["State"]],
            ArrayDimensions[r["State"]],
            Chop[N[Normal[ArrayMaterialize[ArrayReplaceAll[r["State"], VectorSymbol["mixv", 2] -> {1., 0.}]]]]] ==
                Chop[N[Normal[QuantumOperator["H"][QuantumState[{1., 0.}]]["StateVector"]]]]
        }
    ],
    {True, {2}, True},
    TestID -> "Mixing-symbolic-state-through-an-operator"
]

VerificationTest[
    With[{r = QuantumCircuitOperator[{"H", "X"}][$symState]},
        {
            ArraySymbolicQ[r["State"]],
            Chop[N[Normal[ArrayMaterialize[ArrayReplaceAll[r["State"], VectorSymbol["mixv", 2] -> {1., 0.}]]]]] ==
                Chop[N[Normal[QuantumCircuitOperator[{"H", "X"}][QuantumState[{1., 0.}]]["StateVector"]]]]
        }
    ],
    {True, True},
    TestID -> "Mixing-symbolic-state-through-a-circuit"
]

(* A deferred contraction has values, so applying a gate may compute them; what
   matters is that the values are the contraction's, not an expression taken
   for an amplitude. *)
VerificationTest[
    With[{d = QuantumState[Inactive[Dot][SparseArray[{{0., 1.}, {1., 0.}}], SparseArray[{1., 0.}]], QuantumBasis[2]]},
        Chop[N[Normal[ArrayMaterialize[QuantumOperator["H"][d]["State"]]]]] ==
            Chop[N[Normal[QuantumOperator["H"][QuantumState[{0., 1.}]]["StateVector"]]]]
    ],
    True,
    TestID -> "Mixing-deferred-state-through-an-operator"
]

(* The mixing route is only for non-explicit CONTAINERS: a scalar state tensor -
   the identity of an empty circuit - is not one, and sending it there made
   PauliStabilizer[QuantumOperator["I"]] round-trip to a projector. *)
VerificationTest[
    Normal[PauliStabilizer[QuantumOperator["I"]]["QuantumOperator"]["Matrix"]],
    {{1, 0}, {0, 1}},
    TestID -> "Mixing-scalar-operand-stays-on-the-explicit-path"
]

EndTestSection[]


(* Measurement and time evolution across tiers: an evolved state is a LAZY
   container (the solver's InterpolatingFunction), so a gate applied before
   binding the time takes the composition fold, and must agree with binding
   the time first. *)

BeginTestSection["TierMixing-evolution-measurement"]

$evolved = QuantumEvolve[QuantumOperator["PauliX"], QuantumState["0"], {\[FormalT], 0, 2 Pi}]

VerificationTest[
    ArrayLazyQ[$evolved["State"]],
    True,
    TestID -> "Mixing-evolved-state-is-lazy"
]

VerificationTest[
    Chop[QuantumMeasurement[QuantumMeasurementOperator["Z"][$evolved[1.]]]["ProbabilitiesList"] -
        {0.2919266077143294, 0.7080733922856707}, 1*^-6],
    {0, 0},
    TestID -> "Mixing-measure-evolved-at-a-time"
]

(* Gate before binding time versus after: the fold reinterpolates, so the two
   agree to interpolation accuracy rather than machine precision. *)
VerificationTest[
    With[{before = QuantumOperator["H"][$evolved]},
        Max @ Abs @ Chop[
            N @ Normal @ before[1.]["StateVector"] -
            N @ Normal @ QuantumOperator["H"][$evolved[1.]]["StateVector"], 1*^-4]
    ],
    0,
    TestID -> "Mixing-gate-commutes-with-time-binding"
]

(* A measurement of a symbolic state builds without the container corruption:
   no unevaluated expression posing as an amplitude. *)
VerificationTest[
    With[{qm = QuantumMeasurementOperator["Z"][QuantumState[VectorSymbol["mv", 2]]]},
        {Head[qm], FreeQ[qm["State"]["State"], _ArrayVector | Wolfram`Arrays`ArrayVector]}
    ],
    {QuantumMeasurement, True},
    TestID -> "Mixing-measure-symbolic-state-builds-clean"
]

EndTestSection[]


(* The matrix constructors take a rank-2 array container of ANY tier. MatrixQ
   was the test and is narrower than they need - False for a NumericArray, a
   MatrixSymbol and a deferred contraction alike - so each of those fell to the
   Diagonal catch-all, which reads a non-atomic argument as a scalar eigenvalue
   and built HoldForm[m] * IdentityMatrix. *)

BeginTestSection["TierMixing-operator-construction"]

VerificationTest[
    {
        Normal @ QuantumOperator[{{1., 2.}, {3., 4.}}]["Matrix"],
        Normal @ QuantumOperator[SparseArray[{{1., 2.}, {3., 4.}}]]["Matrix"],
        Normal @ QuantumOperator[NumericArray[{{1., 2.}, {3., 4.}}]]["Matrix"],
        ArrayMaterialize @ ArrayReplaceAll[
            QuantumOperator[MatrixSymbol["cm", {2, 2}]]["Matrix"],
            MatrixSymbol["cm", {2, 2}] -> {{1., 2.}, {3., 4.}}
        ]
    },
    ConstantArray[{{1., 2.}, {3., 4.}}, 4],
    TestID -> "Mixing-operator-from-a-matrix-of-any-tier"
]

(* A deferred operator matrix contracts and applies exactly. *)
VerificationTest[
    With[{op = QuantumOperator[Inactive[Dot][
            SparseArray[{{0., 1.}, {1., 0.}}], SparseArray[{{1., 0.}, {0., -1.}}]]]},
        {
            Normal @ ArrayMaterialize @ op["Matrix"],
            Chop @ Normal @ ArrayMaterialize @ op[QuantumState[SparseArray[{1., 0.}]]]["State"]
        }
    ],
    {{{0., -1.}, {1., 0.}}, {0, 1.}},
    TestID -> "Mixing-deferred-operator-matrix-applies"
]

(* Widening the guard must not swallow what the Diagonal catch-all is for: a
   scalar, or a bare symbol, is still a diagonal operator and not a matrix. *)
VerificationTest[
    {Normal @ QuantumOperator[2]["Matrix"], Normal @ QuantumOperator[\[FormalZ]]["Matrix"]},
    {{{1, 0}, {0, I}}, {{\[FormalZ], 0}, {0, \[FormalZ]}}},
    TestID -> "Mixing-scalar-still-builds-a-diagonal-operator"
]

(* Rectangular and multi-qudit matrices keep their shapes. *)
VerificationTest[
    {
        Dimensions @ Normal @ QuantumOperator[ConstantArray[1., {2, 4}]]["Matrix"],
        QuantumOperator[SparseArray[IdentityMatrix[4]]]["Dimensions"]
    },
    {{2, 4}, {2, 2, 2, 2}},
    TestID -> "Mixing-rectangular-and-multiqudit-matrices-unchanged"
]

(* Conjugating a deferred state is an Arrays-level fix (ArrayConjugate had no
   deferred clause once deferred trees left the symbolic tier), so it is pinned
   in Arrays/Tests/Regressions.wlt: this suite loads only the QuantumFramework
   working tree and takes Arrays from the installed paclet, which cannot carry
   an unreleased fix. *)

EndTestSection[]

BeginTestSection["QuantumStateContainers - Interpolated matrices"]

(* An operator made of an interpolated matrix M(t) is M(t) at every time, not only at the grid times, and so are its
   adjoint and its products. The data gives slopes, slopes and curvatures, a derivative, a period and values alone. Near the
   ends of its range a periodic interpolant differs most from one through the same values that is not periodic. *)
VerificationTest[
    With[{
        m = Sin[3 #] PauliMatrix[1] + Cos[2 #] PauliMatrix[2] + # ^ 2 PauliMatrix[3] &, grid = Range[0., 1., 0.25],
        x = PauliMatrix[1], times = {0.04, 0.13, 0.4, 0.77, 0.96}
    },
        With[{data = Table[{{s}, m[s], m'[s], m''[s]}, {s, grid}]},
            Map[
                f |-> With[{op = QuantumOperator[f[\[FormalT]]]},
                    With[{at = {qo, time} |-> Normal[qo["Matrix"]] /. \[FormalT] -> time},
                        Max[Abs[Table[{at[op, s] - f[s], at[op["Dagger"], s] - ConjugateTranspose[f[s]], at[QuantumOperator["X"][op], s] - x . f[s]}, {s, times}]]] < 10 ^ -13
                    ]
                ],
                {
                    Interpolation[data[[All, ;; 3]]], Interpolation[data, InterpolationOrder -> 5], Interpolation[data[[All, ;; 3]]]',
                    Interpolation[Table[{s, Cos[2 Pi s] x}, {s, 0., 1., 0.125}], PeriodicInterpolation -> True], Interpolation[data[[All, {1, 2}]]]
                }
            ]
        ]
    ],
    {True, True, True, True, True},
    TestID -> "Container-operator-of-an-interpolated-matrix"
]

(* The amplitudes of a spin as an interpolating function of order 5 are those of the function between the grid times, and so
   are their conjugates; the function itself is within 10^-7 of the amplitudes it samples. *)
VerificationTest[
    With[{amplitudes = {Cos[2 #], Exp[I #] Sin[2 #]} &, s = 0.37},
        With[{f = Interpolation[Table[{{u}, amplitudes[u], amplitudes'[u], amplitudes''[u]}, {u, 0., 1., 0.125}], InterpolationOrder -> 5]},
            With[{state = QuantumState[f[\[FormalT]]]},
                {
                    Max[Abs[(Normal[state["StateVector"]] /. \[FormalT] -> s) - f[s]]] < 10 ^ -14,
                    Max[Abs[(Normal[state["Conjugate"]["StateVector"]] /. \[FormalT] -> s) - Conjugate[f[s]]]] < 10 ^ -14,
                    Max[Abs[f[s] - amplitudes[s]]] < 10 ^ -7
                }
            ]
        ]
    ],
    {True, True, True},
    TestID -> "Container-state-of-order-five-interpolated-amplitudes"
]

(* A periodic interpolant repeats beyond its grid, as an operator, as its adjoint, as a ket and as the conjugate of a ket, for
   values alone and with slopes. *)
VerificationTest[
    With[{
        q = (1 - Cos[2 Pi #]) PauliMatrix[2] &, s = 2.3,
        ket = Interpolation[{{0., {1., 0.}}, {0.5, {0., 1. I}}, {1., {1., 0.}}}, PeriodicInterpolation -> True, InterpolationOrder -> 1]
    },
        Max[Abs[#]] < 10 ^ -14 & /@ Join[
            Catenate[Map[
                f |-> With[{op = QuantumOperator[f[\[FormalT]]]}, {
                    (Normal[op["Matrix"]] /. \[FormalT] -> s) - f[0.3], (Normal[op["Dagger"]["Matrix"]] /. \[FormalT] -> s) - ConjugateTranspose[f[0.3]]
                }],
                {
                    Interpolation[Table[{u, q[u]}, {u, 0., 1., 0.125}], PeriodicInterpolation -> True],
                    Interpolation[N @ Table[{{u}, q[u], q'[u]}, {u, 0, 1, 1 / 4}], PeriodicInterpolation -> True]
                }
            ]],
            With[{state = QuantumState[ket[\[FormalT]]]},
                {(Normal[state["StateVector"]] /. \[FormalT] -> s) - ket[0.3], (Normal[state["Conjugate"]["StateVector"]] /. \[FormalT] -> s) - Conjugate[ket[0.3]]}
            ]
        ]
    ],
    ConstantArray[True, 6],
    TestID -> "Container-periodic-interpolants-beyond-their-grid"
]

(* The amplitudes of a solution are interpolating functions, which D differentiates, at early and late times and at 30 digits,
   and so are the entries of a matrix interpolated from rounded values at uneven times. The derivative obeys the Schrodinger
   equation at a grid time. *)
VerificationTest[
    With[{h = QuantumOperator["X"] + Cos[3 \[FormalT]] QuantumOperator["Z"]},
        Append[
            MapThread[
                {start, precision} |-> With[{state = QuantumEvolve[h, {\[FormalT], start, start + 20}, WorkingPrecision -> precision, AccuracyGoal -> 8, PrecisionGoal -> 8]},
                    With[{amplitudes = Normal[state["StateVector"]]},
                        With[{s = Part[First[First[Cases[amplitudes, _InterpolatingFunction, Infinity, Heads -> True]]["Coordinates"]], 60]},
                            FreeQ[amplitudes, Indexed | Dot] &&
                                Max[Abs[(D[amplitudes, \[FormalT]] + I Normal[h["Matrix"]] . amplitudes) /. \[FormalT] -> s]] < 10 ^ -6
                        ]
                    ]
                ],
                {{0, 10 ^ 5, 0}, {MachinePrecision, MachinePrecision, 30}}
            ],
            With[{times = 10 ^ 5 + Accumulate[1. + Sin[Range[200]] / 2]},
                FreeQ[Normal[QuantumOperator[Interpolation[Table[{s, Sin[s] PauliMatrix[1] + Cos[7 s] PauliMatrix[3]}, {s, times}]][\[FormalT]]]["Matrix"]], Indexed | Dot]
            ]
        ]
    ],
    {True, True, True, True},
    TestID -> "Container-amplitudes-of-a-solution-are-interpolating-functions"
]

(* The derivative of an operator and of a ket made of periodic interpolants is the derivative of those, in the first period and
   in a later one: straight lines and cubics through values, and cubics through values and slopes. *)
VerificationTest[
    With[{
        samples = {a, slopes} |-> Table[If[slopes, {{s}, Cos[2 Pi s] a, - 2 Pi Sin[2 Pi s] a}, {s, Cos[2 Pi s] a}], {s, 0, 1, 1 / 8}],
        x = PauliMatrix[1], ket = {1, I / 2}
    },
        Map[
            f |-> With[{
                op = f[x][\[FormalT]], amplitudes = f[ket][\[FormalT]]
            },
                Max[Abs[Flatten[Table[
                    {
                        (D[Normal[QuantumOperator[op]["Matrix"]], \[FormalT]] /. \[FormalT] -> s) - f[x]'[s],
                        (D[Normal[QuantumState[amplitudes]["StateVector"]], \[FormalT]] /. \[FormalT] -> s) - f[ket]'[s]
                    },
                    {s, {0.2, 2.7}}
                ]]]] < 10 ^ -12
            ],
            {
                a |-> Interpolation[N[samples[a, False]], PeriodicInterpolation -> True, InterpolationOrder -> 1],
                a |-> Interpolation[N[samples[a, False]], PeriodicInterpolation -> True],
                a |-> Interpolation[N[samples[a, True]], PeriodicInterpolation -> True]
            }
        ]
    ],
    {True, True, True},
    TestID -> "Container-derivative-of-a-periodic-interpolant"
]

(* Components of an interpolant that its values and slopes do not determine are differentiable too: the amplitudes of a rotation
   about X solved with InterpolationOrder -> All, and a population that moves as 3 t^2 - 2 t^3, with its first two
   derivatives 3/2 and 0 at the middle. *)
VerificationTest[
    With[{
        amplitudes = Normal[QuantumEvolve[QuantumOperator["X"], {\[FormalT], 0, 1}, InterpolationOrder -> All, MaxStepSize -> 1 / 100]["StateVector"]],
        population = Normal[QuantumState[
            Interpolation[
                Table[{{s}, DiagonalMatrix[{1 - 3 s ^ 2 + 2 s ^ 3, 3 s ^ 2 - 2 s ^ 3}], (6 s - 6 s ^ 2) DiagonalMatrix[{-1, 1}], (6 - 12 s) DiagonalMatrix[{-1, 1}]}, {s, {0., 1.}}],
                InterpolationOrder -> 5
            ][\[FormalT]]
        ]["DensityMatrix"]][[2, 2]]
    },
        {
            Max[Abs[(D[amplitudes, \[FormalT]] /. \[FormalT] -> 0.37) - {- Sin[0.37], - I Cos[0.37]}]] < 10 ^ -6,
            Max[Abs[({population, D[population, \[FormalT]], D[population, {\[FormalT], 2}]} /. \[FormalT] -> 0.5) - {1 / 2, 3 / 2, 0}]] < 10 ^ -12
        }
    ],
    {True, True},
    TestID -> "Container-derivative-of-higher-order-interpolants"
]

(* The velocity of a ket over times so short that its amplitudes round to the same numbers: under t Y from (3, 4)/5 it is
   t (-4, 3)/5 to first order in t. *)
VerificationTest[
    With[{step = 10 ^ -8, ket = {3 Cos[#^2 / 2] - 4 Sin[#^2 / 2], 4 Cos[#^2 / 2] + 3 Sin[#^2 / 2]} / 5 &},
        With[{amplitudes = Normal[QuantumState[
            Interpolation[N[Table[{{s}, ket[s], ket'[s], ket''[s]}, {s, step Range[0, 6]}]], InterpolationOrder -> 5][\[FormalT]]
        ]["StateVector"]]},
            Max[Abs[(D[amplitudes, \[FormalT]] /. \[FormalT] -> N[step]) / step - {-4, 3} / 5]] < 10 ^ -6
        ]
    ],
    True,
    TestID -> "Container-velocity-over-very-short-times"
]

(* A ket with the same value and the same slope at every grid time keeps the slope, however short the steps. *)
VerificationTest[
    With[{step = 10. ^ -13},
        Table[
            With[{f = Interpolation[Table[{{s}, {0.6, 0.8}, {-0.8, 0.6}}, {s, Range[0, 4] step}], PeriodicInterpolation -> periodic]},
                With[{amplitudes = Normal[QuantumState[f[\[FormalT]]]["StateVector"]]},
                    Max[Abs[Table[(D[amplitudes, \[FormalT]] /. \[FormalT] -> s) - f'[s], {s, {step, step / 4}}]]] < 10 ^ -12
                ]
            ],
            {periodic, {False, True}}
        ]
    ],
    {True, True},
    TestID -> "Container-slopes-over-short-steps"
]

(* Values that change by 1 on top of 10^12 are interpolated as the function interpolates them, at every order. *)
VerificationTest[
    Table[
        With[{f = Interpolation[Table[{s, (10. ^ 12 + Boole[s >= 3]) PauliMatrix[1]}, {s, 0, 6}], InterpolationOrder -> order]},
            With[{op = QuantumOperator[f[\[FormalT]], "ParameterSpec" -> {\[FormalT], 0, 6}]},
                Max[Abs[{Normal[op[2.5]["Matrix"]] - f[2.5], (Normal[op["Dagger"]["Matrix"]] /. \[FormalT] -> 2.5) - f[2.5]}]] < 0.01
            ]
        ],
        {order, 0, 3}
    ],
    {True, True, True, True},
    TestID -> "Container-step-on-a-large-constant"
]

(* Entries of an interpolated matrix that a comparison with its values alone, or with its largest entry, would miss: a polynomial
   of degree 7 that meets the cubic through the same values and slopes at both thirds of the step, an entry 10^13 times smaller
   than another, and 55 digits, for a curvature and for the bend of straight lines through values. *)
VerificationTest[
    With[{
        x = PauliMatrix[1], z = PauliMatrix[3],
        g = 1 + 100 # ^ 2 (1 - #) ^ 2 (3 # - 1) (3 # - 2) (1 / 2 + #) &,
        read = {f, s} |-> Normal[QuantumOperator[f[\[FormalT]]]["Matrix"]] /. \[FormalT] -> s
    },
        With[{
            seventh = Interpolation[Table[{{s}, g[s] x, g'[s] x, g''[s] x, Derivative[3][g][s] x}, {s, 0., 1.}], InterpolationOrder -> 7],
            uneven = Interpolation[Table[{{s}, 10. ^ 13 z, x, 0. x}, {s, 0., 5.}], InterpolationOrder -> 5],
            lines = Interpolation[Table[{s, N[(1 + 10 ^ -14 s ^ 2) x, 55]}, {s, 0, 2}], InterpolationOrder -> 1],
            precise = Interpolation[Table[{{s}, N[x, 55], N[10 ^ -14 x, 55], 0 x}, {s, 0, 5}], InterpolationOrder -> 5]
        },
            {
                Max[Abs[read[seventh, 0.5] - g[0.5] x]] < 10 ^ -12,
                Abs[read[uneven, 0.25][[1, 2]] / uneven[0.25][[1, 2]] - 1] < 10 ^ -12,
                Max[Abs[read[precise, 1 / 4] - precise[1 / 4]]] < 10 ^ -48,
                Max[Abs[read[lines, 3 / 2] - lines[3 / 2]]] < 10 ^ -48
            }
        ]
    ],
    {True, True, True, True},
    TestID -> "Container-interpolated-matrix-entries-of-any-size"
]

(* The cubic with the value 0 at every grid time and the slope 1 - 2 t is 1/16 at t = 1/4. Simplifying an operator or a state
   made of it keeps it, and so does taking a ket of two qubits apart by its first qubit. *)
VerificationTest[
    With[{cubic = data |-> Interpolation[Table[{{s}, 0. data, (1. - 2 s) data}, {s, 0., 1., 0.5}], InterpolationOrder -> 3][\[FormalT]]},
        With[{x = PauliMatrix[1], ket = {1., 2., 3., 4.}, at = # /. \[FormalT] -> 0.25 &},
            {
                Max[Abs[at[Normal[FullSimplify[QuantumOperator[cubic[x]]]["Matrix"]]] - x / 16]] < 10 ^ -14,
                Max[Abs[at[Normal[Simplify[QuantumState[cubic[ket]]]["StateVector"]]] - ket / 16]] < 10 ^ -14,
                Max[Abs[at[Normal /@ Through[QuantumState[cubic[ket]]["UnstackOutput"]["StateVector"]]] - Partition[ket, 2] / 16]] < 10 ^ -14
            }
        ]
    ],
    {True, True, True},
    TestID -> "Container-simplify-and-unstack-an-interpolated-state"
]

EndTestSection[]
