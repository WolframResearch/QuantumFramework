(* QuantumEvolve stores the solver's array-valued InterpolatingFunction whole,
   as a lazy array container, instead of splitting it into one scalar
   interpolation per amplitude.  These tests pin that the container is what is
   stored, that reading it agrees with the split form it replaces, and that
   "Expand" -> True still produces the split form. *)

(* ArrayLazyQ and ArrayDimensions below are Wolfram`Arrays` functions named by
   their short names, so that context has to be on $ContextPath when this file
   is read for those names to resolve rather than intern as inert Global
   symbols.  The runner puts it there for every file; naming it here lets this
   one also run under a bare TestReport. *)
Needs["Wolfram`Arrays`"]

BeginTestSection["QuantumEvolve - lazy container"]

$evolved := QuantumEvolve[
    QuantumOperator["PauliX"], {} -> {},
    QuantumState["0"],
    {\[FormalT], 0, 2}
]

$expanded := QuantumEvolve[
    QuantumOperator["PauliX"], {} -> {},
    QuantumState["0"],
    {\[FormalT], 0, 2},
    "Expand" -> True
]

(* The stored amplitudes are one applied InterpolatingFunction, not an array of
   scalar ones: the container's head-of-head is the whole solver result. *)
VerificationTest[
    Head @ Head @ $evolved["State"],
    InterpolatingFunction,
    TestID -> "Evolve-stores-InterpolatingFunction-whole"
]

VerificationTest[
    ArrayLazyQ @ $evolved["State"],
    True,
    TestID -> "Evolve-container-is-lazy"
]

(* The container reports the state's shape without being materialized, which is
   what lets validity and every shape property answer for it. *)
VerificationTest[
    ArrayDimensions @ $evolved["State"],
    {2},
    TestID -> "Evolve-lazy-container-reports-shape"
]

VerificationTest[
    {$evolved["Dimension"], $evolved["StateType"], $evolved["Qudits"]},
    {2, "Vector", 1},
    TestID -> "Evolve-lazy-state-answers-shape-properties"
]

(* The evolution parameter survives into the state, so the state is callable. *)
VerificationTest[
    {$evolved["ParameterArity"], Length @ $evolved["Parameters"]},
    {1, 1},
    TestID -> "Evolve-lazy-state-keeps-its-parameter"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - lazy and expanded agree"]

(* Binding the parameter evaluates the array-valued function once and gives an
   ordinary explicit state, which is the dominant usage. *)
VerificationTest[
    Head @ $evolved[1.]["State"],
    SparseArray,
    TestID -> "Evolve-bound-state-is-explicit"
]

(* Under a PauliX Hamiltonian from |0>, the populations are cos^2 t and sin^2 t.
   The tolerance is the solver's, not the container's: both routes interpolate
   the same NDSolve grid. *)
VerificationTest[
    Max @ Abs[$evolved[1.]["ProbabilitiesList"] - {Cos[1.] ^ 2, Sin[1.] ^ 2}] < 10 ^ -5,
    True,
    TestID -> "Evolve-lazy-matches-closed-form"
]

VerificationTest[
    Max @ Abs[$expanded[1.]["ProbabilitiesList"] - {Cos[1.] ^ 2, Sin[1.] ^ 2}] < 10 ^ -5,
    True,
    TestID -> "Evolve-expanded-matches-closed-form"
]

(* The two routes agree with each other far more tightly than either agrees
   with the closed form, since they share the solver's grid and differ only in
   how the interpolation is arranged. *)
VerificationTest[
    Max @ Abs[$evolved[1.]["ProbabilitiesList"] - $expanded[1.]["ProbabilitiesList"]] < 10 ^ -6,
    True,
    TestID -> "Evolve-lazy-equals-expanded"
]

VerificationTest[
    Max @ Abs[$evolved[0.3]["ProbabilitiesList"] - $expanded[0.3]["ProbabilitiesList"]] < 10 ^ -6,
    True,
    TestID -> "Evolve-lazy-equals-expanded-off-grid"
]

(* "Expand" -> True restores the pre-container form: an array of scalar
   interpolations rather than one applied InterpolatingFunction. *)
VerificationTest[
    Head @ Head @ $expanded["State"],
    Symbol,
    TestID -> "Evolve-Expand-splits-per-amplitude"
]

VerificationTest[
    ArrayLazyQ @ $expanded["State"],
    False,
    TestID -> "Evolve-Expand-container-is-not-lazy"
]

(* Norm is preserved by unitary evolution on both routes. *)
VerificationTest[
    Abs[$evolved[1.7]["Norm"] - 1] < 10 ^ -5,
    True,
    TestID -> "Evolve-lazy-preserves-norm"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - open-system and operator routes"]

(* A Lindblad evolution produces a density-matrix state; the container has to
   report a square shape for the state to be a valid matrix state. *)
VerificationTest[
    Block[{r = QuantumEvolve[
        QuantumOperator["PauliZ"], {QuantumOperator["PauliX"]} -> {0.4},
        QuantumState["0"],
        {\[FormalT], 0, 1}
    ]},
        {r["StateType"], ArrayDimensions[r["State"]]}
    ],
    {"Matrix", {2, 2}},
    TestID -> "Evolve-Lindblad-lazy-matrix-state"
]

(* A decohering evolution drives the state toward the maximally mixed one, so
   purity falls below 1 and trace is preserved. *)
VerificationTest[
    Block[{r = QuantumEvolve[
        QuantumOperator["PauliZ"], {QuantumOperator["PauliX"]} -> {0.4},
        QuantumState["0"],
        {\[FormalT], 0, 1}
    ][1.]},
        {r["Purity"] < 1, Abs[Total[r["ProbabilitiesList"]] - 1] < 10 ^ -5}
    ],
    {True, True},
    TestID -> "Evolve-Lindblad-decoheres"
]

(* With no state given, the solve produces the propagator as an operator; the
   square-shape branch has to recognize the lazy container as square. *)
VerificationTest[
    Block[{u = QuantumEvolve[QuantumOperator["PauliX"], {} -> {}, None, {\[FormalT], 0, 2}]},
        {Head[u], u["OutputDimension"], u["InputDimension"]}
    ],
    {QuantumOperator, 2, 2},
    TestID -> "Evolve-propagator-is-an-operator"
]

(* The propagator at t reproduces MatrixExp[-I X t] applied to |0>. *)
VerificationTest[
    Block[{u = QuantumEvolve[QuantumOperator["PauliX"], {} -> {}, None, {\[FormalT], 0, 2}]},
        Max @ Abs[
            Normal[(u[1.] @ QuantumState["0"])["ProbabilitiesList"]] - {Cos[1.] ^ 2, Sin[1.] ^ 2}
        ] < 10 ^ -5
    ],
    True,
    TestID -> "Evolve-propagator-matches-closed-form"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - phase-space picture"]

(* Evolving a phase-space state with a symbolic time returns a phase-space state
   carrying the time, not an unevaluated DSolveValue with QuantumEvolve::error.
   The evolution is the linear system W'[t] = R.W[t] with a time-independent rate
   matrix R, so its closed form is the matrix exponential. *)

VerificationTest[
    With[{ev = QuantumEvolve[QuantumOperator["Z"], QuantumPhaseSpaceTransform[QuantumState[{1, 1}/Sqrt[2]]], \[FormalT]]},
        {Head[ev], ev["Picture"]}
    ],
    {QuantumState, "PhaseSpace"},
    TestID -> "Evolve-phase-space-symbolic-time"
]

(* The evolved quasiprobability vector equals exp(R t) W(0) with R the transition
   rate matrix, for real time. *)
VerificationTest[
    With[{
        ev = QuantumEvolve[QuantumOperator["Z"], QuantumPhaseSpaceTransform[QuantumState[{1, 1}/Sqrt[2]]], \[FormalT]],
        rate = Normal @ HamiltonianTransitionRate[QuantumOperator["Z"]],
        w0 = Normal @ QuantumPhaseSpaceTransform[QuantumState[{1, 1}/Sqrt[2]]]["StateVector"]
    },
        Simplify[Normal[ev["StateVector"]] - MatrixExp[\[FormalT] rate] . w0, Element[\[FormalT], Reals]]
    ],
    {0, 0, 0, 0},
    TestID -> "Evolve-phase-space-matches-matrix-exponential"
]

(* A dense state with a symbolic time still evolves, on the unchanged solver path. *)
VerificationTest[
    Head @ QuantumEvolve[QuantumOperator["Z"], QuantumState[{1, 1}/Sqrt[2]], \[FormalT]],
    QuantumState,
    TestID -> "Evolve-dense-symbolic-time-still-works"
]

(* A phase-space state with a time interval still integrates numerically. *)
VerificationTest[
    With[{ev = QuantumEvolve[QuantumOperator["Z"], QuantumPhaseSpaceTransform[QuantumState[{1, 1}/Sqrt[2]]], {\[FormalT], 0, 1}]},
        {Head[ev], ev["Picture"]}
    ],
    {QuantumState, "PhaseSpace"},
    TestID -> "Evolve-phase-space-time-interval-still-works"
]

(* A numerically integrated density matrix carries roundoff that can fail
   PhysicalQ, and so can the state "Physical" repairs it into. Reading its
   probabilities must not ask the repaired state for "Weights" again, which
   recursed until $RecursionLimit on this driven, damped five-level ladder. *)
VerificationTest[
    Module[{b = QuantumOperator[DiagonalMatrix[Sqrt[Range[4]], 1], {1}, 5], h, rho, p},
        h = (-Pi/5) (b["Dagger"] @ b["Dagger"] @ b @ b) + ((Pi/12) (1 - Cos[2 Pi \[FormalT]/12])/2) (b + b["Dagger"]);
        rho = QuantumEvolve[h, {b} -> {1/100000}, QuantumState[UnitVector[5, 1], 5], {\[FormalT], 0, 12}];
        p = rho[12]["ProbabilitiesList"];
        {Length[p], Chop[Total[p] - 1, 1*^-8], 0.96 < p[[2]] < 0.97}
    ],
    {5, 0, True},
    TestID -> "Evolve-Lindblad-probabilities-of-a-roundoff-state-do-not-recurse"
]

(* A jump operator on a subsystem acts as the identity on the rest. Damped Jaynes-Cummings
   with cavity loss: in the one-excitation sector the population of |e,0> is
   e^(-k t/2) (cos w t + k/(4 w) sin w t)^2 with w = sqrt(g^2 - k^2/16). *)
VerificationTest[
    Module[{n = 12, g = 1., k = 0.05, w, a, sm, h, psi0, rho},
        w = Sqrt[g ^ 2 - k ^ 2 / 16];
        a = QuantumOperator[DiagonalMatrix[Sqrt[Range[n - 1]], 1], {2}, n];
        sm = QuantumOperator[{{0, 1}, {0, 0}}, {1}];
        h = g (sm["Dagger"] @ a + sm @ a["Dagger"]);
        psi0 = QuantumState[UnitVector[2 n, n + 1], {2, n}];
        rho = QuantumEvolve[h, {a} -> {k}, psi0, {\[FormalT], 0, 2}];
        Abs[rho[2]["ProbabilitiesList"][[n + 1]] - Exp[-k] (Cos[2 w] + k / (4 w) Sin[2 w]) ^ 2] < 10 ^ -5
    ],
    True,
    TestID -> "Evolve-Lindblad-jump-on-a-subsystem"
]

(* Loss on both modes of a NOON state, with jump operators built on the full space through
   a nine-dimensional identity: the coherence between |n,0> and |0,n> decays as
   e^(-n t) / 2 at unit rates. *)
VerificationTest[
    Module[{d = 9, n = 8, t = -Log[0.9], a, a1, a2, psi, rho},
        a = DiagonalMatrix[Sqrt[Range[d - 1]], 1];
        a1 = QuantumTensorProduct[QuantumOperator[a, {1}, d], QuantumOperator[IdentityMatrix[d], {2}]];
        a2 = QuantumTensorProduct[QuantumOperator[IdentityMatrix[d], {1}], QuantumOperator[a, {2}, d]];
        psi = QuantumState[(UnitVector[d ^ 2, n d + 1] + UnitVector[d ^ 2, n + 1]) / Sqrt[2.], {d, d}];
        rho = QuantumEvolve[0. (a1["Dagger"] @ a1), {a1, a2} -> {1., 1.}, psi, {\[FormalT], 0, t}];
        {a1["Dimensions"], Abs[Abs[Normal[rho[t]["DensityMatrix"]][[n d + 1, n + 1]]] - Exp[-n t] / 2] < 10 ^ -6}
    ],
    {{9, 9, 9, 9}, True},
    TestID -> "Evolve-Lindblad-two-mode-loss-at-a-composite-cutoff"
]

(* Above $QuantumEvolveSparseThreshold unknowns the numeric solve keeps its operators
   sparse, splitting a time-dependent one into numeric arrays with time-dependent
   coefficients; lowering the threshold puts small systems on that route. Under
   H = cos(t) X from |0>, the population of |1> is sin(sin t)^2. *)
VerificationTest[
    Block[{$QuantumEvolveSparseThreshold = 0},
        Abs[QuantumEvolve[QuantumOperator[Cos[\[FormalT]] PauliMatrix[1]], QuantumState["0"], {\[FormalT], 0, 2}][2]["ProbabilitiesList"][[2]] - Sin[Sin[2.]] ^ 2] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-time-dependent-sparse-matches-closed-form"
]

(* An entry can hold an exact and an inexact multiple of the same time factor, which Plus
   keeps apart; both reach the sparse route. A DRAG-corrected pi pulse on a five-level
   transmon gives the same final state on both routes. *)
VerificationTest[
    Module[{b = QuantumOperator[DiagonalMatrix[Sqrt[Range[4]], 1], {1}, 5], env, h, final},
        env = (Pi / 12) (1 - Cos[2 Pi \[FormalT] / 12]);
        h = (-Pi / 5) (b["Dagger"] @ b["Dagger"] @ b @ b) + 0.03 (b["Dagger"] @ b) + (env / 2) (b + b["Dagger"]) -
            (0.7 D[env, \[FormalT]] / (-4 Pi / 5)) (I (b["Dagger"] - b));
        final[] := Normal @ QuantumEvolve[h, QuantumState[UnitVector[5, 1], 5], {\[FormalT], 0, 12}][12]["StateVector"];
        Max @ Abs[Block[{$QuantumEvolveSparseThreshold = 0}, final[]] - final[]] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-time-dependent-sparse-keeps-exact-and-inexact-terms"
]

VerificationTest[
    Module[{a = QuantumOperator[DiagonalMatrix[Sqrt[Range[5]], 1], {1}, 6], h, rho, ref},
        h = 0.25 (a["Dagger"] @ a["Dagger"] @ a @ a) + (0.7 Cos[\[FormalT]]) (a + a["Dagger"]);
        rho = Block[{$QuantumEvolveSparseThreshold = 0}, QuantumEvolve[h, {a} -> {0.2}, QuantumState[UnitVector[6, 1], 6], {\[FormalT], 0, 3}]];
        ref = QuantumEvolve[h, {a} -> {0.2}, QuantumState[UnitVector[6, 1], 6], {\[FormalT], 0, 3}, "MergeInterpolatingFunctions" -> False];
        Max @ Abs[Normal[rho[3]["DensityMatrix"]] - Normal[ref[3]["DensityMatrix"]]] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-Lindblad-time-dependent-sparse-matches-dense-route"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - short pulses"]

(* A pi pulse of width 0.01 at t = 50 in [0, 100], under H = Omega(t) X / 2: step control
   steps over it unless the integration restarts at times read off the time
   dependence. Captured, the population of |1> at t = 100 is 1. *)
$piPulse[omega_] := QuantumEvolve[(omega / 2) QuantumOperator["X"], QuantumState["0"], {\[FormalT], 0, 100}][100]["ProbabilitiesList"][[2]]

VerificationTest[
    Quiet[$piPulse[(Pi / (Sqrt[2 Pi] 0.0025)) Exp[-(\[FormalT] - 50) ^ 2 / (2 0.0025 ^ 2)]], General::munfl] > 1 - 10 ^ -6,
    True,
    TestID -> "Evolve-short-Gaussian-pulse-captured"
]

VerificationTest[
    $piPulse[Piecewise[{{Pi / 0.01, Abs[\[FormalT] - 50] < 0.005}}, 0]] > 1 - 10 ^ -6,
    True,
    TestID -> "Evolve-short-square-pulse-captured"
]

(* Each discontinuity is crossed at its own time, and restarts sit between discontinuities and
   across exponential profiles: nothing for a smooth drive, a crossing for the single edge of a
   step, crossings at both edges of a window with a restart halfway across it, and restarts at
   the centre of a Gaussian and two and four standard deviations either side. *)
VerificationTest[
    Map[
        With[{events = Cases[First @ QuantumEvolve[QuantumOperator[# PauliMatrix[1]], QuantumState["0"], {\[FormalT], 0, 10}, "ReturnEquations" -> True], _WhenEvent]},
            Cases[events, WhenEvent[_ == x_, #] :> Round[x, 10 ^ -6]] & /@ {"RestartIntegration", "CrossDiscontinuity"}
        ] &,
        {Cos[\[FormalT]], UnitStep[\[FormalT] - 3], Piecewise[{{1, 3 < \[FormalT] < 4}}, 0], Exp[-(\[FormalT] - 5) ^ 2 / 2 / 0.01]}
    ],
    {{{}, {}}, {{}, {3}}, {{7 / 2}, {3, 4}}, {{23 / 5, 24 / 5, 5, 26 / 5, 27 / 5}, {}}},
    TestID -> "Evolve-restart-times"
]

(* A solution whose grid repeats the time of a discontinuity, with a different value on
   each side, expands to the same state on both sides of it: just past the pulse edge and
   at the end. *)
VerificationTest[
    Module[{h = (Piecewise[{{Pi / 0.01, Abs[\[FormalT] - 50] < 0.005}}, 0] / 2) QuantumOperator["X"], lazy, expanded},
        lazy = QuantumEvolve[h, QuantumState["0"], {\[FormalT], 0, 100}];
        expanded = QuantumEvolve[h, QuantumState["0"], {\[FormalT], 0, 100}, "Expand" -> True];
        Max @ Abs[Flatten[Table[Normal[expanded[x]["StateVector"]] - Normal[lazy[x]["StateVector"]], {x, {50.006, 50.01, 60., 100.}}]]] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-Expand-across-a-discontinuity"
]

(* Through the same pulse, a time tau after its first edge and up to its last, the state is
   {Cos[Omega tau / 2], -I Sin[Omega tau / 2]} with Omega = Pi / 0.01, and the expanded state
   follows it on both sides of each edge: NDSolve brackets each edge of this pulse by grid times
   about 1e-12 apart, and the interpolation runs on either side are kept apart. *)
VerificationTest[
    With[{expanded = QuantumEvolve[(Piecewise[{{Pi / 0.01, Abs[\[FormalT] - 50] < 0.005}}, 0] / 2) QuantumOperator["X"], QuantumState["0"], {\[FormalT], 0, 100}, "Expand" -> True]},
        Max @ Abs[Flatten[Table[
            Normal[expanded[x]["StateVector"]] - With[{tau = Clip[x, {49.995, 50.005}] - 49.995}, {Cos[Pi / 0.01 tau / 2], - I Sin[Pi / 0.01 tau / 2]}],
            {x, {49.9949, 49.9950001, 49.9951, 50.0049, 50.0051}}
        ]]] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-Expand-inside-a-pulse-matches-closed-form"
]

(* Issue #1945: a square pulse of area 2 Pi on [100, 600], read before its time is bound. NDSolve
   crosses each edge by a pair of grid times, 128 rounding errors apart, that carry slightly
   different values, and the amplitudes, rebuilt from the solution's values and derivatives,
   follow the solution through them: the norm stays 1 to the solver's tolerance on both sides of
   each edge. *)
VerificationTest[
    With[{amplitudes = Normal @ QuantumEvolve[(Piecewise[{{0, \[FormalT] < 100}, {0, \[FormalT] > 600}}, 2 Pi 2*^-3] / 2) QuantumOperator["X"], QuantumState["0"], {\[FormalT], 0, 700}]["StateVector"]},
        Max @ Abs[Map[Norm[amplitudes /. \[FormalT] -> #] &, Union[Subdivide[0., 700., 267], {99.999, 100.001, 599.999, 600.001}]] - 1] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-lazy-read-normalized-across-pulse-edges"
]

(* Through the same pulse, the state vector and, under dephasing, the density matrix read before
   the time is bound are the solution itself: they agree with the state at each bound time to
   rounding. *)
VerificationTest[
    With[{
        h = (Piecewise[{{0, \[FormalT] < 100}, {0, \[FormalT] > 600}}, 2 Pi 2*^-3] / 2) QuantumOperator["X"],
        times = Union[Subdivide[0., 700., 267], {99.999, 100.001, 599.999, 600.001}]
    },
        With[{
            pure = QuantumEvolve[h, QuantumState["0"], {\[FormalT], 0, 700}],
            mixed = QuantumEvolve[h, {QuantumOperator["Z"]} -> {0.01}, QuantumState["0"], {\[FormalT], 0, 700}]
        },
            Thread[{
                Max @ Abs @ Flatten @ Map[(Normal[pure["StateVector"]] /. \[FormalT] -> #) - Normal[pure[#]["StateVector"]] &, times],
                Max @ Abs @ Flatten @ Map[(Normal[mixed["DensityMatrix"]] /. \[FormalT] -> #) - Normal[mixed[#]["DensityMatrix"]] &, times]
            } < 10 ^ -12]
        ]
    ],
    {True, True},
    TestID -> "Evolve-lazy-read-is-the-solution-across-pulse-edges"
]

(* An interpolant that Interpolation builds by its default method from 41 values of cos and sin,
   at unit scale, at 1e-9, and with one component at each, is no cubic Hermite interpolant of its
   values and derivatives, and a state holding one reads as that interpolant, each component to
   rounding of its own scale. *)
VerificationTest[
    Map[
        Function[scale, With[{interpolant = Interpolation[{#, scale {Cos[#], I Sin[#]}} & /@ Subdivide[0., 10., 40]]},
            With[{amplitudes = Normal @ QuantumState[interpolant[\[FormalT]]]["StateVector"]},
                Max[Map[Abs[(amplitudes /. \[FormalT] -> #) - interpolant[#]] / scale &, Subdivide[0., 10., 997]]] < 10 ^ -12
            ]
        ]],
        {{1, 1}, {10 ^ -9, 10 ^ -9}, {1, 10 ^ -9}}
    ],
    {True, True, True},
    TestID -> "Evolve-lazy-read-keeps-an-interpolant-of-values"
]

(* A pi pulse of width 0.01 a million time units from the time origin, where the middle of a
   step, as rounded, lies measurably off its exact middle: read before its time is bound, the
   state keeps its norm 1 to the solver's tolerance through the pulse. *)
VerificationTest[
    With[{amplitudes = Normal @ QuantumEvolve[((Pi / 0.01) Boole[Abs[\[FormalT] - (10 ^ 6 + 50)] < 0.005] / 2) QuantumOperator["X"], QuantumState["0"], {\[FormalT], 10 ^ 6, 10 ^ 6 + 100}]["StateVector"]},
        Max @ Abs[Map[Norm[amplitudes /. \[FormalT] -> #] &, 10 ^ 6 + Union[Subdivide[0., 100., 200], 50 + Subdivide[-0.01, 0.01, 40]]] - 1] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-lazy-read-normalized-far-from-the-time-origin"
]

(* With no initial state, the propagator of the #1945 pulse is unitary through both edges, read with
   the time bound and before it is: its singular values stay 1 to the solver's tolerance, while the
   propagator NDSolve gives has grid times at each edge and within 2e-11 of it on either
   side. *)
VerificationTest[
    With[{
        u = QuantumEvolve[(Piecewise[{{0, \[FormalT] < 100}, {0, \[FormalT] > 600}}, 2 Pi 2*^-3] / 2) QuantumOperator["X"], None, {\[FormalT], 0, 700}],
        times = Union[Subdivide[0., 700., 267], {99.999, 100.001, 599.999, 600.001}]
    },
        With[{lazy = Normal[u["Matrix"]]},
            Thread[{
                Max @ Map[Abs[SingularValueList[Normal[u[#]["Matrix"]], Tolerance -> 0] - 1] &, times],
                Max @ Map[Abs[SingularValueList[lazy /. \[FormalT] -> #, Tolerance -> 0] - 1] &, times]
            } < 10 ^ -6]
        ]
    ],
    {True, True},
    TestID -> "Evolve-propagator-unitary-across-pulse-edges"
]

(* With a weak constant Y added to the same pulse the propagator is no longer symmetric. Read with
   the time bound and before it is, it is NDSolve's own entry for entry, through both edges. *)
VerificationTest[
    With[{
        args = {(Piecewise[{{0, \[FormalT] < 100}, {0, \[FormalT] > 600}}, 2 Pi 2*^-3] / 2) QuantumOperator["X"] + 0.003 QuantumOperator["Y"], None, {\[FormalT], 0, 700}},
        times = Union[Subdivide[0., 700., 267], {99.999, 100.001, 599.999, 600.001}]
    },
        With[{u = QuantumEvolve @@ args, solution = QuantumEvolve @@ Append[args, "ReturnSolution" -> True]},
            With[{lazy = Normal[u["Matrix"]]},
                Thread[{
                    Max @ Abs @ Flatten @ Map[Normal[u[#]["Matrix"]] - solution[#] &, times],
                    Max @ Abs @ Flatten @ Map[(lazy /. \[FormalT] -> #) - solution[#] &, times]
                } < 10 ^ -12]
            ]
        ]
    ],
    {True, True},
    TestID -> "Evolve-propagator-is-the-solution-across-pulse-edges"
]

(* The propagator of a pi pulse of width 0.01 a million time units from the time origin, where the
   rounding of a time, about 1e-10, is large against the 1e-12 tolerance of the Hermite check, stays
   unitary through the pulse, read with the time bound and before it is. *)
VerificationTest[
    With[{
        u = QuantumEvolve[((Pi / 0.01) Boole[Abs[\[FormalT] - (10 ^ 6 + 50)] < 0.005] / 2) QuantumOperator["X"], None, {\[FormalT], 10 ^ 6, 10 ^ 6 + 100}],
        times = 10 ^ 6 + Union[Subdivide[0., 100., 200], 50 + Subdivide[-0.01, 0.01, 40]]
    },
        With[{lazy = Normal[u["Matrix"]]},
            Thread[{
                Max @ Map[Abs[SingularValueList[Normal[u[#]["Matrix"]], Tolerance -> 0] - 1] &, times],
                Max @ Map[Abs[SingularValueList[lazy /. \[FormalT] -> #, Tolerance -> 0] - 1] &, times]
            } < 10 ^ -6]
        ]
    ],
    {True, True},
    TestID -> "Evolve-propagator-unitary-far-from-the-time-origin"
]

(* Under dephasing the propagator is a superoperator, whose entries "Undouble" rearranges. Applied
   to |0><0| through the same pulse, it gives the density matrix the state's own evolution does. *)
VerificationTest[
    With[{
        h = (Piecewise[{{0, \[FormalT] < 100}, {0, \[FormalT] > 600}}, 2 Pi 2*^-3] / 2) QuantumOperator["X"],
        rho = QuantumState[{{1, 0}, {0, 0}}],
        times = {50., 99.999, 100.001, 350., 599.999, 600.001, 650.}
    },
        With[{
            u = QuantumEvolve[h, {QuantumOperator["Z"]} -> {0.01}, None, {\[FormalT], 0, 700}],
            mixed = QuantumEvolve[h, {QuantumOperator["Z"]} -> {0.01}, rho, {\[FormalT], 0, 700}]
        },
            Max @ Abs @ Flatten @ Map[Normal[u[#][rho]["DensityMatrix"]] - Normal[mixed[#]["DensityMatrix"]] &, times] < 10 ^ -5
        ]
    ],
    True,
    TestID -> "Evolve-dephased-propagator-matches-state-across-pulse-edges"
]

(* An event that resets the propagator to the identity at t = 1 repeats that time on the grid. The
   propagator, read with the time bound and before it is, is NDSolve's own, which takes the value
   before the reset at t = 1 itself. *)
VerificationTest[
    With[{
        args = {QuantumOperator["X"], None, {\[FormalT], 0, 2}, "AdditionalEquations" -> {WhenEvent[\[FormalT] == 1, \[FormalS][\[FormalT]] -> IdentityMatrix[2]]}},
        times = Union[Subdivide[0., 2., 40], {0.999999, 1., 1.000001}]
    },
        With[{u = QuantumEvolve @@ args, solution = QuantumEvolve @@ Append[args, "ReturnSolution" -> True]},
            With[{lazy = Normal[u["Matrix"]]},
                Thread[{
                    Max @ Abs @ Flatten @ Map[Normal[u[#]["Matrix"]] - solution[#] &, times],
                    Max @ Abs @ Flatten @ Map[(lazy /. \[FormalT] -> #) - solution[#] &, times]
                } < 10 ^ -12]
            ]
        ]
    ],
    {True, True},
    TestID -> "Evolve-propagator-with-a-reset-is-the-solution"
]

(* InterpolationOrder -> All gives NDSolve a "Local Taylor series" interpolant. It is told apart by
   its method, and the propagator is built from it with no derivative of an interpolant taken on the
   way. *)
VerificationTest[
    With[{args = {(Piecewise[{{0, \[FormalT] < 100}, {0, \[FormalT] > 600}}, 2 Pi 2*^-3] / 2) QuantumOperator["X"], None, {\[FormalT], 0, 700}, InterpolationOrder -> All}},
        With[{solution = QuantumEvolve @@ Append[args, "ReturnSolution" -> True]},
            {
                Head[QuantumEvolve @@ args],
                hermiteInterpolantQ[solution],
                Trace[QuantumEvolve @@ args, HoldPattern[Derivative[1][_InterpolatingFunction]]] === {}
            }
        ]
    ],
    {QuantumOperator, False, True},
    TestID -> "Evolve-propagator-local-taylor-series-builds"
]

(* With "MergeInterpolatingFunctions" -> False the initial state sits at the start of the
   time range: a Rabi flop over [-1, 1] leaves cos^2 2 in |0>. *)
VerificationTest[
    Abs[QuantumEvolve[QuantumOperator["X"], QuantumState["0"], {\[FormalT], -1, 1}, "MergeInterpolatingFunctions" -> False][1]["ProbabilitiesList"][[1]] - Cos[2.] ^ 2] < 10 ^ -6,
    True,
    TestID -> "Evolve-unmerged-route-starts-at-the-range-start"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - restart times"]

(* Under H = Omega(t) X / 2 from |0>, the drive commutes with itself at all times, so the
   population of |1> after it is Sin[A / 2] ^ 2, with A the area under Omega. A Gaussian narrow
   enough to fit inside the steps NDSolve takes before it is captured only through its restart
   times. At machine precision such a Gaussian underflows far from its centre, which NDSolve
   reports with General::munfl. *)
$excited[omega_, {t0_, t1_}, opts___] := QuantumEvolve[(omega / 2) QuantumOperator["X"], QuantumState["0"], {\[FormalT], t0, t1}, opts][t1]["ProbabilitiesList"][[2]]

$gaussian[area_, centre_, sigma_] := area / (Sqrt[2 Pi] sigma) Exp[-(\[FormalT] - centre) ^ 2 / (2 sigma ^ 2)]

(* A pi/2 square pulse from the start of the range, written as a product of step functions of
   which Boole[t >= 0] has no edge inside the range, then a Gaussian pi/2 pulse half the range
   later: A = Pi. The dense, sparse and unmerged routes solve the same equations; NDSolve cannot
   see into the right-hand side of the unmerged one. *)
$squareThenGaussian = (Pi / 2) Boole[\[FormalT] >= 0] Boole[\[FormalT] <= 1] + $gaussian[Pi / 2, 50, 0.025];

VerificationTest[
    Abs[$excited[$squareThenGaussian, {0, 100}] - 1] < 10 ^ -6,
    True,
    {General::munfl},
    TestID -> "Evolve-square-from-range-start-then-Gaussian"
]

VerificationTest[
    Abs[Block[{$QuantumEvolveSparseThreshold = 0}, $excited[$squareThenGaussian, {0, 100}]] - 1] < 10 ^ -6,
    True,
    {General::munfl},
    TestID -> "Evolve-square-from-range-start-then-Gaussian-sparse"
]

VerificationTest[
    Abs[$excited[$squareThenGaussian, {0, 100}, "MergeInterpolatingFunctions" -> False] - 1] < 10 ^ -6,
    True,
    {General::munfl},
    TestID -> "Evolve-square-from-range-start-then-Gaussian-unmerged"
]

VerificationTest[
    Abs[$excited[(Pi / 2) UnitStep[\[FormalT]] UnitStep[1 - \[FormalT]] + $gaussian[Pi / 2, 50, 0.025], {0, 100}] - 1] < 10 ^ -6,
    True,
    {General::munfl},
    TestID -> "Evolve-UnitStep-square-from-range-start-then-Gaussian"
]

(* A Gaussian pi/2 pulse, then a pi/2 square pulse that ends where the range ends: A = Pi. *)
VerificationTest[
    Abs[$excited[$gaussian[Pi / 2, 50, 0.025] + (Pi / 2) Boole[\[FormalT] >= 99] Boole[\[FormalT] <= 100], {0, 100}] - 1] < 10 ^ -6,
    True,
    {General::munfl},
    TestID -> "Evolve-square-ending-at-range-end"
]

(* A square pulse whose edges are the two ends of the range, pi/2 spread over all of it, under a
   Gaussian pi/2 pulse at its middle: A = Pi. *)
VerificationTest[
    Abs[$excited[(Pi / 200) Boole[\[FormalT] >= 0] Boole[\[FormalT] <= 100] + $gaussian[Pi / 2, 50, 0.025], {0, 100}] - 1] < 10 ^ -6,
    True,
    {General::munfl},
    TestID -> "Evolve-square-over-the-whole-range"
]

(* The two raised-cosine pi/2 windows of width 20 of QuTiP issue #1265, each a product of two
   Boole factors, the first from the start of the range, then a Gaussian pi/4 pulse after a long
   wait, evolved as a density matrix: A = 5 Pi / 4. *)
VerificationTest[
    With[{window = Function[centre, With[{x = \[FormalT] - centre}, (Pi / 2) / 20 (1 + Cos[2 Pi x / 20]) Boole[x + 20 / 2. > 0] Boole[- x + 20 / 2. > 0]]]},
        Abs[
            QuantumEvolve[((window[10.] + window[70.] + $gaussian[Pi / 4, 300, 0.05]) / 2) QuantumOperator["X"], QuantumState["0"]["MatrixState"], {\[FormalT], 0, 400}][400]["ProbabilitiesList"][[2]] -
                Sin[5 Pi / 8] ^ 2
        ] < 10 ^ -6
    ],
    True,
    {General::munfl},
    TestID -> "Evolve-raised-cosine-windows-then-Gaussian"
]

(* A drive Omega E^(I delta t) detuned by delta, on a narrow window written as one condition,
   whose two edges are the two roots of one switching function. In the frame of the drive the
   window is a constant Rabi problem: P1 = Omega^2 / (Omega^2 + delta^2) Sin[Sqrt[Omega^2 + delta^2] w / 2] ^ 2. *)
VerificationTest[
    With[{w = 0.001, omega = Pi / 0.001, delta = Pi / 0.001},
        With[{window = Abs[\[FormalT] - 50] < w / 2},
            Abs[
                QuantumEvolve[
                    QuantumOperator[{{0, Piecewise[{{omega Exp[I delta \[FormalT]], window}}, 0]}, {Piecewise[{{omega Exp[- I delta \[FormalT]], window}}, 0], 0}} / 2],
                    QuantumState["0"],
                    {\[FormalT], 0, 100}
                ][100]["ProbabilitiesList"][[2]] -
                    omega ^ 2 / (omega ^ 2 + delta ^ 2) Sin[Sqrt[omega ^ 2 + delta ^ 2] w / 2] ^ 2
            ] < 10 ^ -6
        ]
    ],
    True,
    TestID -> "Evolve-detuned-narrow-window"
]

(* A pi pulse of 10 ns with the time in seconds, and a pi pulse of width 0.01 a million time
   units from the time origin: each window is short against its distance from the origin, and
   P1 = 1 after it. *)
VerificationTest[
    Abs[$excited[(Pi / 1*^-8) Boole[Abs[\[FormalT] - 5*^-5] < 0.5*^-8], {0, 1*^-4}] - 1] < 10 ^ -6,
    True,
    TestID -> "Evolve-nanosecond-pulse-in-seconds"
]

VerificationTest[
    Abs[$excited[(Pi / 0.01) Boole[Abs[\[FormalT] - (10 ^ 6 + 50)] < 0.005], {10 ^ 6, 10 ^ 6 + 100}] - 1] < 10 ^ -6,
    True,
    TestID -> "Evolve-pulse-far-from-the-time-origin"
]

(* A three-level transmon in the frame rotating at its qubit frequency, anharmonicity
   alpha / 2 Pi = -200 MHz with time in ns, from its ground state: a pi pulse windowed on [0, 16]
   as a product of Boole factors, a 1000 ns idle, then a Gaussian pi pulse of sigma 4 ns. The
   reference integrates each pulse alone, at WorkingPrecision 40 and 30, and carries the state
   across the idle by its exact phases; it agrees with a WorkingPrecision 50 solve to 1e-15. The
   leaked |2> amplitude keeps turning through the idle, and NDSolve's default tolerances leave an
   error near 1e-6 over the 1100 ns, against an error of order one if the second pulse is
   stepped over. *)
VerificationTest[
    Module[{alpha = -2 Pi 2 / 10, sigma = 4, window = 16, idle = 1000, centre, end, a, h0, hd, first, second, pulse, reference},
        a = {{0, 1, 0}, {0, 0, Sqrt[2]}, {0, 0, 0}};
        h0 = alpha / 2 ConjugateTranspose[a] . ConjugateTranspose[a] . a . a;
        hd = (a + ConjugateTranspose[a]) / 2;
        centre = window + idle + 48;
        end = centre + 48;
        first = Pi / (sigma Sqrt[2 Pi] Erf[window / (2 Sqrt[2] sigma)]) Exp[-(\[FormalT] - window / 2) ^ 2 / (2 sigma ^ 2)];
        second = Pi / (Sqrt[2 Pi] sigma) Exp[-(\[FormalT] - centre) ^ 2 / (2 sigma ^ 2)];
        pulse[drive_, psi0_, {ta_, tb_}, wp_] := Block[{psi},
            NDSolveValue[{psi'[\[FormalT]] == -I (h0 + drive hd) . psi[\[FormalT]], psi[ta] == psi0}, psi[tb], {\[FormalT], ta, tb},
                WorkingPrecision -> wp, PrecisionGoal -> wp / 2, AccuracyGoal -> wp / 2, MaxStepSize -> 1 / 20, MaxSteps -> Infinity
            ]
        ];
        reference = Abs[pulse[second, Exp[-I Diagonal[h0] idle] pulse[first, {1, 0, 0}, {0, window}, 40], {window + idle, end}, 30]] ^ 2;
        Max @ Abs[
            QuantumEvolve[QuantumOperator[h0 + (first Boole[\[FormalT] >= 0] Boole[\[FormalT] <= window] + second) hd], QuantumState[{1, 0, 0}], {\[FormalT], 0, end}][end]["ProbabilitiesList"] -
                reference
        ] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-transmon-window-idle-Gaussian"
]

(* A Gaussian pi pulse of sigma 0.01 given as samples 0.0025 apart, beside a constant energy
   offset that only shifts the phase. No restart times are read off data, and its samples lie
   closer together than the steps NDSolve may take, which QuantumEvolve says. With MaxStepSize at
   the sample spacing the pulse is captured: P1 = Sin[A / 2] ^ 2, with A the trapezoidal area of
   the samples, which their linear interpolation integrates exactly. *)
VerificationTest[
    With[{samples = Join[{{0., 0.}}, Table[{x, Pi / (Sqrt[2 Pi] 0.01) Exp[-(x - 10) ^ 2 / (2 0.01 ^ 2)]}, {x, 9.95, 10.05, 0.0025}], {{20., 0.}}]},
        With[{
            h = (Interpolation[samples, InterpolationOrder -> 1][\[FormalT]] / 2) QuantumOperator["X"] + QuantumOperator["I"],
            area = Total[Differences[samples[[All, 1]]] MovingAverage[samples[[All, 2]], 2]]
        },
            QuantumEvolve[h, QuantumState["0"], {\[FormalT], 0, 20}, "ReturnEquations" -> True];
            Abs[QuantumEvolve[h, QuantumState["0"], {\[FormalT], 0, 20}, MaxStepSize -> 0.0025][20]["ProbabilitiesList"][[2]] - Sin[area / 2] ^ 2] < 10 ^ -6
        ]
    ],
    True,
    {QuantumEvolve::pulsedata},
    TestID -> "Evolve-sampled-pulse-names-MaxStepSize"
]

(* Floor[1 / (t - 50)] jumps at 50 + 1 / k for every integer k, times that accumulate at 50, so
   its discontinuities are not a list of times; QuantumEvolve says so, and crosses only t = 50,
   the one time Reduce lists. *)
VerificationTest[
    Cases[
        First @ QuantumEvolve[(Floor[1 / (\[FormalT] - 50)] / 2) QuantumOperator["X"], QuantumState["0"], {\[FormalT], 0, 100}, "ReturnEquations" -> True],
        WhenEvent[_ == x_, action_] :> {Round[x, 10 ^ -6], action}
    ],
    {{50, "CrossDiscontinuity"}},
    {QuantumEvolve::pulseedges},
    TestID -> "Evolve-accumulating-discontinuities-are-named"
]

(* A smooth drive has no discontinuity and no exponential profile, so no restart times: under
   Omega = 2 Cos[3 t] the population of |1> at t = 10 is Sin[Sin[30] / 3] ^ 2. *)
VerificationTest[
    {
        Abs[$excited[2 Cos[3 \[FormalT]], {0, 10}] - Sin[Sin[30.] / 3] ^ 2] < 10 ^ -6,
        Cases[First @ QuantumEvolve[Cos[3 \[FormalT]] QuantumOperator["X"], QuantumState["0"], {\[FormalT], 0, 10}, "ReturnEquations" -> True], _WhenEvent]
    },
    {True, {}},
    TestID -> "Evolve-smooth-drive-has-no-restart-times"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - malformed input"]

(* A call that fits none of QuantumEvolve's forms returns a Failure at once, with a
   message naming the argument at fault. TimeConstrained turns a call that rewrites
   itself without end into a failed test instead of a stalled run. First of a Failure
   is its tag. *)

$sigmaMinus = QuantumOperator[{{0, 1}, {0, 0}}];

VerificationTest[
    With[{f = TimeConstrained[QuantumEvolve[QuantumOperator["Z"], {foo[2]} -> {1}, QuantumState["1"], \[FormalT]], 10, {"TIMEOUT"}]},
        {First[f], f["MessageParameters"]}
    ],
    {"InvalidJumpOperators", {{foo[2]}}},
    {QuantumEvolve::jump},
    TestID -> "Evolve-nonoperator-jump-fails"
]

VerificationTest[
    First @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], foo[2] -> 1, QuantumState["1"], \[FormalT]], 10, {"TIMEOUT"}],
    "InvalidJumpOperators",
    {QuantumEvolve::jump},
    TestID -> "Evolve-nonoperator-jump-rule-fails"
]

VerificationTest[
    First @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus, foo} -> {1, 1}, QuantumState["1"], \[FormalT]], 10, {"TIMEOUT"}],
    "InvalidJumpOperators",
    {QuantumEvolve::jump},
    TestID -> "Evolve-mixed-jump-list-fails"
]

(* Through the observable form the Failure comes back as it is. *)
VerificationTest[
    First @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], {foo} -> {1}, QuantumOperator["X"], \[FormalT]], 10, {"TIMEOUT"}],
    "InvalidJumpOperators",
    {QuantumEvolve::jump},
    TestID -> "Evolve-observable-form-returns-the-failure"
]

VerificationTest[
    First @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], QuantumState["1"], {\[FormalT], 0, T}], 10, {"TIMEOUT"}],
    "InvalidArguments",
    {QuantumEvolve::args},
    TestID -> "Evolve-symbolic-time-range-fails"
]

VerificationTest[
    First @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {1}, "1", \[FormalT]], 10, {"TIMEOUT"}],
    "InvalidArguments",
    {QuantumEvolve::args},
    TestID -> "Evolve-string-state-fails"
]

(* Rates go in a rule with the jump operators, never as a separate argument. *)
VerificationTest[
    First @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus}, {1}, QuantumState["1"], \[FormalT]], 10, {"TIMEOUT"}],
    "InvalidArguments",
    {QuantumEvolve::args},
    TestID -> "Evolve-positional-rates-fail"
]

VerificationTest[
    First @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {1}, QuantumState["1"], \[FormalT], 5], 10, {"TIMEOUT"}],
    "InvalidArguments",
    {QuantumEvolve::args},
    TestID -> "Evolve-extra-argument-fails"
]

(* A rate list of the wrong length is refused, neither padded with unit rates nor cut. *)
VerificationTest[
    With[{f = QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus, $sigmaMinus} -> {\[FormalG]}, QuantumState["1"], \[FormalT]]},
        {First[f], f["MessageParameters"]}
    ],
    {"InvalidRates", {{\[FormalG]}, 2}},
    {QuantumEvolve::rates},
    TestID -> "Evolve-too-few-rates-fail"
]

VerificationTest[
    First @ QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {1, 2}, QuantumState["1"], \[FormalT]],
    "InvalidRates",
    {QuantumEvolve::rates},
    TestID -> "Evolve-too-many-rates-fail"
]

VerificationTest[
    First @ QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {{1, 0}, {0, 1}}, QuantumState["1"], \[FormalT]],
    "InvalidRates",
    {QuantumEvolve::rates},
    TestID -> "Evolve-rate-matrix-of-the-wrong-size-fails"
]

(* An option in the second argument is an option, not a jump operator. *)
VerificationTest[
    Length @ TimeConstrained[QuantumEvolve[QuantumOperator["Z"], "ReturnEquations" -> True], 10, {"TIMEOUT"}],
    3,
    TestID -> "Evolve-options-without-a-state"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - Lindblad forms"]

(* Amplitude damping of |1> by sigma-minus at rate g: the excited population decays as
   Exp[-g t] whether the rate is a rule, folded into the jump operator, or given as a
   1 by 1 rate matrix. *)
$dampingClosedForm = {{1 - Exp[-\[FormalG] \[FormalT]], 0}, {0, Exp[-\[FormalG] \[FormalT]]}};

VerificationTest[
    Simplify[
        Normal[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {\[FormalG]}, QuantumState["1"], \[FormalT]]["DensityMatrix"]] - $dampingClosedForm,
        \[FormalG] > 0
    ],
    {{0, 0}, {0, 0}},
    TestID -> "Evolve-damping-closed-form"
]

VerificationTest[
    Simplify[
        {
            Normal[QuantumEvolve[QuantumOperator["Z"], {Sqrt[\[FormalG]] $sigmaMinus}, QuantumState["1"], \[FormalT]]["DensityMatrix"]],
            Normal[QuantumEvolve[QuantumOperator["Z"], $sigmaMinus -> \[FormalG], QuantumState["1"], \[FormalT]]["DensityMatrix"]],
            Normal[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {{\[FormalG]}}, QuantumState["1"], \[FormalT]]["DensityMatrix"]]
        } - {$dampingClosedForm, $dampingClosedForm, $dampingClosedForm},
        \[FormalG] > 0
    ],
    ConstantArray[0, {3, 2, 2}],
    TestID -> "Evolve-damping-rate-forms-agree"
]

(* No rates means a unit rate for each jump operator. *)
VerificationTest[
    Normal[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {}, QuantumState["1"], \[FormalT]]["DensityMatrix"]] ===
        Normal[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus}, QuantumState["1"], \[FormalT]]["DensityMatrix"]] ===
        Normal[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {1}, QuantumState["1"], \[FormalT]]["DensityMatrix"]],
    True,
    TestID -> "Evolve-no-rates-are-unit-rates"
]

(* The damped state relaxes to the ground state |0>. *)
VerificationTest[
    Limit[
        Simplify[Normal[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {\[FormalG]}, QuantumState["1"], \[FormalT]]["DensityMatrix"]], \[FormalG] > 0],
        \[FormalT] -> Infinity,
        Assumptions -> \[FormalG] > 0
    ],
    {{1, 0}, {0, 0}},
    TestID -> "Evolve-damping-relaxes-to-the-ground-state"
]

(* A numeric time range reproduces the closed form. *)
VerificationTest[
    Max @ Abs[
        Normal[QuantumEvolve[QuantumOperator["Z"], {$sigmaMinus} -> {1 / 2}, QuantumState["1"], {\[FormalT], 0, 3}][3]["DensityMatrix"]] -
            N[$dampingClosedForm /. {\[FormalG] -> 1 / 2, \[FormalT] -> 3}]
    ] < 10 ^ -6,
    True,
    TestID -> "Evolve-damping-numeric-time-matches-closed-form"
]

(* Without jump operators a symbolic time gives the unitary closed form. *)
VerificationTest[
    Simplify[Normal[QuantumEvolve[QuantumOperator["X"], QuantumState["0"], \[FormalT]]["StateVector"]] - {Cos[\[FormalT]], -I Sin[\[FormalT]]}],
    {0, 0},
    TestID -> "Evolve-symbolic-time-unitary"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - Interpolated drives"]

(* A spin-1/2 driven on resonance in the laboratory frame: w Z/2 + W(t) (Cos[w t] X + Sin[w t] Y)/2.
   In the frame rotating at w only W(t) X/2 is left, which commutes with itself at all times, so the
   state is Exp[-I w t Z/2] . Exp[-I A X/2] . |0>, with A the area of the envelope W: the Bloch vector turns by A. (For a
   drive g(t) X, without the factor 1/2, it turns by twice the area of g.) The area under
   the parabola through (0, 0), (T/2, m) and (T, 0) is 2 m T/3. Straight lines through the three
   points have the area m T/2, and the carrier is not resolved by them at all. *)
$parabola[m_, T_] := ListInterpolation[{0., m, 0.}, {{0., T / 2, T}}, InterpolationOrder -> 2]
$rotating[w_, envelope_] := w / 2 QuantumOperator["Z"] + envelope / 2 (Cos[w \[FormalT]] QuantumOperator["X"] + Sin[w \[FormalT]] QuantumOperator["Y"])
$resonantState[w_, area_, T_] := MatrixExp[- I w T / 2 PauliMatrix[3]] . MatrixExp[- I area / 2 PauliMatrix[1]] . {1, 0}

VerificationTest[
    Table[
        Norm[Normal[QuantumEvolve[$rotating[7., $parabola[m, 2][\[FormalT]]], {\[FormalT], 0, 2},
            "MergeInterpolatingFunctions" -> merge, AccuracyGoal -> 10, PrecisionGoal -> 10][2.]["StateVector"]] - $resonantState[7., 4 m / 3, 2.]] < 10 ^ -7,
        {m, {0.6, 2.5}}, {merge, {True, False}}
    ],
    {{True, True}, {True, True}},
    TestID -> "Evolve-curved-envelope-area-theorem"
]

(* Two spins driven independently, by envelopes known at different times: the state is a product, and
   each spin turns by the area of its own envelope. *)
VerificationTest[
    With[{
        f = ListInterpolation[{0., 2., 0.}, {{0., 0.5, 1.}}, InterpolationOrder -> 1],
        g = ListInterpolation[{0., 3., 1., 0.}, {{0., 0.3, 0.7, 1.}}, InterpolationOrder -> 1]
    },
        Norm[
            Normal[QuantumEvolve[f[\[FormalT]] QuantumOperator["X", {1}] + g[\[FormalT]] QuantumOperator["X", {2}], {\[FormalT], 0, 1},
                AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["StateVector"]] -
            Flatten[KroneckerProduct[{Cos[1.], - I Sin[1.]}, {Cos[1.4], - I Sin[1.4]}]]
        ] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-drives-on-different-grids"
]

(* The propagator of a commuting family is the exponential of the area, and is unitary; a drive that is
   read at another time, f(t/2), has the area of the stretched envelope. *)
VerificationTest[
    With[{u = Normal[QuantumEvolve[$parabola[1.5, 1][\[FormalT] / 2] QuantumOperator["XX"], None, {\[FormalT], 0, 2},
        AccuracyGoal -> 10, PrecisionGoal -> 10][2.]["Matrix"]]},
        {Norm[u - MatrixExp[- 2. I KroneckerProduct[PauliMatrix[1], PauliMatrix[1]]]] < 10 ^ -7, Norm[ConjugateTranspose[u] . u - IdentityMatrix[4]] < 10 ^ -7}
    ],
    {True, True},
    TestID -> "Evolve-propagator-of-a-stretched-envelope"
]

(* Spontaneous emission with a rate that varies in time leaves the excited population Exp[-area of the
   rate] and the coherence Exp[-area/2] of what they were, 1/2 each, whether the rate is given or, as it is nowhere
   negative, its square root is folded into the jump operator. *)
VerificationTest[
    With[{rate = $parabola[3., 1][\[FormalT]], lower = QuantumOperator[{{0, 1}, {0, 0}}], h = QuantumOperator["I"]},
        Map[
            Max[Abs[Normal[QuantumEvolve[h, #, QuantumState["+"], {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["DensityMatrix"]] -
                {{1 - Exp[-2.] / 2, Exp[-1.] / 2}, {Exp[-1.] / 2, Exp[-2.] / 2}}]] < 10 ^ -7 &,
            {{lower} -> {rate}, {Sqrt[rate] lower}}
        ]
    ],
    {True, True},
    TestID -> "Evolve-interpolated-decay-rate"
]

(* The returned equations, their sparse arrays made dense, turn the spins by the area of the envelope in
   NDSolveValue. Merged, the two nonzero matrix elements share one interpolating function; apart, each has its own. *)
VerificationTest[
    Table[
        With[{equations = ReplaceAll[
            QuantumEvolve[$parabola[1.2, 1][\[FormalT]] QuantumOperator["X"], {\[FormalT], 0, 1}, "MergeInterpolatingFunctions" -> merge, "ReturnEquations" -> True],
            a_SparseArray :> Normal[a]
        ]},
            {
                Norm[(NDSolveValue @@ equations)[1.] - {Cos[0.8], - I Sin[0.8]}] < 10 ^ -5,
                Count[equations, _InterpolatingFunction[_], Infinity]
            }
        ],
        {merge, {True, False}}
    ],
    {{True, 1}, {True, 2}},
    TestID -> "Evolve-returned-equations-of-an-interpolated-drive"
]

(* With the interpolating functions kept apart, a small system whose Hamiltonian depends on time without
   any of them is solved too: the area under t is T^2/2. *)
VerificationTest[
    Abs[QuantumEvolve[\[FormalT] QuantumOperator["X"], {\[FormalT], 0, 1}, "MergeInterpolatingFunctions" -> False][1.]["ProbabilitiesList"][[1]] - Cos[0.5] ^ 2] < 10 ^ -6,
    True,
    TestID -> "Evolve-separate-interpolation-of-a-small-system"
]

(* A pulse that falls as 53 (1 - t)^52 has area 1. Expanded in powers of t its terms are larger than 10^16 and cancel, so the
   pulse keeps its factors in every form of the equation. *)
VerificationTest[
    With[{ramp = ListInterpolation[{0., 1.}, {{0., 1.}}, InterpolationOrder -> 1]},
        Table[
            Norm[Normal[QuantumEvolve[53 (1 - ramp[\[FormalT]]) ^ 52 QuantumOperator["X"], {\[FormalT], 0, 1}, "MergeInterpolatingFunctions" -> merge][1.]["StateVector"]] -
                {Cos[1.], - I Sin[1.]}] < 10 ^ -6,
            {merge, {True, False}}
        ]
    ],
    {True, True},
    TestID -> "Evolve-steep-polynomial-pulse-area"
]

(* Every level of a 24-level system has its own fluctuating frequency, as one dephasing operator with 24 different time
   dependences: the coherence of levels j and k falls as Exp[-(area of (f_j - f_k)^2)/2] and the populations stay. *)
VerificationTest[
    With[{d = 24, ramp = ListInterpolation[{0., 1.}, {{0., 1.}}, InterpolationOrder -> 1]},
        With[{slopes = N[Range[d] / d], functions = Table[ListInterpolation[{0., N[j / d]}, {{0., 1.}}, InterpolationOrder -> 1][\[FormalT]], {j, d}]},
            Max[Abs[
                Normal[QuantumEvolve[
                    QuantumOperator[IdentityMatrix[d], {1}, d], {QuantumOperator[DiagonalMatrix[functions], {1}, d]},
                    QuantumState[ConstantArray[1 / Sqrt[d], d], d], {\[FormalT], 0, 1}
                ][1.]["DensityMatrix"]] - Exp[- Outer[Subtract, slopes, slopes] ^ 2 / 6] / d
            ]] < 10 ^ -6
        ]
    ],
    True,
    TimeConstraint -> 10,
    TestID -> "Evolve-dephasing-with-many-time-dependences"
]

(* A sparse Hamiltonian may be stored with a value other than 0 for the entries it does not list: f(t) I + X written so gives
   the phase Exp[-I area] and the rotation of X. *)
VerificationTest[
    With[{f = $parabola[1., 1][\[FormalT]]},
        Norm[Normal[QuantumEvolve[QuantumOperator[SparseArray[{{1, 1} -> f, {2, 2} -> f}, {2, 2}, 1]], {\[FormalT], 0, 1}][1.]["StateVector"]] -
            Exp[-2. I / 3] {Cos[1.], - I Sin[1.]}] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-sparse-Hamiltonian-with-a-background"
]

(* At 40 digits the area 2/3 of the parabola turns the spin to 20 digits: every number in the equation keeps the precision of
   the solve. *)
VerificationTest[
    With[{pulse = ListInterpolation[SetPrecision[{0, 1, 0}, 55], {SetPrecision[{0, 1 / 2, 1}, 55]}, InterpolationOrder -> 2]},
        Norm[
            Normal[QuantumEvolve[pulse[\[FormalT]] QuantumOperator["X"], QuantumState["0"], {\[FormalT], 0, 1},
                WorkingPrecision -> 40, AccuracyGoal -> 24, PrecisionGoal -> 24][1]["StateVector"]] - {Cos[2 / 3], - I Sin[2 / 3]}
        ] < 10 ^ -20
    ],
    True,
    TestID -> "Evolve-interpolated-drive-at-40-digits"
]

(* For H = g(t) X the Bloch vector rotates about x by twice the area under g, here a product of 14 factors, which has 16384
   terms when it is expanded. *)
VerificationTest[
    With[{g = Times @@ Table[1 + Sin[k #], {k, 14}] &},
        With[{area = NIntegrate[g[s], {s, 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10]},
            Norm[
                Normal[QuantumEvolve[g[\[FormalT]] QuantumOperator["X"], {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["StateVector"]] -
                {Cos[area], - I Sin[area]}
            ] < 10 ^ -6
        ]
    ],
    True,
    TimeConstraint -> 10,
    TestID -> "Evolve-drive-that-is-a-product-of-many-factors"
]

(* The equations returned are those given to NDSolveValue, with sparse arrays made lists. Solving them gives the rotation by the
   area 2/3. A small system holds the interpolating function once if merged and else in both entries of X, and one above the
   sparse threshold once. *)
VerificationTest[
    With[{
        pulse = ListInterpolation[{0., 1., 0.}, {{0., 0.5, 1.}}, InterpolationOrder -> 2],
        count = Count[#, _InterpolatingFunction[_], Infinity] &
    },
        Table[
            Block[{$QuantumEvolveSparseThreshold = threshold},
                With[{
                    returned = QuantumEvolve[pulse[\[FormalT]] QuantumOperator["X"], {\[FormalT], 0, 1},
                        "MergeInterpolatingFunctions" -> merge, "ReturnEquations" -> True] /. array_SparseArray :> Normal[array],
                    solved = Block[{NDSolveValue},
                        NDSolveValue[equations_, __] := count[equations];
                        QuantumEvolve[pulse[\[FormalT]] QuantumOperator["X"], {\[FormalT], 0, 1},
                            "MergeInterpolatingFunctions" -> merge, "ReturnSolution" -> True]
                    ]
                },
                    {
                        Norm[(NDSolveValue @@ returned)[1.] - {Cos[2 / 3], - I Sin[2 / 3]}] < 10 ^ -6,
                        count[First[returned]],
                        solved
                    }
                ]
            ],
            {threshold, {0, 1024}}, {merge, {True, False}}
        ]
    ],
    {{{True, 1, 1}, {True, 1, 1}}, {{True, 1, 1}, {True, 2, 2}}},
    TestID -> "Evolve-returned-equations-are-those-solved"
]

(* A window of width 10^-4 opened on a ramp, with the ramp as data: the area of the pulse of height 10^4 is the value of the
   ramp at the middle of the window. The ramp is read at one time or two, and stands before the window, in an exponent with it,
   in the value of a Piecewise, in the condition that opens the window, as a positive factor of its argument, or in the square of a field with a constant part. *)
VerificationTest[
    With[{
        ramp = ListInterpolation[{0., 1.}, {{0., 1.}}, InterpolationOrder -> 1][\[FormalT]],
        half = ListInterpolation[{0., 1.}, {{0., 1.}}, InterpolationOrder -> 1][\[FormalT] / 2], middle = 6283 / 20000, w = 1 / 20000
    },
        With[{open = Abs[\[FormalT] - middle] < w},
            Map[
                With[{ket = Normal[QuantumEvolve[10 ^ 4 First[#] QuantumOperator["X"], {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["StateVector"]]},
                    Norm[ket - {Cos[Last[#]], - I Sin[Last[#]]}] < 10 ^ -6
                ] &,
                {
                    {(1 - ramp) Boole[open], 1 - middle},
                    {Exp[(1 - ramp) Boole[open]] - 1, 10 ^ 4 Exp[1 - middle] 2 Sinh[w] - 1},
                    {Exp[(ramp - half) Boole[open]] - 1, 4 10 ^ 4 Exp[middle / 2] Sinh[w / 2] - 1},
                    {Piecewise[{{ramp - half, open}}], middle / 2},
                    {Boole[open && ramp < 2], 1},
                    {UnitStep[(w ^ 2 - (\[FormalT] - middle) ^ 2) (1 + ramp)], 1},
                    {Boole[(w ^ 2 - (\[FormalT] - middle) ^ 2) (1 + ramp) > 0], 1},
                    {UnitStep[(w ^ 2 - (\[FormalT] - middle) ^ 2) Max[0, 3 / 2 - ramp]], 1},
                    {Boole[(w ^ 2 - (\[FormalT] - middle) ^ 2) Max[0, 3 / 2 - ramp] > 0], 1},
                    {Boole[(1 + ramp) (\[FormalT] - middle) ^ 2 / w ^ 2 < 1 + ramp], 1},
                    {Boole[(\[FormalT] - middle) ^ 2 / w ^ 2 + (ramp - half - middle / 2) ^ 2 < 1], 1},
                    {10 (1 - half) Boole[(\[FormalT] - middle) ^ 2 / (w / 10) ^ 2 < ramp], (1 - middle / 2) Sqrt[middle]},
                    With[{width = w / 5 Sqrt[middle / 2]}, {
                        10 ^ -4 (1 / 2 + 500 (1 - ramp) Boole[(\[FormalT] - middle) ^ 2 / (w / 5) ^ 2 < half]) ^ 2,
                        1 / 4 + 2 width (500 (1 - middle) + 500 ^ 2 ((1 - middle) ^ 2 + width ^ 2 / 3))
                    }]
                }
            ]
        ]
    ],
    ConstantArray[True, 13],
    TestID -> "Evolve-short-window-on-an-interpolated-ramp"
]

(* A step function of several arguments is the product of its steps: a window of width 10^-4 and height 10^4 in the first
   argument has the area 1. A square wave between data and 0 is restarted at each of its edges. *)
VerificationTest[
    With[{ramp = ListInterpolation[{0., 1.}, {{0., 1.}}, InterpolationOrder -> 1][\[FormalT]], window = (1 / 20000) ^ 2 - (\[FormalT] - 6283 / 20000) ^ 2},
        Append[
            Map[
                Norm[Normal[QuantumEvolve[10 ^ 4 #[window, 1 + ramp] QuantumOperator["X"], {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["StateVector"]] -
                    {Cos[1.], - I Sin[1.]}] < 10 ^ -6 &,
                {UnitStep, HeavisideTheta}
            ],
            Max[Abs[
                Cases[
                    QuantumEvolve[SquareWave[{ramp, 0}, 2 \[FormalT] + 1 / 5] QuantumOperator["X"], {\[FormalT], 0, 1}, "ReturnEquations" -> True],
                    HoldPattern[WhenEvent[_ == time_, "CrossDiscontinuity"]] :> time,
                    Infinity
                ] - {0.15, 0.4, 0.65, 0.9}
            ]] < 10 ^ -12
        ]
    ],
    {True, True, True},
    TestID -> "Evolve-step-functions-of-time-and-data"
]

(* The time is the first parameter that the Hamiltonian declares, or else the jump operator, whether the Hamiltonian is an operator or a superoperator, with
   unit rates, other rates and a matrix of rates. A spin driven into dephasing at the rate (u X)^2 loses its polarization
   along Z as Exp[-2 u^3/3]. *)
VerificationTest[
    With[{h = QuantumOperator["X"], hv = QuantumOperator[v PauliMatrix[3], "ParameterSpec" -> {v, 0, 2}], jump = QuantumOperator[u PauliMatrix[1], "ParameterSpec" -> {u, 0, 1}]},
        {
            Table[
                Last[QuantumEvolve[op, jumps, QuantumState["0"], "ReturnEquations" -> True]],
                {op, {h, QuantumOperator["Hamiltonian"[h]], hv, QuantumOperator["Hamiltonian"[hv]]}}, {jumps, {{jump}, {jump} -> {2}, {jump} -> {{1}}}}
            ],
            With[{rho = Normal[QuantumEvolve[I QuantumOperator["Liouvillian"[None, {jump}]], QuantumState["0"], {u, 0, 1}][1.]["DensityMatrix"]]},
                Abs[rho[[1, 1]] - rho[[2, 2]] - Exp[-2 / 3]] < 10 ^ -6
            ]
        }
    ],
    {{{u, u, u}, {u, u, u}, {v, v, v}, {v, v, v}}, True},
    TestID -> "Evolve-time-declared-by-the-operators"
]

(* A triangular drive along X, given as a periodic matrix with the area 1/2 in each period and half of that in half a period,
   turns the spin through whole periods and through two and a half. *)
VerificationTest[
    With[{drive = Interpolation[{{0., 0. PauliMatrix[1]}, {0.5, 1. PauliMatrix[1]}, {1., 0. PauliMatrix[1]}}, PeriodicInterpolation -> True, InterpolationOrder -> 1]},
        Table[
            Norm[Normal[QuantumEvolve[QuantumOperator[drive[\[FormalT]]], {\[FormalT], 0, T}, MaxStepSize -> 0.05, AccuracyGoal -> 10, PrecisionGoal -> 10][N[T]]["StateVector"]] -
                {Cos[T / 2], - I Sin[T / 2]}] < 10 ^ -6,
            {T, {2, 5 / 2}}
        ]
    ],
    {True, True},
    TestID -> "Evolve-periodic-drive-over-several-periods"
]
(* The jump operator f(t) X flips the spin at the rate f^2, so the population of the other state grows to (1 - Exp[-2 A])/2, A
   the area 8/15 of f^2. f is held as the entry that the sparse matrix does not list. *)
VerificationTest[
    With[{f = ListInterpolation[{0., 1., 0.}, {{0., 0.5, 1.}}, InterpolationOrder -> 2][\[FormalT]]},
        Abs[
            Normal[QuantumEvolve[QuantumOperator["I"], {QuantumOperator[SparseArray[{{1, 1} -> 0, {2, 2} -> 0}, {2, 2}, f]]},
                QuantumState["1"], {\[FormalT], 0, 1}][1.]["DensityMatrix"]][[1, 1]] - (1 - Exp[-16 / 15]) / 2
        ] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-sparse-jump-operator-with-a-background"
]

(* The same jump operator with the data and the solve at 40 digits and more. *)
VerificationTest[
    With[{f = ListInterpolation[SetPrecision[{0, 1, 0}, 55], {SetPrecision[{0, 1 / 2, 1}, 55]}, InterpolationOrder -> 2][\[FormalT]]},
        Abs[
            Normal[QuantumEvolve[QuantumOperator["I"], {QuantumOperator[SparseArray[{{1, 1} -> 0, {2, 2} -> 0}, {2, 2}, f]]},
                QuantumState["1"], {\[FormalT], 0, 1}, WorkingPrecision -> 40, AccuracyGoal -> 24, PrecisionGoal -> 24][1]["DensityMatrix"]][[1, 1]] -
            (1 - Exp[-16 / 15]) / 2
        ] < 10 ^ -20
    ],
    True,
    TestID -> "Evolve-sparse-jump-operator-at-40-digits"
]

(* A Hamiltonian matrix given as one interpolating function keeps the slopes it was given. t (1 - t) (1 - 2 t)^2 X is zero at
   the three grid times, and its area 1/30 comes from the slopes alone. *)
VerificationTest[
    With[{h = Interpolation[Table[{{s}, 0. PauliMatrix[1], (1. - 2 s) PauliMatrix[1]}, {s, 0., 1., 0.5}], InterpolationOrder -> 5]},
        Norm[
            Normal[QuantumEvolve[QuantumOperator[h[\[FormalT]]], {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["StateVector"]] -
            {Cos[1 / 30], - I Sin[1 / 30]}
        ] < 10 ^ -8
    ],
    True,
    TestID -> "Evolve-matrix-drive-given-by-its-slopes"
]

(* The Hamiltonian A'(t), with A(t) = a(t) n.sigma an interpolating function, gives exactly the rotation by A(1) - A(0). *)
VerificationTest[
    With[{axis = {1, 2, 2} / 3., angle = Sin[3. #] + # ^ 2 &},
        With[{generator = Sum[axis[[k]] PauliMatrix[k], {k, 3}]},
            With[{a = Interpolation[Table[{{s}, angle[s] generator, angle'[s] generator}, {s, 0., 1., 0.25}]]},
                Norm[
                    Normal[QuantumEvolve[QuantumOperator[a'[\[FormalT]]], {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["StateVector"]] -
                    MatrixExp[- I (angle[1.] - angle[0.]) generator, {1., 0.}]
                ] < 10 ^ -7
            ]
        ]
    ],
    True,
    TestID -> "Evolve-derivative-of-a-rotation-angle"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - Rates below zero and generators"]

(* The equation of a density matrix is linear in the rates, also where a rate is negative, as the rates of
   a time-local master equation with memory are at some times. Under the rates 1/2, 1/2, -Tanh[t]/2 of the
   Pauli operators (Hall, Cresser, Li and Andersson, Phys. Rev. A 89, 042120 (2014)) the third rate is
   negative at all times t > 0, and the map is still completely positive: it scales the x and y components of the
   Bloch vector by (1 + Exp[-2 t])/2 and the z component by Exp[-2 t]. *)
VerificationTest[
    With[{r = {0.48, -0.36, 0.6}, jumps = QuantumOperator /@ {"X", "Y", "Z"}},
        With[{evolved = QuantumEvolve[QuantumOperator["I"], jumps -> {1 / 2, 1 / 2, - Tanh[\[FormalT]] / 2},
            QuantumState[(IdentityMatrix[2] + r . Array[PauliMatrix, 3]) / 2], {\[FormalT], 0, 3}, AccuracyGoal -> 10, PrecisionGoal -> 10]},
            AllTrue[{0.5, 1.5, 3.}, t |->
                Max[Abs[Table[Tr[PauliMatrix[k] . Normal[evolved[t]["DensityMatrix"]]], {k, 3}] - {(1 + Exp[-2 t]) / 2, (1 + Exp[-2 t]) / 2, Exp[-2 t]} r]] < 10 ^ -7
            ]
        ]
    ],
    True,
    TestID -> "Evolve-eternally-negative-rate"
]

(* An atom coupled to a cavity mode of width l, detuned by d: its excited amplitude is multiplied by G(t),
   and the exact master equation has the rate -2 Re[G'/G] and the level shift -2 Im[G'/G]. At strong
   coupling the rate is negative at some times and the atom takes excitation back from the cavity. The
   excited population must be p |G|^2 and the coherence c G, at the revivals too. *)
VerificationTest[
    With[{l = 0.4, d = 1.5, coupling = 5., T = 6.},
        With[{k = l - I d}, With[{w = Sqrt[k ^ 2 - 2 coupling l]},
            With[{
                G = t |-> Exp[- k t / 2] (Cosh[w t / 2] + k / w Sinh[w t / 2]),
                step = 0.01
            },
                With[{log = t |-> G'[t] / G[t]},
                    With[{
                        rate = Interpolation[Table[{t, -2 Re[log[t]]}, {t, 0., T, step}]],
                        shift = Interpolation[Table[{t, -2 Im[log[t]]}, {t, 0., T, step}]],
                        p = 0.8, c = 0.3 + 0.2 I, times = {1., 2., 3.5, 5., 6.}
                    },
                        With[{rho = QuantumEvolve[
                            shift[\[FormalT]] / 2 QuantumOperator[{{1, 0}, {0, 0}}], {QuantumOperator[{{0, 0}, {1, 0}}]} -> {rate[\[FormalT]]},
                            QuantumState[{{p, c}, {Conjugate[c], 1 - p}}], {\[FormalT], 0, T}, MaxStepSize -> step
                        ]},
                            {
                                Min[rate["ValuesOnGrid"]] < -0.5,
                                Max[Differences[Abs[G /@ Range[0., T, 0.1]]]] > 0.01,
                                Max[Abs[Normal[rho[#]["DensityMatrix"]][[1]] - {p Abs[G[#]] ^ 2, c G[#]}] & /@ times] < 10 ^ -5
                            }
                        ]
                    ]
                ]
            ]
        ]]
    ],
    {True, True, True},
    TestID -> "Evolve-atom-takes-excitation-back-from-a-cavity"
]

(* A rate solved for with its symbol holds for every real value of it: the population grows where the rate
   is negative, and the trace stays 1. *)
VerificationTest[
    With[{rho = Normal[QuantumEvolve[QuantumOperator["Z"], {QuantumOperator[{{0, 1}, {0, 0}}]} -> {\[FormalG]}, QuantumState["1"], \[FormalT]]["DensityMatrix"]]},
        Simplify[{rho[[2, 2]] - Exp[- \[FormalG] \[FormalT]], Tr[rho] - 1} /. \[FormalG] -> - 3 / 2]
    ],
    {0, 0},
    TestID -> "Evolve-symbolic-rate-at-a-negative-value"
]

(* One master equation by two ways, from the jump operators and from the Liouvillian superoperator built
   of them, with one rate below zero. *)
VerificationTest[
    With[{
        h = QuantumOperator[{{1., 0.3 - 0.2 I}, {0.3 + 0.2 I, -0.5}}],
        jumps = {QuantumOperator[{{0, 1}, {0, 0}}], QuantumOperator[{{0.2, 0.5 I}, {1., -0.2}}]}, rates = {0.9, -0.15},
        rho = QuantumState[{{0.7, 0.1 - 0.2 I}, {0.1 + 0.2 I, 0.3}}]
    },
        Max[Abs[Normal[
            QuantumEvolve[h, jumps -> rates, rho, {\[FormalT], 0, 2}, AccuracyGoal -> 10, PrecisionGoal -> 10][2.]["DensityMatrix"] -
            QuantumEvolve[I QuantumOperator["Liouvillian"[h, jumps, rates]], rho, {\[FormalT], 0, 2}, AccuracyGoal -> 10, PrecisionGoal -> 10][2.]["DensityMatrix"]
        ]]] < 10 ^ -8
    ],
    True,
    TestID -> "Evolve-signed-rates-agree-with-the-Liouvillian"
]

(* Jump operators can be given as dissipators, superoperators that generate the evolution by themselves. The
   propagator is then Exp[t (g1 D1 + g2 D2)], linear in the rates. With D1 the spontaneous emission of a qubit
   and D2 its dephasing, D2[r] = Z r Z - r, the excited population decays as Exp[-g1 t] and the coherence as
   Exp[-(g1/2 + 2 g2) t]. The rates differ from 1, where a rate and its square root are the same. *)
VerificationTest[
    With[{
        dissipators = QuantumOperator["Liouvillian"[None, {#}]] & /@ {QuantumOperator[{{0, 1}, {0, 0}}], QuantumOperator["Z"]},
        none = QuantumOperator["Hamiltonian"[QuantumOperator[{{0., 0.}, {0., 0.}}]]],
        rho = QuantumState[{{0.3, 0.2 - 0.1 I}, {0.2 + 0.1 I, 0.7}}], g1 = 2.5, g2 = 0.3, t = 0.8
    },
        With[{excited = 0.7 Exp[- g1 t], coherence = (0.2 - 0.1 I) Exp[- (g1 / 2 + 2 g2) t]},
            Max[Abs[
                Normal[QuantumEvolve[none, dissipators -> {g1, g2}, None, {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][t][rho]["DensityMatrix"]] -
                {{1 - excited, coherence}, {Conjugate[coherence], excited}}
            ]] < 10 ^ -7
        ]
    ],
    True,
    TestID -> "Evolve-rates-of-dissipators"
]

(* The rate 1 - 2 t of spontaneous emission is positive up to t = 1/2 and negative after: the population falls to Exp[-1/4]
   and is back at 1 at t = 1. A phase on a jump operator, unlike the sign of its rate, changes nothing. *)
VerificationTest[
    With[{h = QuantumOperator["I"], lower = QuantumOperator[{{0, 1}, {0, 0}}], excited = QuantumState["1"]},
        With[{rho = QuantumEvolve[h, {lower} -> {1 - 2 \[FormalT]}, excited, {\[FormalT], 0, 1}]},
            Max[Abs[{
                Normal[rho[0.5]["DensityMatrix"]][[2, 2]] - Exp[-0.25], Normal[rho[1.]["DensityMatrix"]][[2, 2]] - 1,
                Normal[QuantumEvolve[h, {I lower}, excited, {\[FormalT], 0, 1}][1.]["DensityMatrix"]][[2, 2]] - Exp[-1.]
            }]] < 10 ^ -6
        ]
    ],
    True,
    TestID -> "Evolve-rate-changes-sign-and-the-population-recovers"
]

(* A superoperator as the Hamiltonian or among the jump operators adds its generator, in any order, for a density matrix,
   its propagator and the phase-space picture alike: one Lindblad equation given five ways. The Hamiltonian X commutes with
   neither dissipator, and spontaneous emission at the rate 3/2 and dephasing at the rate 1/5 are not interchangeable. The
   solution is the exponential of the 4 by 4 matrix that the equation has for the elements of the density matrix. *)
VerificationTest[
    With[{
        x = PauliMatrix[1], z = PauliMatrix[3], a = {{0, 1}, {0, 0}}, one = IdentityMatrix[2], excited = QuantumState["1"],
        left = {m, n} |-> KroneckerProduct[m, Transpose[n]]
    },
        With[{dissipator = l |-> left[l, ConjugateTranspose[l]] - (left[ConjugateTranspose[l] . l, one] + left[one, ConjugateTranspose[l] . l]) / 2},
            With[{
                expected = ArrayReshape[MatrixExp[N[- I (left[x, one] - left[one, x]) + 3 / 2 dissipator[a] + 1 / 5 dissipator[z]], {0., 0., 0., 1.}], {2, 2}],
                h = QuantumOperator["X"], emission = QuantumOperator[a], dephasing = QuantumOperator["Liouvillian"[None, {QuantumOperator["Z"]}]],
                evolve = QuantumEvolve[##, {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.] &
            },
                Map[
                    Max[Abs[Normal[#] - expected]] < 10 ^ -7 &,
                    {
                        evolve[h, {emission, dephasing} -> {3 / 2, 1 / 5}, excited]["DensityMatrix"],
                        evolve[h, {dephasing, emission} -> {1 / 5, 3 / 2}, excited]["DensityMatrix"],
                        evolve[QuantumOperator["Hamiltonian"[h]], {emission, QuantumOperator["Z"]} -> {3 / 2, 1 / 5}, excited]["DensityMatrix"],
                        evolve[h, {dephasing, emission} -> {1 / 5, 3 / 2}, None][excited["MatrixState"]]["DensityMatrix"],
                        QuantumWeylTransform[evolve[h, {dephasing, emission} -> {1 / 5, 3 / 2}, QuantumPhaseSpaceTransform[excited]]]["DensityMatrix"]
                    }
                ]
            ]
        ]
    ],
    {True, True, True, True, True},
    TestID -> "Evolve-generators-add"
]

(* The matrix {{1, -I}, {I, 1}}/4 of rates of X and Y is spontaneous emission by (X + I Y)/2 at the rate 1, also where the
   Hamiltonian is a superoperator: the excited population is 1/E at t = 1. *)
VerificationTest[
    Map[
        Abs[Normal[QuantumEvolve[#, {QuantumOperator["X"], QuantumOperator["Y"]} -> {{1, - I}, {I, 1}} / 4, QuantumState["1"], {\[FormalT], 0, 1}][1.]["DensityMatrix"]][[2, 2]] - Exp[-1]] < 10 ^ -6 &,
        {QuantumOperator["Z"], QuantumOperator["Hamiltonian"[QuantumOperator["Z"]]]}
    ],
    {True, True},
    TestID -> "Evolve-rate-matrix-with-a-superoperator-Hamiltonian"
]

(* Rates that are all 0 add nothing: the spin turns under X alone, its trace stays 1, and the excited population is Cos[1]^2. *)
VerificationTest[
    With[{rho = Normal[QuantumEvolve[QuantumOperator["Hamiltonian"[QuantumOperator["X"]]], {QuantumOperator["Z"]} -> #, QuantumState["1"], {\[FormalT], 0, 1}][1.]["DensityMatrix"]]},
        Thread[Abs[{Tr[rho] - 1, rho[[2, 2]] - Cos[1.] ^ 2}] < 10 ^ -6]
    ] & /@ {{{0}}, {0}},
    {{True, True}, {True, True}},
    TestID -> "Evolve-rates-that-are-all-zero"
]

(* A matrix of rates couples pairs of jump operators and has no meaning for a generator; a rate that is a list is no rate. *)
VerificationTest[
    First @ QuantumEvolve[QuantumOperator["Z"], {QuantumOperator["Liouvillian"[None, {QuantumOperator["X"]}]]} -> {{1}}, QuantumState["1"], {\[FormalT], 0, 1}],
    "InvalidRates",
    {QuantumEvolve::generatorrates},
    TestID -> "Evolve-rate-matrix-with-a-generator-fails"
]

VerificationTest[
    First[QuantumEvolve[QuantumOperator["Z"], {QuantumOperator["X"]} -> {#}, QuantumState["1"], {\[FormalT], 0, 1}]] & /@
        ({1, 2} Interpolation[{{0., {1., 2.}}, {1., {2., 3.}}}, InterpolationOrder -> 1][\[FormalT]]),
    {"InvalidRates", "InvalidRates"},
    {QuantumEvolve::rates, QuantumEvolve::rates},
    TestID -> "Evolve-rate-that-is-a-list-fails"
]

(* In the phase-space picture a rate that depends on time enters by its integral: with the rate t the population is Exp[-t^2/2]. *)
VerificationTest[
    With[{rho = QuantumWeylTransform[QuantumEvolve[QuantumOperator["I"], {QuantumOperator[{{0, 1}, {0, 0}}]} -> {\[FormalT]},
        QuantumPhaseSpaceTransform[QuantumState["1"]], \[FormalT]]]},
        Simplify[Normal[rho["DensityMatrix"]] - {{1 - Exp[- \[FormalT] ^ 2 / 2], 0}, {0, Exp[- \[FormalT] ^ 2 / 2]}}]
    ],
    {{0, 0}, {0, 0}},
    TestID -> "Evolve-phase-space-symbolic-rate-that-depends-on-time"
]

EndTestSection[]

(* A pulse of width 10^-5 in the square of a field with a smooth part that is no elementary function: the quadratic B-spline
   2 t (1 - t). The rotation angle about X is the integral of the square of the field. *)
VerificationTest[
    With[{middle = 6283 / 20000, width = 10 ^ -5},
        With[{
            field = BSplineBasis[{2, {0, 0, 0, 1, 1, 1}}, 1, \[FormalT]] + 300 Boole[Abs[\[FormalT] - middle] < width / 2],
            area = Integrate[(2 s (1 - s)) ^ 2, {s, 0, 1}] + Integrate[600 2 s (1 - s) + 300 ^ 2, {s, middle - width / 2, middle + width / 2}]
        },
            Norm[Normal[QuantumEvolve[field ^ 2 QuantumOperator["X"], {\[FormalT], 0, 1}][1.]["StateVector"]] - {Cos[area], - I Sin[area]}] < 10 ^ -6
        ]
    ],
    True,
    {QuantumEvolve::pulseedges},
    TestID -> "Evolve-short-pulse-in-the-square-of-a-field"
]

(* The returned equations of a splitting a and a jump operator t Z, with t as data, solved for several values of a at once: the
   coherence of |+> turns by 2 a and decays by the integral of 2 t^2. *)
VerificationTest[
    With[{ramp = ListInterpolation[{0., 1.}, {{0., 1.}}, InterpolationOrder -> 1][\[FormalT]]},
        With[{solution = ParametricNDSolveValue @@ Append[
            QuantumEvolve[\[FormalA] QuantumOperator["Z"], {ramp QuantumOperator["Z"]}, QuantumState["+"], {\[FormalT], 0, 1}, "ReturnEquations" -> True] /.
                array_SparseArray ? SparseArrayQ :> Normal[array],
            {\[FormalA]}
        ]},
            Abs[solution[#][1.][[1, 2]] - Exp[- 2 / 3 - 2 I #] / 2] < 10 ^ -6 & /@ {1 / 2, 1, 2}
        ]
    ],
    {True, True, True},
    TestID -> "Evolve-returned-equations-with-a-parameter"
]

BeginTestSection["QuantumEvolve - Steep hyperbolic pulses"]

(* On [0, 1] the pulse k (1 - Tanh[k (t - 1/2)]^2) has the area 2 Tanh[k/2], which is 2 to within 10^-8 for k >= 20, so the
   state after a steep pulse does not depend on the slope k. At k = 1000 the squares of the exponentials that Tanh is made
   of are no longer machine numbers at the ends of the range. *)
$tanhPulse[k_] := k (1 - Tanh[k (\[FormalT] - 1 / 2)] ^ 2)
$lowering = QuantumOperator[{{0, 1}, {0, 0}}]
$populationAfter[args__] := Normal[QuantumEvolve[args, {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["DensityMatrix"]][[2, 2]]

(* Decay at the rate g(t) leaves the excited population Exp[-area of g] *)
VerificationTest[
    Table[
        Abs[$populationAfter[0 QuantumOperator["Z"], {$lowering} -> {0.7 $tanhPulse[k]}, QuantumState["1"]] - Exp[-1.4]] < 10 ^ -7,
        {k, {20, 200, 1000, 5000}}
    ],
    {True, True, True, True},
    TestID -> "Evolve-decay-during-a-steep-tanh-pulse"
]

(* Emission and absorption at the rates a g(t) and b g(t) bring the excited population from 0 to
   b/(a + b) (1 - Exp[-(a + b) area of g]) *)
VerificationTest[
    With[{a = 0.5, b = 0.3},
        Abs[
            $populationAfter[0 QuantumOperator["Z"], {$lowering, $lowering["Dagger"]} -> {a $tanhPulse[1000], b $tanhPulse[1000]}, QuantumState["0"]] -
                b / (a + b) (1 - Exp[- 2 (a + b)])
        ] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-thermal-bath-switched-on-by-a-steep-tanh-pulse"
]

(* H = g(t) X/2 commutes with itself at all times: the Bloch vector turns by the area of g *)
VerificationTest[
    Abs[$populationAfter[0.6 $tanhPulse[1000] / 2 QuantumOperator["X"], QuantumState["0"]] - Sin[0.6] ^ 2] < 10 ^ -7,
    True,
    TestID -> "Evolve-rotation-by-a-steep-tanh-pulse"
]

(* The channel of the same decay, solved without a state, as a map of density matrices: it damps the excited population
   by Exp[-area] and the coherence by Exp[-area/2], and keeps the trace *)
VerificationTest[
    With[{channel = QuantumEvolve[0 QuantumOperator["Z"], {$lowering} -> {0.7 $tanhPulse[1000]}, None, {\[FormalT], 0, 1},
            AccuracyGoal -> 10, PrecisionGoal -> 10][1.]},
        Max[Abs[
            Normal[channel[QuantumState[{{0.4, 0.3 I}, {-0.3 I, 0.6}}]]["DensityMatrix"]] -
                {{1 - 0.6 Exp[-1.4], 0.3 I Exp[-0.7]}, {-0.3 I Exp[-0.7], 0.6 Exp[-1.4]}}
        ]] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-channel-of-a-steep-tanh-pulse"
]

(* For a Sech drive whose detuning follows a Tanh, H = k/2 (d Tanh[x] Z + w Sech[x] X) with x = k (t - 1/2), the transition
   probability from x = -Infinity to Infinity is 1 - Cos[Pi/2 Sqrt[w^2 - d^2]]^2 Sech[Pi d/2]^2. The slopes here are
   steep enough for the range [0, 1] to reach this limit. *)
VerificationTest[
    With[{d = 0.5, w = 1.3},
        Table[
            Abs[
                $populationAfter[
                    k / 2 (d Tanh[k (\[FormalT] - 1 / 2)] QuantumOperator["Z"] + w Sech[k (\[FormalT] - 1 / 2)] QuantumOperator["X"]),
                    QuantumState["0"]
                ] - (1 - Cos[Pi / 2 Sqrt[w ^ 2 - d ^ 2]] ^ 2 Sech[Pi d / 2] ^ 2)
            ] < 10 ^ -6,
            {k, {50, 200, 1000}}
        ]
    ],
    {True, True, True},
    TestID -> "Evolve-sech-drive-with-tanh-detuning"
]

(* The rate Exp[-a t] Cosh[b t] is (Exp[-(a - b) t] + Exp[-(a + b) t])/2. For a = 1000 and b = 999 it has a fast term
   Exp[-1999 t]/2 and a slow term Exp[-t]/2, also where Cosh[999 t] alone is beyond the machine numbers. *)
VerificationTest[
    With[{a = 1000, b = 999}, With[{area = N[(1 - Exp[-(a - b)]) / (2 (a - b)) + (1 - Exp[-(a + b)]) / (2 (a + b)), 20]},
        Abs[$populationAfter[0 QuantumOperator["Z"], {$lowering} -> {Exp[-a \[FormalT]] Cosh[b \[FormalT]]}, QuantumState["1"]] - Exp[-area]] < 10 ^ -7
    ]],
    True,
    TestID -> "Evolve-damped-hyperbolic-rate"
]

(* With x = 1000 Tanh[2 t], the rate Sech[x] (Exp[x] + Exp[-x])/2 is 1 *)
VerificationTest[
    With[{x = 1000 Tanh[2 \[FormalT]]},
        Abs[
            $populationAfter[0 QuantumOperator["Z"], {$lowering} -> {Sech[x] (Exp[x] + Exp[- x]) / 2}, QuantumState["1"]] - Exp[-1]
        ] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-constant-rate-written-with-a-hyperbolic-function-of-tanh"
]

(* The population difference of a qubit in equilibrium, m[u] = (Exp[u] - Exp[-u])/(Exp[u] + Exp[-u]), is Tanh[u], so that
   Coth[u] m[u]^2, Tanh[u]/m[u]^2 and Coth[u] m[u] are Tanh[u], Coth[u] and 1. For positive a and b the integrals over [0, 1]
   of Tanh[a + b t] and Coth[a + b t] are Log[Cosh[a + b]/Cosh[a]]/b and Log[Sinh[a + b]/Sinh[a]]/b. *)
VerificationTest[
    With[{m = (Exp[#] - Exp[-#]) / (Exp[#] + Exp[-#]) &, u = 1 + 500 \[FormalT]},
        MapThread[
            Abs[$populationAfter[0 QuantumOperator["Z"], {$lowering} -> {#1}, QuantumState["1"]] - Exp[- N[#2, 20]]] < 10 ^ -7 &,
            {
                {Coth[u] m[u] ^ 2, Tanh[u] / m[u] ^ 2, Coth[\[FormalT]] m[\[FormalT]]},
                {Log[Cosh[501] / Cosh[1]] / 500, Log[Sinh[501] / Sinh[1]] / 500, 1}
            }
        ]
    ],
    {True, True, True},
    TestID -> "Evolve-thermal-factor-times-tanh-or-coth"
]

(* A rate proportional to the square of the population difference Tanh[u], while u sweeps with the slope k: the integral of
   Tanh[c + k t]^2 over [0, 1] is 1 - (Tanh[c + k] - Tanh[c])/k. The offset c is exact, a machine number or a logarithm. *)
VerificationTest[
    With[{k = 1000},
        Map[
            c |-> Abs[
                $populationAfter[0 QuantumOperator["Z"], {$lowering} -> {Tanh[c + k \[FormalT]] ^ 2}, QuantumState["1"]] -
                    Exp[-1 + N[Tanh[c + k] - Tanh[c]] / k]
            ] < 10 ^ -7,
            {- k / 2, 1, 1., - Log[2]}
        ]
    ],
    {True, True, True, True},
    TestID -> "Evolve-square-of-a-swept-population-difference"
]

(* One pulse written in three ways: 1 - Tanh[x]^2, (1 - Tanh[x]) (1 + Tanh[x]) and Sech[x]^2 *)
VerificationTest[
    With[{k = 1000}, With[{x = k (\[FormalT] - 1 / 2)},
        Map[
            Abs[$populationAfter[0 QuantumOperator["Z"], {$lowering} -> {0.7 k #}, QuantumState["1"]] - Exp[-1.4]] < 10 ^ -7 &,
            {1 - Tanh[x] ^ 2, (1 - Tanh[x]) (1 + Tanh[x]), Sech[x] ^ 2}
        ]
    ]],
    {True, True, True},
    TestID -> "Evolve-one-steep-pulse-written-in-three-ways"
]

(* A steep pulse in the rate beside a slow drive Cosh[t] in the Hamiltonian. H = Cosh[t] Z and the decay do not mix the
   populations and the coherence: the excited population falls by Exp[-area], and the coherence by Exp[-area/2] with the
   phase 2 Sinh[1]. *)
VerificationTest[
    With[{rho = Normal[
            QuantumEvolve[Cosh[\[FormalT]] QuantumOperator["Z"], {$lowering} -> {0.7 $tanhPulse[1000]}, QuantumState["+"],
                {\[FormalT], 0, 1}, AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["DensityMatrix"]
        ]},
        Abs[{rho[[2, 2]] - Exp[-1.4] / 2, rho[[1, 2]] - Exp[-0.7 - 2 I Sinh[1]] / 2}] // Map[# < 10 ^ -7 &]
    ],
    {True, True},
    TestID -> "Evolve-steep-tanh-pulse-beside-a-cosh-drive"
]

(* The rate Coth[t] has a pole at t = 0, where the jump amplitude vanishes as Tanh[t], Sinh[t]/(1 + 2 Cosh[t]) or twice the
   latter written in exponentials. Each product with the square of the amplitude is regular there. *)
VerificationTest[
    Map[
        amplitude |-> Abs[
            $populationAfter[0 QuantumOperator["Z"], {amplitude $lowering} -> {Coth[\[FormalT]]}, QuantumState["1"]] -
                Exp[- NIntegrate[Coth[\[FormalT]] amplitude ^ 2, {\[FormalT], 0, 1}]]
        ] < 10 ^ -7,
        {
            Tanh[\[FormalT]], Sinh[\[FormalT]] / (1 + 2 Cosh[\[FormalT]]),
            (Exp[\[FormalT]] - Exp[- \[FormalT]]) / (1 + Exp[\[FormalT]] + Exp[- \[FormalT]])
        }
    ],
    {True, True, True},
    TestID -> "Evolve-rate-with-a-pole-where-the-jump-vanishes"
]

(* Two fast drives whose product is slow: Cos[w t] Cos[(w + 1) t] + Sin[w t] Sin[(w + 1) t] is Cos[t], so the Bloch vector
   turns by 2 Sin[1] about X, and the solver needs no step as short as a period of w *)
VerificationTest[
    With[{w = 10 ^ 11},
        Abs[
            $populationAfter[
                (Cos[w \[FormalT]] Cos[(w + 1) \[FormalT]] + Sin[w \[FormalT]] Sin[(w + 1) \[FormalT]]) QuantumOperator["X"],
                QuantumState["0"]
            ] - Sin[Sin[1]] ^ 2
        ] < 10 ^ -9
    ],
    True,
    TestID -> "Evolve-slow-beat-of-two-fast-drives"
]

(* Adaptive steps can miss a pulse in x = 1000 t - c without a restart near its centre. On [0, 1] the rates 1000 (1 - Tanh[x]^2)
   and 1000 Sech[x]^2 have the area 2 to test precision for these offsets, and 1000/((1 + Exp[x]) (1 + Exp[-x])), which is
   1000 f (1 - f) for the Fermi function f of x and equals 250 Sech[x/2]^2, has the area 1. *)
VerificationTest[
    Table[
        With[{x = 1000 \[FormalT] - c},
            MapThread[
                Abs[$populationAfter[0 QuantumOperator["Z"], {$lowering} -> {1000 #1}, QuantumState["1"]] - Exp[- #2]] < 10 ^ -7 &,
                {{1 - Tanh[x] ^ 2, Sech[x] ^ 2, 1 / ((1 + Exp[x]) (1 + Exp[- x])), Sech[x / 2] ^ 2 / 4}, {2., 2., 1., 1.}}
            ]
        ],
        {c, {120.5, 370., 810.25}}
    ],
    ConstantArray[True, {3, 4}],
    TestID -> "Evolve-decay-during-a-short-pulse-with-an-approximate-offset"
]

(* Short pulses whose argument x is more than an integer multiple of the time and a number: shifted by 12 Log[10], with the
   slope that gives Sech[x]^2 a full width at half maximum of 1/1000, and quadratic in the time. A rate a Sech[x]^2, with
   a the slope of x, has the area 2, and the last rate has the area of Sech[y^2] over all y. *)
VerificationTest[
    With[{k = 1000, b = 2 Log[1 + Sqrt[2]]},
        MapThread[
            Abs[$populationAfter[0 QuantumOperator["Z"], {$lowering} -> {#1}, QuantumState["1"]] - Exp[- #2]] < 10 ^ -7 &,
            {
                {
                    k Sech[k (\[FormalT] - 0.37) - 12 Log[10]] ^ 2,
                    k b Sech[b (k \[FormalT] - 370.)] ^ 2,
                    k Sech[(k (\[FormalT] - 0.37)) ^ 2]
                },
                {2, 2, NIntegrate[Sech[y ^ 2], {y, -10, 10}]}
            }
        ]
    ],
    {True, True, True},
    TestID -> "Evolve-decay-during-a-short-sech-pulse-of-given-width-or-shift"
]

(* Approximate offsets inside a product, inside another function and with an imaginary part. For real b
   and 0 < a < Pi/2, the integrals over the real line of Abs[Sec[a + I x]]^2 and Sech[x]^2 Cos[b + Tanh[x]]^2 are 4 a/Sin[2 a]
   and 1 + Cos[2 b] Sin[2]/2. Abs[Cos[u + I v]]^2 is (Cosh[2 v] + Cos[2 u])/2. *)
VerificationTest[
    MapThread[
        Abs[$populationAfter[0 QuantumOperator["Z"], {$lowering} -> {#1}, QuantumState["1"]] - Exp[- #2]] < 10 ^ -7 &,
        {
            {
                500 Abs[Sec[0.5 + I (500 \[FormalT] - 185.)]] ^ 2,
                With[{x = 1000 \[FormalT] - 810.25}, 1000 Sech[x] ^ 2 Cos[0.3 + Tanh[x]] ^ 2],
                Abs[Cos[0.2 + 0.1 I + 4 \[FormalT]]] ^ 2
            },
            {2 / Sin[1.], 1 + Cos[0.6] Sin[2] / 2, Cosh[0.2] / 2 + (Sin[8.4] - Sin[0.4]) / 16}
        }
    ],
    {True, True, True},
    TestID -> "Evolve-approximate-offsets-inside-a-rate"
]

(* Two Gaussian pulses centred at x = a and x = -a, written as one product: Exp[-(x^2 + a^2)/2] Cosh[a x] is
   (Exp[-(x - a)^2/2] + Exp[-(x + a)^2/2])/2, with the area Sqrt[2 Pi] over all x. In the last three cases
   the centres are 3.2 10^-9, 1.5 10^-9 and 8 10^-9 of the range apart. *)
VerificationTest[
    MapThread[
        {k, a, c} |-> With[{x = k (\[FormalT] - c)},
            Abs[
                $populationAfter[0 QuantumOperator["Z"], {$lowering} -> {k Exp[- (x ^ 2 + a ^ 2) / 2] Cosh[a x]}, QuantumState["1"]] -
                    Exp[- Sqrt[2 Pi]]
            ] < 10 ^ -7
        ],
        {{1000, 10 ^ 10, 2 10 ^ 10, 25 10 ^ 8}, {25, 16, 15, 10}, {1 / 2, 1 / 1000, 1 / 1000, 1 / 2}}
    ],
    {True, True, True, True},
    TestID -> "Evolve-two-gaussian-pulses-written-as-one-product"
]

(* A Gaussian pulse k Exp[-x^2/2] with x = k (t - 1/2), of a standard deviation near 4 10^-10 of the range, has the area Sqrt[2 Pi] *)
VerificationTest[
    With[{k = 23 10 ^ 8},
        Abs[
            $populationAfter[0 QuantumOperator["Z"], {$lowering} -> {k Exp[- k ^ 2 (\[FormalT] - 1 / 2) ^ 2 / 2]}, QuantumState["1"]] -
                Exp[- Sqrt[2 Pi]]
        ] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-gaussian-pulse-narrower-than-the-distance-of-restart-times"
]

(* For these offsets, H = 250 Sech[1000 t - c] X has the integrated coefficient Pi/4 to test precision, which takes |0> to the
   excited population Sin[Pi/4]^2 *)
VerificationTest[
    Map[
        c |-> Abs[
            $populationAfter[250 Sech[1000 \[FormalT] - c] QuantumOperator["X"], QuantumState["0"]] - Sin[Pi / 4] ^ 2
        ] < 10 ^ -7,
        {300.5, 370., 650.25}
    ],
    {True, True, True},
    TestID -> "Evolve-rotation-by-a-short-sech-pulse-with-an-approximate-offset"
]

(* The rate Cos[v t] Cos[w t] + Sin[v t] Sin[w t] is Cos[(v - w) t]. As machine numbers, v = a and v = a + 1 with a = 2^52 + 1 differ
   in the last digit only. A decay at this rate has the area Sin[v - w]/(v - w), and Z at any rate leaves the populations.
   With w = a, the decay is at v = a + 1 beside Z at v = a, and the other way round. With w = a + 1/2, it is at the exact
   v = a beside Z at both machine numbers. *)
VerificationTest[
    With[{
        a = 2 ^ 52 + 1, z = QuantumOperator["Z"],
        rate = {v, w} |-> Cos[v \[FormalT]] Cos[w \[FormalT]] + Sin[v \[FormalT]] Sin[w \[FormalT]]
    },
        Table[
            Abs[
                $populationAfter[0 z, order[First[case]] -> order[case[[2]]], QuantumState["1"]] - Exp[- Last[case]]
            ] < 10 ^ -7,
            {case, {
                {{z, $lowering}, {rate[N[a], a], rate[N[a + 1], a]}, Sin[1]},
                {{$lowering, z}, {rate[N[a], a], rate[N[a + 1], a]}, 1},
                {{$lowering, z, z}, {rate[a, a + 1 / 2], rate[N[a], a + 1 / 2], rate[N[a + 1], a + 1 / 2]}, 2 Sin[1 / 2]}
            }},
            {order, {Identity, Reverse}}
        ]
    ],
    {{True, True}, {True, True}, {True, True}},
    TestID -> "Evolve-rates-whose-frequencies-differ-in-the-last-digit"
]

(* The Gaussian centred at 0.37 uses power 2 for decay and power 2. for Z dephasing, alongside two cosine rates for Z dephasing
   whose frequencies differ only in the last digit. The decay has the area Sqrt[2 Pi]. *)
VerificationTest[
    With[{z = QuantumOperator["Z"], frequencies = 1. + {2 ^ -52, 2 ^ -51}, pulse = power |-> 1000 Exp[- (1000 \[FormalT] - 370) ^ power / 2]},
        Abs[
            $populationAfter[
                0 z, {$lowering, z, z, z} -> Join[{pulse[2], pulse[2.]}, Cos[frequencies \[FormalT]]],
                QuantumState["1"]
            ] - Exp[- Sqrt[2 Pi]]
        ] < 10 ^ -7
    ],
    True,
    TestID -> "Evolve-pulse-beside-its-copy-with-an-approximate-power"
]

(* Hyperbolic functions in the argument of another. Sech[x] (Exp[x] + Exp[-x])/2 is 1, so that the second and the third rate are
   Tanh[1]. The last rate peaks at 1000 Tanh[1] at t = 0.37 and uses an approximate offset. *)
VerificationTest[
    With[{
        unit = Sech[#] (Exp[#] + Exp[- #]) / 2 &,
        survival = $populationAfter[0 QuantumOperator["Z"], {$lowering} -> {#}, QuantumState["1"]] &
    },
        MapThread[
            Abs[survival[#1] - Exp[- #2]] < 10 ^ -7 &,
            {
                {Cosh[Sinh[3 \[FormalT]] / 10], Tanh[unit[1000 \[FormalT]]], Tanh[unit[1000 Tanh[2 \[FormalT]]]], 1000 Tanh[Sech[1000 \[FormalT] - 370.] ^ 2]},
                {
                    NIntegrate[Cosh[Sinh[3 \[FormalT]] / 10], {\[FormalT], 0, 1}], Tanh[1], Tanh[1],
                    NIntegrate[Tanh[Sech[x] ^ 2], {x, -20, 0, 20}]
                }
            }
        ]
    ],
    {True, True, True, True},
    TestID -> "Evolve-hyperbolic-functions-inside-one-another"
]

(* Each factor of these rates is beyond the range of machine numbers at some time of the run, and their product is not. The
   areas are integrals in 30 digits, where no factor overflows. *)
VerificationTest[
    With[{
        survival = $populationAfter[0 QuantumOperator["Z"], {$lowering} -> {#}, QuantumState["1"]] &,
        area = NIntegrate[#, {\[FormalT], 0, 1 / 1000, 1 / 100, 1}, WorkingPrecision -> 30, MaxRecursion -> 30] &
    },
        Abs[survival[#] - Exp[- area[Rationalize[#]]]] < 10 ^ -7 & /@ {
            Cosh[999 \[FormalT]] Sech[1000 \[FormalT]],
            Cosh[1000 \[FormalT]] Sech[1000 \[FormalT] + 1.],
            Sinh[1000 \[FormalT]] Csch[1000 \[FormalT] + 1.],
            Exp[-2 (1. + 1000 \[FormalT])] Cosh[1. + 1000 \[FormalT]] ^ 2
        }
    ],
    {True, True, True, True},
    TestID -> "Evolve-products-of-fast-hyperbolic-functions"
]

(* The pulse k Sech[(k (t - 1/2))^2], of the width 10^-7, has the area of Sech[u^2] over all u. Its argument is a small
   difference of large terms once it is multiplied out. *)
VerificationTest[
    With[{k = 10 ^ 7, area = NIntegrate[Sech[u ^ 2], {u, -12, 0, 12}, WorkingPrecision -> 30]},
        Abs[
            QuantumEvolve[
                0 QuantumOperator["Z"], {$lowering} -> {k Sech[(k (\[FormalT] - 1 / 2)) ^ 2]}, QuantumState["1"], {\[FormalT], 0, 1}
            ][1.]["DensityMatrix"][[2, 2]] - Exp[- area]
        ] < 10 ^ -6
    ],
    True,
    TestID -> "Evolve-decay-during-a-pulse-as-the-sech-of-a-square"
]

(* Four rates and the rate Tanh[t] of Z, which does not move the population: the same kind of product beside interpolated data, which
   are 1 + t, in a sum, and over a constant that is no machine number, and an exponential beside a power whose terms, once
   multiplied out, would cancel *)
VerificationTest[
    With[{
        survival = $populationAfter[0 QuantumOperator["Z"], {$lowering, QuantumOperator["Z"]} -> {#, Tanh[\[FormalT]]}, QuantumState["1"]] &,
        area = NIntegrate[#, {\[FormalT], 0, 1 / 1000, 1 / 2, 999 / 1000, 1}, WorkingPrecision -> 30, MaxRecursion -> 30] &,
        line = ListInterpolation[{1., 2.}, {{0., 1.}}, InterpolationOrder -> 1][\[FormalT]]
    },
        MapThread[
            Abs[survival[#1] - Exp[- area[#2]]] < 10 ^ -7 &,
            Transpose[{
                {line Cosh[999 \[FormalT]] Sech[1000 \[FormalT]], (1 + \[FormalT]) Cosh[999 \[FormalT]] Sech[1000 \[FormalT]]},
                {
                    1 + Exp[-2 (1. + 1000 \[FormalT])] Cosh[1. + 1000 \[FormalT]] ^ 2,
                    1 + Exp[-2 (1 + 1000 \[FormalT])] Cosh[1 + 1000 \[FormalT]] ^ 2
                },
                {1000 Cosh[1000 \[FormalT]] / Cosh[1000], 1000 Cosh[1000 \[FormalT]] / Cosh[1000]},
                {
                    Exp[- \[FormalT]] (4 (Exp[- \[FormalT]] - Exp[-2 \[FormalT]])) ^ 20,
                    Exp[- \[FormalT]] (4 (Exp[- \[FormalT]] - Exp[-2 \[FormalT]])) ^ 20
                }
            }]
        ]
    ],
    {True, True, True, True},
    TestID -> "Evolve-fast-hyperbolic-functions-beside-other-factors"
]

(* Interpolated data beside a hyperbolic function. First two rates whose data differ in the last digit: the data minus 2^52 are 1 and
   2, so that the lowering operator has the rate Sech[t]^2, of the area Tanh[1], and Z, which does not move the population, twice
   that rate. Then the data 1 + t alone as the rate, and Tanh[t] as the rate of Z. *)
VerificationTest[
    With[{
        survival = $populationAfter[0 QuantumOperator["Z"], {$lowering, QuantumOperator["Z"]} -> #, QuantumState["1"]] &,
        line = ListInterpolation[{##}, {{0., 1.}}, InterpolationOrder -> 1][\[FormalT]] &
    },
        {
            Abs[survival[(line[#, #] - 2 ^ 52) (1 - Tanh[\[FormalT]] ^ 2) & /@ N[2 ^ 52 + {1, 2}]] - Exp[- Tanh[1]]] < 10 ^ -7,
            Abs[survival[{line[1., 2.], Tanh[\[FormalT]]}] - Exp[-3 / 2]] < 10 ^ -7
        }
    ],
    {True, True},
    TestID -> "Evolve-interpolated-rates-beside-a-hyperbolic-function"
]

(* A product whose factors have offsets beyond the exponents of machine numbers, which cancel to Exp[-1], and a pulse as a Tanh of a
   square, whose argument is a small difference of large terms once it is multiplied out *)
VerificationTest[
    With[{k = 10 ^ 7, survival = $populationAfter[0 QuantumOperator["Z"], {$lowering} -> {#}, QuantumState["1"]] &},
        MapThread[
            Abs[survival[#1] - Exp[- #2]] < 10 ^ -7 &,
            {
                {Cosh[810. + \[FormalT]] Sech[811. + \[FormalT]], k (1 - Tanh[(k (\[FormalT] - 1 / 2)) ^ 2])},
                {Exp[-1], NIntegrate[1 - Tanh[u ^ 2], {u, -8, 0, 8}, WorkingPrecision -> 30]}
            }
        ]
    ],
    {True, True},
    TestID -> "Evolve-large-offsets-that-cancel-and-the-tanh-of-a-square"
]

(* The zero of the jump at t = 0 cancels the pole of its rate Coth[t]. The first jump is 2 Sinh[t], written as a product, and its rate
   2 Sinh[2 t] has the area 2 Sinh[1]^2. The second is Tanh[t], and its rate Tanh[t] has the area Log[Cosh[1]]. *)
VerificationTest[
    MapThread[
        Abs[$populationAfter[0 QuantumOperator["Z"], {#1 $lowering} -> {Coth[\[FormalT]]}, QuantumState["1"]] - Exp[- #2]] < 10 ^ -7 &,
        {
            {Exp[\[FormalT]] (1 - Exp[-2 \[FormalT]]), Tanh[\[FormalT]]},
            {2 Sinh[1] ^ 2, Log[Cosh[1]]}
        }
    ],
    {True, True},
    TestID -> "Evolve-rate-coth-with-the-jump-as-a-product-or-tanh"
]

(* A large factor of one function cancelled elsewhere: by a number, where the area is that of 1000 Exp[-800 t] up to Exp[-1600], and by the
   square of the jump, where the rate of the decay is 1 *)
VerificationTest[
    MapThread[
        Abs[$populationAfter[0 QuantumOperator["Z"], {#1 $lowering} -> {#2}, QuantumState["1"]] - Exp[- #3]] < 10 ^ -7 &,
        {
            {1, Cosh[810. + \[FormalT]], Sech[810. + \[FormalT]]},
            {1000 Cosh[800.] Sech[800 \[FormalT] + 800.], Sech[810. + \[FormalT]] ^ 2, Cosh[810. + \[FormalT]] ^ 2},
            {5 / 4, 1, 1}
        }
    ],
    {True, True, True},
    TestID -> "Evolve-large-factor-cancelled-by-a-number-or-by-the-jump"
]

(* A sech pulse with Rabi angle Pi/2, detuned by 5 through the phase of its drive, by the formula of Rosen and Zener:
   Sin[Pi/4]^2 Sech[Pi 5/2000]^2 *)
VerificationTest[
    Abs[
        $populationAfter[
            250 Sech[1000 \[FormalT] - 810.25] QuantumOperator[{{0, Exp[5 I \[FormalT]]}, {Exp[-5 I \[FormalT]], 0}}],
            QuantumState["0"]
        ] - Sech[Pi / 400] ^ 2 / 2
    ] < 10 ^ -7,
    True,
    TestID -> "Evolve-short-sech-pulse-with-a-phase"
]

(* The restart at the centre of a pulse keeps a working precision above that of its offset *)
VerificationTest[
    Precision[
        QuantumEvolve[
            2 Sech[2 \[FormalT] - 1.5] QuantumOperator["X"], QuantumState["0"], {\[FormalT], 0, 1},
            WorkingPrecision -> 30, AccuracyGoal -> 12, PrecisionGoal -> 12
        ][1]["DensityMatrix"]
    ] > 25,
    True,
    TestID -> "Evolve-approximate-offset-at-a-higher-working-precision"
]

(* A ring of five sites with unit hopping, written by its exact momentum modes: some entries are zeros that are not written as 0. Multiplied
   by Tanh[1000 t], with the integral F = Log[Cosh[1000]]/1000 = 1 - Log[2]/1000, or by a sech pulse with the integral F = Pi, it takes the first site to the
   amplitudes Sum[Exp[2 Pi I k (a - 1)/5 - 2 I F Cos[2 Pi k/5]], {k, 0, 4}]/5, without a message. *)
VerificationTest[
    With[{ring = Table[Sum[2 Cos[2 Pi k / 5] Exp[2 Pi I k (a - b) / 5], {k, 0, 4}] / 5, {a, 5}, {b, 5}]},
        MapThread[
            Max @ Abs[
                Normal[QuantumEvolve[QuantumOperator[#1 ring, {5}], QuantumState[{1, 0, 0, 0, 0}, 5], {\[FormalT], 0, 1},
                    AccuracyGoal -> 10, PrecisionGoal -> 10][1.]["StateVector"]] -
                Table[Sum[Exp[2. Pi I k (a - 1) / 5 - 2 I #2 Cos[2 Pi k / 5]], {k, 0, 4}] / 5, {a, 5}]
            ] < 10 ^ -7 &,
            {{Tanh[1000 \[FormalT]], 1000 Sech[1000 \[FormalT] - 810.25]}, {1 - Log[2] / 1000, Pi}}
        ]
    ],
    {True, True},
    TestID -> "Evolve-ring-by-its-exact-momentum-modes-under-steep-switching"
]

EndTestSection[]
