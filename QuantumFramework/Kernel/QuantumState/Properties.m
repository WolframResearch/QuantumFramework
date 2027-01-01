Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["lazyClosedForm"]
PackageScope["exactNumericStateQ"]
PackageScope["simplifiedExactState"]
PackageScope["invertibleFrameQ"]
PackageScope["computationalPureState"]
PackageScope["densityMatrixEigenvalues"]



$QuantumStateProperties = {
    "StateType", "State", "Basis",
    "Amplitudes", "Amplitude", "Weights", "Probabilities", "Probability", "StateVector", "DensityMatrix",
    "AmplitudesList", "AmplitudeList", "ProbabilitiesList", "ProbabilityList",
    "NormalizedState", "NormalizedAmplitudes", "NormalizedStateVector", "NormalizedDensityMatrix",
    "Entropy", "VonNeumannEntropy", "LogicalEntropy",
    "Purity", "Type", "PureStateQ", "MixedStateQ", "MatrixQ", "VectorQ", "UnknownQ", "PhysicalQ",
    "NumericQ", "NumberQ",
    "Kind", "Scalar",
    "Norm", "TraceNorm", "NormalizedQ",
    "BlochSphericalCoordinates", "BlochCartesianCoordinates",
    "Projector", "NormalizedProjector",
    "Operator", "NormalizedOperator",
    "Eigenvalues", "Eigenvectors", "Eigenstates",
    "Computational", "SchmidtBasis", "SpectralBasis", "PrimeBasis", "UniformBasis",
    "StateTensor", "StateMatrix",
    "VectorState", "MatrixState",
    "Tensor", "Matrix", "Table",
    "Purify", "Unpurify",
    "Bend", "BendDual", "Unbend", "Double",
    "Pure", "Mixed",
    "Trace", "Transpose", "Conjugate", "ConjugateTranspose", "Inverse",
    "Physical",
    "ReverseOutput", "ReverseInput", "Reverse",
    "TensorReverseOutput", "TensorReverseInput",
    "Split", "SplitDual",
    "Bipartition",
    "Disentangle", "Decompose", "DecomposeWithAmplitudes", "DecomposeWithProbabilities",
    "SchmidtDecompose",
    "Formula", "Simplify", "FullSimplify",
    "Diagram", "CircuitDiagram",
    "BlochPlot", "AmplitudePlot", "ProbabilityPlot",
    "PieChart", "SectorChart",
    "PauliTree",
    "AmplitudeChart",
    "AmplitudesChart",
    "AmplitudesPlot",
    "BasisDecompose",
    "BlochSpherePlot",
    "BlochVector",
    "BlochVectorWithPhase",
    "Canonical",
    "CanonicalState",
    "CanonicalStateVector",
    "Compress",
    "Dagger",
    "DegenerateStateQ",
    "DensityMatrixTensor",
    "DensityTensor",
    "DensityVector",
    "DensityVectorMatrix",
    "Discard",
    "Distribution",
    "EigenPrune",
    "Eigensystem",
    "EmptyStateQ",
    "FullTransitionGraph",
    "GraphRule",
    "MatrixDimensions",
    "MatrixRepresentation",
    "MatrixStateQ",
    "MultivariateDistribution",
    "Normalize",
    "Normalized",
    "NormalizedMatrixRepresentation",
    "Number",
    "PauliGraph",
    "Permute",
    "PermuteInput",
    "PermuteOutput",
    "PhaseSpace",
    "PrimePhaseSpace",
    "PrimeQuasiProbability",
    "PrimeTransitionPhaseSpace",
    "PrimeTransitionQuasiProbability",
    "ProbabilitiesChart",
    "ProbabilitiesPlot",
    "ProbabilityAssociation",
    "ProbabilityChart",
    "QuasiProbability",
    "TensorRepresentation",
    "ToMatrix",
    "ToVector",
    "TransitionGraph",
    "TransitionPhaseSpace",
    "TransitionQuasiProbability",
    "Uncompress",
    "Undouble",
    "UnknownStateQ",
    "UnstackInput",
    "UnstackOutput",
    "Vector",
    "VectorRepresentation",
    "VectorStateQ",
    "Weight"
};

QuantumState["Properties"] := Union @ Join[$QuantumStateProperties, QuantumBasis["Properties"]]


qs_QuantumState["ValidQ"] := QuantumStateQ[qs]


QuantumState::undefprop = "property `` is undefined for this state"

QuantumState::failprop = "property `` failed with ``"

(qs_QuantumState[prop_ ? propQ, args___]) /; QuantumStateQ[Unevaluated[qs]] := With[{
    result = cachedProperty[QuantumStateProp[qs, prop, args]]
},
    If[ TrueQ[$QuantumFrameworkPropCache] && ! cachedPropertyQ[QuantumStateProp[qs, prop, args]] &&
        ! MemberQ[{"Properties", "AllProperties", "Basis", "State"}, prop] &&
        ! MemberQ[$QuantumBasisStructureProperties, prop] &&
        QuantumStateProp[qs, "Basis"]["ParameterArity"] == 0,
        cacheProperty[QuantumStateProp[qs, prop, args], result],
        result
    ] /;
        (!FailureQ[Unevaluated @ result] || Message[QuantumState::failprop, prop, result]) &&
        (!MatchQ[Unevaluated @ result, _QuantumStateProp] || Message[QuantumState::undefprop, prop])
]


QuantumStateProp[qs_, "Properties"] :=
    If[qs["Dimension"] == 2, Union @ $QuantumStateProperties, DeleteCases[Union @ $QuantumStateProperties, _ ? (StringStartsQ["Bloch"])]]

QuantumStateProp[qs_, "AllProperties"] :=
    If[qs["Dimension"] == 2, QuantumState["Properties"], DeleteCases[QuantumState["Properties"], _ ? (StringStartsQ["Bloch"])]]


(* getters *)

QuantumStateProp[QuantumState[state_, _], "State"] := state

QuantumStateProp[QuantumState[_, basis_], "Basis"] := basis

(* Direct parameter getters: the parameter spec lives in the basis. Without these,
   qs["Parameters"] falls through every QuantumStateProp clause to the generic basis
   delegation at the end of this file. The parameterization rule reads these three times per
   qs[t0] - twice in its two-stage dispatch, once in its guard. *)

QuantumStateProp[QuantumState[_, basis_], "ParameterSpec"] := basis["ParameterSpec"]

QuantumStateProp[QuantumState[_, basis_], "Parameters"] := basis["Parameters"]

QuantumStateProp[QuantumState[_, basis_], "ParameterArity"] := basis["ParameterArity"]

(* The basis's data and the shape it gives are read off the basis directly and are not cached
   here: the basis caches its own. *)
QuantumStateProp[QuantumState[_, basis_], prop_String] /; MemberQ[$QuantumBasisStructureProperties, prop] := basis[prop]


(* two types of states *)

(* Read from the container's shape rather than from its elements, so a lazy or
   symbolic container reports its type instead of falling to "UnknownType" and
   poisoning the whole "Type" cascade. *)

QuantumStateProp[qs_, "StateType"] := Replace[
    ArrayDimensions[qs["State"]],
    {
        {_Integer} -> "Vector",
        {d_Integer, d_} -> "Matrix",
        _ -> "UnknownType"
    }
]

QuantumStateProp[qs_, "VectorQ" | "VectorStateQ"] := qs["StateType"] === "Vector"

QuantumStateProp[qs_, "MatrixQ" | "MatrixStateQ"] := qs["StateType"] === "Matrix"

QuantumStateProp[qs_, "UnknownQ" | "UnknownStateQ"] := qs["StateType"] === "UnknownType"

QuantumStateProp[qs_, "PhysicalQ"] := ! qs["UnknownQ"]

(* Reading a lazy container costs a materialization, and the property cascade
   asks for the same one over and over: "Type" alone is consulted by
   PureStateQ, MixedStateQ, DegenerateStateQ and every guard branching on
   those, and each of those reads the state again. Once caches the result
   against the container expression, so a net or a deferred contraction is
   computed once per distinct state rather than once per question.

   Keying on the container rather than on the whole QuantumState is what makes
   it worth doing: states that differ only in basis share the entry, and two
   equal containers share it as well. This is sound because a container is an
   immutable expression - the same amplitudes always give the same array.

   A compute-native container skips the cache entirely rather than being stored
   in it. ArrayComputable hands a SparseArray straight back, so there is nothing
   to save; going through Once anyway would make the common path pay a hash of
   the whole array on every property read and then keep a second reference to it
   for the rest of the session. The cache is for containers that actually cost
   something to read.

   The amplitudes of f[qo] for an operator with declared parameters, a Function of
   the parameters whose body is matrixMapAmplitudes, are read as the body at
   the parameters themselves: the closed form in the parameter symbols, where
   ArrayComputable would hand the lazy container back and a reshape would expand
   it into an array of scalar Functions.

   The amplitudes of an array-valued InterpolatingFunction applied to its
   parameter, the state a numeric QuantumEvolve returns, are expanded by
   ExpandInterpolatingFunction when the function agrees with the cubic Hermite
   interpolant of its values and first derivatives on the grid at two points
   inside every step, as NDSolve's does for a first-order system at its default
   interpolation order: each amplitude is rebuilt from the same values and
   derivatives, so binding the parameter gives the solution's own values.
   ArrayComputable rebuilds each from the values alone. That reproduces an
   interpolant Interpolation builds from values alone by its default method,
   but departs from NDSolve's between grid times, and swings far beyond
   it through the pair of grid times, apart by about 1e-13 of their magnitude
   or less, by which NDSolve brackets a discontinuity it crosses. *)

(* The closed form of lazy matrix-map amplitudes, cached on the Function, so that
   evaluating it when the operator is built also serves every later read. *)
lazyClosedForm[state_] := onceInPrecision[state, Replace[state @@ Flatten[{First[state]}], a_ ? ArrayQ :> SparseArray[a]]]

computableState[qs_] := With[{state = qs["State"]},
    Which[
        ArrayComputeNativeQ[state],
        state,
        lazyMatrixMapAmplitudesQ[state],
        lazyClosedForm[state],
        MatchQ[state, _InterpolatingFunction[_]] && ArrayLazyQ[state],
        onceInPrecision[state, If[hermiteInterpolantQ[Head[state]], ExpandInterpolatingFunction[state], ArrayComputable[state]]],
        True,
        onceInPrecision[state, ArrayComputable[state]]
    ]
]

(* These three predicates answer False for a lazy or symbolic container by
   contract, since they inspect elements and a lazy container has none to
   inspect. That is the right contract for them and the wrong question to ask
   here: a state backed by a net holds numbers, and one whose amplitudes all
   evaluate to zero is degenerate, whichever container carries them. *)

QuantumStateProp[qs_, "NumericQ"] := ArrayNumericQ[computableState[qs]]

QuantumStateProp[qs_, "NumberQ"] := ArrayNumberQ[computableState[qs]]


QuantumStateProp[qs_, "Kind"] := Which[
    qs["InputQudits"] === qs["OutputQudits"] === 0,
    "Scalar",
    qs["InputQudits"] === 0,
    "State",
    qs["OutputQudits"] === 0,
    "Effect",
    True,
    "Map"
]

(* amplitudes are only defined for pure states *)

QuantumState::notpure = "is not a pure state";

QuantumStateProp[qs_, "Amplitudes"] := Block[{s = qs["Pure"], result},
    result = Enclose @ Association @ Thread[s["ElementNames"] -> ConfirmBy[Chop @ s["StateVector"], VectorQ]];
    result /; ! FailureQ[result]
]

QuantumStateProp[qs_, "Amplitude"] := Block[{s = qs["Pure"], v, pos, order},
    v = Enclose @ ConfirmBy[Chop @ s["StateVector"], VectorQ];
    pos = Catenate @ ArrayExplicitPositions[v];
    order = Ordering[pos];
    AssociationThread[
        s["Names", QuotientRemainder[pos[[order]] - 1, s["InputDimension"]] + 1],
        ArrayExplicitValues[v][[order]]
    ] /; ! FailureQ[v]
]

QuantumStateProp[qs_, "StateVector"] := Module[{result},
    result = Enclose @ Which[
        qs["StateType"] === "Vector",
        computableState[qs],
        skewMatrixStateQ[qs] && nearlyParallelQ[qs["DensityMatrix"], qs["Basis"], All] && qs["PureStateQ"],
        largestColumnVector[Normal[qs["DensityMatrix"]], qs["Basis"]],
        (* the eigenvectors are orthonormal in the computational frame *)
        skewMatrixStateQ[qs] && qs["PureStateQ"],
        QuantumState[QuantumState[skewPureVector[qs["Computational"]], QuantumBasis[qs["OutputDimensions"], qs["InputDimensions"]]], qs["Basis"]]["State"],
        (* a pure density matrix of 2^10 dimensions or more, whose eigensystem takes seconds, or a minute when exact, gives
           a state vector v with v.v^dagger = rho directly: its column with the largest diagonal entry, divided by the
           square root of that entry *)
        qs["PureStateQ"] && qs["Dimension"] >= 2 ^ 10,
        With[{m = qs["DensityMatrix"]}, With[{k = First @ Ordering[Abs @ Normal @ Diagonal[m], -1]}, SparseArray[m[[All, k]] / Sqrt[m[[k, k]]]]]],
        qs["PureStateQ"],
        Module[{eigenvalues = Chop[qs["Eigenvalues"]], pick},
            pick = ConfirmBy[Map[# =!= 0 &, eigenvalues], Apply[Or]];
            SparseArray @ First @ MapThread[Times, {Pick[qs["Eigenvectors", "Normalize" -> qs["NormalizedQ"]], pick], Pick[eigenvalues, pick]}]
        ],
        qs["Type"] === "Degenerate",
        SparseArray[{}, qs["Dimension"]],
        True,
        ArrayVector @ qs["Bend"]["State"]
    ];
    result /; !FailureQ[result]
]

(* Every column of the matrix D of a pure state v is a multiple of v. The one with the largest entry is taken as it is stored,
   since a change to the computational basis and back would multiply its roundoff in nearly parallel elements, and scaled
   to the trace of D. *)
largestColumnVector[d_, qb_] := With[{column = d[[All, Last @ First @ Position[Abs[d], Max[Abs[d]], {2}, 1]]]},
    SparseArray[column First @ guarded[read |-> {Sqrt[Abs[Tr[read[d]]]] / Norm[First @ timesElements[{read[column]}, qb, Range[qb["Qudits"]], Transpose, read]]}, d, {qb -> All}]]
]

(* the state vector of a pure state, scaled by the square root of the trace, from its density matrix in the computational
   frame: for an exact one its column with the largest diagonal entry, divided by the square root of that entry, and
   otherwise an eigenvector, where roundoff can leave the matrix short of the purity test *)
skewPureVector[qs_] /; exactNumericStateQ[qs] := With[{m = Normal @ simplifiedExactState[qs]["DensityMatrix"]},
    With[{k = First @ Ordering[N @ Re @ Diagonal[m], -1]}, m[[All, k]] / Sqrt[m[[k, k]]]]
]

skewPureVector[qs_] := Sqrt[qs["Norm"]] With[{state = qs["Normalized"]},
    If[ state["PureStateQ"],
        state["StateVector"],
        With[{m = Normal @ state["DensityMatrix"]}, Normalize @ First @ Eigenvectors[(m + ConjugateTranspose[m]) / 2, 1]]
    ]
]

(* The state in the computational basis, from which a state vector is read. A change of basis adds roundoff, after which the
   matrix of a pure state may not count as pure and has no state vector; the state vector is then found first. *)
computationalPureState[qs_] := With[{c = qs["Computational"]},
    If[qs["MatrixQ"] && ! TrueQ[c["PureStateQ"]] && TrueQ[qs["PureStateQ"]], qs["VectorState"]["Computational"], c]
]

QuantumStateProp[qs_, "AmplitudeList"] := Values @ qs["Amplitude"]

QuantumStateProp[qs_, "AmplitudesList"] := Normal @ qs["StateVector"]

QuantumStateProp[qs_, "Scalar" | "Number"] /; qs["Kind"] === "Scalar" := First[Flatten[computableState[qs]]]

QuantumStateProp[qs_, "Weights"] := Which[
    qs["PureStateQ"] || qs["VectorQ"] && ! qs["NumericQ"],
    Abs[qs["StateVector"]] ^ 2,
    qs["PhysicalQ"] || ! qs["NumericQ"],
    Abs @ Diagonal @ ketBraMatrix[qs],
    True,
    (* the repaired state's own diagonal: asking it for "Weights" retests
       PhysicalQ, which roundoff left by the repair can fail again *)
    Abs @ Diagonal @ ketBraMatrix[qs["Physical"]]
]

QuantumStateProp[qs_, "Weight"] := Normalize[qs["Weights"], Total]

QuantumStateProp[qs_, "Probabilities"] := AssociationThread[qs["Names"], qs["ProbabilityList"]]

QuantumStateProp[qs_, "ProbabilityList" | "ProbabilitiesList"] := Normal @ qs["Weight"]

QuantumStateProp[qs_, "ProbabilityAssociation" | "Probability"] := With[{proba = Chop @ SparseArray @ qs["Weight"]},
    AssociationThread[
        qs["Names", QuotientRemainder[Catenate @ proba["ExplicitPositions"] - 1, qs["InputDimension"]] + 1],
        proba["ExplicitValues"]
    ]
]

QuantumStateProp[qs_, "Distribution"] := CategoricalDistribution[qs["Names"], qs["ProbabilitiesList"]]

QuantumStateProp[qs_, "MultivariateDistribution"] := CategoricalDistribution[Comap[qs["QuditBasis"]["Decompose"], "Names"], ReshapeArray[qs["ProbabilitiesList"], qs["Dimensions"]]]

QuantumStateProp[qs_, "PhaseSpace"] /; qs["Picture"] === "PhaseSpace" := Enclose @ With[{dims = ConfirmBy[Sqrt[qs["Dimensions"]], AllTrue[IntegerQ]]},
    Fold[
        With[{ds = Dimensions[#1][[#2]] {1, 1}, lds = Dimensions[#1][[;; #2 - 1]], rds = Dimensions[#1][[#2 + 2 ;;]]},
            If[ EvenQ[ds[[1]]],
                Block[{makeTensor},
                    makeTensor[t_] := TensorProduct[ConstantArray[1, lds, SparseArray], t, ConstantArray[1, rds, SparseArray]];
                    Join[
                        Join[#1, #1 makeTensor[SparseArray[{i_, _} :> (-1) ^ Mod[i + 1, 2], ds]], #2 + 1],
                        Join[#1 makeTensor[SparseArray[{_, j_} :> (-1) ^ Mod[j + 1, 2], ds]], #1 makeTensor[SparseArray[{i_, j_} :> (-1) ^ Mod[i + j, 2], ds]], #2 + 1],
                        #2
                    ]
                ],
                #1
            ]
        ] &,
        ReshapeArray[qs["StateVector"], Catenate[{#, #} & /@ dims]],
        2 Range[qs["Qudits"]] - 1
    ]
]

QuantumStateProp[qs_, "TransitionPhaseSpace"] /; qs["Picture"] === "PhaseSpace" := Enclose @ With[{dims = ConfirmBy[Sqrt[qs["Dimensions"]], AllTrue[IntegerQ]]},
    SparseArray @ Fold[
        With[{ds = Dimensions[#1][[#2]] {1, 1}, lds = Dimensions[#1][[;; #2 - 1]], rds = Dimensions[#1][[#2 + 2 ;;]]}, {d = ds[[1]]},
            Map[
                If[ OddQ[d],
                    #,
                    Transpose @ Permute[Transpose @ Permute[#, Riffle[Range[d], Range[d] + d]], Riffle[Range[d] + d, Range[d]]]
                ] &,
                If[ EvenQ[d],
                    Block[{makeTensor},
                        makeTensor[t_] := TensorProduct[ConstantArray[1, lds, SparseArray], t, ConstantArray[1, rds, SparseArray]];
                        Join[
                            Join[#1, #1 makeTensor[SparseArray[{i_, _} :> (-1) ^ Mod[i + 1, 2], ds]], #2 + 1],
                            Join[#1 makeTensor[SparseArray[{_, j_} :> (-1) ^ Mod[j + 1, 2], ds]], #1 makeTensor[SparseArray[{i_, j_} :> (-1) ^ Mod[i + j, 2], ds]], #2 + 1],
                            #2
                        ]
                    ],
                    Join[
                        Join[ConstantArray[0, Dimensions[#1]], #1, #2 + 1],
                        Join[ConstantArray[0, Dimensions[#1]], ConstantArray[0, Dimensions[#1]], #2 + 1],
                        #2
                    ]
                ],
                {#2 - 1}
            ]
        ] &,
        ReshapeArray[qs["StateVector"], Catenate[{#, #} & /@ dims]],
        2 Range[qs["Qudits"]] - 1
    ]
]

QuantumStateProp[qs_, "PrimePhaseSpace"] /; qs["Picture"] === "PhaseSpace" := Enclose @ With[{dims = ConfirmBy[Sqrt[qs["Dimensions"]], AllTrue[IntegerQ]]},
    Chop @ ReshapeArray[qs["StateVector"], Catenate[{#, #} & /@ dims]]
]

QuantumStateProp[qs_, "PrimeTransitionPhaseSpace" | "PrimeTransitionQuasiProbability"] /; qs["Picture"] === "PhaseSpace" := Enclose @ With[{
    mat = ReshapeArray[
        Transpose[
            ReshapeArray[qs["StateVector"], Catenate[{#, #} & /@ ConfirmBy[Sqrt[qs["Dimensions"]], AllTrue[IntegerQ]]]],
            FindPermutation[Join[Range[1, 2 #, 2], Range[2, 2 # - 1, 2]]] & @ qs["Qudits"]
        ],
        {#, #} & @ Sqrt[qs["Dimension"]]
    ]
},
    SparseArray @ Chop @ Join[
        Join[ConstantArray[0, Dimensions[mat]], mat, 2],
        Join[ConstantArray[0, Dimensions[mat]], ConstantArray[0, Dimensions[mat]], 2],
        1
    ]
]

QuantumStateProp[qs_, prop : "PhaseSpace" | "TransitionPhaseSpace", opts___] := QuantumWignerTransform[qs, opts][prop]

QuantumStateProp[qs_, "PrimePhaseSpace"] :=
    QuantumPhaseSpaceTransform[qs["PrimeBasis"], If[qs["NumberQ"], N, Identity] @ QuantumBasis["Wootters"[qs["Dimension"]]]]["PrimePhaseSpace"]

QuantumStateProp[qs_, "PrimeTransitionPhaseSpace" | "PrimeTransitionQuasiProbability"] :=
    QuantumPhaseSpaceTransform[qs["PrimeBasis"], If[qs["NumberQ"], N, Identity] @ QuantumBasis["Wootters"[qs["Dimension"]]]]["PrimeTransitionPhaseSpace"]

QuantumStateProp[qs_, "QuasiProbability", opts___] :=
    ReshapeArray[
        QuantumWignerTransform[QuantumState[qs["Split", qs["Qudits"]], qs["Dimension"]], opts, "Exact" -> ! qs["NumberQ"]]["PhaseSpace"],
        If[EvenQ[qs["Dimension"]], 2, 1] {1, 1} qs["Dimension"]
    ]

QuantumStateProp[qs_, "PrimeQuasiProbability"] := With[{n = Total[FactorInteger[qs["Dimension"]][[All, 2]]]},
    ReshapeArray[
        Transpose[qs["PrimePhaseSpace"], FindPermutation[Join[Range[1, 2 n, 2], Range[2, 2 n - 1, 2]]]],
        {1, 1} qs["Dimension"]
    ]
]

QuantumStateProp[qs_, "TransitionQuasiProbability", opts___] :=
    ReshapeArray[
        QuantumWignerTransform[QuantumState[qs["Split", qs["Qudits"]], qs["Dimension"]], opts, "Exact" -> ! qs["NumberQ"]]["TransitionPhaseSpace"],
        2 {1, 1} qs["Dimension"]
    ]


QuantumStateProp[qs_, "TransitionGraph", opts : OptionsPattern[]] := With[{
    q = qs["Qudits"], dims = qs["Dimensions"]
}, {
    vs = Join[QuditBasis["X"[dims]]["Names"], QuditBasis[dims]["Names"]],
    mat = qs[If[TrueQ[Lookup[{opts, "Prime" -> True}, "Prime"]], "PrimeTransitionQuasiProbability", "TransitionQuasiProbability"]] //
        If[TrueQ[Lookup[{opts, "Positive" -> False}, "Positive"]], UnitStep[#] # - Transpose[UnitStep[- #] #], #] &
}, {
    g = WeightedAdjacencyGraph[
        vs,
        Replace[Normal[mat], 0 | 0. -> Infinity, {2}],
        FilterRules[{opts}, Options[Graph]],
        EdgeLabelStyle -> {_ -> Background -> White},
        VertexShapeFunction -> Catenate @ MapThread[{verts, color} |-> Thread[verts -> Function[Inset[Framed[Style[#2, Black], Background -> color], #1, #3]]], {Partition[vs, Times @@ dims], {LightBlue, LightRed}}],
        VertexStyle -> Catenate @ MapThread[{verts, color} |-> Thread[verts -> color], {Partition[vs, Times @@ dims], {LightBlue, LightRed}}],
        PerformanceGoal -> "Quality"
    ]
},
    Graph[g, EdgeStyle -> (# -> Replace[Sign[AnnotationValue[{g, #}, EdgeWeight]], {0 | 1 -> Red, -1 -> Blue}] & /@ EdgeList[g])]
]

QuantumStateProp[qs_, "FullTransitionGraph", opts : OptionsPattern[]] := With[{
    q = qs["Qudits"], dims = If[qs["Picture"] === "PhaseSpace", Sqrt, Identity] @ qs["Dimensions"]
}, {
    vs = QuantumTensorProduct /@ Tuples[Join[QuditBasis["X"[#]]["Names"], QuditBasis[#]["Names"]] & /@ dims],
    tensor = qs[If[TrueQ[Lookup[{opts, "Prime" -> True}, "Prime"]], "PrimeTransitionPhaseSpace", "TransitionPhaseSpace"]] //
        If[TrueQ[Lookup[{opts, "Positive" -> False}, "Positive"]], UnitStep[#] # - Transpose[UnitStep[-#] #, Catenate[Reverse /@ Partition[Range[TensorRank[#]], 2]]], #] &
},  {
    g = WeightedAdjacencyGraph[
        vs,
        Replace[
            Normal @ ReshapeArray[Transpose[tensor, Riffle[Range[q], Range[q] + q]], Length[vs] {1, 1}],
            0 -> Infinity,
            {2}
        ],
        FilterRules[{opts}, Options[Graph]],
        EdgeLabelStyle -> {_ -> Background -> White},
        VertexShapeFunction -> Join[
            {_ -> Function[Inset[Framed[Style[#2, Black], Background -> LightGray], #1, #3]]},
            Thread[QuditBasis["X"[dims]]["Names"] -> Function[Inset[Framed[Style[#2, Black], Background -> LightBlue], #1, #3]]],
            Thread[QuditBasis[dims]["Names"] -> Function[Inset[Framed[Style[#2, Black], Background -> LightRed], #1, #3]]]
        ],
        PerformanceGoal -> "Quality"
    ]
},
    Graph[g, EdgeStyle -> (# -> Replace[Sign[AnnotationValue[{g, #}, EdgeWeight]], {0 | 1 -> Red, -1 -> Blue}] & /@ EdgeList[g])]
]


QuantumStateProp[qs_, "Formula", OptionsPattern[]] /; qs["DegenerateStateQ"] := RawBoxes[0]

QuantumStateProp[qs_, "Formula", OptionsPattern[]] /; qs["EmptyStateQ"] := RawBoxes[""]

MinusBoxQ[boxes_] := MatchQ[boxes, RowBox[{"-" | _ ? MinusBoxQ, __}]]

QuantumStateProp[qs_, "Formula", OptionsPattern[{"Normalize" -> False, "Form" -> StandardForm}]] := RawBoxes @ With[{s = qs["Pure"], form = OptionValue["Form"]},
    If[ s["Dimension"] == 0, 0,
        With[{v = SparseArray @ s[If[TrueQ[OptionValue["Normalize"]], "NormalizedStateVector", "StateVector"]], d = s["InputDimension"]},
            RowBox @ MapThread[
                With[{coef = Replace[Parenthesize[#2, form, Plus], {
                    RowBox[{"-", "1"}] -> "-",
                    "1" :> If[#3 > 1, "+", Nothing],
                    x : Except[_ ? MinusBoxQ] :> If[#3 > 1, Splice[{"+", x}], x]
                }]},
                    RowBox[{coef, ToBoxes[#1, form]}]
                ] &,
                {
                    With[{pos = Catenate @ ArrayExplicitPositions[v]}, s["Names", Thread[{Quotient[pos - 1, d] + 1, Mod[pos - 1, d] + 1}]]],
                    ArrayExplicitValues[v],
                    Range[ArrayExplicitLength[v]]
                }
            ]
        ]
    ]
]

QuantumStateProp[qs_, "GraphRule"] := Block[{v = qs["Pure"]["StateVector"], pos},
    pos = QuotientRemainder[Catenate @ ArrayExplicitPositions[v] - 1, qs["InputDimension"]] + 1;
    MapThread[
        #2[[1]] -> GraphProduct[#1, #2[[2]]] &,
        {
            AdjacencyGraph @* QuditAdjacencyMatrix /@ (Sqrt[ArrayExplicitLength[v]] ArrayExplicitValues[v]),
            qs["Basis"]["GraphRules", pos]
        }
    ]
]

(* Chop and ComplexExpand thread over a whole array on their own, so they
   apply to the container directly; Simplify and FullSimplify would treat one
   as a single expression, so they are mapped over its elements. *)

QuantumStateProp[qs_, prop : "Chop" | "ComplexExpand", args___] :=
    QuantumState[Symbol[prop][computableState[qs], args], qs["Basis"][prop]]

QuantumStateProp[qs_, prop : "Simplify" | "FullSimplify", args___] :=
    QuantumState[ArrayMap[Symbol[prop][#, args] &, qs["State"], {If[qs["VectorQ"], 1, 2]}], qs["Basis"][prop]]


(* normalization *)

QuantumStateProp[qs_, "Norm"] := Simplify @ If[qs["StateType"] === "Vector", Norm[qs["StateVector"]], Tr @ qs["DensityMatrix"]]

(* The trace norm of a positive matrix is its trace, the same in every frame; that of any other matrix is the sum of its
   singular values in an orthonormal one. *)
QuantumStateProp[qs_, "TraceNorm"] /; skewMatrixStateQ[qs] := If[MatchQ[qs["Type"], "Pure" | "Mixed"], qs["Norm"], qs["Computational"]["TraceNorm"]]

QuantumStateProp[qs_, "TraceNorm"] := Total @ SingularValueList @ qs["DensityMatrix"]


QuantumStateProp[qs_, "NormalizedQ"] := qs["Norm"] == 1

QuantumStateProp[qs_, "NormalizedState"] := With[{state = computableState[qs]},
    QuantumState[
        Switch[qs["StateType"], "Vector", Normalize[state], "Matrix", normalizeMatrix[state], _, state],
        qs["Basis"]
    ]
]

QuantumStateProp[qs_, "NormalizedAmplitudes"] := With[{amplitudes = qs["Amplitudes"]},
    With[{norm = Norm[Values[amplitudes]]},
        If[TrueQ[norm == 0], $Failed, amplitudes / norm]
    ]
]

QuantumStateProp[qs_, "NormalizedStateVector"] := Normalize @ qs["StateVector"]

QuantumStateProp[qs_, "CanonicalStateVector"] := qs["StateVector"] / First[SparseArray[Chop @ qs["StateVector"]]["ExplicitValues"], 1]

QuantumStateProp[qs_, "CanonicalState"] := If[qs["PureStateQ"], QuantumState[qs["CanonicalStateVector"], qs["Basis"]], qs]

QuantumStateProp[qs_, "NormalizedDensityMatrix"] := Enclose @ Confirm[normalizeMatrix @ qs["DensityMatrix"]]

QuantumStateProp[qs_, "Operator", args___] := QuantumOperator[qs["Projector"], args]

QuantumStateProp[qs_, "NormalizedOperator"] := qs["NormalizedProjector"]["Amplitudes"]

QuantumStateProp[qs_, "Table"] := TableForm[
    qs["StateMatrix"],
    TableHeadings -> If[qs["MatrixQ"],
        {QuantumTensorProduct[qs["Output"], qs["Output"]["Dual"]]["Names"], QuantumTensorProduct[qs["Input"]["Dual"], qs["Input"]]["Names"]},
        {qs["Output"]["Names"], qs["Input"]["Names"]}
    ],
    TableAlignments -> Center
]


(* density matrix *)

QuantumStateProp[qs_, "DensityMatrix"] /; qs["StateType"] === "Vector" :=
    With[{state = qs["StateVector"]}, KroneckerProduct[state, Conjugate[state]]]

QuantumStateProp[qs_, "DensityMatrix"] /; qs["StateType"] === "Matrix" := computableState[qs]

QuantumStateProp[qs_, "DensityTensor"] := ReshapeArray[qs["DensityMatrix"], Join[qs["Dimensions"], qs["Dimensions"]]]

QuantumStateProp[qs_, "DensityMatrixTensor"] := ReshapeArray[qs["DensityMatrix"], Join[#, #] & @ qs["MatrixNameDimensions"]]

(* The density matrix as a vector, and as a map from the bent inputs to the bent outputs, in the basis qs["Basis"]["Bend"]. *)
QuantumStateProp[qs_, "DensityVectorMatrix"] := ReshapeArray[Transpose[ketBraTensor[qs], 2 <-> 3], qs["MatrixNameDimensions"] ^ 2]

QuantumStateProp[qs_, "DensityVector"] := ArrayVector @ Transpose[ketBraTensor[qs], 2 <-> 3]

ketBraTensor[qs_] := If[skewMatrixStateQ[qs], ReshapeArray[ketBraMatrix[qs, All, guardedIn[##, qs["Basis"] -> All, ConjugateTranspose] &], Join[#, #] & @ qs["MatrixNameDimensions"]], qs["DensityMatrixTensor"]]

(* An input qudit has the elements W^-1^T, and among the outputs, or in the projector, W. Unless the two are the same, the
   state is first written in the computational basis. *)
QuantumStateProp[qs_, "Projector"] /; ! realInputsQ[qs["Basis"]] := With[{projector = simplifiedExactState[qs["Computational"]]["Projector"]},
    QuantumState[projector, projectorBasis[qs["Basis"]]]
]

QuantumStateProp[qs_, "Projector"] := QuantumState[Flatten @ qs["MatrixState"]["DensityMatrix"], projectorBasis[qs["Basis"]]]

projectorBasis[qb_] := QuantumBasis[qb,
    "Output" -> QuantumTensorProduct[qb["Output"], qb["Input"]["Dual"]],
    "Input" -> QuantumTensorProduct[qb["Output"]["Dual"], qb["Input"]]
]

QuantumStateProp[qs_, "NormalizedProjector"] := QuantumState[Flatten @ qs["MatrixState"]["NormalizedDensityMatrix"], QuantumBasis[qs["Basis"], "Input" -> qs["Output"]["Dual"]]]

QuantumStateProp[qs_, "MatrixDimensions"] := Replace[{qs["Dimension"], qs["Dimension"]}, {0, 0} -> {1, 0}]

QuantumStateProp[qs_, "Eigenvalues"] := Eigenvalues[qs["DensityMatrix"]]

QuantumStateProp[qs_, "Eigenvectors", opts___] := eigenvectors[qs["DensityMatrix"], opts]

QuantumStateProp[qs_, "Eigensystem", opts___] := eigensystem[qs["DensityMatrix"], opts]

QuantumStateProp[qs_, "Eigenstates", opts___] /; skewMatrixStateQ[qs] := QuantumState[#, qs["Basis"]] & /@ qs["Computational"]["Eigenstates", opts]

QuantumStateProp[qs_, "Eigenstates", opts___] := QuantumState[#, qs["Basis"]] & /@ qs["Eigenvectors", opts]


(* entropy *)

(* The entropy is read off the eigenvalues of the density matrix: those of a diagonal matrix are its diagonal entries,
   which spares the exact eigenvalue computation of a large one. A numeric matrix of 2^10 dimensions or more is read
   in machine numbers, since its exact eigenvalues are out of reach and Simplify of an exact sum of that many distinct
   logarithms takes up to a minute; a diagonal one whose entries take at most 16 values, the maximally mixed state of
   ten qubits among them, is read exactly, its sum having at most 16 distinct terms. Any other matrix is read in its
   dense form, of which Eigenvalues gives every eigenvalue without the message it gives on a large sparse array. A
   symbolic matrix of 2^10 dimensions or more is not read: its entropy is Indeterminate. *)
QuantumStateProp[qs_, "VonNeumannEntropy" | "Entropy", logBase_ ? NumericQ] := Enclose[
    If[
        qs["PureStateQ"],
        0,
        ConfirmAssert[qs["Dimension"] < 2 ^ 10 || qs["NumericQ"]];
        Chop[Simplify[Total[- # Log[logBase, #]] & @ Normalize[Select[entropyEigenvalues[qs], ! NumericQ[#] || # != 0 &], Total]]]
    ],
    Indeterminate &
]

densityMatrixEigenvalues[m_] := With[{diagonalQ = DiagonalMatrixQ[m, Tolerance -> 0]}, Which[
    diagonalQ && (Length[m] < 2 ^ 10 || Length[DeleteDuplicates[Diagonal[m]]] <= 16), Diagonal[m],
    diagonalQ, Diagonal[N[m]],
    Length[m] >= 2 ^ 10, Eigenvalues[N[Normal[m]]],
    True, Eigenvalues[Normal[m]]
]]

QuantumStateProp[qs_, "VonNeumannEntropy" | "Entropy"] := Quantity[qs["VonNeumannEntropy", 2], "Bits"]

QuantumStateProp[qs_, {"VonNeumannEntropy" | "Entropy", logBase_}] := qs["VonNeumannEntropy", logBase]


QuantumStateProp[qs_, "LogicalEntropy"] /; machineSkewStateQ[qs] := With[{d = qs["DensityMatrix"]},
    If[Precision[d] === Infinity, 1 - Total[d Transpose[d], 2] / Tr[d] ^ 2, N[1 - guardedPurity[d]]]
]

QuantumStateProp[qs_, "LogicalEntropy"] := 1 - Tr[MatrixPower[qs["NormalizedDensityMatrix"], 2]]


(* purity *)

(* Tr[rho^2], summed over the entries as Total[rho Transpose[rho], 2], which takes n^2 products where the matrix square
   takes n^3. A numeric matrix of 2^10 dimensions or more is summed in machine numbers: Simplify of an exact sum of
   that many terms, the exponentials of a thermal state among them, takes minutes, and "Type" and "PureStateQ" read
   the purity. A symbolic matrix of that size is not read, its purity is Indeterminate: Simplify of its sum takes
   minutes when its diagonal entries are distinct parameters. *)
QuantumStateProp[qs_, "Purity"] := Enclose[
    If[ qs["StateType"] === "Vector",
        1,
        ConfirmAssert[qs["Dimension"] < 2 ^ 10 || qs["NumericQ"]];
        With[{m = ConfirmBy[If[qs["Dimension"] < 2 ^ 10, qs["NormalizedDensityMatrix"], normalizeMatrix[N[qs["DensityMatrix"]]]], MatrixQ]},
            Simplify @ Abs[Total[m Transpose[m], 2]]
        ]
    ],
    Indeterminate &
]

(* The products in the purity cancel digits in nearly parallel elements, and are taken with many digits where they would
   otherwise be taken with machine numbers: for a machine-precision matrix and for one of 2^10 dimensions or more. *)
QuantumStateProp[qs_, "Purity"] /; machineSkewStateQ[qs] := N[Abs[guardedPurity[qs["DensityMatrix"]]]]

(* Positivity is read off a Hermitian matrix, which a density matrix has in an orthonormal frame. Writing it there
   multiplies the roundoff of a machine-precision matrix, so that a machine matrix not found pure is tested again within
   the error of the products taken, and its purity is read off the matrix as stored, within the
   roundoff of its entries. An exact matrix is read in digits, its entries
   being sums of radicals that are long to simplify, and the eigenvalues of one of 2^7 dimensions or more, which take
   seconds to minutes with many digits, in machine numbers. A matrix without numeric values, whose positivity is
   not decided in any frame, is left to the next definition. *)
QuantumStateProp[qs_, "Type"] /; exactSkewStateQ[qs] && ! ArrayAllZeroQ[qs["DensityMatrix"]] := With[{m = orthonormalFrameMatrix[qs, 60]},
    Replace[
        hermitianStateType[Sequence @@ If[Length[m] < 2 ^ 7, {m, 10 ^ -30}, {N[m], 10 ^ -10}], Which[qs["ParameterArity"] > 0, "Parametric", qs["OutputDimension"] == qs["InputDimension"], "Superoperator", True, "Unknown"]],
        "Pure" /; ! unitPurityQ[qs["DensityMatrix"]] -> "Mixed"
    ] /; MatrixQ[m]
]

QuantumStateProp[qs_, "Type"] /; qs["MatrixQ"] && MatrixQ[qs["DensityMatrix"], NumericQ] && skewMatrixStateQ[qs] := With[{
    type = qs["Computational"]["Type"], d = Normal[qs["DensityMatrix"]], w = Normal[doubledReducedMatrix[qs["Basis"]]]
},
    If[ MatchQ[type, "Mixed" | "Superoperator" | "Unknown"] && MatrixQ[w, NumericQ] && (Precision[{d, w}] === MachinePrecision || nearlyParallelQ[d, qs["Basis"], All]) && Abs[Tr[d]] > 0,
        With[{error = 10 $MachineEpsilon Length[d], trace = Abs[Tr[d]]},
            Replace[
                hermitianStateType[
                    Normal @ qs["Computational"]["DensityMatrix"],
                    Min[10 ^ -6, error Length[d] Max[Abs[w] . Abs[d] . Abs[frameMatrix[qs["Basis"], Range[qs["Qudits"]], Inverse]]] / trace],
                    type
                ],
                "Pure" | "Mixed" :> If[unitPurityQ[qs, error], "Pure", "Mixed"]
            ]
        ],
        type
    ]
]

(* The positivity of a matrix without numeric values is not decided. That such a matrix is not 0 is seen at a sample, where
   the zero test of its entries can take minutes. *)
QuantumStateProp[qs_, "Type"] /; qs["MatrixQ"] && skewMatrixStateQ[qs] && ! MatrixQ[qs["DensityMatrix"], NumericQ] && ! zeroAtSampleQ[sampleMatrix[Normal[qs["DensityMatrix"]]]] :=
    Which[qs["ParameterArity"] > 0, "Parametric", qs["OutputDimension"] == qs["InputDimension"], "Superoperator", True, "Unknown"]

QuantumStateProp[qs_, "Type"] := Which[
    qs["Dimension"] == 0,
    "Empty",
    ArrayAllZeroQ[computableState[qs]],
    (* TrueQ[qs["Purity"] == Indeterminate], *)
    "Degenerate",
    qs["VectorQ"] || PositiveSemidefiniteMatrixQ[N @ qs["DensityMatrix"]] && TrueQ[qs["Purity"] == 1],
    "Pure",
    PositiveSemidefiniteMatrixQ[N @ qs["DensityMatrix"]],
    "Mixed",
    qs["ParameterArity"] > 0,
    "Parametric",
    qs["MatrixQ"] && qs["OutputDimension"] == qs["InputDimension"],
    "Superoperator",
    True,
    "Unknown"
]

QuantumStateProp[qs_, "PureStateQ"] := qs["Type"] === "Pure"

QuantumStateProp[qs_, "MixedStateQ"] := qs["Type"] === "Mixed"

QuantumStateProp[qs_, "DegenerateStateQ"] := qs["Type"] === "Degenerate"

QuantumStateProp[qs_, "EmptyStateQ"] := qs["Type"] === "Empty"

QuantumStateProp[qs_, "UnknownQ"] := qs["Type"] === "Unknown"


(* transforms *)

QuantumStateProp[qs_, "Computational"] := If[
    qs["Basis"]["ComputationalQ"],
    QuantumState[qs["State"], QuantumBasis[qs["OutputDimensions"], qs["InputDimensions"], "Label" -> qs["Label"]]],
    QuantumState[qs,
        "Output" -> QuditBasis[qs["OutputDimensions"]],
        "Input" -> QuditBasis[qs["InputDimensions"]]["Dual"]
    ]
]

QuantumStateProp[qs_, "Canonical"] := QuantumState[qs, qs["Basis"]["Canonical"]]


QuantumStateProp[qs_, "SchmidtBasis", dim : _Integer | Automatic : Automatic] /; qs["VectorQ"] && (dim === Automatic || Divisible[qs["Dimension"], dim]) := Module[{
    uMatrix, alphaValues, wMatrix,
    n = Replace[dim, Automatic :> If[
        qs["Qudits"] > 1,
        First @ qs["Dimensions"],
        Replace[Divisors[qs["Dimension"]], {{1, d_} :> d, {___, d_, _} :> d}]
    ]],
    m,
    state = qs["Computational"],
    mat
},
    m = qs["Dimension"] / n;
    mat = ReshapeArray[state["StateVector"], {n, m}];
    {uMatrix, alphaValues, wMatrix} = SingularValueDecomposition[mat];
    QuantumState[
        Flatten @ alphaValues,
        QuantumBasis[
            {
                QuditBasis[Association @ MapIndexed[Subscript["u", First @ #2] -> #1 &, Transpose[uMatrix]]],
                QuditBasis[Association @ MapIndexed[Subscript["v", First @ #2] -> #1 &, ConjugateTranspose[wMatrix]]]
            },
            Sequence @@ qs["Basis"]["Options"]
        ]
    ]
]

(* A Schmidt basis belongs to a pure state. A density matrix that is pure, or zero, takes the Schmidt basis of its
   state vector in the computational frame, scaled by the square root of its trace; a mixed one has none, and fails
   with QuantumState::notpure. Exact numeric entries are simplified first, so that a purity written as radicals is
   read as the 1 it is. A symbolic density matrix fails with QuantumState::symbolicschmidt: a state vector read off
   it holds for some parameter values only. *)
QuantumStateProp[qs_, "SchmidtBasis", dim : _Integer | Automatic : Automatic] /; qs["MatrixQ"] := With[{c = simplifiedExactState[computationalPureState[qs]]},
    Which[
        c["VectorQ"],
        c["SchmidtBasis", dim],
        ! c["NumericQ"],
        Failure["SymbolicDensityMatrix", <|"MessageTemplate" :> QuantumState::symbolicschmidt|>],
        c["PureStateQ"] || c["DegenerateStateQ"],
        With[{v = c["Normalized"]["VectorState"]}, QuantumState[Sqrt[c["Norm"]] v["StateVector"], v["Basis"]]]["SchmidtBasis", dim],
        True,
        Failure["NotPure", <|"MessageTemplate" :> QuantumState::notpure|>]
    ]
]

QuantumState::symbolicschmidt = "is a symbolic density matrix; its Schmidt basis is taken from a state vector only";


QuantumStateProp[qs_, "PrimeBasis"] := QuantumState[qs, QuantumBasis[primeFactors[qs["OutputDimension"]], primeFactors[qs["InputDimension"]]]]


(* A state vector held in a frame that is not unitary on each qudit is first written in the computational frame; a
   density matrix, stored by similarity, has the right partial trace in any invertible frame. A state with no density matrix in the computational frame is refused before the
   trace. *)
QuantumStateProp[qs_, "Bipartition", bipartition : {{_Integer..}, {_Integer..}}] := With[{
    qudits = Catenate @ bipartition,
    allQudits = Range[qs["Qudits"]]
},
    With[{trace = Complement[allQudits, qudits]},
        If[ computationalDensityMatrixQ[qs],
            QuantumPartialTrace[If[qs["VectorQ"] && ! qs["ComputationalQ"] && ! unitaryFrameQ[qs["Basis"]], qs["Computational"], qs], trace][
                "Bipartition",
                bipartition[[1]] /. Thread[
                    Join[Complement[allQudits, trace], trace] -> allQudits
                ]
            ],
            Failure["NoDensityMatrix", <|"MessageTemplate" :> QuantumState::nodensitymatrix|>]
        ]
    ] /; DuplicateFreeQ[qudits] && ContainsAll[allQudits, qudits]
]

(* A permutation of the qudits returns a state in the Schrodinger picture, so a state with no density matrix in the
   computational frame is refused before it. *)
QuantumStateProp[qs_, "Bipartition", qudits : {_Integer..}] /; ContainsAll[Range[qs["Qudits"]], qudits] := If[
    computationalDensityMatrixQ[qs],
    If[realInputsQ[qs["Basis"]], qs, simplifiedExactState[qs["Computational"]]]["Split", qs["Qudits"]]["Permute", FindPermutation[Join[qudits, Complement[Range[qs["Qudits"]], qudits]]]]["Bipartition", Times @@ qs["Dimensions"][[qudits]]],
    Failure["NoDensityMatrix", <|"MessageTemplate" :> QuantumState::nodensitymatrix|>]
]

(* A change of basis to the computational frame exists when each qudit's basis elements form a square matrix of
   full rank. The rank of an exact numeric frame is read in machine numbers, which keeps roots-of-unity frames fast,
   when its nonzero entries lie between 10^-290 and 10^290 in size (machineRangeQ), and exactly where that falls short:
   nearly parallel elements, as {1, 0} and {1, 10^-14}, are independent. An approximate frame is ranked at its own
   precision. *)
invertibleFrameQ[qb_] := AllTrue[
    Join[qb["Output"]["Decompose"], qb["Input"]["Decompose"]],
    With[{m = Normal @ #["ReducedMatrix"]}, SquareMatrixQ[m] && fullRankQ[m]] &
]

fullRankQ[m_ /; ArrayQ[m, 2, NumericQ] && Precision[m] === Infinity] := machineRangeQ[ReIm[m]] && MatrixRank[N[m]] == Length[m] || MatrixRank[m] == Length[m]
fullRankQ[m_] := MatrixRank[m] == Length[m]

(* The coefficients of a state vector in a frame that is unitary on each qudit are its amplitudes up to a local
   unitary, which changes no entanglement quantity; in any other frame they are not. A numeric frame is tested
   numerically. *)
unitaryFrameQ[qb_] := AllTrue[
    Join[qb["Output"]["Decompose"], qb["Input"]["Decompose"]],
    With[{m = Normal @ #["ReducedMatrix"]},
        SquareMatrixQ[m] && ArrayQ[m, 2, NumericQ] && ! skewElementsQ[m]
    ] &
]

QuantumState::nodensitymatrix = "has no density matrix in the computational basis: it is held in the phase-space picture, or as a density matrix in a frame that has no inverse";

computationalDensityMatrixQ[qs_] := qs["Picture"] =!= "PhaseSpace" && (qs["VectorQ"] || qs["ComputationalQ"] || invertibleFrameQ[qs["Basis"]])

(* A split reads the state itself: in the computational frame, or as a state vector with approximate or symbolic
   coefficients in a frame unitary on each qudit. Any other state is first written in the computational frame, a
   state vector from any frame and a density matrix, stored by similarity, from an invertible one, two-qudit states
   included; a pair split ends here too, on the two-qudit state its partial trace leaves. A ket with exact numeric
   coefficients is written there from a unitary frame too: the frame's own elements, roots of unity in a Fourier
   frame, would otherwise enter its Schmidt basis as sums that cancel to exact zeros, on which every Abs or comparison
   raises N::meprec. Exact or symbolic entries are simplified after the change of basis, which leaves them as long
   unsimplified sums on which exact trace norms stall; Simplify acts on the Normal array, a SparseArray being atomic
   to it. A state held in the phase-space picture, or a density matrix in a frame with no inverse, has no density
   matrix in the computational frame and is refused. A computational state is regrouped into the two parts, a
   two-qudit state in a unitary frame is returned as it is, and any other state vector in a unitary frame takes its
   Schmidt basis. *)
QuantumStateProp[qs_, "Bipartition", dim : _Integer | Automatic : Automatic] := Which[
    ! computationalDensityMatrixQ[qs],
    Failure["NoDensityMatrix", <|"MessageTemplate" :> QuantumState::nodensitymatrix|>],
    ! qs["ComputationalQ"] && (qs["MatrixQ"] || exactNumericStateQ[qs] || ! unitaryFrameQ[qs["Basis"]]),
    With[{c = qs["Computational"]},
        Which[exactNumericStateQ[c], simplifiedExactState[c], Precision[c["State"]] === Infinity, QuantumState[Simplify[Normal @ c["State"]], c["Basis"]], True, c]
    ]["Bipartition", dim],
    qs["Qudits"] == 2,
    qs,
    qs["ComputationalQ"],
    QuantumState[qs, With[{d = Replace[dim, Automatic :> If[qs["Qudits"] > 1, First @ qs["Dimensions"], Replace[Divisors[qs["Dimension"]], {{1, d_} :> d, {___, d_, _} :> d}]]]}, {d, qs["Dimension"] / d}]],
    True,
    qs["SchmidtBasis", dim]
]

exactNumericStateQ[qs_] := qs["NumericQ"] && Precision[qs["State"]] === Infinity

(* An entry in which Simplify leaves a root of unity, a power of E or of -1, is reduced by RootReduce to a single
   algebraic number, in which a sum of roots of unity that cancels is 0; within 5 seconds, or the entry stays as
   Simplify leaves it. *)
simplifiedExactState[qs_] := If[
    exactNumericStateQ[qs],
    With[{s = Simplify[Normal @ qs["State"]]},
        QuantumState[
            If[ FreeQ[s, Power[E, _] | Power[-1, _Rational]],
                s,
                TimeConstrained[Map[If[FreeQ[#, Power[E, _] | Power[-1, _Rational]], #, RootReduce[#]] &, s, {ArrayDepth[s]}], 5, s]
            ],
            qs["Basis"]
        ]
    ],
    qs
]

QuantumStateProp[qs_, "SpectralBasis"] := QuantumState[
    Chop @ SparseArray @ If[qs["VectorQ"], qs["Eigenvalues"], DiagonalMatrix[qs["Eigenvalues"]]],
    QuantumBasis[Association @ Catenate @ MapIndexed[
            If[ qs["InputDimension"] == 1,
                Subscript["s", First @ #2],
                QuditName[QuditName[Subscript["s", First @ #2]], QuditName[Subscript["s", Last @ #2]]["Dual"]]
            ] -> #1 &,
            Partition[qs["Eigenvectors"], qs["InputDimension"]],
            {2}
        ]
    ]
]

QuantumStateProp[qs_, "UniformBasis"] /; qs["VectorQ"] := QuantumState[Table[1 / Sqrt[qs["Dimension"]], qs["Dimension"]],
    QuantumBasis[AssociationThread[Array[Subscript["u", #] &, qs["Dimension"]], Normal[DiagonalMatrix[Sqrt[qs["Dimension"]] qs["StateVector"]]]]]
]

QuantumStateProp[qs_, "Disentangle"] /; qs["PureStateQ"] := With[{s = qs["SchmidtBasis"]},
	MapThread[QuantumState[SparseArray[#1 -> #2, s["Dimension"]], s["Basis"]] &, {ArrayExplicitPositions[s["StateVector"]], ArrayExplicitValues[s["StateVector"]]}]
]

QuantumStateProp[qs_, "Decompose", {}] := {{qs}}

QuantumStateProp[qs_, "Decompose", dims : {_Integer ? Positive ...}] /; qs["VectorQ"] || qs["DegenerateStateQ"] || qs["EmptyStateQ"] := Enclose @ If[Length[dims] == 1, {{qs}},
Block[{s = Confirm @ qs["SchmidtBasis", First[dims]], basis},
    basis = s["Basis"]["Decompose"];
    If[s["DegenerateStateQ"], Return[{QuantumState[0, #] & /@ basis}]];
	MapIndexed[{v, idx} |->
		Splice[Catenate /@ Tuples[If[Length[basis] == 2, MapAt[Confirm @ #["Decompose", {}] &, 1], Identity] @
            MapAt[Confirm @ #["Decompose", Rest[dims]] &, -1] @ MapIndexed[QuantumState[SparseArray[idx -> If[#2 === {1}, v, 1], #["Dimension"]], #] &, basis]]],
		ArrayExplicitValues[s["StateVector"]]
	]
]]

QuantumStateProp[qs_, "Decompose", All] := MapThread[QuantumState, {#, qs["QuditBasis"]["Decompose"]}] & /@ qs["Decompose", qs["Dimensions"]]


decompose[qs_, {}] := {1 -> {qs}}

decompose[qs_, dims : {_Integer ? Positive ...}] := Enclose @ If[Length[dims] == 1, {1 -> {qs}}, Block[{s = Confirm @ qs["SchmidtBasis", First[dims]], basis},
    basis = s["Basis"]["Decompose"];
    If[s["DegenerateStateQ"], Return[{1 -> (QuantumState[0, #] & /@ basis)}]];
	MapIndexed[{v, idx} |->
		With[{decomp = If[Length[basis] == 2, MapAt[Confirm @ decompose[#, {}] &, 1], Identity] @
            MapAt[Confirm @ decompose[#, Rest[dims]] &, -1] @ Map[QuantumState[SparseArray[idx -> 1, #["Dimension"]], #] &, basis]
        },
            Splice @ Thread[v Times @@@ Tuples[decomp[[All, All, 1]]] -> Catenate /@ Tuples[decomp[[All, All, 2]]]]
        ],
		ArrayExplicitValues[s["StateVector"]]
	]
]]

decompose[qs_, All] := MapAt[MapThread[QuantumState, {#, qs["QuditBasis"]["Decompose"]}] &, {All, 2}] @ decompose[qs, qs["Dimensions"]]


QuantumStateProp[qs_, "DecomposeWithProbabilities", dims : {_Integer ? Positive ...} | All] /; qs["VectorQ"] || qs["DegenerateStateQ"] := SubsetMap[Normalize[#, Total] &, {All, 1}] @ decompose[qs, dims]

QuantumStateProp[qs_, "DecomposeWithAmplitudes", dims : {_Integer ? Positive ...} | All] /; qs["VectorQ"] || qs["DegenerateStateQ"] := decompose[qs, dims]

QuantumStateProp[qs_, prop : "DecomposeWithProbabilities" | "DecomposeWithAmplitudes", dims : {_Integer ? Positive ...}] /; skewMatrixStateQ[qs] := qs["Computational"][prop, dims]

QuantumStateProp[qs_, prop : "DecomposeWithProbabilities" | "DecomposeWithAmplitudes", dims : {_Integer ? Positive ...}] /; qs["MatrixQ"] :=
    Enclose @ SubsetMap[Normalize[#, Total] &, {All, 1}] @ Catenate @ MapThread[
        {p, v} |-> If[p == 0,
            Nothing,
            (* MapAt[QuantumState[Partition[#, Sqrt[Length[#]]] & @ #["Computational"]["StateVector"]] &, {All, 2, All}] @ *)
                MapAt[p # &, Confirm @ QuantumState[v, qs["Basis"]][prop, dims], {All, 1}]
        ],
        qs["Eigensystem"]
    ]

QuantumStateProp[qs_, prop : "Decompose" | "DecomposeWithProbabilities" | "DecomposeWithAmplitudes"] := qs[prop, primeFactors[qs["Dimension"]]]

QuantumStateProp[qs_, "SchmidtDecompose"] := #1 Inactive[CircleTimes] @@ ##2 & @@@
		MapAt[MatrixForm @ ReshapeArray[#["Computational"]["StateVector"], If[qs["MatrixQ"], qs["MatrixNameDimensions"], qs["OutputDimensions"]]] &, {All, 2, All}] @
			If[qs["MatrixQ"], qs["Bend"], qs]["DecomposeWithProbabilities", If[qs["MatrixQ"], qs["Dimensions"], qs["OutputDimensions"]]] // Total // Chop


QuantumStateProp[qs_, "BasisDecompose"] := With[{tensor = toTensor @ qs["StateTensor"], basis = qs["QuditBasis"]["Decompose"]},
	Switch[
		TensorRank[tensor],
		1, Return[{1 -> {qs}}],
		2, Block[{u, s, v},
			{u, s, v} = SingularValueDecomposition[tensor];
			s = SparseArray[Diagonal[s]];
			MapThread[#1 -> {#2, #3} &, {
				s["ExplicitValues"],
				QuantumState[#, First[basis]] & /@ Extract[Transpose[u], s["ExplicitPositions"]],
				QuantumState[#, Last[basis]] & /@ Extract[ConjugateTranspose[v], s["ExplicitPositions"]]
			}]
        ]
		,
		_,
		With[{restBasis = QuantumTensorProduct[Rest[basis]]},
			With[{p = #[[1]], decompose = QuantumState[#[[2, 2]], restBasis]["BasisDecompose"]},
				Splice[MapAt[Prepend[#[[2, 1]]], {All, 2}] @ MapAt[p * # &, {All, 1}] @ decompose]
			] & /@ QuantumState[qs, {First[basis], Times @@ Rest[basis]}]["BasisDecompose"]
		]
	]
]

QuantumStateProp[qs_, "Compress"] := With[{decomp = qs["DecomposeWithProbabilities"]},
	QuantumState[
		decomp[[All, 1]],
		QuantumBasis @ QuditBasis[
            Array[Subscript[\[FormalC], #] &, Length[decomp]],
            Join @@@ Map[First @ Extract[#["Basis"]["Representations"], ArrayExplicitPositions[#["State"]]] &, decomp[[All, 2]], {2}]
        ]
	]
]

PrimesUpTo[n_Integer] := If[n < 2, {}, First @ NestWhile[{Append[#[[1]], Prime[#[[2]]]], #[[2]] + 1} &, {{2}, 2}, Last[#[[1]]] < n &]]

DimensionPartition[n_Integer] := Sort @ First @ TakeSmallestBy[IntegerPartitions[n, All, PrimesUpTo[n]], Apply[Times], 1]

QuantumStateProp[qs_, "Uncompress", ds : {_Integer ? Positive..} | Automatic : Automatic] /; qs["Qudits"] == 1 := Enclose @ Module[{
    qb = qs["Basis"]["QuditBasis"]["Canonical"],
    repr, d,
    dims
},
    repr = Values[qb["Representations"]];
    d = qb["ElementDimension"];
    dims = ConfirmBy[Replace[ds, Automatic -> DimensionPartition[d]], Total[#] == d &];
    QuantumState[
        qs["StateVector"] . Flatten /@ kroneckerProduct @@@ Map[TakeList[#, dims] &, repr],
        dims
    ]
]

QuantumStateProp[qs_, "Uncompress", dims : {_Integer ? Positive..} | Automatic : Automatic] := QuantumState[qs, QuantumBasis[qs["Dimension"]]]["Uncompress", dims]


QuantumStateProp[qs_, "Normalized" | "NormalizedState" | "Normalize"] :=
    QuantumState[If[qs["StateType"] === "Vector", qs["NormalizedStateVector"], qs["NormalizedDensityMatrix"]], qs["Basis"]]


QuantumStateProp[qs_, "Bend"] := simplifyLabel @ QuantumState[qs["DensityVector"], qs["Basis"]["Bend"], "Label" -> CircleTimes[qs["Label"], SuperStar[qs["Label"]]]]

QuantumStateProp[qs_, "BendDual"] := simplifyLabel @ QuantumState[qs["DensityVector"], qs["Basis"]["BendDual"], "Label" -> CircleTimes[qs["Label"], SuperStar[qs["Label"]]]]


QuantumStateProp[qs_, "Double"] := With[{out = qs["OutputQudits"], in = qs["InputQudits"]},
    qs["Bend"]["PermuteOutput", FindPermutation @ Riffle[Range[out], Range[out + 1, 2 out]]]["PermuteInput", FindPermutation @ Riffle[Range[in], Range[in + 1, 2 in]]]
]

QuantumStateProp[qs_, "Unbend"] := Enclose @ With[{out = Sqrt[qs["OutputDimension"]], in = Sqrt[qs["InputDimension"]]},
    If[
        qs["VectorQ"] && IntegerQ[out] && IntegerQ[in],
        (* every key at once, which skips rebuilding the basis once per option rule *)
        With[{basis = QuantumBasis[<|
                "Input" -> ConfirmBy[qs["Input"]["TakeDimension", in], QuditBasisQ],
                "Output" -> ConfirmBy[qs["Output"]["TakeDimension", out], QuditBasisQ],
                qs["Basis"]["Options"]
            |>]
        },
            QuantumState[
                fromKetBraMatrix[
                    ReshapeArray[
                        Transpose[ReshapeArray[qs["StateVector"], {out, out, in, in}], {1, 3, 2, 4}],
                        Table[out * in, 2]
                    ],
                    basis
                ],
                basis
            ]
        ],
        qs
    ]
]

QuantumStateProp[qs_, "Undouble"] := Enclose @ With[{out = ConfirmBy[qs["OutputQudits"] / 2, IntegerQ], in = ConfirmBy[qs["InputQudits"] / 2, IntegerQ]},
    qs["PermuteOutput", PermutationCycles @ Riffle[Range[out], Range[out + 1, 2 out]]]["PermuteInput", PermutationCycles @ Riffle[Range[in], Range[in + 1, 2 in]]]["Unbend"]
]

QuantumStateProp[qs_, "Purify"] := Sqrt[qs]["Bend"]

QuantumStateProp[qs_, "Unpurify"] := qs["Unbend"] ^ 2


QuantumStateProp[qs_, "Pure"] := If[qs["PureStateQ"] || qs["DegenerateStateQ"] || qs["EmptyStateQ"], qs, qs["Bend"]]

QuantumStateProp[qs_, "Mixed"] := If[qs["MixedStateQ"], qs, qs["Unbend"]]


QuantumStateProp[qs_, "VectorState" | "ToVector" | "Vector"] := If[qs["VectorQ"], qs, QuantumState[qs["StateVector"], qs["Basis"]]]

QuantumStateProp[qs_, "MatrixState" | "ToMatrix"] := If[qs["MatrixQ"], qs, QuantumState[fromKet[qs["StateVector"], qs["Basis"]], qs["Basis"]]]

QuantumStateProp[qs_, "Transpose"] := With[{qb = qs["Basis"]["Transpose"], dims = qs["MatrixNameDimensions"]},
    If[ qs["VectorQ"],
        QuantumState[ArrayVector @ Transpose[qs["StateMatrix"]], qb],
        mapKetBra[ReshapeArray[Transpose[ReshapeArray[#, Join[dims, dims]], {2, 1, 4, 3}], qb["MatrixDimensions"]] &, qs, qb]
    ]
]

(* Partial transpose swaps the ket and bra sides of the chosen qudits, so those
   qudits' basis elements are conjugated (dual contraction convention, see
   QuantumBasis "Transpose"); the other qudits keep their elements. *)
QuantumStateProp[qs_, "Transpose", qudits : {_Integer...}] := With[{out = qs["Basis"]["OutputQudits"]},
    mapKetBra[
        ReshapeArray[
            Transpose[ReshapeArray[#, Join[qs["Dimensions"], qs["Dimensions"]]], Cycles[{#, # + qs["Qudits"]} & /@ qudits]],
            qs["MatrixDimensions"]
        ] &,
        qs,
        QuantumBasis[qs["Basis"],
            "Output" -> qs["Output"]["Conjugate", Select[qudits, # <= out &]],
            "Input" -> qs["Input"]["Conjugate", Select[qudits, # > out &] - out]
        ],
        qudits
    ]
]

QuantumStateProp[qs_, "ReverseOutput"] := qs["PermuteOutput", FindPermutation[Reverse @ Range @ qs["OutputQudits"]]]

QuantumStateProp[qs_, "ReverseInput"] := qs["PermuteInput", FindPermutation[Reverse @ Range @ qs["InputQudits"]]]

QuantumStateProp[qs_, "Reverse"] := qs["ReverseOutput"]["ReverseInput"]

QuantumStateProp[qs_, "Trace"] := QuantumPartialTrace[qs]

QuantumStateProp[qs_, "Trace", qudits : {_Integer...}] := QuantumPartialTrace[qs, qudits]

QuantumStateProp[qs_, "Discard", qudits : {_Integer...}] /; ContainsOnly[qudits, Range[qs["OutputQudits"]]] :=
    QuantumOperator["Discard", qudits, qs["OutputDimensions"][[qudits]]][qs]

(* the conjugate of D is the matrix of the conjugate state on the qudits whose elements are conjugated *)
QuantumStateProp[qs_, prop : "Dual" | "Conjugate", args___] /; skewMatrixStateQ[qs] := With[{qb = qs["Basis"][prop, args]}, {
    conjugated = Pick[Range[qs["Qudits"]], MapThread[Normal[#1["ReducedMatrix"]] =!= Conjugate[Normal[#2["ReducedMatrix"]]] &,
        {Join[qb["Output"]["Decompose"], qb["Input"]["Decompose"]], Join[qs["Output"]["Decompose"], qs["Input"]["Decompose"]]}][[;; qs["Qudits"]]]]
},
    If[conjugated === {}, QuantumState[conjugatedAmplitudes[qs["State"]], qb], mapKetBra[ArrayConjugate, qs, qb, conjugated]]
]

QuantumStateProp[qs_, prop : "Dual" | "Conjugate", args___] := QuantumState[conjugatedAmplitudes[qs["State"]], qs["Basis"][prop, args]]

QuantumStateProp[qs_, "ConjugateTranspose" | "Dagger"] := simplifyLabel @ QuantumState[qs["Conjugate"]["Transpose"], "Label" -> SuperDagger[qs["Label"]]]

(* "Physical" and "EigenPrune" rebuild a state as sum_k w_k |v_k><v_k|, which takes
   an orthonormal eigenbasis, one that a Hermitian matrix has. So every machine
   density matrix is replaced by its Hermitian part (m + m^†)/2, the Hermitian
   matrix nearest to it and the matrix itself when it is Hermitian: a matrix that
   roundoff, integration error or noise left slightly non-Hermitian then gives a
   state that does not depend on which eigensolver roundoff selects. "Physical"
   takes the Hermitian part before it divides by the trace. An exact or symbolic
   matrix is taken as it is.

   "Physical" returns the density matrix nearest to the state in the
   Hilbert-Schmidt norm, nearestDensityMatrix: the eigenvalues are projected onto
   the probability simplex, so the smallest are set to 0 and the others all
   shifted by one common amount. A spectrum that is not numeric cannot be
   ordered, so its negative eigenvalues are set to 0 and the rest rescaled. The
   result is returned with every entry it has: setting a small entry to 0 can
   give the matrix a negative eigenvalue again, as the population 2.5 10^-11 of a
   pure state does when it is removed and its coherence 5 10^-6 is kept.
   "EigenPrune" is a different operation: it keeps the n eigenvalues of largest
   magnitude, whatever their sign, and by default ("Normalize" -> True)
   rescales them to trace 1, a rank-n truncation rather than a nearest state. *)
machineHermitianPart[m_] := If[MatrixQ[m, NumericQ] && Precision[m] === MachinePrecision, (m + ConjugateTranspose[m]) / 2, m]

(* a physical state is returned as it is stored: a basis change there and back would round it *)
QuantumStateProp[qs_, "Physical"] /; skewMatrixStateQ[qs] && TrueQ[qs["PhysicalQ"]] := qs

QuantumStateProp[qs_, prop : "Physical" | "EigenPrune", args___] /; skewMatrixStateQ[qs] := QuantumState[qs["Computational"][prop, args], qs["Basis"]]

QuantumStateProp[qs_, "Physical"] := If[qs["PhysicalQ"], qs,
	Block[{d, u},
		{d, u} = eigensystem[normalizeMatrix[machineHermitianPart[qs["DensityMatrix"]]], Chop -> True, "Normalize" -> True];
		QuantumState[
			If[ VectorQ[Re[d], NumericQ],
				nearestDensityMatrix[{d, u}],
				Transpose[u] . DiagonalMatrix[Normalize[Max[#, 0] & /@ Re[d], Total]] . Conjugate[u]
			],
			qs["Basis"]
		]
    ]
]

QuantumStateProp[qs_, "EigenPrune", n : _Integer ? Positive : 1, opts : OptionsPattern["Normalize" -> True]] /; qs["NumericQ"] :=
	Block[{d, u, p},
		{d, u} = eigensystem[machineHermitianPart[qs["DensityMatrix"]], Chop -> True, "Normalize" -> True];
        p = Catenate[PositionLargest[Abs[d], n]];
        d = d[[p]];
		If[TrueQ[OptionValue["Normalize"]], d = Normalize[d, Total]];
        u = u[[p]];
		QuantumState[Transpose[u] . DiagonalMatrix[d] . Conjugate[u] // Chop, qs["Basis"]]
    ]


QuantumStateProp[qs_, prop : "TensorReverseOutput" | "TensorReverseInput", qudits : {_Integer...}] /; skewMatrixStateQ[qs] := With[{
    legs = qudits + If[prop === "TensorReverseInput", qs["OutputQudits"], 0]
},
    mapKetBra[
        ReshapeArray[Reverse[ReshapeArray[#, Join[qs["Dimensions"], qs["Dimensions"]]], Join[legs, qs["Qudits"] + legs]], qs["MatrixDimensions"]] &,
        qs, qs["Basis"], legs
    ]
]

QuantumStateProp[qs_, "TensorReverseOutput", qudits : {_Integer...}] := QuantumState[
    If[qs["VectorQ"], ArrayVector, ReshapeArray[#, qs["MatrixDimensions"]] &] @
        Reverse[qs["StateTensor"], If[qs["VectorQ"], qudits, Join[qudits, qs["Qudits"] + qudits]]],
    qs["Basis"]
]

QuantumStateProp[qs_, "TensorReverseInput", qudits : {_Integer...}] := QuantumState[
    If[qs["VectorQ"], ArrayVector, ReshapeArray[#, qs["MatrixDimensions"]] &] @
        Reverse[qs["StateTensor"], qs["OutputQudits"] + If[qs["VectorQ"], qudits, Join[qudits, qs["Qudits"] + qudits]]],
    qs["Basis"]
]


QuantumStateProp[qs_, "Permute", perm_Cycles] := If[
    perm === Cycles[{}],
    qs,
    If[ qs["VectorQ"],
        QuantumState[ArrayVector @ Transpose[qs["StateTensor"], perm], qs["Basis"]["Permute", perm]],
        (* the qudits that the permutation moves between the outputs and the inputs keep their components *)
        With[{list = PermutationList[perm, qs["Qudits"]], qb = qs["Basis"]["Permute", perm]}, With[{
            moved = Select[Range[qs["Qudits"]], (# <= qs["OutputQudits"]) =!= (list[[#]] <= qb["OutputQudits"]) &]
        },
        mapKetBra[
            ReshapeArray[
                Transpose[
                    ReshapeArray[#, Join[qs["Dimensions"], qs["Dimensions"]]],
                    PermutationCycles[Join[list, list + qs["Qudits"]]]
                ],
                Table[qs["Dimension"], 2]
            ] &,
            qs, qb, moved, list[[moved]]
        ]]]
    ]
]

QuantumStateProp[qs_, "PermuteOutput", perm_Cycles] := If[
    perm === Cycles[{}],
    qs,
    QuantumState[
        If[ qs["VectorQ"],
            ArrayVector @ Transpose[qs["StateTensor"], perm],
            ReshapeArray[
                Transpose[qs["StateTensor"], PermutationCycles[With[{list = PermutationList[perm, qs["Qudits"]]}, Join[list, list + qs["Qudits"]]]]],
                Table[qs["Dimension"], 2]
            ]
        ],
        qs["Basis"]["PermuteOutput", perm]
    ]
]

QuantumStateProp[qs_, "PermuteInput", perm_Cycles] := If[
    perm === Cycles[{}],
    qs,
    QuantumState[
        With[{inPerm = PermutationCycles @ Join[Range[qs["OutputQudits"]], PermutationList[perm, qs["InputQudits"]] + qs["OutputQudits"]]},
            If[ qs["VectorQ"],
                ArrayVector @ Transpose[qs["StateTensor"], inPerm],
                ReshapeArray[
                    Transpose[qs["StateTensor"], PermutationCycles[With[{list = PermutationList[inPerm, qs["Qudits"]]}, Join[list, list + qs["Qudits"]]]]],
                    Table[qs["Dimension"], 2]
                ]
            ]
        ],
        qs["Basis"]["PermuteInput", perm]
    ]
]

QuantumStateProp[qs_, prop : "Permute" | "PermuteOutput" | "PermuteInput", list_List] := qs[prop, FindPermutation[list]]


(* The qudits that a split moves to the other side keep their components, as those of a state vector do. *)
QuantumStateProp[qs_, prop : "Split" | "SplitDual", n_Integer : 0] /; skewMatrixStateQ[qs] := With[{qb = qs["Basis"][prop, n]},
    mapKetBra[Identity, qs, qb, Range[Min[#] + 1, Max[#]] & @ {qs["OutputQudits"], qb["OutputQudits"]}]
]

QuantumStateProp[qs_, "Split", n_Integer : 0] := With[{basis = qs["Basis"]["Split", n]},
    QuantumState[qs["State"], basis]
    (* QuantumState[QuantumState[qs["Computational"]["State"], QuantumBasis[basis["OutputDimensions"], basis["InputDimensions"]]], basis] *)
]

QuantumStateProp[qs_, "SplitDual", n_Integer : 0] := With[{basis = qs["Basis"]["SplitDual", n]},
    QuantumState[qs["State"], basis]
]

(* the inverse keeps the components, as that of a state vector does *)
QuantumStateProp[qs_, "Inverse"] /; skewMatrixStateQ[qs] := mapKetBra[Identity, qs, qs["Basis"]["Inverse"]]

QuantumStateProp[qs_, "Inverse"] := QuantumState[qs["State"], qs["Basis"]["Inverse"]]


QuantumStateProp[qs_, "UnstackOutput", n_Integer : 1] /; 1 <= n <= qs["OutputQudits"] :=
    Module[{state = If[n == 1, qs, qs["PermuteOutput", FindPermutation[RotateLeft[Range[qs["OutputQudits"]], n - 1]]]], basis},
        basis = QuantumBasis[state["Basis"], "Output" -> Last @ state["Output"]["Split", 1]];
        QuantumState[#, basis] & /@ ReshapeArray[state["State"], {First @ state["Dimensions"], Times @@ Rest @ state["Dimensions"]}]
    ]

QuantumStateProp[qs_, "UnstackInput", n_Integer : 1] /; 1 <= n <= qs["InputQudits"] :=
    #["Transpose"] & /@ qs["Transpose"]["UnstackOutput", n]


(* representations *)

QuantumStateProp[qs_, "StateTensor"] := If[
    qs["VectorQ"],
    ReshapeArray[qs["StateVector"], qs["Dimensions"]],
    qs["DensityTensor"]
]

QuantumStateProp[qs_, "StateMatrix"] := If[
    qs["VectorQ"],
    ReshapeArray[qs["StateVector"], qs["MatrixNameDimensions"]],
    qs["DensityVectorMatrix"]
]


QuantumStateProp[qs_, "Matrix"] := qs["Computational"]["StateMatrix"]

QuantumStateProp[qs_, "VectorRepresentation"] := computationalPureState[qs]["StateVector"]

QuantumStateProp[qs_, "MatrixRepresentation"] := qs["Computational"]["DensityMatrix"]

QuantumStateProp[qs_, "Tensor" | "TensorRepresentation"] := qs["Computational"]["StateTensor"]

QuantumStateProp[qs_, "NormalizedMatrixRepresentation"] := normalizeMatrix @ qs["MatrixRepresentation"]


(* Bloch sphere *)

QuantumStateProp[qs_, "BlochSphericalCoordinates"] /; qs["Dimension"] == 2 := With[{
    state = Simplify @ Normal[computationalPureState[qs]["NormalizedStateVector"]],
    matrix = Simplify @ Normal[qs["Computational"]["NormalizedDensityMatrix"]]
},
    If[
        qs["PureStateQ"],

        With[{
            alpha = state[[1]], beta = state[[2]]
        },
            {1, 2 ArcCos[Abs[alpha]], Arg[beta] - Arg[alpha]}
        ],

        With[{
            u = 2 Re[matrix[[1, 2]]], v = 2 Im[matrix[[2, 1]]], w = Re[matrix[[1, 1]] - matrix[[2, 2]]]
        },
            If[ u == v == w == 0,
                {0, 0, 0},
                Map[Abs, CoordinateTransformData["Cartesian" -> "Spherical", "Mapping", {u, v, w}]]
            ]
        ]
    ]
]

QuantumStateProp[qs_, "BlochVector"] := With[{d = qs["Dimension"], rho = qs["Computational"]["DensityMatrix"]},
    If[d > 1, Sqrt[d / 2 / (d - 1)], 1] (Chop[Tr[rho . #]] & /@ GellMannMatrices[d])
]

QuantumStateProp[qs_, "BlochVectorWithPhase"] /; qs["Dimension"] == 2 := Append[
    qs["BlochVector"],
    If[qs["VectorQ"], Arg[First[qs["StateVector"]]], 0]
]

QuantumStateProp[qs_, "BlochCartesianCoordinates"] /; qs["Dimension"] == 2 := With[{
    state = Simplify @ Normal[computationalPureState[qs]["NormalizedStateVector"]],
    matrix = Simplify @ Normal[qs["Computational"]["NormalizedDensityMatrix"]]
},
    If[
        qs["VectorQ"],

        Module[{
            alpha = state[[1]], beta = state[[2]], theta, phi
        },
            {theta, phi} = {2 ArcCos[Abs[alpha]], Arg[beta] - Arg[alpha]};
            {Sin[theta] Cos[phi], Sin[theta] Sin[phi], Cos[theta]}
        ],

        With[{
            u = 2 Re[matrix[[1, 2]]], v = 2 Im[matrix[[2, 1]]], w = Re[matrix[[1, 1]] - matrix[[2, 2]]]
        },
            {u, v, w}
        ]
    ]
]


QuantumStateProp[qs_, "CircuitDiagram", opts___] := QuantumCircuitOperator[{qs}]["Diagram", opts]

QuantumStateProp[qs_, "BlochPlot" | "BlochSpherePlot", opts : OptionsPattern[BlochPlot]] /; qs["Dimension"] == 2 := BlochPlot[qs["BlochVectorWithPhase"], opts]

QuantumStateProp[qs_, "AmplitudePlot" | "AmplitudeChart", opts : OptionsPattern[AmplitudeChart]] := AmplitudeChart[qs["Amplitude"], opts]

QuantumStateProp[qs_, "ProbabilityPlot" | "ProbabilityChart", opts : OptionsPattern[ProbabilityChart]] := ProbabilityChart[qs["Probability"], opts]

QuantumStateProp[qs_, "AmplitudesPlot" | "AmplitudesChart", opts : OptionsPattern[AmplitudeChart]] := AmplitudeChart[qs["Amplitudes"], opts]

QuantumStateProp[qs_, "ProbabilitiesPlot" | "ProbabilitiesChart", opts : OptionsPattern[ProbabilityChart]] := ProbabilityChart[qs["Probabilities"], opts]

QuantumStateProp[qs_, "PieChart", args___] := QuditPieChart[qs, args]

QuantumStateProp[qs_, "SectorChart", args___] := QuditSectorChart[qs, args]

QuantumStateProp[qs_, "PauliTree" | "PauliGraph", args___] := QuantumStatePauliTree[qs, args]


(* basis properties *)

(* The properties a state hands to its basis: those both "Properties" lists share. Both lists are
   fixed, so the set is computed once. *)
stateBasisProperties := stateBasisProperties = AssociationThread[Intersection[QuantumBasis["Properties"], QuantumState["Properties"]], True]

QuantumStateProp[qs_, prop_ ? propQ, args___] /; KeyExistsQ[stateBasisProperties, prop] := qs["Basis"][prop, args]

