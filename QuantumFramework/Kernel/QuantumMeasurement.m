Package["Wolfram`QuantumFramework`"]

PackageExport["QuantumMeasurement"]

PackageScope["QuantumMeasurementQ"]


CategoricalDistribution



QuantumMeasurementQ[QuantumMeasurement[qmo_QuantumMeasurementOperator /; QuantumMeasurementOperatorQ[Unevaluated[qmo]]]] := True

QuantumMeasurementQ[___] := False


qm_QuantumMeasurement["ValidQ"] := QuantumMeasurementQ[qm]


(* constructors *)

QuantumMeasurement[qs_ ? QuantumStateQ, target_ ? targetQ] := QuantumMeasurement[QuantumMeasurementOperator[qs["Operator"], target]]

QuantumMeasurement[qo_ ? QuantumFrameworkOperatorQ, target_ ? targetQ] := QuantumMeasurement[QuantumMeasurementOperator[qo, target]]

QuantumMeasurement[proba_Association] := Enclose @ QuantumMeasurement[KeySort[proba], QuantumBasis[2, ConfirmBy[Log2[Length[proba]], IntegerQ]]["BasisStates"]]

(* Outcome r with weight p_r leaves the ket psi_r: with w_r = p_r / Sum_s p_s, the joint
   record (x) system ket is Sum_r Sqrt[w_r] |r> (x) |psi_r> / |psi_r|, the record on wire 0
   and outcome r the r-th key in sorted order; the record basis is named by the keys, which
   must give distinct names. "Tensor" gives each ket's computational amplitudes, which are
   normalized there, so the system wire is stored in the computational basis, on the qudits
   of the first ket, whatever basis (orthonormal or not) the kets carry. A weight is a
   scalar: symbolic, or numeric, real and nonnegative, kept as its real part. *)

(* A numeric weight is finite, real and nonnegative. A symbolic one is a scalar expression:
   its leaves are numbers or symbols that may stand for a number (Pi, a user symbol, a
   formal symbol), and its heads are numeric functions, Subscript or user functions. *)
weightSymbolQ[s_Symbol] := NumericQ[s] || Context[s] =!= "System`" ||
    StringStartsQ[ToString[Unevaluated[s], InputForm, CharacterEncoding -> "ASCII"], "\\[Formal"]
weightSymbolQ[_] := False

weightHeadQ[h_Symbol] := MemberQ[Attributes[h], NumericFunction] || h === Subscript || Context[h] =!= "System`"
weightHeadQ[_] := False

measurementWeightQ[w_ ? NumericQ] := FreeQ[w, Overflow[] | Underflow[]] && (PossibleZeroQ[w] || PossibleZeroQ[Im[w]] && TrueQ[Re[w] > 0])
measurementWeightQ[w_] :=
    AllTrue[If[AtomQ[w], {w}, Level[w, {-1}]], NumberQ[#] || weightSymbolQ[#] &] &&
    AllTrue[Cases[w, x_ /; ! AtomQ[x] :> Head[x], {0, Infinity}, Heads -> True], weightHeadQ]

measurementWeight[w_] := Which[! NumericQ[w], w, PossibleZeroQ[w], 0, True, ComplexExpand[Re[w]]]

QuantumMeasurement[proba_Association, states : {_ ? QuantumStateQ..}] := Enclose[
    ConfirmAssert[Length[proba] == Length[states], "There must be one branch state per outcome"];
    ConfirmAssert[Length[proba] >= 2, "A measurement needs at least two outcomes"];
    ConfirmAssert[DuplicateFreeQ[QuditName /@ Keys[proba]], "Outcomes must have distinct names"];
    ConfirmAssert[AllTrue[states, #["VectorQ"] && #["InputDimensions"] === {} &],
        "Branch states must be kets: a density matrix has no amplitudes to place on a branch"];
    ConfirmAssert[SameQ @@ Through[states["Dimension"]], "Branch states must have the same dimension"];
    ConfirmAssert[First[states]["Dimension"] >= 2, "Branch states must have dimension at least two"];
    ConfirmAssert[AllTrue[states, FreeQ[Normal[#["Tensor"]], Indeterminate | Undefined | _DirectedInfinity | Overflow[] | Underflow[]] &],
        "Branch states must have finite amplitudes"];
    ConfirmAssert[NoneTrue[states, PossibleZeroQ[Norm[Flatten[#["Tensor"]]]] &], "Branch states must be nonzero kets"];
    ConfirmAssert[AllTrue[Values[proba], measurementWeightQ] && ! PossibleZeroQ[Total[Values[proba]]],
        "Outcome weights must be nonnegative and not all zero"];
    With[{weights = measurementWeight /@ Values[proba], s = First[states]},
    With[{
        branches = KeySort @ AssociationThread[Keys[proba], Transpose[{weights, states}]],
        total = Total[weights]
    },
        ConfirmBy[
            QuantumMeasurement[
                QuantumOperator[
                    QuantumState[
                        Flatten[Sqrt[#1] / Sqrt[total] Normalize[Flatten[#2["Tensor"]]] & @@@ Values[branches]],
                        QuantumTensorProduct[
                            QuantumBasis[QuditName /@ Keys[branches]],
                            QuantumBasis[s["OutputDimensions"]]
                        ]
                    ],
                    {Prepend[Range[s["Qudits"]], 0], {}}
                ],
                Range[s["Qudits"]]
            ],
            QuantumMeasurementQ
        ]
    ]]
]


(* properties *)

$QuantumMeasurementProperties = {
    "QuantumOperator",
    "Distribution",
    "Outcomes", "Probability", "Probabilities",
    "Mean", "States", "StateAssociation",
    "Entropy",
    "PostMeasurementState",
    "Eigenvalues", "EigenvalueVectors",
    "Eigenvectors", "Projectors",
    "SimulatedMeasurement", "SimulatedCounts"
};


QuantumMeasurement["Properties"] := QuantumMeasurement["Properties"] =
    DeleteDuplicates @ Join[$QuantumMeasurementProperties, QuantumMeasurementOperator["Properties"]]


QuantumMeasurement::undefprop = "QuantumMeasurement property `` is undefined for this basis";

(qm_QuantumMeasurement[prop_ ? propQ, args___]) /; QuantumMeasurementQ[qm] := With[{
    result = QuantumMeasurementProp[qm, prop, args]
    },
    If[ ! TrueQ[$QuantumFrameworkPropCache] || cachedPropertyQ[QuantumMeasurementProp[qm, prop, args]] ||
        (* don't cache Simulated* results *)
        MatchQ[prop, name_String | {name_String, ___} /; StringStartsQ[name, "Simulated"]] ||
        MemberQ[{"Properties", "AllProperties", "QuantumOperator", "Basis"}, prop] ||
        QuantumMeasurementProp[qm, "Basis"]["ParameterArity"] > 0,
        result,
        cacheProperty[QuantumMeasurementProp[qm, prop, args], result]
    ] /; !MatchQ[result, _QuantumMeasurementProp] || Message[QuantumMeasurement::undefprop, prop]
]

QuantumMeasurement[qm_QuantumMeasurement, args___] := QuantumMeasurement[QuantumMeasurementOperator[qm["QuantumOperator"], args]]

QuantumMeasurement[qmo_QuantumMeasurementOperator, args__] := QuantumMeasurement[QuantumMeasurementOperator[qmo, args]]


QuantumMeasurementProp[qm_, "Properties"] := Union @ $QuantumMeasurementProperties

QuantumMeasurementProp[qm_, "AllProperties"] := Union @ Join[$QuantumMeasurementProperties, qm["QuantumOperator"]["AllProperties"]]

QuantumMeasurementProp[QuantumMeasurement[qmo_], "QuantumOperator"] := qmo

(* direct getter so qm["Basis"] does not fall through to the AllProperties-intersection delegation *)
QuantumMeasurementProp[QuantumMeasurement[qmo_], "Basis"] := qmo["Basis"]

QuantumMeasurementProp[qm_, "Operator"] := qm["QuantumOperator"]["Operator"]

QuantumMeasurementProp[qm_, prop : "Canonical" | "Computational" | "SortTarget" | "ReverseEigenQudits", opts___] :=
    QuantumMeasurement @ qm["QuantumOperator"][prop, opts]

QuantumMeasurementProp[qm_, prop : "Reverse"] := QuantumMeasurement[
        qm["Operator"]["PermuteOutput", FindPermutation[
            Join[Reverse[Range[qm["Eigenqudits"]]], qm["Eigenqudits"] + Range[qm["StateQudits"]]],
            Join[Range[qm["Eigenqudits"]], qm["Eigenqudits"] + Reverse[Range[qm["StateQudits"]]]]
        ]],
        Reverse[qm["StateQudits"] - qm["Target"] + 1]
    ]

QuantumMeasurementProp[qm_, "StateDual"] := qm["State"]["Split", qm["Qudits"]]["PermuteOutput",
    FindPermutation @ Catenate[{#1, #3, #2}] & @@
        TakeList[Range[qm["Qudits"]], {qm["Eigenqudits"], qm["StateQudits"], qm["InputQudits"]}]
]["Split", qm["Eigenqudits"] + qm["InputQudits"]]

QuantumMeasurementProp[qm_, "Eigenstate"] :=
    QuantumPartialTrace[qm["State"]["Canonical"], qm["Eigenqudits"] + Range[qm["StateQudits"]]]


QuantumMeasurementProp[qm_, "PostMeasurementState"] := QuantumPartialTrace[
    qm["State"],
    Join[Range[qm["Eigenqudits"]], qm["Eigenqudits"] + Complement[Range[qm["StateQudits"]], qm["Target"]]]
]

QuantumMeasurementProp[qm_, "MixedStates"] := With[{rep = If[qm["State"]["StateType"] === "Vector", 1, 2]},
    Which[
        MatchQ[qm["LabelHead"], "Computational" | Automatic],
        QuantumState[QuantumState[ArrayReshape[#, Table[qm["StateDimension"], rep]], QuantumBasis[qm["StateDimensions"]]], qm["StateBasis"]]["Computational"] & /@
            qm["StateDual"]["StateMatrix"],
        MatchQ[qm["LabelHead"], "Eigen" | "Eigen"[_]],
        QuantumState[ArrayReshape[#, Table[qm["StateDimension"], rep]], qm["StateBasis"]] & /@
            qm["StateDual"]["StateMatrix"],
        True,
        QuantumState[ArrayReshape[#, Table[qm["StateDimension"], rep]], qm["StateBasis"]] & /@
            qm["Canonical"]["StateDual"]["StateMatrix"]
    ]
]

(* Branch state for outcome m: the diagonal block M_m . rho . ConjugateTranspose[M_m]
   of the joint pointer-system state. A vector-stored (ket) input has no bra pointer
   index, so "MixedStates" already lists one branch per outcome and they are returned as
   is. A matrix-stored (density-operator) input carries both pointer indices, so
   "MixedStates" lists the blocks M_i . rho . ConjugateTranspose[M_j] in row-major order,
   Eigendimension blocks per block-row, and outcome m's branch is the m-th diagonal block.
   Summing a block-row instead would collapse the bra index (Sum_j M_m rho M_j^dag =
   M_m rho), which is not Hermitian. The split is on storage type, not purity: a pure
   state given as a density matrix still carries both pointer indices. *)
QuantumMeasurementProp[qm_, "States"] := If[
    qm["State"]["StateType"] === "Vector",
    qm["MixedStates"],
    Diagonal @ Partition[qm["MixedStates"], qm["Eigendimension"] qm["InputDimension"]]
]

QuantumMeasurementProp[qm_, prop : "ProbabilityList" | "ProbabilitiesList"] := With[{
    record = Which[
        MatchQ[qm["LabelHead"], "Computational" | Automatic],
        qm["Computational"],
        MatchQ[qm["LabelHead"], "Eigen" | "Eigen"[_]],
        qm["ReverseEigenQudits"],
        True,
        qm["Canonical"]
    ]},
    {state = record["State"]["Canonical"]},
    (* For an exact joint ket, the diagonal of the reduced record is just
       the squared norm of each row. Avoid building a d^2 by d^2 matrix of
       algebraic entries and testing its purity for a d-dimensional SIC. *)
    If[state["VectorQ"] && state["InputDimensions"] === {} && state["NumericQ"] && Precision[state["State"]] === Infinity,
        With[{rows = ArrayReshape[state["StateVector"], {record["Eigendimension"], record["StateDimension"]}]},
            Normalize[Normal[Total[Abs[rows]^2, {2}]], Total]
        ],
        Normal[record["Eigenstate"][prop]]
    ]
]

QuantumMeasurementProp[qm_, "Eigenvalues", args___] := QuditName /@ Replace[Normal /@ qm["Eigenbasis"]["Names", args], SuperStar[x_] :> x, {2}]

QuantumMeasurementProp[qm_, "Eigenvectors"] := qm["Eigenstate"]["Eigenvectors"]

QuantumMeasurementProp[qm_, "Projectors"] := qm["Eigenstate"]["Projectors"]

QuantumMeasurementProp[qm_, "Outcomes", args___] := Which[
    MatchQ[qm["LabelHead"], "Computational" | Automatic],
    qm["Computational"],
    MatchQ[qm["LabelHead"], "Eigen" | "Eigen"[_]],
    qm["ReverseEigenQudits"],
    True,
    qm["Canonical"]
]["Eigenvalues", args]

(* one outcome label per branch: split on storage type, matching "MixedStates" and
   "States". A vector-stored (ket) input has one outcome per branch; a matrix-stored
   input pairs each outcome with a dual to label the Eigendimension^2 pointer blocks. *)
QuantumMeasurementProp[qm_, "MixedOutcomes"] := If[
    qm["State"]["StateType"] === "Vector",
    qm["Outcomes"],
    QuantumTensorProduct @@@ Tuples[{qm["Outcomes"], #["Dual"] & /@ qm["Outcomes"]}]
]

(* Outcome ordering and Monte-Carlo sampling are defined only when every outcome
   probability is numeric. For a symbolic / parametric measurement the held body would
   feed a non-numeric distribution into Information / RandomVariate, whose sampling
   fallback then emits RandomVariate::unsdst, MultinomialDistribution::vprobprm,
   CategoricalDistribution::elmntavsl, Extract::psl1 and the like. Return Indeterminate
   instead, mirroring QuantumState["VonNeumannEntropy"] and QuantumMeasurement["Entropy"]. *)
numericProbabilitiesQ[qm_] := AllTrue[qm["ProbabilitiesList"], NumericQ]

SetAttributes[whenNumericProbabilities, HoldRest]
whenNumericProbabilities[qm_, body_] := Enclose[ConfirmAssert[numericProbabilitiesQ[qm]]; body, Indeterminate &]


QuantumMeasurementProp[qm_, "NDistribution"] := CategoricalDistribution[
    qm["Outcomes"],
    Chop @ N @ qm["ProbabilitiesList"]
]

QuantumMeasurementProp[qm_, "Distribution"] := CategoricalDistribution[
    qm["Outcomes"],
    Simplify @ qm["ProbabilitiesList"]
]

QuantumMeasurementProp[qm_, "NMultivariateDistribution"] := CategoricalDistribution[
    Thread[qm["EigenvalueVectors"] -> Chop @ N @ qm["ProbabilitiesList"]]
]

QuantumMeasurementProp[qm_, "MultivariateDistribution"] := With[{values = Replace[qm["EigenvalueVectors"], x_ ? NumberQ :> Round[x] /; x == Round[x], {-1}]},
    CategoricalDistribution[Thread[values -> Chop @ Simplify @ qm["ProbabilitiesList"]]]
]

QuantumMeasurementProp[qm_, "Probabilities"] := AssociationThread[
    qm["Outcomes"],
    qm["ProbabilitiesList"]
]

QuantumMeasurementProp[qm_, "Probability"] :=  With[{proba = Chop @ SparseArray @ qm["ProbabilitiesList"]},
    AssociationThread[
        qm["Outcomes", Catenate @ proba["ExplicitPositions"]],
        proba["ExplicitValues"]
    ]
]

QuantumMeasurementProp[qm_, "DistributionInformation", args___] :=
    whenNumericProbabilities[qm, Information[qm["Distribution"], args]]

(* outcome categories and the probability vector / table are well defined for symbolic
   probabilities, so query the distribution directly and skip the numeric guard *)
QuantumMeasurementProp[qm_, args :
    "Categories" | "Probabilities" | "ProbabilityTable" | "ProbabilityArray"] := Information[qm["Distribution"], args]

(* the top outcomes require ordering the probabilities, which needs them numeric *)
QuantumMeasurementProp[qm_, args : "TopProbabilities" | ("TopProbabilities" -> _Integer)] :=
    whenNumericProbabilities[qm, Information[qm["Distribution"], args]]

QuantumMeasurementProp[qm_, "ProbabilityPlot" | "ProbabilityChart", opts___] := ProbabilityChart[qm["Probability"], FilterRules[{opts}, Options[ProbabilityChart]]]

QuantumMeasurementProp[qm_, "ProbabilitiesPlot" | "ProbabilitiesChart", opts___] := ProbabilityChart[qm["Probabilities"], FilterRules[{opts}, Options[ProbabilityChart]]]


QuantumMeasurementProp[qm_, "Entropy", logBase_ ? NumericQ] := Enclose[
    With[{probs = qm["ProbabilitiesList"]},
        ConfirmAssert[Length[probs] < 2 ^ 10];
        Chop @ Simplify[Total[- # Log[logBase, #]] & @ Normalize[Select[probs, ! NumericQ[#] || # != 0 &], Total]]
    ],
    Indeterminate &
]

QuantumMeasurementProp[qm_, "Entropy"] := Quantity[qm["Entropy", 2], "Bits"]

QuantumMeasurementProp[qm_, {"Entropy", logBase_}] := qm["Entropy", logBase]

QuantumMeasurementProp[qm_, "SimulatedMeasurement"] :=
    whenNumericProbabilities[qm, RandomVariate[qm["Distribution"]]]

QuantumMeasurementProp[qm_, "SimulatedMeasurement", n_Integer] :=
    whenNumericProbabilities[qm, RandomVariate[qm["Distribution"], n]]

QuantumMeasurementProp[qm_, "SimulatedCounts", n_Integer : 100] :=
    whenNumericProbabilities[qm, RandomVariate[MultinomialDistribution[n, qm["ProbabilitiesList"]]]]

QuantumMeasurementProp[qm_, "Mean"] := Replace[Total @ MapThread[Times, {QuantumMeasurement[qm, "Label" -> "Eigen"]["ProbabilitiesList"], qm["EigenvalueVectors"]}], {x_} :> x]

QuantumMeasurementProp[qm_, "StateAssociation" | "StatesAssociation"] := Part[
    KeySort @ AssociationThread[qm["Outcomes"], qm["States"]],
    Catenate @ SparseArray[qm["ProbabilitiesList"]]["ExplicitPositions"]
]

QuantumMeasurementProp[qm_, "StateAmplitudes"] := Map[Simplify, #["Amplitudes"]] & /@ qm["StateAssociation"]

QuantumMeasurementProp[qm_, "StateProbability"] := AssociationThread[qm["States"], qm["ProbabilitiesList"]]

QuantumMeasurementProp[qm_, "StateProbabilities"] := Select[Chop /@ Merge[Thread[qm["States"] -> qm["ProbabilitiesList"]], Total], ! NumericQ[#] || # != 0 &]

QuantumMeasurementProp[qm_, "StateProbabilityTable"] := Dataset[qm["StateProbabilities"]]

QuantumMeasurementProp[qm_, "TopStateProbabilities"] :=
    whenNumericProbabilities[qm, KeyMap[qm["StateAssociation"], Association @ qm["TopProbabilities"]]]

QuantumMeasurementProp[qm_, "TopStateProbabilities" -> n_Integer] :=
    whenNumericProbabilities[qm, KeyMap[qm["StateAssociation"], Association @ qm["TopProbabilities" -> n]]]

QuantumMeasurementProp[qm_, "SimulatedStateMeasurement"] :=
    whenNumericProbabilities[qm, qm["StateAssociation"][qm["SimulatedMeasurement"]]]

QuantumMeasurementProp[qm_, "SimulatedStateMeasurement", n_] :=
    whenNumericProbabilities[qm, Part[qm["StateAssociation"], Key /@ qm["SimulatedMeasurement", n]]]

QuantumMeasurementProp[qm_, "MeanState"] := Total @ KeyValueMap[Times, qm["StateAssociation"]]

QuantumMeasurementProp[qm_, prop : "Simplify" | "FullSimplify" | "Chop" | "ComplexExpand", args___] := QuantumMeasurement[qm["QuantumOperator"][prop, args]]


(* qmo properties *)

QuantumMeasurementProp[qm_, prop_ ? propQ, args___] /;
    operatorPropertyQ[qm["QuantumOperator"], prop] := qm["QuantumOperator"][prop, args]


(* equality *)

QuantumMeasurement /: Equal[qms__QuantumMeasurement] :=
    Equal @@ (#["Canonical"]["State"] & /@ {qms})

QuantumMeasurement /: Unequal[qms__QuantumMeasurement] := ! Equal[qms]


(* simplify *)

Scan[
    (Symbol[#][qm_QuantumMeasurement, args___] ^:= qm[#, args]) &,
    {"Simplify", "FullSimplify", "Chop", "ComplexExpand"}
]


(* parameterization *)

(qm_QuantumMeasurement ? QuantumMeasurementQ)[ps : PatternSequence[p : Except[_Association], ___]] /; ! MemberQ[QuantumMeasurement["Properties"], p] && Length[{ps}] <= qm["ParameterArity"] :=
    qm[AssociationThread[Take[qm["Parameters"], UpTo[Length[{ps}]]], {ps}]]

(qm_QuantumMeasurement ? QuantumMeasurementQ)[rules_ ? AssociationQ] /; ContainsOnly[Keys[rules], qm["Parameters"]] :=
    QuantumMeasurement[qm["QuantumOperator"][rules]]


(* formatting *)

QuantumMeasurement /: MakeBoxes[qm_QuantumMeasurement, TraditionalForm] /; QuantumMeasurementQ[Unevaluated[qm]] :=
    With[{proba = ToBoxes[qm["Probabilities"]]},
        InterpretationBox[proba, qm]
    ]

QuantumMeasurement /: MakeBoxes[qm_QuantumMeasurement /; QuantumMeasurementQ[Unevaluated[qm]], format_] := Module[{icon, label = qm["Label"]},
    icon = With[{proba = TimeConstrained[qm["Probability"], 1]},
        If[
            ! FailureQ[proba] && AllTrue[proba, NumericQ],
            Show[
                BarChart[
                    Chop /@ N @ proba, Frame -> {{True, False}, {True, False}}, FrameTicks -> None,
                    ChartLabels -> Placed[KeyValueMap[Column[{##}] &, proba], Tooltip],
                    PlotInteractivity -> False
                ],
                ImageSize -> Dynamic @ {Automatic, 3.5 CurrentValue["FontCapHeight"] / AbsoluteCurrentValue[Magnification]}
            ],
            Graphics[{
                {GrayLevel[0.55], Rectangle[{0., 0.}, {0.87, 1.}]},
                {GrayLevel[0.8], Rectangle[{1.,0.}, {1.88, 2.}]},
                {GrayLevel[0.65], Rectangle[{2., 0.}, {2.88, 3.}]}},
                Background -> GrayLevel[1], ImageSize -> {Automatic, 29.029}, AspectRatio -> 1]
        ]
    ];
    BoxForm`ArrangeSummaryBox["QuantumMeasurement", qm,
        If[label === None, icon, Tooltip[icon, label]],
        {
            {
                BoxForm`SummaryItem[{"Target: ", qm["Target"]}]
            },
            {
                BoxForm`SummaryItem[{"Measurement Outcomes: ", Length[qm["Outcomes"]]}]
            }
        },
        {
            {
                BoxForm`SummaryItem[{"Entropy: ", TimeConstrained[Enclose[ConfirmBy[N @ qm["Entropy"], NumericQ @* QuantityMagnitude], Indeterminate &], 1]}]
            },
            {
                BoxForm`SummaryItem[{"Parameters: ", qm["Parameters"]}]
            }
        },
        format,
        "Interpretable" -> Automatic
    ]
]

