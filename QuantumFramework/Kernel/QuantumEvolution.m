Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageExport[QuantumEvolve]
PackageExport[HamiltonianTransitionRate]
PackageExport[LindbladTransitionRates]

PackageScope[$QuantumEvolveSparseThreshold]
PackageScope[ExpandInterpolatingFunction]
PackageScope[hermiteInterpolantQ]
PackageScope[interpolantEntries]
PackageScope[rearrangedState]
PackageScope[conjugatedAmplitudes]



QuantumEvolve::error = "Differential Solver failed to find a solution"
QuantumEvolve::jump = "the jump operators `1` are not QuantumOperators"
QuantumEvolve::jumpdims = "the Hamiltonian, of dimensions `1`, and the jump operators, of dimensions `2`, do not act on the same space"
QuantumEvolve::rates = "the rates `1` do not fit the jump operators: give as many rates as there are jump operators, `2`, or a `2` by `2` rate matrix"
QuantumEvolve::generatorrates = "a matrix of rates needs jump operators, and cannot be used with a superoperator among them"
QuantumEvolve::args = "the arguments `1` do not fit QuantumEvolve[hamiltonian, jumps, state, time]: jumps are {L1, ...} or {L1, ...} -> {rate1, ...}, the state is a QuantumState, Automatic or None, and the time is a symbol t or {t, t0, t1} with numeric t0 and t1"
QuantumEvolve::pulseedges = "the discontinuities of `1` in [`2`, `3`] are not all given as a list of times, so restart times are read only off those that are; if it holds a pulse shorter than the steps NDSolve takes around it, bound them with MaxStepSize"
QuantumEvolve::pulsetime = "the discontinuities of `1` were not found within `2` seconds, so no restart times are read off them; if it holds a pulse shorter than the steps NDSolve takes around it, bound them with MaxStepSize"
QuantumEvolve::pulsedata = "`1` is data sampled `2` apart, closer than the steps of up to `3` that NDSolve may take, and no restart times are read off data; set MaxStepSize to `2` or less if it holds a pulse shorter than those steps"
QuantumEvolve::pulseform = "`1` is not a formula in the time, so no restart times are read off it; if it holds a pulse shorter than the steps NDSolve takes around it, bound them with MaxStepSize"

(* the number of unknowns above which a numeric solve keeps its operators sparse: NDSolve
   integrates the dense equations faster up to about a thousand unknowns and slows sharply
   beyond *)
$QuantumEvolveSparseThreshold = 1024

Options[QuantumEvolve] = DeleteDuplicatesBy[First] @ Join[
    {"AdditionalEquations" -> {}, "ReturnEquations" -> False, "ReturnSolution" -> False, "MergeInterpolatingFunctions" -> True, "Expand" -> False},
    Options[NDSolveValue], Options[DSolveValue]
]

QuantumEvolve[
    hamiltonian_,
    lindblad_,
    observable_ ? QuantumOperatorQ,
    args___
] := With[{evolution = QuantumEvolve[hamiltonian, lindblad, None, args]},
    If[FailureQ[evolution], evolution, SuperDagger[evolution][observable["MatrixQuantumState"]]["Operator"]]
]

QuantumEvolve[hamiltonian_QuantumOperator, lindblad : {___QuantumOperator}, args___] := QuantumEvolve[hamiltonian, ToList[lindblad] -> {}, args]

(* jump operators given by name or as matrices, with or without wires, alone or among operators,
   are built as the "Liouvillian" constructor builds them (jumpOperator), with its message for one
   that is not a square operator; a name on its own is an option, so names come in a list *)
jumpSpecQ[l_] := MatchQ[l, Alternatives[_String | _String[___] | _ ? MatrixQ, Rule[_String | _String[___] | _ ? MatrixQ, _]]]

jumpSpecsQ[ls_List] := ! AllTrue[ls, QuantumOperatorQ] && AllTrue[ls, QuantumOperatorQ[#] || jumpSpecQ[#] &]
jumpSpecsQ[_] := False

QuantumEvolve[hamiltonian_QuantumOperator, lindblad_List ? jumpSpecsQ, args___] := QuantumEvolve[hamiltonian, lindblad -> {}, args]

QuantumEvolve[hamiltonian_QuantumOperator, (lindblad_List ? jumpSpecsQ) -> gammas_, args___] := Enclose[
    QuantumEvolve[hamiltonian, Map[Confirm @* jumpOperator, lindblad] -> gammas, args],
    #["Expression"] &
]

(* a jump operator acts on the Hamiltonian's qudits, with their dimensions, on the wires the two share *)
QuantumEvolve[hamiltonian_ ? QuantumOperatorQ, lindblad : {__ ? QuantumOperatorQ} -> _, ___] /; ! AllTrue[lindblad, sameQuditDimensionsQ[#, hamiltonian] &] := (
    Message[QuantumEvolve::jumpdims, hamiltonian["Dimensions"], Through[lindblad["Dimensions"]]];
    Failure["InvalidJumpDimensions", <|"MessageTemplate" :> QuantumEvolve::jumpdims, "MessageParameters" -> {hamiltonian["Dimensions"], Through[lindblad["Dimensions"]]}|>]
)

(* on every wire the operator shares with the Hamiltonian, the same dimension *)
sameQuditDimensionsQ[op_, h_] := With[{dims = AssociationThread[h["InputOrder"], h["InputDimensions"]]},
    AllTrue[Transpose[{op["InputOrder"], op["InputDimensions"]}], Lookup[dims, #[[1]], #[[2]]] === #[[2]] &] &&
    AllTrue[Transpose[{op["OutputOrder"], op["OutputDimensions"]}], Lookup[dims, #[[1]], #[[2]]] === #[[2]] &]
]

(* a rule whose left side is a string or a symbol is an option, not a jump operator *)
QuantumEvolve[
    hamiltonian_QuantumOperator,
    (lindblad : Except[_List | _String | _Symbol] -> gamma_) | (lindblad : Except[_String | _Symbol] -> gamma : Except[_List]),
    args___
] := QuantumEvolve[hamiltonian, ToList[lindblad] -> ToList[gamma], args]

(* A superoperator, as "Liouvillian" and "Hamiltonian" give, generates an evolution by itself. With one in the place of the
   Hamiltonian or of a jump operator, the evolution is that of the sum of all generators, each times its rate, where "+"
   extends each by the identity. Its parameters are those of the Hamiltonian, then those of the jump operators. The rates between different jump operators have no meaning for a generator. *)
QuantumEvolve[hamiltonian_ ? QuantumOperatorQ, lindblad : {__ ? QuantumOperatorQ} -> gammas_List, args___] /;
    jumpRatesQ[lindblad, gammas] && AnyTrue[Prepend[lindblad, hamiltonian], #["MatrixQ"] &] :=
    If[ MatrixQ[gammas] && AnyTrue[lindblad, #["MatrixQ"] &],
        Message[QuantumEvolve::generatorrates];
        Failure["InvalidRates", <|"MessageTemplate" :> QuantumEvolve::generatorrates|>],
        QuantumEvolve[
            QuantumOperator[
                Fold[
                    Plus,
                    If[hamiltonian["MatrixQ"], hamiltonian, QuantumOperator["Hamiltonian"[hamiltonian]]],
                    If[ MatrixQ[gammas],
                        {I QuantumOperator["Liouvillian"[None, lindblad, gammas]]},
                        MapThread[I #1 If[#2["MatrixQ"], #2, QuantumOperator["Liouvillian"[None, {#2}]]] &, {PadRight[gammas, Length[lindblad], 1], lindblad}]
                    ]
                ],
                "ParameterSpec" -> MergeParameterSpecs[hamiltonian, Sequence @@ lindblad]
            ],
            args
        ]
    ]

(* a jump operator on some of the qudits acts as the identity on the rest *)
QuantumEvolve[hamiltonian_ ? QuantumOperatorQ, lindblad : {__ ? QuantumOperatorQ} -> gammas_List, args___] /;
    AnyTrue[lindblad, #["Order"] =!= hamiltonian["Order"] &] :=
    With[{ops = padJumpOperators[hamiltonian, lindblad]},
        QuantumEvolve[First[ops], Last[ops] -> gammas, args] /; AllTrue[Last[ops], #["Order"] === First[ops]["Order"] &]
    ]

(* a matrix of rates is a Kossakowski matrix: evolve with the corresponding Liouvillian superoperator *)
QuantumEvolve[hamiltonian_ ? QuantumOperatorQ, lindblad : {__ ? QuantumOperatorQ} -> gammas_List ? MatrixQ, args___] /; jumpRatesQ[lindblad, gammas] :=
    QuantumEvolve[QuantumOperator["Hamiltonian"[hamiltonian, lindblad, gammas]], args]

(* The equation of a density matrix takes the adjoints of the jump operators, and its propagator rearranges the matrix
   elements, as in an orthonormal basis: a Hamiltonian held in one that is not is first written in the computational basis. *)
QuantumEvolve[hamiltonian_ ? QuantumOperatorQ, lindblad : {___ ? QuantumOperatorQ} -> gammas_List ? VectorQ, args___] /;
    (lindblad =!= {} || hamiltonian["MatrixQ"]) && skewFrameQ[hamiltonian["Basis"]] :=
    QuantumEvolve[hamiltonian["Computational"], lindblad -> gammas, args]

QuantumEvolve[
    hamiltonian_ ? QuantumOperatorQ,
    lindblad : {___ ? QuantumOperatorQ} -> gammas_List ? VectorQ,
    defaultState : _ ? QuantumStateQ | Automatic | None : Automatic,
    defaultParameter : _Symbol | {_Symbol, _ ? NumericQ, _ ? NumericQ} | Automatic : Automatic,
    opts : OptionsPattern[]
] /; jumpRatesQ[lindblad, gammas] := Enclose @ Block[{
    state = None, basis,
    matrix, jumps, rates,
    parameter, parameterSpec,
    numericQ, solution,
    rhs, init, exponentials, events = {},
    equations, additional, return, param,
    phaseSpaceQ = False,
    mergeQ = TrueQ[OptionValue["MergeInterpolatingFunctions"]]
},
    If[ defaultState =!= None,
        state = Replace[defaultState, Automatic :> QuantumState["Register"[hamiltonian["InputDimensions"]]]];
        phaseSpaceQ = state["Picture"] === "PhaseSpace" && state["VectorQ"] && AllTrue[Sqrt[state["Dimensions"]], IntegerQ]
    ];
    ConfirmAssert[AllTrue[Prepend[lindblad, hamiltonian] , #["OutputDimensions"] == #["InputDimensions"] &]];
    ConfirmAssert[state === None || phaseSpaceQ || hamiltonian["InputDimension"] == state["Dimension"]];
    If[ defaultParameter === Automatic,
        parameter = First[Join[hamiltonian["Parameters"], Catenate[Through[lindblad["Parameters"]]]], \[FormalT]];
        parameterSpec = Replace[First[Join[hamiltonian["ParameterSpec"], Catenate[Through[lindblad["ParameterSpec"]]]], {}], {} :> {parameter, 0, 1}],

        parameter = Replace[defaultParameter, {p_Symbol, _, _} :> p];
        parameterSpec = Replace[defaultParameter, _Symbol :> {parameter, 0, 1}]
    ];
    ConfirmAssert[Developer`SymbolQ[parameter]];
    numericQ = MatchQ[defaultParameter, {_Symbol, _ ? NumericQ, _ ? NumericQ}];
    basis = If[state =!= None && phaseSpaceQ, state["Basis"], hamiltonian["OutputBasis"]];
    matrix = Progress`EvaluateWithProgress[
        If[ (phaseSpaceQ || state === None && lindblad =!= {}) && ! hamiltonian["MatrixQ"],
            HamiltonianTransitionRate[hamiltonian, If[phaseSpaceQ, basis, basis["Double"]]],
            If[ hamiltonian["MatrixQ"] || phaseSpaceQ,
                QuantumOperator[hamiltonian["Double"], If[state =!= None && phaseSpaceQ, basis, basis["Double"]]],
                QuantumOperator[hamiltonian, basis]
            ]["Matrix"] / I
        ],
        <|"Text" -> "Preparing Hamiltonian"|>
    ];
    (* transition rates are linear in the rates of the jump operators and take them as factors; a jump operator keeps its
       rate apart, since the equation of a density matrix is linear in the rate and quadratic in the operator *)
    {jumps, rates} = Progress`EvaluateWithProgress[
        With[{gamma = PadRight[gammas, Length[lindblad], 1]},
            If[ phaseSpaceQ || state === None,
                {gamma * LindbladTransitionRates[lindblad, If[phaseSpaceQ, basis, basis["Double"]]], {}},
                {QuantumOperator[#, basis]["Matrix"] & /@ lindblad, gamma}
            ]
        ],
        <|"Text" -> "Preparing Lindblad jumps"|>
    ];
    If[ numericQ,
        {matrix, jumps, rates} = rangeConditions[{matrix, jumps, rates}, parameter, Rest[parameterSpec]]
    ];
    (* Exponentials help DSolve with some examples, and cancel what cancels in products as Exp[-a t] Cosh[b t] *)
    exponentials = Progress`EvaluateWithProgress[
        If[numericQ, numericTrigToExp, Map[TrigToExp]] @ {matrix, jumps, rates},
        <|"Text" -> "Preparing equations"|>
    ];
    (* A numeric solve reads the discontinuities off the time dependence as written, and the profiles of pulses off its
       exponentials, where a product as Exp[-x^2] Cosh[a x] is a sum of pulses *)
    If[ numericQ,
        events = restartEvents[
            {matrix, jumps, rates}, exponentials, parameter, Rest[parameterSpec],
            Min[Replace[OptionValue[MaxStepSize], Except[_ ? NumericQ] -> Infinity], OptionValue[MaxStepFraction] Abs[Subtract @@ Rest[parameterSpec]]],
            OptionValue[WorkingPrecision]
        ]
    ];
    {matrix, jumps, rates} = exponentials;
    If[ jumps =!= {},
        If[ phaseSpaceQ || state === None,
            matrix += Total[jumps],
            state = state["MatrixState"]
        ]
    ];
    rhs = With[{s = \[FormalS][parameter]}, If[
        phaseSpaceQ || state === None || jumps === {} && (state["VectorQ"] || hamiltonian["MatrixQ"]),
        matrix . s,
        matrix . s - s . matrix + Total[MapThread[With[{L = #1 #2, Ldg = ConjugateTranspose[#2]}, L . s . Ldg - 1 / 2 (Ldg . L . s + s . Ldg . L)] &, {rates, jumps}]]
    ]];
    If[ state =!= None && ! phaseSpaceQ,
        (* the equation acts on all qudits as outputs; an input whose elements are not real and orthonormal has others as
           an output, and is written in the computational basis *)
        state = If[realInputsQ[state["Basis"]], state, state["Computational"]]["Split", state["Qudits"]];
        If[ hamiltonian["MatrixQ"],
            basis = basis["Double"];
            state = QuantumState[state["Double"], basis]
            ,
            state = QuantumState[state, hamiltonian["Output"]]
        ]
    ];
    init = If[defaultState === None, IdentityMatrix[Length[matrix], SparseArray], state["State"]];
    additional = Join[Flatten[{OptionValue["AdditionalEquations"]}], events];
    (* NDSolve integrates the dense equations of a small system faster, and those of a large one, or of one driven by
       interpolating functions, with sparse arrays *)
    If[ numericQ && (
            Times @@ ArrayDimensions[init] > $QuantumEvolveSparseThreshold ||
            mergeQ && ! FreeQ[arrayValues[{matrix, jumps}], _InterpolatingFunction]
        ),
        rhs = numericRHS[rhs, parameter, OptionValue[WorkingPrecision]]
    ];
    equations = Join[
        {
            \[FormalS]'[parameter] == rhs,
            \[FormalS][If[numericQ, parameterSpec[[2]], 0]] == init
        },
        additional
    ];
    return = If[ numericQ,
        \[FormalS],
        Element[
            \[FormalS][parameter],
            If[ state === None,
                Matrices[Dimensions[matrix]],
                If[state["VectorQ"], Vectors[state["Dimension"], Complexes], Matrices[state["MatrixDimensions"]]]
            ]
        ]
    ];
    param = If[numericQ, parameterSpec, parameter];
    If[TrueQ[OptionValue["ReturnEquations"]], Return[{equations, return, param}]];

    equations = equations /. sa_SparseArray ? SparseArrayQ :> Normal[sa];

    solution = If[numericQ,
        Module[{time, protectedQ = MemberQ[Attributes[Evaluate[parameter]], Protected]},
            WithCleanup[
                Unprotect[\[FormalS]];
                If[protectedQ, Unprotect[Evaluate[parameter]]]
                ,
                Progress`EvaluateWithProgress[
                    NDSolveValue[
                        equations,
                        return,
                        param,
                        FilterRules[{opts}, Options[NDSolveValue]],
                        StepMonitor :> (time = parameter)
                    ],
                    <|"Text" -> "Integrating", "Progress" :> time / Last[param], "Percentage" :> time / Last[param], "ElapsedTime" -> Automatic, "RemainingTime" -> Automatic|>
                ]
                ,
                Protect[\[FormalS]];
                If[protectedQ, Protect[Evaluate[parameter]]]
            ]
        ],
        If[ phaseSpaceQ && FreeQ[arrayValues[matrix], parameter],
            (* Phase-space evolution is the linear system s'[t] == R.s[t] with a
               time-independent rate matrix R, whose closed form is the matrix
               exponential. *)
            MatrixExp[parameter Normal[matrix]] . Normal[init],
            DSolveValue[
                equations,
                return,
                param,
                FilterRules[{opts}, Options[DSolveValue]]
            ]
        ]
    ];
    If[ TrueQ[OptionValue["ReturnSolution"]], Return[solution]];
    (* The solver returns one array-valued InterpolatingFunction.  Applied to
       the parameter it is already a lazy array container, so it is stored
       whole: expanding it into one scalar interpolation per amplitude
       duplicates the time grid d^2 times and turns each later read into d^2
       separate interpolation calls.  "Expand" -> True restores that form. *)
    If[ MatchQ[solution, _InterpolatingFunction],
        solution = If[
            TrueQ[OptionValue["Expand"]],
            ExpandInterpolatingFunction[solution, parameter],
            solution[parameter]
        ]
    ];
    Which[
        state === None && MatchQ[ArrayDimensions[solution], {d_, d_}],
        QuantumOperator[
            rearrangedState[
                solution,
                If[ ArrayDimensions[solution] == hamiltonian["MatrixNameDimensions"] ^ 2,
                    QuantumState[ArrayVector[#], propagatorBasis[hamiltonian["Basis"]]["Double"]]["Undouble"] &,
                    QuantumState[ArrayVector[#], propagatorBasis[hamiltonian["Basis"]]] &
                ]
            ],
            hamiltonian["Order"],
            "ParameterSpec" -> DeleteDuplicatesBy[Append[hamiltonian["ParameterSpec"], parameterSpec], First]
        ],
        stateQ[solution],
        If[ state =!= None && phaseSpaceQ,
            QuantumState[
                QuantumState[
                    QuantumWeylTransform[QuantumState[solution, basis, "Picture" -> "PhaseSpace"]],
                    Sqrt[basis["Dimensions"]]
                ]["Double"],
                basis,
                "ParameterSpec" -> DeleteDuplicatesBy[Append[basis["ParameterSpec"], parameterSpec], First]
            ],
            If[hamiltonian["MatrixQ"], #["Undouble"], #] & @ QuantumState[solution, basis, "ParameterSpec" -> DeleteDuplicatesBy[Append[basis["ParameterSpec"], parameterSpec], First]]
        ],
        True,
        Message[QuantumEvolve::error];
        solution
    ]
]

(* a call without jump operators gets an empty list of them; the rule it adds in their
   place keeps this definition from applying a second time *)
QuantumEvolve[hamiltonian_QuantumOperator, args___] /; ! MatchQ[{args}, {_List -> _, ___}] := QuantumEvolve[hamiltonian, {} -> {}, args]

(* a call that reaches this definition matched none of the forms above: name the argument at fault *)
QuantumEvolve[_QuantumOperator, lindblad_List -> gammas_, args___] := Which[
    ! AllTrue[lindblad, QuantumOperatorQ],
    With[{bad = Select[lindblad, ! QuantumOperatorQ[#] &]},
        Message[QuantumEvolve::jump, bad];
        Failure["InvalidJumpOperators", <|"MessageTemplate" :> QuantumEvolve::jump, "MessageParameters" -> {bad}|>]
    ],
    ! jumpRatesQ[lindblad, gammas],
    Message[QuantumEvolve::rates, gammas, Length[lindblad]];
    Failure["InvalidRates", <|"MessageTemplate" :> QuantumEvolve::rates, "MessageParameters" -> {gammas, Length[lindblad]}|>],
    True,
    Message[QuantumEvolve::args, {args}];
    Failure["InvalidArguments", <|"MessageTemplate" :> QuantumEvolve::args, "MessageParameters" -> {{args}}|>]
]


(* The values the arrays hold, those of a SparseArray with the one of the entries it does not list, which ReplaceAll, FreeQ
   and Cases do not see into *)
arrayValues[arrays_] := Flatten[{arrays /. sa_SparseArray ? SparseArrayQ :> sparseValues[sa]}]

sparseValues[sa_] := Append[sa["ExplicitValues"], sa["ImplicitValue"]]

(* Each condition on the time is refined on the open range of a numeric solve: one that is
   constant there becomes True or False, and one bounded at an end of the range loses that bound.
   NDSolve's discontinuity processing stalls on a Boole condition that vanishes where the
   integration stops (NDSolve::ndsz), and the values at the ends do not enter the solution. *)
rangeConditions[arrays_, t_, {t0_, t1_}] := With[{
    rules = DeleteCases[
        # -> Refine[#, Min[t0, t1] < t < Max[t0, t1]] & /@ DeleteDuplicates @ Cases[arrayValues[arrays],
            condition : (_Less | _LessEqual | _Greater | _GreaterEqual | _Inequality) /; ! FreeQ[condition, t],
            {0, Infinity}
        ],
        condition_ -> condition_
    ]
},
    If[ rules === {},
        arrays,
        replaceEntries[arrays, rules]
    ]
]

(* ReplaceAll that also reaches the values of a SparseArray *)
replaceEntries[arrays_, rules_] := ReplaceAll[arrays /. sa_SparseArray ? SparseArrayQ :> ArrayReplaceAll[sa, rules], rules]

(* TrigToExp for a numeric solve, which keeps the hyperbolic functions that machine numbers cannot hold in exponentials. Differences as
   1 - Tanh[x]^2 lose all digits there, so Tanh and Coth stay, except with the argument of a Sinh or a Cosh in the arrays, which can
   cancel them. An approximate offset becomes a factor, as Exp[-810.] of Sech[1000 t - 810.], which can be no machine number. Such a
   Sech or Csch stays, except where the arrays hold a factor as large or as small, which can cancel it. *)
numericTrigToExp[arrays_] := With[{values = arrayValues[arrays]},
    If[ FreeQ[values, Tanh | Coth | (Sech | Csch)[_ ? hugeOffsetQ]],
        TrigToExp /@ arrays,
        With[{arguments = hyperbolicArguments[values], offsets = ! FreeQ[values, (Sech | Csch)[_ ? hugeOffsetQ]] && FreeQ[values, _ ? hugeFactorQ]},
            replaceEntries[arrays, entry : Except[_List | _SparseArray | _ ? NumberQ] :> keepHyperbolic[entry, arguments, offsets]]
        ]
    ]
]

keepHyperbolic[g_, ___] /; FreeQ[g, $hyperbolic] := TrigToExp[g]

keepHyperbolic[g_, arguments_, offsets_] := Activate[
    TrigToExp[g /. (f : Tanh | Coth | Sech | Csch)[x_] /; If[MatchQ[f, Tanh | Coth], FreeQ[arguments, x, {1}], offsets && hugeOffsetQ[x]] :>
        Inactive[f][If[FreeQ[x, $hyperbolic | E], x, keepHyperbolic[x, arguments, offsets]]]],
    $hyperbolic
]

$hyperbolic = Sinh | Cosh | Tanh | Coth | Sech | Csch

hugeOffsetQ[x_, numberQ_ : InexactNumberQ] := MatchQ[x, _Plus] && MemberQ[x, offset_ ? numberQ /; Abs[Re[offset]] > Log[$MaxMachineNumber]]

(* A number beyond the machine numbers, or an exponential, a Sinh or a Cosh with such a factor. An exact number is read at 20 digits,
   since one that is a hidden zero cannot be compared with 0. *)
hugeFactorQ[x_ ? NumericQ] := With[{size = Abs[SetPrecision[x, 20]]}, size != 0 && Abs[Log[size]] > Log[$MaxMachineNumber]]

hugeFactorQ[Power[E, x_] | (Sinh | Cosh)[x_]] := hugeOffsetQ[x, NumericQ]

hugeFactorQ[_] := False

(* The arguments of Sinh and Cosh, with either sign, also of those written as sums of real exponentials with opposite exponents, once
   products as Exp[x] (1 - Exp[-2 x]) are expanded *)
hyperbolicArguments[values_] := With[{
    arguments = Cases[values, (Sinh | Cosh)[x_] :> x, {0, Infinity}],
    exponents = Cases[Expand[values, Power[E, _]], sum_Plus :> Cases[sum, _. Power[E, x_] /; FreeQ[x, _Complex] :> x], {0, Infinity}]
},
    Union[arguments, - arguments, Sequence @@ (Intersection[#, - #] & /@ exponents)]
]

(* The formulas in the time that the values are made of, none of them a sum, a product or a power. The discontinuities of a value are
   among those of its formulas. An expression that holds data, or another function that is no formula, is taken apart down to
   the formulas in it, and a condition on the time found there counts as its Boole. A step of several arguments is the product
   of the steps of each, and a product changes sign only where one of its factors does. Every such expression, at any depth,
   is also read with 1 in place of the data, or of a component of it, for a function of both, as SquareWave[{f[t], 0}, t]. *)
timeFormulas[values_, t_] := DeleteDuplicates @ Flatten @ formulaParts[booleTerms[values], t]

formulaParts[x_, t_] /; FreeQ[x, t] || x === t := {}

formulaParts[x : _List | _Plus | _Times, t_] := formulaParts[#, t] & /@ List @@ x

formulaParts[x : _Less | _LessEqual | _Greater | _GreaterEqual | _Inequality | _Equal | _Unequal | _And | _Or | _Not, t_] :=
    formulaParts[Boole[x], t]

formulaParts[Power[x_, _Integer ? Positive], t_] := formulaParts[x, t]

formulaParts[x_, t_] /; FreeQ[x, f_ /; opaqueQ[f, t]] := {x}

formulaParts[x_, t_] := {
    formulaParts[x /. {HoldPattern[Dot[___, f_ /; opaqueQ[f, t], ___]] -> 1, f_ /; opaqueQ[f, t] -> 1}, t],
    innerParts[x, t]
}

innerParts[Boole[condition_], t_] := Replace[
    BooleanVariables[LogicalExpand[condition]],
    {
        comparison_ /; FreeQ[comparison, f_ /; opaqueQ[f, t]] :> Boole[comparison],
        (Less | LessEqual | Greater | GreaterEqual)[x_, y_] :> formulaParts[{x, y, UnitStep[x - y]}, t],
        comparison_ :> formulaParts[List @@ comparison, t]
    },
    {1}
]

innerParts[(step : UnitStep | UnitBox | HeavisideTheta | HeavisidePi)[x_, y__], t_] := formulaParts[step /@ {x, y}, t]

innerParts[(step : UnitStep | HeavisideTheta | Sign)[x_], t_] := Replace[Factor[x], {
    product_Times :> formulaParts[step /@ List @@ product, t],
    _ :> formulaParts[{x}, t]
}]

innerParts[x_, t_] := formulaParts[List @@ x, t]

(* The parts of a factor that are no formula in the time: data, as an InterpolatingFunction, and
   functions that are not System` symbols, which FunctionDiscontinuities knows nothing about *)
opaqueParts[g_, t_] := DeleteDuplicates @ Cases[g,
    f_ /; opaqueQ[f, t],
    {0, Infinity}
]

opaqueQ[f : h_[__], t_] := ! MatchQ[h, _Symbol ? (Context[#] === "System`" &)] && ! FreeQ[f, t]

opaqueQ[_, _] := False

(* No restart times are read off data. It is named when its samples lie closer together than the
   largest step NDSolve may take, beyond rounding, since a pulse they resolve can then fit inside
   one step. *)
opaqueMessage[f : interpolation_InterpolatingFunction[_], {lower_, upper_}, maxStep_] :=
    With[{spacing = Min[Differences[Select[First[interpolation["Coordinates"]], Between[{lower, upper}]]]]},
        If[spacing (1 + 10 ^ -9) < maxStep, Message[QuantumEvolve::pulsedata, f, spacing, maxStep]]
    ]

opaqueMessage[f_, _, _] := Message[QuantumEvolve::pulseform, f]

(* A Piecewise as the sum of its values, each times the Boole of its own condition and of no
   earlier one: Piecewise holds its arguments, so ComplexExpand does not reach into it, while
   Boole is real *)
booleTerms[g_] := g //. HoldPattern[Piecewise[cases_, default_ : 0]] :> With[{conditions = cases[[All, 2]]},
    Total[MapThread[#1 Boole[#2 && ! Or @@ #3] &, {cases[[All, 1]], conditions, Most[FoldList[Append, {}, conditions]]}]] +
        default Boole[! Or @@ conditions]
]

(* The discontinuities of a factor of the time dependence in [lower, upper], exact. Over the reals
   FunctionDiscontinuities counts the times where a function is not real, so it reads the real and
   imaginary parts. The factor is rationalized first, so that no approximate zero is left in an
   imaginary part and Reduce solves an exact system. Reduce describes the whole set: a part of it
   that is not isolated times, or an analysis that does not finish, gives no restart times and a
   message. *)
edgeTimes[g_, t_, {lower_, upper_}] := With[{seconds = 5},
    With[{set = TimeConstrained[
        Reduce[
            FunctionDiscontinuities[ComplexExpand[{Re[#], Im[#]}] & @ booleTerms[Rationalize[g, 0]], {t}, Reals] &&
                Rationalize[lower, 0] <= t <= Rationalize[upper, 0],
            t,
            Reals
        ],
        seconds,
        Message[QuantumEvolve::pulsetime, g, seconds]; False
    ]},
        With[{parts = Replace[set, {False -> {}, HoldPattern[Or[p__]] :> {p}, p_ :> {p}}]},
            If[! MatchQ[parts, {(t == _) ...}], Message[QuantumEvolve::pulseedges, g, lower, upper]];
            Cases[parts, t == time_ :> time]
        ]
    ]
]

(* Times across an exponential profile, as a Gaussian, sech or tanh pulse, read off the real parts
   of the coefficients of its exponent, so that a phase or a detuning does not move them. For a
   Gaussian, its centre and two and four standard deviations either side, so that no step within
   four standard deviations of the centre is longer than two; for an exponential, the times where
   its magnitude is E^0, E^+-2 and E^+-4. *)
profileTimes[g_, t_] := Catenate[
    exponentTimes[Re @ CoefficientList[#, t]] & /@ Select[DeleteDuplicates[profileExponents[g]], PolynomialQ[#, t] &]
]

(* An argument with an approximate number as a direct summand, or with a numeric logarithm. Its offset can leave the exponent:
   Cosh[x - 2.] in exponentials has the factors Exp[2.] and Exp[-2.], and Exp[x - 12 Log[10]] is 10^-12 Exp[x]. *)
factoredOffsetQ[x_] := MatchQ[x, _Plus] && MemberQ[x, _ ? InexactNumberQ] || ! FreeQ[x, _Log ? NumericQ]

(* The exponents in g. A hyperbolic function of x is made of Exp[x] and Exp[-x]. *)
profileExponents[g_] := Join[
    Cases[g, Power[E, x_] :> x, {0, Infinity}],
    Cases[g, $hyperbolic[x_] :> Splice[{x, - x}], {0, Infinity}]
]

exponentTimes[{_, b_, a_}] /; TrueQ[a < 0] := - b / (2 a) + {-4, -2, 0, 2, 4} / Sqrt[- 2 a]

exponentTimes[{b_, a_}] /; TrueQ[a != 0] := - b / a + {-4, -2, 0, 2, 4} / Abs[a]

exponentTimes[_] := {}

(* Restart events of a numeric solve, so that step control cannot step over a feature of the time
   dependence much shorter than the steps around it. Each discontinuity inside the range is crossed
   with "CrossDiscontinuity" at its exact time: NDSolve's own processing, which finds an edge by the
   sign change of a switching function across a step, misses one whose switching function changes
   sign twice within a step, and when a window is short against its distance from the time origin
   it carries the solution past an edge on the wrong side of it. A restart halfway between each
   pair of consecutive discontinuities keeps a grid point inside every window. The profile times
   of exponentials are restarts too, except on a discontinuity, which is crossed already. So are those
   of the hyperbolic functions as written whose offset is no longer in the exponentials, except where
   the exponentials have a time already. *)
restartEvents[arrays_, exponentials_, t_, {t0_, t1_}, maxStep_, precision_] := With[{
    lower = Min[t0, t1],
    upper = Max[t0, t1],
    tolerance = 10 ^ -9 Abs[t1 - t0],
    values = DeleteDuplicates @ Select[arrayValues[arrays], ! FreeQ[#, t] &],
    (* a machine number in an event would lower a higher working precision *)
    number = N[SetPrecision[#, Infinity], precision] &
},
    With[{
        formulas = timeFormulas[values, t],
        profiles = If[values === {}, {}, number @ profileTimes[DeleteDuplicates[arrayValues[exponentials]], t]],
        shifted = number @ profileTimes[Cases[values, $hyperbolic[_ ? factoredOffsetQ], {0, Infinity}], t]
    },
        Scan[opaqueMessage[#, {lower, upper}, maxStep] &, opaqueParts[values, t]];
        With[{edges = Union @ N[Catenate[edgeTimes[#, t, {lower, upper}] & /@ formulas], precision]},
            Join[
                WhenEvent[t == #, "CrossDiscontinuity"] & /@ Select[edges, lower < # < upper &],
                WhenEvent[t == #, "RestartIntegration"] & /@ First /@ Split[
                    Sort @ Join[
                        Mean /@ Partition[edges, 2, 1],
                        Select[profiles, lower < # < upper && Min[Abs[# - edges]] > tolerance &],
                        Select[shifted, lower < # < upper && Min[Abs[# - edges], Abs[# - profiles]] > tolerance &]
                    ],
                    Abs[#2 - #1] < tolerance &
                ]
            ]
        ]
    ]
]

(* NDSolve rejects a SparseArray that holds a symbol. The entries of the arrays are linear in their factors that are no numbers,
   so the right side is given as a function of the values of the factors and of the state, which multiplies numeric sparse
   arrays. The factors stay in the equation as they are written, where NDSolve evaluates them and finds their
   discontinuities, and where a parameter can be given a value, as in ParametricNDSolveValue. *)
numericRHS[rhs_, parameter_, precision_] := Module[{f, factor, operand, variable, count = 0, slot = 1, arrays, entries, factors, functions, product},
    factor[x_] := factor[x] = (Sow[x]; variable[++ count]);
    operand[x_] := operand[x] = (Sow[SparseArray[x]]; Slot[++ slot]);
    {product, arrays} = MapAt[Catenate, 2] @ Reap[
        rhs /. {\[FormalS][parameter] -> Slot[1], x : _SparseArray ? SparseArrayQ | _List ? MatrixQ :> operand[x]}
    ];
    {entries, factors} = MapAt[Catenate, 2] @ Reap[
        mapFactors[factor, sparseValues /@ arrays]
    ];
    functions = MapThread[linearArray[#1, CoefficientArrays[#2, Array[variable, count]], precision] &, {arrays, entries}];
    With[{functions = functions, product = Function @@ {product}},
        f[values_List, s_ ? ArrayQ] /; VectorQ[values, NumericQ] := Normal[product[s, Sequence @@ Through[functions[values]]]]
    ];
    Format[f, StandardForm] ^:= Interpretation["SparseLinearFunction", f];
    f[factors, \[FormalS][parameter]]
]

(* f at the factors of each entry: the largest parts that are no number, no sum and no numeric multiple of another part *)
mapFactors[_, x_ ? NumericQ] := x

mapFactors[_, x_List ? (VectorQ[#, NumericQ] &)] := x

mapFactors[f_, x : _List | _Plus] := mapFactors[f, #] & /@ x

mapFactors[f_, x_Times] /; Count[List @@ x, Except[_ ? NumericQ]] == 1 := mapFactors[f, #] & /@ x

mapFactors[f_, x_] := f[x]

(* The array whose entries have these coefficients, as a function of the values of the factors. ArrayPack speeds up machine
   numbers, and can turn numbers of a higher precision into them. *)
linearArray[sa_, {constant_}, precision_] := With[{array = N[sa, precision]}, array &]

linearArray[sa_, {constant_, linear_}, precision_] := With[{pack = If[precision === MachinePrecision, ArrayPack, Identity]},
    With[{
        positions = sa["ExplicitPositions"], dimensions = Dimensions[sa],
        c0 = pack[N[Normal[constant], precision]],
        c1 = SparseArray[linear["ExplicitPositions"] -> pack[N[linear["ExplicitValues"], precision]], Dimensions[linear]]
    },
        With[{entries = Normal[c0 + c1 . #]}, SparseArray[positions -> Most[entries], dimensions, Last[entries]]] &
    ]
]


(* For a first-order system, as QuantumEvolve's are, NDSolve's InterpolatingFunction at its
   default interpolation order is a cubic Hermite interpolant: between two successive grid times
   it is the cubic through the values and first derivatives at both. Each component is rebuilt
   from those values and derivatives, so it is that component of the solution. With
   InterpolationOrder -> All the rebuild is still the cubic through the same values and
   derivatives, and departs from the solution by that cubic's interpolation error. The cubic on a
   step reads only the step's two ends: the pair of grid times, apart by about 1e-13 of their
   magnitude or less, by which NDSolve brackets an edge it crosses stays a step of its own, as it
   is in the solution. A cubic through values alone reads two more grid times, and through two
   that close it swings far beyond them.

   Interpolation refuses a repeated time, which NDSolve gives where an event resets the state,
   with a different value on each side: the grid is split there, each run is interpolated on its
   own, and the runs are joined, the earlier one up to and including its last time, as the
   solution takes the value before the reset at the time itself. A repeat carrying the same value
   and derivative is no reset and is dropped. The join is built with Apply, so the bound variable
   is not renamed. *)
gridInterpolation[rows_List, periodic_ : False] := With[{
    runs = If[DuplicateFreeQ[rows[[All, 1]]], {rows}, Split[DeleteDuplicates[rows], First[#1] =!= First[#2] &]]
},
    With[{interpolants = If[ Length[#] == 1,
        With[{value = #[[1, 2]]}, value &],
        Interpolation[#, InterpolationOrder -> 3, PeriodicInterpolation -> periodic]
    ] & /@ runs},
        If[ Length[interpolants] == 1,
            First[interpolants],
            Function @@ {\[FormalT], Piecewise[
                MapThread[{#1[\[FormalT]], \[FormalT] <= #2} &, {Most[interpolants], Most[runs][[All, -1, 1, 1]]}],
                Last[interpolants][\[FormalT]]
            ]}
        ]
    ]
]

(* Whether an interpolant of one time repeats beyond its grid *)
periodicInterpolantQ[f_InterpolatingFunction] := f["Periodicity"] === {True}

(* The values and the first derivatives on the grid, each with the grid index moved last, so
   that the components of the two pair up level by level. The rebuild reproduces what NDSolve
   returns for a first-order system, and not an interpolant built from values alone, so
   computableState asks hermiteInterpolantQ before it calls this. *)
ExpandInterpolatingFunction[f_InterpolatingFunction, parameter_] := With[{
    times = List /@ First[f["Coordinates"]],
    rank = ArrayDepth[f["ValuesOnGrid"]] - 1
},
    MapThread[
        gridInterpolation[Thread[{times, #1, #2}], periodicInterpolantQ[f]][parameter] &,
        Transpose[#, InversePermutation[Cycles[{Range[rank + 1]}]]] & /@ {f["ValuesOnGrid"], f'["ValuesOnGrid"]},
        rank
    ]
]

(* On a step from a to b of width w, at s = (t - a) / w, the cubic Hermite interpolant of the
   values and first derivatives on the grid takes
   (2 s^3 - 3 s^2 + 1) f[a] + (s^3 - 2 s^2 + s) w f'[a] + (3 s^2 - 2 s^3) f[b] + (s^3 - s^2) w f'[b],
   and for a first-order system, as QuantumEvolve's are, NDSolve's InterpolatingFunction at its
   default interpolation order is that interpolant. It is checked a third and two thirds of the way
   across every step: a polynomial of degree five or less that keeps the step's end values and
   slopes departs from the cubic by s^2 (1 - s)^2 (c0 + c1 s), which vanishes at both points only
   if it vanishes everywhere. Each s is read off its point as rounded, since rounding moves the
   point off the exact third by more than the tolerance allows, and each value is compared against
   the size of the four terms that make it, so that the check holds to rounding at any scale of the
   values. Numbers of higher precision carry their own rounding errors and need no tolerance. Within
   the tolerance, a large constant can hide that the values alone make the interpolant, so it is
   read as one of values where those give it back. One that Interpolation builds from values alone reports the same "InterpolationMethod"
   but passes a cubic through four neighbouring values instead, and generally fails the check.
   Only a function of one time and of order 3 or less, with no units on the time or the values,
   is checked; a step of zero length, at a repeated time, has no interior, and values that are not
   numbers fail. *)
hermiteInterpolantQ[f_InterpolatingFunction] := MatchQ[f["InterpolationOrder"], {0 | 1 | 2 | 3}] && f["QuantityUnits"] === {None, None} && f["InterpolationMethod"] === "Hermite" && With[{
    times = First[f["Coordinates"]],
    values = f["ValuesOnGrid"],
    slopes = f'["ValuesOnGrid"]
},
    With[{steps = Flatten @ Position[Sign[Differences[times]], 1]},
        With[{a = times[[steps]], w = times[[steps + 1]] - times[[steps]]},
            AllTrue[{1 / 3, 2 / 3}, Function[fraction, With[{points = a + fraction w}, With[{s = (points - a) / w},
                With[{terms = {
                    (2 s ^ 3 - 3 s ^ 2 + 1) values[[steps]], (s ^ 3 - 2 s ^ 2 + s) w slopes[[steps]],
                    (3 s ^ 2 - 2 s ^ 3) values[[steps + 1]], (s ^ 3 - s ^ 2) w slopes[[steps + 1]]
                }},
                    With[{value = f[points]},
                        TrueQ[Max[Abs[value - Total[terms]] - If[Precision[value] === MachinePrecision, 10 ^ -12, 0] Total[Abs[terms]]] <= 0]
                    ]
                ]
            ]]]]
        ]
    ] && ! valuesInterpolantQ[f]
]

ExpandInterpolatingFunction[f_InterpolatingFunction[parameter_]] := ExpandInterpolatingFunction[f, parameter]

(* The values of an interpolant on its grid, interpolated at its order *)
valuesInterpolant[f_InterpolatingFunction] := Interpolation[
    Thread[{List /@ First[f["Coordinates"]], f["ValuesOnGrid"]}],
    InterpolationOrder -> First[f["InterpolationOrder"]],
    PeriodicInterpolation -> periodicInterpolantQ[f]
]

(* Whether interpolating the values on the grid at the order of the interpolant gives the same interpolant back. One that was
   given slopes or is a derivative holds other data, even where its values round to the same numbers. *)
valuesInterpolantQ[f_InterpolatingFunction] := MatchQ[f["InterpolationOrder"], {_Integer}] && With[{times = First[f["Coordinates"]]},
    Length[times] > First[f["InterpolationOrder"]] && DuplicateFreeQ[times] && valuesInterpolant[f] === f
]

(* Whether Arrays rearranges an interpolant without changing it: Arrays interpolates the values on the grid again, and not
   periodically *)
arraysInterpolantQ[f_InterpolatingFunction] := ! periodicInterpolantQ[f] && valuesInterpolantQ[f]

(* The entries of an array-valued interpolant as scalar functions of its parameter with the values of the interpolant at every
   time: interpolating functions where its data determine it, and else the components of the interpolant itself, as its
   products with unit vectors, which D differentiates *)
interpolantEntries[state : f_InterpolatingFunction[parameter_]] := Which[
    hermiteInterpolantQ[f], ExpandInterpolatingFunction[state],
    arraysInterpolantQ[f], ArrayComputable[state],
    valuesInterpolantQ[f], With[{times = List /@ First[f["Coordinates"]], rank = ArrayDepth[f["ValuesOnGrid"]] - 1},
        Map[
            Interpolation[Thread[{times, #}], InterpolationOrder -> First[f["InterpolationOrder"]], PeriodicInterpolation -> True][parameter] &,
            Transpose[f["ValuesOnGrid"], InversePermutation[Cycles[{Range[rank + 1]}]]],
            {rank}
        ]
    ],
    True, arrayComponents[state, ArrayDimensions[state]]
]

arrayComponents[state_, {n_}] := Array[SparseArray[{#} -> 1, {n}] . state &, n]

arrayComponents[state_, {n_, m_}] := Array[SparseArray[{#1} -> 1, {n}] . state . SparseArray[{#2} -> 1, {m}] &, {n, m}]

arrayComponents[state_, dimensions_] := Array[Indexed[state, {##}] &, dimensions]


(* The state that build makes of an array, where build only moves the entries of the array it is
   given, as a reshape or a transpose does. The array can be an interpolant, as the propagator
   NDSolve returns is. Where it moves each entry is read off
   the array of the entries' own positions, and the values and first derivatives on the grid are
   moved alike: their cubic Hermite interpolant is the array so rearranged, as NDSolve's own
   interpolant is the cubic Hermite interpolant of its values and derivatives. Given the interpolant
   itself, a reshape is rebuilt by Arrays from the values alone, which swings far beyond the
   solution where NDSolve, crossing an edge, puts grid times at the edge and within 2e-11 of
   it on either side.

   Interpolation refuses a repeated time, which an event that resets the state gives: each entry is
   then expanded on its own, run by run, before it is moved. An interpolant that is no cubic Hermite
   interpolant of its values and derivatives is given to build as it is if Arrays keeps it,
   and else by its entries. hermiteInterpolantQ tells
   one apart by its method before it reads any derivative value, and the values of its derivative
   are read here only after that: reading those of the "Local Taylor series" interpolant that
   InterpolationOrder -> All gives NDSolve can end the kernel or abort with General::nomem. *)
rearrangedState[f_InterpolatingFunction[parameter_], build_] /; hermiteInterpolantQ[f] := With[{
    times = First[f["Coordinates"]]
},
    If[ DuplicateFreeQ[times],
        With[{positions = build[ArrayReshape[Range[Times @@ f["OutputDimensions"]], f["OutputDimensions"]]]},
            With[{order = Flatten[Normal[positions["State"]]], shape = Prepend[Dimensions[positions["State"]], Length[times]]},
                QuantumState[
                    Interpolation[
                        Thread[Prepend[
                            ArrayReshape[ArrayReshape[#, {Length[times], Length[order]}][[All, order]], shape] & /@ {f["ValuesOnGrid"], f'["ValuesOnGrid"]},
                            List /@ times
                        ]],
                        InterpolationOrder -> 3,
                        PeriodicInterpolation -> periodicInterpolantQ[f]
                    ][parameter],
                    positions["Basis"]
                ]
            ]
        ],
        build[ExpandInterpolatingFunction[f, parameter]]
    ]
]

rearrangedState[array : f_InterpolatingFunction[_], build_] /; ArrayLazyQ[array] && ! arraysInterpolantQ[f] := build[interpolantEntries[array]]

rearrangedState[array_, build_] := build[array]

(* The conjugate of the amplitudes of a state. ArrayConjugate conjugates an interpolant by its values alone, which swings far
   beyond the solution at the edge of a pulse, as rebuilding one from its values does in rearrangedState. The cubic Hermite
   interpolant that NDSolve returns is built again from the conjugates of its values and of its derivatives, for a real time. *)
conjugatedAmplitudes[state : f_InterpolatingFunction[parameter_]] /; hermiteInterpolantQ[f] := With[{times = First[f["Coordinates"]]},
    If[ DuplicateFreeQ[times],
        Interpolation[Thread[{List /@ times, Conjugate[f["ValuesOnGrid"]], Conjugate[f'["ValuesOnGrid"]]}], InterpolationOrder -> 3, PeriodicInterpolation -> periodicInterpolantQ[f]][parameter],
        ArrayConjugate[ExpandInterpolatingFunction[state]]
    ]
]

conjugatedAmplitudes[state : f_InterpolatingFunction[_]] /; ArrayLazyQ[state] && ! arraysInterpolantQ[f] := ArrayConjugate[interpolantEntries[state]]

conjugatedAmplitudes[state_] := ArrayConjugate[state]

(* The equation is written in the output basis of the Hamiltonian, on both sides: a propagator is held in the
   Hamiltonian's own basis when its inputs have the elements of its outputs, and has the output basis on both sides
   otherwise. *)
propagatorBasis[qb_] := If[
    MemberQ[Normal[#["ReducedMatrix"]] & /@ {qb["Input"], qb["Input"]["Dual"]}, Normal[qb["Output"]["ReducedMatrix"]]],
    qb,
    QuantumBasis[qb, "Input" -> qb["Output"]["Dual"]]
]


HamiltonianTransitionRate[h_QuantumOperator, args___] := Chop[QuantumPhaseSpaceTransform[QuantumOperator["Hamiltonian"[h]], args]["Matrix"] / I]

LindbladTransitionRates[ls : {___QuantumOperator}, args___] := Chop[QuantumPhaseSpaceTransform[QuantumOperator["Hamiltonian"[None, {#}]], args]["Matrix"] / I] & /@ ls

