Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["$QuantumOperatorNames"]
PackageScope["pauliZGate"]
PackageScope["controlledZGate"]
PackageScope["FromOperatorShorthand"]
PackageScope["jumpOperator"]
PackageScope["controlledOrder"]



$QuantumOperatorNames = {
    "Identity", "I", "Permutation", "Uncurry", "Curry", "Zero",
    "Fourier", "InverseFourier",
    "XRotation", "YRotation", "ZRotation", "U", "U1", "U2", "U3", "Phase", "P", "RX", "RY", "RZ", "R",
    "Diagonal", "GlobalPhase",
    "PhaseShift", "FlipSign",
    "SUM", "RootNOT",
    "X", "Y", "Z", "PauliX", "PauliY", "PauliZ", "Shift", "ShiftPhase",
    "H", "Hadamard", "NOT",
    "0", "1",
    "SWAP", "RootSWAP", "CSWAP", "Fredkin", "C0SWAP", "Braid",
    "C", "Controlled", "C0", "Controlled0", "CX", "CY", "CZ", "CH", "CT", "CS", "CPHASE", "CNOT", "C0NOT",
    "S", "T", "V", "SX",
    "Toffoli", "Deutsch",
    "RandomUnitary", "RandomHermitian",
    "Spider", "SimpleSpider", "ZSpider", "XSpider", "WSpider",
    "HeisenbergWeyl",
    "Measure", "Encode", "Copy", "Decohere", "Marginal", "Discard",
    "Cup", "Cap", "Trace", "Reset", "Channel", "Measurement",
    "Switch",
    "Multiplexer",
    "WignerD", "JX", "JY", "JZ", "JX+", "JY+", "JZ+", "JX-", "JY-", "JZ-", "J+", "J-", "+", "-", "Up", "Down",
    "Double",
    "Left", "Right",
    "Hamiltonian", "Liouvillian"
}


pauliZGate = SparseArray[{j_, j_} :> Exp[(2 Pi I j / 2) + I Pi], {2, 2}];

controlledZGate = ReplacePart[
    identityMatrix[4],
    Thread[
        Flatten[Table[{i, j}, {i, 4 - Length[pauliZGate] + 1, 4}, {j, 4 - Length[pauliZGate] + 1, 4}], {2, 1}] ->
        Flatten[pauliZGate]
    ]
];

(* A bare symbol is a symbolic scalar shorthand (a scalar-eigenvalue diagonal operator).
   Numeric constants (E, Pi, ...) are numbers, not parameters: they stay scalar
   coefficients, so the base of Power[E, ...] is never lifted to an operator. *)
$ShorthandOperatorPattern =
    _Rule |
    _String |
    Except[_ ? NumericQ, _Symbol] |
    _SuperDagger |
    (name_String[___] /; MemberQ[$QuantumOperatorNames, name]) |
    (c : g_Symbol[___] /; ! NumericQ[c] && numericFunctionQ[g])

FromOperatorShorthand[f_Symbol[
    left___,
    op : $ShorthandOperatorPattern,
    right___]
] /; numericFunctionQ[f] :=
    Enclose @ With[{qo = ConfirmBy[QuantumOperator[Unevaluated[op]], QuantumOperatorQ]},
        If[MatchQ[f, Times], f[left, qo, right], FromOperatorShorthand[Unevaluated[f[left, qo, right]]]]
]

FromOperatorShorthand[{}] := QuantumOperator["I"]

FromOperatorShorthand[op_ ? QuantumFrameworkOperatorQ] := op
FromOperatorShorthand[op_ ? QuantumFrameworkOperatorQ -> order_ ? autoOrderQ] := Head[op][op, order]

FromOperatorShorthand[qm_ ? QuantumMeasurementQ] := qm["QuantumOperator"]
FromOperatorShorthand[qm_ ? QuantumMeasurementQ -> order_ ? autoOrderQ] := QuantumMeasurementOperator[qm["QuantumOperator"], order]

FromOperatorShorthand[SuperDagger[arg_]] := FromOperatorShorthand[Unevaluated[arg]]["Dagger"]
FromOperatorShorthand[SuperDagger[arg_] -> rest_] := FromOperatorShorthand[Unevaluated[arg -> rest]]["Dagger"]

namePattern = name_String[___] | name_String

FromOperatorShorthand[arg : (namePattern /; MemberQ[$QuantumStateNames, name]) | (name_String /; StringMatchQ[name, ("0" | "1" | "+" | "-" | "L" | "R") ..])] :=
    With[{s = QuantumState[arg]}, QuantumOperator[s, "Label" -> Ket[{s["Label"]}]]]

FromOperatorShorthand[arg : namePattern] /; MemberQ[$QuantumMeasurementOperatorNames, name] := QuantumMeasurementOperator[arg]
FromOperatorShorthand[target_ ? targetQ] := QuantumMeasurementOperator[target]
FromOperatorShorthand[target_ ? targetQ -> {arg_, opts___} | arg_] := QuantumMeasurementOperator[arg, target, opts]
FromOperatorShorthand[target_Integer ? Positive -> {arg_, opts___} | arg_] := QuantumMeasurementOperator[arg, {target}, opts]


FromOperatorShorthand[arg : namePattern] /; MemberQ[$QuantumChannelNames, name] := QuantumChannel[arg]

FromOperatorShorthand[arg : namePattern] /; MemberQ[$QuantumOperatorNames, name] := QuantumOperator[arg]

FromOperatorShorthand[arg : namePattern -> order : _ ? orderQ] /;
    MemberQ[$QuantumOperatorNames, name] && ! (MemberQ[$QuantumStateNames, name] || StringMatchQ[name, ("0" | "1" | "+" | "-" | "L" | "R") ..]) := QuantumOperator[arg, order]
(* a single-qudit gate on wire n is built there, as on {n}; any other operator on wire n is
   built on its own wires and its first wire moved to n (the general rule below) *)
FromOperatorShorthand[arg : namePattern -> qudit_Integer ? Positive] /; MemberQ[$singleQuditGateNames, name] := QuantumOperator[arg, {qudit}]
(* "Lueders"[op] -> order measures op, placed on order, as one observable; the next rule
   would measure each qudit of order on its own *)
FromOperatorShorthand["Lueders"[op_] -> order : _Integer | _ ? orderQ] :=
    QuantumMeasurementOperator["Lueders"[QuantumOperator[op, Flatten[{order}]]]]
FromOperatorShorthand[arg : namePattern -> order : _Integer | _ ? orderQ] /; MemberQ[$QuantumMeasurementOperatorNames, name] :=
    With[{ops = QuantumMeasurementOperator[arg, {#}] & /@ Flatten[{order}]}, QuantumMeasurementOperator[Fold[#2[#1] &, ops], "Label" -> First[ops]["Label"]]]
FromOperatorShorthand[arg : namePattern -> order : _Integer | _ ? orderQ] /; MemberQ[$QuantumChannelNames, name] :=
    With[{ops = QuantumChannel[arg, {#}] & /@ Flatten[{order}]}, QuantumChannel[Fold[#2[#1] &, ops], "Label" -> First[ops]["Label"]]]
FromOperatorShorthand[arg : namePattern -> order : _Integer | _ ? orderQ] := With[{op = FromOperatorShorthand[Unevaluated[arg]]}, Head[op][op, Flatten[{order}]]]

FromOperatorShorthand[lhs_ -> order_ ? autoOrderQ] := QuantumOperator[FromOperatorShorthand[Unevaluated[lhs]], order]
FromOperatorShorthand[lhs_ -> n_Integer] := FromOperatorShorthand[Unevaluated[lhs -> {n}]]
FromOperatorShorthand[lhs_ -> n : _Integer | _ ? orderQ -> m : _Integer | _ ? orderQ] := QuantumOperator[lhs, {Flatten[{m}], Flatten[{n}]}]
FromOperatorShorthand[(lhs_ -> rhs_) -> label : Except[OptionsPattern[]]] := FromOperatorShorthand[Unevaluated[(lhs -> rhs) -> ("Label" -> label)]]
FromOperatorShorthand[(lhs_ -> rhs_) -> opts : OptionsPattern[]] := With[{op = FromOperatorShorthand[Unevaluated[lhs -> rhs]]}, Head[op][op, opts]]
FromOperatorShorthand[lhs_ -> opts : OptionsPattern[]] := FromOperatorShorthand[Unevaluated[(lhs -> {1}) -> {opts}]]
FromOperatorShorthand[lhs_ -> label : Except[OptionsPattern[]]] := FromOperatorShorthand[Unevaluated[(lhs -> {1}) -> ("Label" -> label)]]

FromOperatorShorthand[lhs_ -> rest_] := QuantumOperator[Unevaluated[lhs], Sequence @@ ToList[rest]]
FromOperatorShorthand[args_List] := Function[Null, FromOperatorShorthand[Unevaluated[#]], HoldFirst] /@ Unevaluated[args]
FromOperatorShorthand[arg_] := QuantumOperator[arg]



QuantumOperator[] := QuantumOperator["Identity"]

QuantumOperator[arg : _String | {_String, ___}, n_Integer ? Positive, opts___] := QuantumOperator[arg, Range[n], opts]

QuantumOperator[arg_, inputOrder : _ ? orderQ | Automatic -> outputOrder : _ ? orderQ | Automatic, opts___] := QuantumOperator[arg, {outputOrder, inputOrder}, opts]

QuantumOperator[("Identity" | "I")[], opts___] := QuantumOperator["I"[], Automatic, opts]

QuantumOperator[("Identity" | "I")[], order : _ ? orderQ | Automatic, opts___] :=
    QuantumOperator["Identity"[Table[2, If[order === Automatic, 1, Length[order]]]], order, opts]

QuantumOperator[("Identity" | "I")[], order : {outOrder : _ ? orderQ | Automatic, inOrder : _ ? orderQ | Automatic}, opts___] :=
    QuantumOperator["Identity"[Table[2, If[outOrder === Automatic, 1, Length[outOrder]]], Table[2, If[inOrder === Automatic, 1, Length[inOrder]]]], order, opts]

QuantumOperator[("Identity" | "I")[dims : {_Integer ? Positive ...}], opts___] := QuantumOperator[
    QuantumOperator[QuantumState[ArrayVector @ identityMatrix[Times @@ dims], QuantumBasis[QuditBasis[dims], QuditBasis[dims], "Label" -> "I"]]],
    opts
]

QuantumOperator[("Identity" | "I")[outDims : {_Integer ? Positive ...}, inDims : {_Integer ? Positive ...}], opts___] := QuantumOperator[
    QuantumOperator[QuantumState[ArrayVector @ identityMatrix[{Times @@ outDims, Times @@ inDims}], QuantumBasis[QuditBasis[outDims], QuditBasis[inDims], "Label" -> "I"]]],
    opts
]

QuantumOperator[("Identity" | "I")[qb_ ? QuditBasisQ], opts___] := QuantumOperator[
    QuantumOperator["Identity"[qb["FullDimensions"]]],
    opts,
    "Output" -> qb, "Input" -> qb["Dual"]
]

QuantumOperator[("Identity" | "I")[qb_ ? QuantumBasisQ], opts___] :=
    QuantumOperator["Identity"[qb["OutputDimensions"], qb["InputDimensions"]], opts]

QuantumOperator[("Identity" | "I")[params__], opts___] :=
    Enclose @ QuantumOperator["Identity"[ConfirmBy[QuantumBasis[params], QuantumBasisQ]], opts]

QuantumOperator[("Identity" | "I")[dim_Integer ? Positive], opts___] :=
    Enclose @ QuantumOperator["Identity"[{dim}], opts]


QuantumOperator[("Zero" | "O")[args___] | "Zero" | "O", opts___] := Log[QuantumOperator["I"[args], opts]]


(* exp(-i angle/2 sigma_k) for a qubit: cos(angle/2) - i sin(angle/2) sigma_k, since
   sigma_k^2 = 1. A qudit rotation is the operator exponential of the generalized Pauli
   operator passed through FullSimplify, built by the rules without a wire below and then
   placed on its wire, so it is stored as FullSimplify returns it. *)
rotationMatrix[3, angle_, 2] := DiagonalMatrix[zRotationPhases[angle]]

(* FullSimplify of the phases e^(-+i angle/2) costs several milliseconds per angle. It is
   skipped for an inexact number, and, with no $Assumptions, for a single parameter (theta,
   theta[1], Subscript[theta, 1]) times an integer or a rational, where it returns the
   phases as they are; any other angle, a sum, a function of parameters or a numeric
   function of an integer such as ArcCos[2] among them, keeps it. *)
zRotationPhases[angle_] := With[{phases = {Exp[- I angle / 2], Exp[I angle / 2]}},
    If[ InexactNumberQ[angle] || $Assumptions === True && MatchQ[angle, _ ? angleParameterQ | (_Integer | _Rational) _ ? angleParameterQ],
        phases,
        FullSimplify[phases]
    ]
]

angleParameterQ[s_Symbol] := ! NumericQ[s]
angleParameterQ[e : (_Symbol ? angleParameterQ)[__Integer]] := ! NumericQ[e]
angleParameterQ[Subscript[_Symbol ? angleParameterQ, __Integer]] := True
angleParameterQ[_] := False

rotationMatrix[k_, angle_, 2] := Cos[angle / 2] IdentityMatrix[2] - I Sin[angle / 2] PauliMatrix[k]

QuantumOperator[("XRotation" | "RX")[angle_ : Pi / 2, dimension : 2 : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[rotationMatrix[1, angle, dimension], qudit, Subscript["R", "X"][angle], opts]

QuantumOperator[("YRotation" | "RY")[angle_ : Pi / 2, dimension : 2 : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[rotationMatrix[2, angle, dimension], qudit, Subscript["R", "Y"][angle], opts]

QuantumOperator[("ZRotation" | "RZ")[angle_ : Pi / 2, dimension : 2 : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[rotationMatrix[3, angle, dimension], qudit, Subscript["R", "Z"][angle], opts]

QuantumOperator[("XRotation" | "RX")[angle_ : Pi / 2, dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    If[ dimension == 2,
        QuantumOperator[Cos[angle / 2] IdentityMatrix[2] - I Sin[angle / 2] PauliMatrix[1], "Label" -> Subscript["R", "X"][angle]],
        FullSimplify @ QuantumOperator[Exp[- I angle / 2 QuantumOperator["PauliX"[dimension]]], "Label" -> Subscript["R", "X"][angle]]
    ],
    opts
]

QuantumOperator[("YRotation" | "RY")[angle_ : Pi / 2, dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    If[ dimension == 2,
        QuantumOperator[Cos[angle / 2] IdentityMatrix[2] - I Sin[angle / 2] PauliMatrix[2], "Label" -> Subscript["R", "Y"][angle]],
        FullSimplify @ QuantumOperator[Exp[- I angle / 2 QuantumOperator["PauliY"[dimension]]], "Label" -> Subscript["R", "Y"][angle]]
    ],
    opts
]

QuantumOperator[("ZRotation" | "RZ")[angle_ : Pi / 2, dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    If[ dimension == 2,
        QuantumOperator[rotationMatrix[3, angle, 2], "Label" -> Subscript["R", "Z"][angle]],
        FullSimplify @ QuantumOperator[Exp[- I angle / 2 QuantumOperator["PauliZ"[dimension]]], "Label" -> Subscript["R", "Z"][angle]]
    ],
    opts
]

(* exp(-i angle/2 G) for the product G of the operators args, the operators composed in the
   order given as a circuit of them would apply them.

   An operator given by a name or a matrix acts on the wires after those of the operators
   before it, so "R"[angle, "X", "Y"] is the rotation by X on wire 1 and Y on wire 2, as
   "R"[angle, "XY"]; one given with its wires ("YY" -> {2, 3}), a controlled one naming its
   wires ("C"["Z", {1}, {2}]), or one given as an operator keeps its wires. Hermitian operators
   that share a wire and whose product is not Hermitian give no rotation. *)
rotationGenerator[args_] := Enclose @ With[{
    ops = rotationLayout[ConfirmBy[QuantumOperator[#], QuantumOperatorQ] & /@ args, args]
},
    With[{op = ConfirmBy[Fold[#2[#1] &, ops]["Sort"], QuantumOperatorQ]},
        If[ Length[ops] > 1 && AllTrue[ops, TrueQ[#["HermitianQ"]] &] && ! TrueQ[op["HermitianQ"]],
            Message[QuantumOperator::rgen, args];
            Confirm[Failure["NonHermitianGenerator", <|"MessageTemplate" :> QuantumOperator::rgen, "MessageParameters" -> {args}|>]]
        ];
        op
    ]
]

rotationWiresQ[_Rule | _QuantumOperator] := True
rotationWiresQ[("C" | "Controlled" | "C0" | "Controlled0")[_Rule, ___] | ("C" | "Controlled" | "C0" | "Controlled0")[_, __]] := True
rotationWiresQ[_] := False

rotationLayout[ops_, args_] := First @ Fold[
    Function[{acc, next}, With[{
        op = If[ ! rotationWiresQ[next[[2]]] && acc[[2]] > 0,
            QuantumOperator[next[[1]], {next[[1]]["OutputOrder"], next[[1]]["InputOrder"]} + acc[[2]]],
            next[[1]]
        ]
    },
        {Append[acc[[1]], op], Max[acc[[2]], op["OutputOrder"], op["InputOrder"]]}
    ]],
    {{}, 0},
    Transpose[{ops, args}]
]

(* A generator whose square is the identity, as every Pauli string is, gives
   cos(angle/2) - i sin(angle/2) G, as "RX" is built; a diagonal one gives the phases
   e^(-i angle/2 g) on its diagonal, as "RZ" is built; any other gives the operator
   exponential. All read the matrix G stores, as Exp does. *)
rotationOperator[angle_, op_, opts___] /; op["VectorQ"] && op["ParameterArity"] == 0 && diagonalMatrixQ[op["Matrix"]] && MatrixQ[op["Matrix"], NumericQ] := QuantumOperator[
    matrixOperator[op, DiagonalMatrix[Exp[- I angle / 2 Normal[Diagonal[op["Matrix"]]]], TargetStructure -> "Sparse"]],
    opts,
    "Label" -> Subscript["R", op["Label"]][angle]
]

rotationOperator[angle_, op_, opts___] /; op["VectorQ"] && op["ParameterArity"] == 0 && involutoryMatrixQ[op["Matrix"]] := With[{m = op["Matrix"]},
    QuantumOperator[
        matrixOperator[op, Cos[angle / 2] IdentityMatrix[Length[m], SparseArray] - I Sin[angle / 2] m],
        opts,
        "Label" -> Subscript["R", op["Label"]][angle]
    ]
]

rotationOperator[angle_, op_, opts___] := FullSimplify @ QuantumOperator[
    Exp[- I angle / 2 op],
    opts,
    "Label" -> Subscript["R", op["Label"]][angle]
]

(* m . m is the identity, entry by entry: an exact entry by PossibleZeroQ, exactly for algebraic
   numbers, and an inexact one up to rounding, well below the default Chop tolerance *)
involutoryMatrixQ[m_] := SquareMatrixQ[m] && MatrixQ[m, NumericQ] &&
    AllTrue[Flatten[Normal[m . m - IdentityMatrix[Length[m], SparseArray]]], If[InexactNumberQ[#], Abs[#] < 10 ^ -12, PossibleZeroQ[#, Method -> "ExactAlgebraics"]] &]

QuantumOperator["R"[angle_, args__], opts___] := Enclose[rotationOperator[angle, Confirm[rotationGenerator[{args}]], opts], rotationFailure]

(* the generator's own Failure, which a failed Confirm wraps; any other Failure as it comes *)
rotationFailure[failure_] := FirstCase[{failure}, f : Failure["NonHermitianGenerator", _] :> f, failure, Infinity]

QuantumOperator[("U" | "U3")[theta_ : 0, phi_ : Pi, lambda_ : Pi], opts___] := QuantumOperator[
    QuantumOperator[
        {{Cos[theta / 2], - Exp[I lambda] Sin[theta / 2]}, {Exp[I phi] Sin[theta / 2], Exp[I * (phi + lambda)] Cos[theta / 2]}},
         "Label" -> "U"[theta, phi, lambda]
    ],
    opts
]

QuantumOperator["U2"[phi_ : 0, lambda_ : Pi], opts___] := QuantumOperator[
    QuantumOperator[
        1 / Sqrt[2] {{1, - Exp[I lambda]}, {Exp[I phi], Exp[I * (phi + lambda)]}},
        "Label" -> "U2"[phi, lambda]
    ],
    opts
]

(* An operator on qudits of the given dimensions in the computational basis, built in its final
   form - the state of its matrix, its basis and its order - instead of through the general
   constructors. Its options apply to its basis, as they do on the general path. *)
computationalOperator[matrix_, order : {_List, _List}, {outputDimensions_List, inputDimensions_List}, label_, opts : OptionsPattern[]] := QuantumOperator[
    QuantumState[
        SparseArray[Flatten[matrix]],
        QuantumBasis[
            QuantumBasis[<|
                "Input" -> QuditBasis[inputDimensions]["Dual"], "Output" -> QuditBasis[outputDimensions],
                "Picture" -> "Schrodinger", "Label" -> label, "ParameterSpec" -> {}
            |>],
            opts
        ]
    ],
    order
]

(* a single-qudit gate on the qudit given; the named gates below take this route when called with
   at most that qudit and options, and any other arguments go through the general constructors *)
singleQuditGate[matrix_, {qudit_}, label_, opts : OptionsPattern[]] :=
    computationalOperator[matrix, {{qudit}, {qudit}}, {{Length[matrix]}, {Length[matrix]}}, label, opts]

(* the names whose gates have a singleQuditGate rule *)
$singleQuditGateNames = {
    "Phase", "P", "U1", "PhaseShift", "S", "T", "PauliX", "X", "Shift", "PauliY", "Y", "PauliZ", "Z", "ShiftPhase",
    "Hadamard", "H", "XRotation", "RX", "YRotation", "RY", "ZRotation", "RZ"
}

QuantumOperator[("Phase" | "P" | "U1")[angle_ : Pi, dimension : _Integer ? Positive : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[SparseArray[{{i_, i_} /; i < dimension -> 1, {dimension, dimension} -> Exp[I angle]}, {dimension, dimension}], qudit, "P"[angle], opts]

QuantumOperator[("Phase" | "P" | "U1")[angle_ : Pi, dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    QuantumOperator[
        SparseArray[{{i_, i_} /; i < dimension -> 1, {dimension, dimension} -> Exp[I angle]}],
        dimension,
        "Label" -> "P"[angle]
    ],
    opts
]


QuantumOperator["PhaseShift"[k : _Integer | _Symbol : 1], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[SparseArray[{{1, 1} -> 1, {2, 2} -> Exp[I Sign[k] 2 Pi / 2 ^ Abs[k]]}, {2, 2}], qudit, "PhaseShift"[k], opts]

QuantumOperator["PhaseShift"[k : _Integer | _Symbol : 1], opts___] := QuantumOperator[
    QuantumOperator["Phase"[Sign[k] 2 Pi / 2 ^ Abs[k]], "Label" -> "PhaseShift"[k]],
    opts
]


QuantumOperator["GlobalPhase"[angle_ : Pi, dimension : _Integer ? Positive : 1], opts___] := QuantumOperator[
    QuantumOperator[
        ReplacePart[identityMatrix[dimension], {i_, i_} -> Exp[I angle]],
        dimension,
        "Label" -> "GlobalPhase"[angle]
    ],
    opts
]

QuantumOperator["Diagonal"[x_ : 1, dimension : _Integer ? Positive : 2], opts___] := QuantumOperator["Diagonal"[x, dimension], {1}, opts]

QuantumOperator["Diagonal"[x_ : 1, dimension : _Integer ? Positive : 2], order_ ? orderQ, opts___] :=
    QuantumOperator["Diagonal"[Table[x, dimension ^ Length[order]], dimension], order, opts]

QuantumOperator["Diagonal"[x_List, dimension : _Integer ? Positive : 2], order_ ? orderQ, opts___] := With[{
    size = Ceiling[Log[dimension, Length[x]]]
},
    QuantumOperator[
        QuantumOperator[
            DiagonalMatrix[PadRight[x, dimension ^ Max[size, Length[order]]]],
            dimension,
            "Label" -> OverHat[If[MatchQ[x, {_}], First[x], x]]
        ],
        Join[order, Max[order] + Range[Max[size - Length[order], 0]]],
        opts
    ]
]

QuantumOperator["FlipSign"[digits : {__Integer} : {1, 1, 1}, dim : _Integer ? Positive | Automatic : Automatic], opts___] := With[{
    d = Replace[dim, Automatic :> Max[Max[digits] + 1, 2]],
    n = Length[digits]
},
    QuantumOperator[
        QuantumOperator[
            DiagonalMatrix[ReplacePart[ConstantArray[1, d ^ n], FromDigits[digits, d] + 1 -> -1]], d, 
            "Label" -> If[
                d == 2, 
                With[{index = PositionIndex[Most[digits]]}, 
                    Subscript["C", ToString[Last[digits]]][Lookup[index, 1, {}], 
                    Lookup[index, 0, {}]]
                ],
                "FlipSign"[Row[digits]]
            ]
        ],
        opts
    ] /; AllTrue[digits, Between[{0, d - 1}]]
]

QuantumOperator["FlipSign"[s_String, args___], opts___] := QuantumOperator["FlipSign"[FromDigits /@ Characters[s], args], opts]


QuantumOperator["S"[], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[SparseArray[{{1, 1} -> 1, {2, 2} -> I}, {2, 2}], qudit, "S", opts]

QuantumOperator["S"[], opts___] := QuantumOperator[QuantumOperator["Phase"[Pi / 2], "Label" -> "S"], opts]

QuantumOperator["T"[], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[SparseArray[{{1, 1} -> 1, {2, 2} -> Exp[I Pi / 4]}, {2, 2}], qudit, "T", opts]

QuantumOperator["T"[], opts___] := QuantumOperator[QuantumOperator["Phase"[Pi / 4], "Label" -> "T"], opts]

QuantumOperator[("V" | "SX")[], opts___] := QuantumOperator[QuantumOperator[Sqrt[QuantumOperator["X"]], "Label" -> "V"], opts]


QuantumOperator["CNOT"[dimension_Integer : 2], opts___] := QuantumOperator["C"["NOT"[dimension] -> 2], opts]

QuantumOperator["C0NOT"[dimension_Integer : 2], opts___] := QuantumOperator["C0"["NOT"[dimension] -> 2], opts]


QuantumOperator[("CPHASE" | "CP")[angle_ : Pi, dimension : _Integer ? Positive : 2], opts___] :=
    QuantumOperator["Controlled"["Phase"[angle, dimension] -> 2], opts]


controlledMatrix[matrix_ ? MatrixQ, dimension_Integer] := ReplacePart[
    identityMatrix[dimension ^ 2],
    Thread[
        Flatten[
            Table[{i, j},
                {i, (dimension ^ 2) - Length[matrix] + 1, dimension ^ 2},
                {j, (dimension ^ 2) - Length[matrix] + 1, dimension ^ 2}
            ],
            {2, 1}
        ] -> Flatten[matrix]
    ]
]

QuantumOperator["CX"[dimension : _Integer ? Positive : 2], opts___] :=
    QuantumOperator["Controlled"["PauliX"[dimension] -> {2}], opts]

QuantumOperator["CY"[dimension : _Integer ? Positive : 2], opts___] :=
    QuantumOperator["Controlled"["PauliY"[dimension] -> {2}], opts]

QuantumOperator["CZ"[dimension : _Integer ? Positive : 2], opts___] :=
    QuantumOperator["Controlled"["PauliZ"[dimension] -> {2}], opts]

QuantumOperator["CH"[], opts___] := QuantumOperator["Controlled"["H" -> {2}], opts]

QuantumOperator["CT"[], opts___] := QuantumOperator["Controlled"["T" -> {2}], opts]

QuantumOperator["CS"[], opts___] := QuantumOperator["Controlled"["S" -> {2}], opts]


QuantumOperator[("C" | "Controlled")[args___, ctrl_Integer ? NonNegative, order : _ ? orderQ | Automatic : Automatic], opts___] := Block[{
    controlSize, controlOrder
},
    controlSize = Max[IntegerLength[ctrl, 2], 1];
    controlOrder = Replace[order, Automatic :> Range[controlSize]];
    controlOrder = Join[controlOrder, Max[controlOrder] + Range[Max[controlSize - Length[controlOrder], 0]]];
    controlSize = Max[controlSize, Length[controlOrder]];
    QuantumOperator["C"[args, Splice[controlOrder[[#]] & /@ Lookup[PositionIndex[IntegerDigits[ctrl, 2, controlSize]], {1, 0}, {}]]], opts]
]

QuantumOperator[(name : "C" | "Controlled" | "C0" | "Controlled0")[qmo_ ? QuantumMeasurementOperatorQ, args___], opts___] :=
    QuantumOperator[name[qmo["SuperOperator"], args], opts]

QuantumOperator[("C" | "Controlled")[qo : Except[_QuantumOperator], control1 : _ ? orderQ | {}, control0 : _ ? orderQ | {} : {}], opts___] :=
    QuantumOperator["Controlled"[QuantumOperator[qo, opts], control1, control0]]

QuantumOperator[(name : "C" | "Controlled")[params : PatternSequence[___, Except[_ ? orderQ | {}]]], order_ ? orderQ, opts___] :=
    Enclose @ With[{op = ConfirmBy[QuantumOperator[params, Replace[Rest @ order, {} -> {First @ order + 1}]], QuantumOperatorQ]},
        QuantumOperator[name[op, {First @ order}], opts]
    ]

QuantumOperator[("C0" | "Controlled0")[params : PatternSequence[___, Except[_ ? orderQ | {}]]], order : _ ? orderQ, opts___] :=
    Enclose @ With[{op = ConfirmBy[QuantumOperator[params, Replace[Rest @ order, {} -> {First @ order + 1}]], QuantumOperatorQ]},
        QuantumOperator["Controlled"[op, {}, {First @ order}], opts]
    ]

QuantumOperator[(name : "C" | "Controlled")[params : Shortest @ PatternSequence[Except[_QuantumOperator], ___], defaultControl : _ ? orderQ | Automatic : Automatic, control0 : _ ? orderQ | {} : {}], opts___] :=
    Enclose @ Block[{op = ConfirmBy[QuantumOperator[params], QuantumOperatorQ], control},
        control = Replace[defaultControl, Automatic -> {First[Complement[Range[Max[op["InputOrder"]] + 1], op["InputOrder"]]]}];
        QuantumOperator["C"[op, control, control0], opts]
    ]

QuantumOperator[("C0" | "Controlled0")[params : Shortest @ PatternSequence[Except[_QuantumOperator], ___], defaultControl0 : _ ? orderQ | Automatic : Automatic], opts___] :=
    Enclose @ Block[{op = ConfirmBy[QuantumOperator[params], QuantumOperatorQ], control0},
        control0 = Replace[defaultControl0, Automatic -> {First[Complement[Range[Max[op["InputOrder"]] + 1], op["InputOrder"]]]}];
        QuantumOperator["C"[op, {}, control0], opts]
    ]

QuantumOperator[(name : "C" | "Controlled" | "C0" | "Controlled0")[qo_ ? QuantumOperatorQ, Automatic, control0 : _ ? orderQ : {}], opts___] := With[{
    control = {First[Complement[Range[Max[qo["InputOrder"]] + 1], qo["InputOrder"]]]}
},
    QuantumOperator[name[qo, control, control0], opts]
]

QuantumOperator[(name : "C" | "Controlled")[params : Shortest @ PatternSequence[Except[_QuantumOperator], ___], control : _ ? orderQ | {}, control0 : _ ? orderQ | {} : {}], target_ ? orderQ, opts___] :=
    Enclose @ QuantumOperator[name[ConfirmBy[QuantumOperator[params, target], QuantumOperatorQ], control, control0], opts]

QuantumOperator[(name : "C0" | "Controlled0")[params : Shortest @ PatternSequence[Except[_QuantumOperator], ___], control0 : _ ? orderQ | {} : {}], target_ ? orderQ, opts___] :=
    Enclose @ QuantumOperator[name[ConfirmBy[QuantumOperator[params, target], QuantumOperatorQ], control0], opts]


QuantumOperator[(name : "C" | "Controlled" | "C0" | "Controlled0")[qo_ ? QuantumOperatorQ], opts___] :=
    QuantumOperator[name[qo, {First[Complement[Range[Max[qo["InputOrder"]] + 1], qo["InputOrder"]]]}], opts]

QuantumOperator[(name : "C" | "Controlled" | "C0" | "Controlled0")[qo_ ? QuantumOperatorQ, control___], target_ ? orderQ, opts___] :=
    QuantumOperator[name[QuantumOperator[qo, target], control], opts]

QuantumOperator[("C0" | "Controlled0")[qo_ ? QuantumOperatorQ, control0 : _ ? orderQ | {}], opts___] := QuantumOperator["Controlled"[qo, {}, control0], opts]


QuantumOperator[("C" | "Controlled")[qo_ ? QuantumOperatorQ /; qo["ControlOrder"] =!= {}, control1 : _ ? orderQ | {}, control0 : _ ? orderQ | {} : {}], opts___] :=
    QuantumOperator["Controlled"[qo["TargetOperator"],
        Complement[Union[qo["ControlOrder1"], control1], control0],
        Complement[Union[qo["ControlOrder0"], control0], control1]
    ], opts]

(* The control wires followed by the wires of the gate. A gate wire that is also a control wire moves to a free one. *)
controlledOrder[control_, order_] := Join @@ NestWhile[
    Apply[
        Block[{
            lhs = Intersection[#1, #2], rhs},
            rhs = Take[DeleteElements[Range[Min[#1, #2], Max[#1, #2] + Length[lhs]], #1], UpTo[Length[lhs]]];
            {Join[#1, rhs], DeleteElements[#2, lhs]}
        ] &
    ],
    {control, order},
    Apply[IntersectingQ]
]

QuantumOperator[("C" | "Controlled")[qo_ ? QuantumOperatorQ, control1 : _ ? orderQ | {}, control0 : _ ? orderQ | {} : {}], opts___] /; qo["VectorQ"] := Enclose @ With[{
    controls1 = Length[control1],
    controls0 = Length[control0],
    control = Join[control0, control1],
    op = qo["Sort"]
},
    (*ConfirmAssert[! IntersectingQ[qo["Order"], control], "Target and control qudits shouldn't intersect"];*)
    controlledOperator[
        blockDiagonalMatrix[{
            identityMatrix[(2 ^ controls1 - 1) qo["MatrixNameDimensions"]],
            op["Matrix"],
            identityMatrix[(2 ^ controls0 - 1) 2 ^ controls1 qo["MatrixNameDimensions"]]
        }],
        controlledOrder[control, #] & /@ op["Order"],
        op, controls1, controls0,
        Subscript["C", op["Label"]][control1, control0],
        opts
    ]
]

(* a controlled gate whose target is in the computational basis, with no picture or parameters
   of its own, is built directly; any other keeps the general constructor *)
controlledOperator[matrix_, order_, op_, controls1_, controls0_, label_, opts : OptionsPattern[]] /;
    op["Output"]["ComputationalQ"] && op["Input"]["ComputationalQ"] && op["Picture"] === "Schrodinger" && op["ParameterSpec"] === {} :=
    computationalOperator[
        matrix, order,
        {Join[ConstantArray[2, controls1 + controls0], op["OutputDimensions"]], Join[ConstantArray[2, controls1 + controls0], op["InputDimensions"]]},
        label,
        opts
    ]

controlledOperator[matrix_, order_, op_, controls1_, controls0_, label_, opts___] := QuantumOperator[
    matrix, order,
    QuantumTensorProduct[
        QuantumBasis[QuditBasis[2, controls1], QuditBasis[2, controls1]],
        QuantumBasis[QuditBasis[2, controls0], QuditBasis[2, controls0]],
        op["Basis"]
    ],
    opts,
    "Label" -> label
]

QuantumOperator[(name : "C" | "Controlled" | "C0" | "Controlled0")[qo_ ? QuantumOperatorQ, args___], opts___] /; qo["MatrixQ"] := Enclose @ Block[{
    cop = ConfirmBy[QuantumOperator[name[qo["Bend"], args]], QuantumOperatorQ]["Sort"], control, target, targetDimensions
},
    control = cop["ControlOrder"];
    target = cop["TargetOrder"];
    ConfirmAssert[control =!= target =!= {}];
    targetDimensions = Take[cop["TargetDimensions"], Length[target] / 2];
    target = Thread[TakeDrop[target, Length[target] / 2]];
    QuantumOperator[
        QuantumCircuitOperator[{
            "Measure" -> control,
            MapThread["Uncurry"[#2] -> {First[#1]} -> #1 &, {target, targetDimensions}],
            cop,
            MapThread["Curry"[#2] -> #1 -> {First[#1]} &, {target, targetDimensions}],
            "Encode" -> control
        }],
        opts,
        "Label" -> ReplacePart[cop["Label"], {0, 2} -> qo["Label"]]
    ]["Undouble"] //
        QuantumOperator[#,
            QuantumBasis[
                "Output" -> QuantumTensorProduct @ ReplacePart[#["Output"]["Decompose"], Thread[(qo["OutputOrder"] /. #["OutputOrderQuditMapping"]) -> qo["Output"]["Decompose"]]],
                "Input" -> QuantumTensorProduct @ ReplacePart[#["Input"]["Decompose"], Thread[(qo["InputOrder"] /. #["InputOrderQuditMapping"]) -> qo["Input"]["Decompose"]]],
                #["Basis"]["Options"]
            ]
        ] &
]

QuantumOperator[(name : "C" | "Controlled")[], opts___] := QuantumOperator["CNOT", opts]

QuantumOperator[(name : "C0" | "Controlled0")[], opts___] := QuantumOperator["C0NOT", opts]

(* QuantumOperator[(name : "C" | "Controlled" | "C0" | "Controlled0")[qo_ ? QuantumOperatorQ, args___], opts___] /; qo["MatrixQ"] := Enclose @ Block[{
    weights, vectors, ops
},
    {weights, vectors} = qo["State"]["Eigensystem"];
    ops = MapThread[Confirm[QuantumOperator[name[QuantumOperator[QuantumState[Sqrt[#1] #2, qo["Basis"]], qo["Order"]], args], opts]] &, {weights, vectors}];
    QuantumOperator[
        QuantumState[Total[Through[ops["DensityMatrix"]]], First[ops]["Basis"]],
        First[ops]["Order"]
    ]
] *)


(* The matrix of each operator is a block, in the order given, and the operator acts on the direct sum of their whole spaces,
   which is one qudit on the first of their wires. One operator alone keeps its qudits. *)
QuantumOperator[("Multiplexer" | "BlockDiagonal")[qos__], opts___] := Block[{
    sorted = QuantumOperator[#]["Sort"] & /@ {qos},
    order, basis
},
    order = {Union @@ (#["OutputOrder"] & /@ sorted), Union @@ (#["InputOrder"] & /@ sorted)};
    basis = QuantumBasis[#["OutputDimensions"], #["InputDimensions"]] & /@ sorted;
    If[ Length[sorted] == 1,
        basis = First[basis],
        order = Take[#, UpTo[1]] & /@ order;
        basis = QuantumBasis[
            "Output" -> directSumQuditBases @@ (#["Output"] & /@ basis),
            "Input" -> directSumQuditBases @@ (#["Input"] & /@ basis)
        ]
    ];
    QuantumOperator[
        QuantumOperator[blockDiagonalMatrix[#["MatrixRepresentation"] & /@ sorted], order, basis],
        opts,
        "Label" -> CirclePlus @@ (#["Label"] & /@ sorted)
    ]["SetFullOrder"]
]

(* The dimensions of the wires that the blocks are written on. Blocks that act on the same qudits give a multiplexer: the
   first wires select the block and the last ones carry the qudits. Other blocks share the prime factors of the whole dimension. *)
multiplexerDimensions[_, dim_, 1] := {dim}

multiplexerDimensions[dims_, dim_, n_] := SelectFirst[
    {
        If[SameQ @@ dims, Splice @ {
            Prepend[First[dims], Length[dims]],
            Join[Catenate[ConstantArray @@@ FactorInteger[Length[dims]]], First[dims]]
        }, Nothing],
        Catenate[ConstantArray @@@ FactorInteger[dim]]
    },
    Length[#] == n &
]

QuantumOperator[("Multiplexer" | "BlockDiagonal")[qos__], Automatic, opts___] := QuantumOperator["Multiplexer"[qos], opts]

QuantumOperator[("Multiplexer" | "BlockDiagonal")[qos__], order : _ ? autoOrderQ, opts___] := Enclose @ Block[{
    ops = QuantumOperator /@ {qos},
    op, orders, dims
},
    op = ConfirmBy[QuantumOperator["Multiplexer"[Splice[ops]], opts], QuantumOperatorQ];
    orders = If[MatchQ[order, _ ? orderQ], {order, order}, MapThread[Replace[#1, Automatic -> #2] &, {order, op["Order"]}]];
    dims = MapThread[
        ConfirmMatch[
            multiplexerDimensions[Function[qo, qo[#1]] /@ ops, op[#2], Length[#3]],
            _List,
            StringTemplate["Blocks of total dimension `` can not be written on the wires ``"][op[#2], #3]
        ] &,
        {{"OutputDimensions", "InputDimensions"}, {"OutputDimension", "InputDimension"}, orders}
    ];
    QuantumOperator[op["MatrixRepresentation"], orders, QuantumBasis[First[dims], Last[dims], Sequence @@ op["Basis"]["Options"]]]
]

QuantumOperator[("Multiplexer" | "BlockDiagonal")[], opts___] := QuantumOperator["I", opts]


QuantumOperator["Fourier"[dimension : _Integer ? Positive : 2], order : (_ ? orderQ) : {1}, opts___] := QuantumOperator[
    QuantumOperator[
        kroneckerProduct @@ ConstantArray[FourierMatrix[dimension], Length[order]],
        dimension,
        Length[order]
    ],
    {order, order},
    opts,
    "Label" -> "QFT"
]

QuantumOperator["InverseFourier"[dimension : _Integer ? Positive : 2], order : (_ ? orderQ) : {1}, opts___] := QuantumOperator[
    QuantumOperator[
        kroneckerProduct @@ ConstantArray[ConjugateTranspose @ FourierMatrix[dimension], Length[order]],
        dimension,
        Length[order]
    ],
    {order, order},
    opts,
    "Label" -> SuperDagger["QFT"]
]


swapMatrix[dimension_] := SparseArray[# -> 1 & /@
    Thread[{
        Range[dimension ^ 2],
        Flatten @ Table[j + i - 1, {i, dimension}, {j, 1, dimension ^ 2, dimension}]
    }]
]

QuantumOperator["SWAP"[dimension : _Integer ? Positive : 2], opts___] :=
    QuantumOperator[QuantumOperator["Permutation"[{dimension, dimension}, Cycles[{{1, 2}}]], opts], "Label" -> "SWAP"]

QuantumOperator["RootSWAP"[dimension : _Integer ? Positive : 2], opts___] :=
    QuantumOperator[Sqrt[QuantumOperator["SWAP"[dimension], opts]], "Label" -> "RootSWAP"]


QuantumOperator["Braid"[method_ : "Bell"], opts___] := QuantumOperator[
    Switch[method, "Bell", QuditBasis["Bell"]["Matrix"], "SwapPhase" | _, ReplacePart[PermutationMatrix[{1, 3, 2, 4}], {4, 4} -> -1]],
    opts,
    "Label" -> "Braid"
]


QuantumOperator["SUM"[dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    QuantumOperator[
        SparseArray[{output_, input_} :>
            With[{
                i = IntegerDigits[input - 1, dimension, 2],
                o = IntegerDigits[output - 1, dimension, 2]
            },
                1 /; i[[1]] == o[[1]] && o[[2]] == Mod[Total[i], dimension]
            ],
            {dimension ^ 2, dimension ^ 2}
        ],
        dimension,
        2,
        "Label" -> "SUM"
    ],
    opts
]


QuantumOperator[("PauliX" | "X" | "Shift")[dimension : _Integer ? Positive : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[pauliMatrix[1, dimension], qudit, "X", opts]

QuantumOperator[("PauliX" | "X" | "Shift")[dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    QuantumOperator[pauliMatrix[1, dimension], dimension, "Label" -> "X"],
    opts
]

QuantumOperator[("PauliY" | "Y")[dimension : _Integer ? Positive : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[pauliMatrix[2, dimension], qudit, "Y", opts]

QuantumOperator[("PauliY" | "Y")[dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    QuantumOperator[pauliMatrix[2, dimension], dimension, "Label" -> "Y"],
    opts
]

QuantumOperator[("PauliZ" | "Z" | "ShiftPhase")[dimension : _Integer ? Positive : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[pauliMatrix[3, dimension], qudit, "Z", opts]

QuantumOperator[("PauliZ" | "Z" | "ShiftPhase")[dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    QuantumOperator[pauliMatrix[3, dimension], dimension, "Label" -> "Z"],
    opts
]

QuantumOperator["0"[], opts___] := QuantumOperator[- "Z", opts, "Label" -> "0"]

QuantumOperator["1"[], opts___] := QuantumOperator["Z", opts, "Label" -> "1"]

QuantumOperator["NOT"[dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[QuantumOperator["X"[dimension], "Label" -> "NOT"], opts]


QuantumOperator["RootNOT"[dimension : _Integer ? Positive : 2], opts___] := QuantumOperator[
    QuantumOperator[
        MatrixPower[
            SparseArray[({i_, j_} /; Mod[i - 1, dimension, 1] == j) -> 1, {dimension, dimension}],
            1 / 2
        ],
        dimension,
        "Label" -> Sqrt["NOT"]
    ],
    opts
]


hadamardMatrix[dim_] := hadamardMatrix[dim] = QuantumOperator["Fourier"[dim]]["Matrix"]

QuantumOperator[("Hadamard" | "H")[dim : _Integer ? Positive : 2], qudit : {_Integer ? Positive} : {1}, opts : OptionsPattern[]] :=
    singleQuditGate[hadamardMatrix[dim], qudit, "H", opts]

QuantumOperator[("Hadamard" | "H")[dim : _Integer ? NonNegative : 2], order : _ ? orderQ : {1}, opts___] :=
    QuantumOperator["Fourier"[dim] -> order,
        opts,
        "Label" -> If[Length[order] > 1, Superscript["H", CircleTimes[Length[order]]], "H"]
    ]


QuantumOperator["Toffoli", order : (_ ? orderQ) : {1, 2, 3}] :=
    QuantumOperator["Controlled"["NOT", Most[order]], {Last[order]}]


QuantumOperator[("CSWAP" | "Fredkin")[d : _Integer ? Positive : 2], opts___] := QuantumOperator["Controlled"["SWAP"[d] -> {2, 3}], opts]

QuantumOperator[("C0SWAP" | "Fredkin0")[d : _Integer ? Positive : 2], opts___] := QuantumOperator["Controlled0"["SWAP"[d] -> {2, 3}], opts]



QuantumOperator["RandomUnitary", order : {outputOrder_ ? orderQ, inputOrder_ ? orderQ}, opts___] := Enclose @
    QuantumOperator["RandomUnitary"[ConfirmBy[QuantumBasis[QuditBasis[2, Length[outputOrder]], QuditBasis[2, Length[inputOrder]]], QuantumBasisQ]], order, opts]


QuantumOperator["RandomUnitary", order : (_ ? orderQ) : {1}, opts___] := Enclose @
    QuantumOperator["RandomUnitary", {order, order}, opts]

QuantumOperator["RandomUnitary"[qb_ ? QuantumBasisQ], order : (_ ? autoOrderQ), opts___] :=
    QuantumOperator[
        Which[
            qb["InputDimension"] == 1,
            RandomVariate @ CircularUnitaryMatrixDistribution[qb["OutputDimension"]],
            IntegerQ[Sqrt[qb["Dimension"]]],
            RandomVariate @ CircularUnitaryMatrixDistribution[Sqrt[qb["Dimension"]]],
            True,
            QuantumState["RandomPure", qb["Dimensions"]]["Split", qb["OutputQudits"]]
        ],
        order, qb, opts, "Label" -> None
    ]

QuantumOperator["RandomUnitary"[args___], order : (_ ? autoOrderQ) : {1}, opts___] := Enclose @
    With[{basis = ConfirmBy[QuantumBasis[args], QuantumBasisQ]}, QuantumOperator["RandomUnitary"[basis], Join[order, Max[order] + Range[basis["Qudits"] - Length[order]]], opts]]


QuantumOperator["RandomHermitian", order : (_ ? orderQ) : {1}, opts___] := Enclose @
    QuantumOperator["RandomHermitian"[ConfirmBy[QuantumBasis[2, Length[order]], QuantumBasisQ]], order, opts]

QuantumOperator["RandomHermitian"[qb_ ? QuantumBasisQ], order : (_ ? orderQ) : {1}, opts___] :=
    Enclose @ With[{u = ConfirmBy[QuantumOperator["RandomUnitary"[qb], order, opts], #["InputDimensions"] == #["OutputDimensions"] &]}, u + SuperDagger[u]]

QuantumOperator["RandomHermitian"[args___], order : (_ ? orderQ) : {1}, opts___] := Enclose @
    With[{basis = ConfirmBy[QuantumBasis[args], QuantumBasisQ]}, QuantumOperator["RandomHermitian"[basis], Join[order, Max[order] + Range[basis["Qudits"] - Length[order]]], opts]]


QuantumOperator["Permutation"[], order_ ? orderQ, opts___] := QuantumOperator["Permutation"[ConstantArray[2, Length[order]]], Sort[order] -> order, opts]

QuantumOperator["Permutation"[], {out_ ? orderQ, in_ ? orderQ} | (in_ ? orderQ -> out_ ? orderQ), opts___] /; Length[out] == Length[in] :=
    QuantumOperator["Permutation"[ConstantArray[2, Length[out]]], {out, in}, opts]

QuantumOperator["Permutation"[perm_Cycles : Cycles[{}]], opts___] := QuantumOperator["Permutation"[2, perm], opts]

QuantumOperator["Permutation"[dim : _Integer ? Positive, perm_Cycles : Cycles[{}]], opts___] := QuantumOperator["Permutation"[Table[dim, Max[PermutationMax[perm], 1]], perm], opts]

QuantumOperator["Permutation"[dims : {_Integer ? Positive..}, perm_Cycles : Cycles[{}]], opts___] :=
    Enclose @ QuantumOperator[
        QuantumState[
            ArrayVector @ TensorTranspose[ArrayReshape[identityMatrix[Times @@ dims], Join[dims, dims]], perm],
            QuantumBasis[QuditBasis[ConfirmBy[Permute[dims, perm], ListQ]], QuditBasis[dims], "Label" -> "\[Pi]" @@ PermutationList[perm, Length[dims]]]
        ],
        opts
    ]

QuantumOperator["Permutation"[dims : {_Integer ? Positive..} | Automatic : Automatic, perm_List], opts___] :=
    QuantumOperator["Permutation"[Replace[dims, Automatic :> ConstantArray[2, Length[perm]]], PermutationCycles[perm]], opts]


QuantumOperator[(name : "Curry" | "Uncurry")[args__ : 2], opts___] := With[{basis = QuditBasis[args]}, QuantumOperator[name[{basis, basis}], opts]]

QuantumOperator[(name : "Curry" | "Uncurry")[args_List], opts___] := With[{bases = QuditBasis /@ args},
    QuantumOperator[
        QuantumState[
            ArrayVector @ identityMatrix[Times @@ Through[bases["Dimension"]]],
            If[ name === "Curry",
                QuantumBasis[QuditBasis[Tuples[Through[bases["Names"]]]], QuantumTensorProduct[bases]],
                QuantumBasis[QuantumTensorProduct[bases], QuditBasis[Tuples[Through[bases["Names"]]]]]
            ]
        ],
        opts,
        "Label" -> name
    ]
]


QuantumOperator[(name : "XSpider" | "YSpider" | "ZSpider")[phase_ : 0],
    order : {outputOrder : _ ? orderQ, inputOrder : _ ? orderQ} | (inputOrder : _ ? orderQ -> outputOrder : _ ? orderQ), opts___] := QuantumOperator["Spider"[QuantumBasis[
            QuditBasis[StringTake[name, 1], Length[outputOrder]],
            QuditBasis[StringTake[name, 1], Length[inputOrder]]
        ],
        phase
    ],
    order,
    opts,
    "Label" -> name[phase]
]


QuantumOperator[(name : "Spider" | "SimpleSpider")[], opts___] := QuantumOperator[name[QuantumBasis[QuditBasis[2], QuditBasis[2]]], opts]

QuantumOperator[(name : "Spider" | "SimpleSpider")[args : Except[_ ? QuantumBasisQ], phase_ : 0], opts___] := Enclose @ QuantumOperator[name[Confirm @ QuantumBasis[args], phase], opts]

QuantumOperator["Spider"[basis_ ? QuantumBasisQ, phase_ : 0], opts___] := Enclose @ Block[{
    phases, dims = Catenate[Table @@@ Catenate[FactorInteger[#] & /@ basis["Dimensions"]]], dim
},
    dim = Max[dims, 1];
    phases = Prepend[0] @ PadRight[Flatten[{phase}], dim - 1];
    QuantumOperator[
        Confirm @ QuantumState[
            If[ dim <= 1,
                {Exp[I First[phases, 0]]},
                ArrayVector @ SparseArray[Thread[Transpose[PadRight[Range[#], dim, #] & /@ dims] -> Exp[I phases]], dims]
            ],
            basis
        ],
        opts,
        "Label" -> "Spider"[phase]
    ]
]


QuantumOperator["SimpleSpider"[basis_ ? QuantumBasisQ, phase_ : 0], opts___] := Enclose @ Block[{
    phases, dims = basis["Dimensions"], dim
},
    dim = Max[dims, 1];
    phases = Prepend[0] @ PadRight[Flatten[{phase}], dim - 1];
    QuantumOperator[
        Confirm @ QuantumState[
            If[ dim <= 1,
                {Exp[I First[phases, 0]]},
                ArrayVector @ SparseArray[Thread[Transpose[PadRight[Range[#], dim, #] & /@ dims] -> Exp[I phases]], dims]
            ],
            basis
        ],
        opts,
        "Label" -> "Spider"[phase]
    ]
]

QuantumOperator["WSpider"[n_Integer : 2, dim_Integer : 2], opts___] := QuantumOperator[
    QuantumState[
        If[ dim <= 1,
            {1},
            ArrayVector @ SparseArray[Thread[
                Prepend[ConstantArray[1, n + 1]] @
                    Catenate @ Table[Prepend[i] @ ReplacePart[ConstantArray[1, n], j -> i], {i, 2, dim}, {j, n}] -> 1],
                Table[dim, n + 1]
            ]
        ],
        QuantumBasis[{dim}, Table[dim, n]]
    ],
    opts,
    "Label" -> "WSpider"
]

$Spider = "XSpider" | "YSpider" | "ZSpider" | "Spider" | "WSpider"

QuantumOperator[(name : $Spider)[args___], order : _ ? orderQ, opts___] :=
    QuantumOperator[name[args], {order, order}, opts]

QuantumOperator[(name : $Spider)[args___], opts : PatternSequence[] | PatternSequence[Except[_ ? autoOrderQ], ___]] /; ! MatchQ[name[args], "Spider"[_ ? QuantumBasisQ, ___] | "SimpleSpider"[_ ? QuantumBasisQ, ___]] :=
    QuantumOperator[name[args], {{1}, {1}}, opts]


QuantumOperator[(name : "Measure" | "Encode" | "Marginal" | "Discard" | "Trace")[args___], order : _ ? orderQ, opts___] /; Length[order] > 1 := QuantumTensorProduct[QuantumOperator[name[args], {#}, opts] & /@ order]

QuantumOperator["Measure"[args__ : 2], opts___] := With[{decohere = QuantumOperator["Decohere"[args], {1, 2} -> {1}]}, QuantumOperator[decohere @ QuantumOperator["Uncurry"[decohere["OutputDimension"]], {1} -> {1, 2}], opts, "Label" -> "Measure"]]

QuantumOperator["Encode"[args__ : 2], opts___] := With[{copy = QuantumOperator["Copy"[args], {1} -> {1, 2}]}, QuantumOperator[QuantumOperator["Curry"[copy["InputDimension"]], {1, 2} -> {1}] @ copy, opts, "Label" -> "Encode"]]

QuantumOperator["Copy"[args__ : 2], opts___] := With[{basis = QuditBasis[args]}, QuantumOperator[QuantumOperator["SimpleSpider"[QuantumBasis[QuantumTensorProduct[basis, basis["Conjugate"]], basis]], {1} -> {1, 2}], opts, "Label" -> "Copy"]]

QuantumOperator["Decohere"[args__ : 2], opts___] := With[{basis = QuditBasis[args]}, QuantumOperator[QuantumOperator["SimpleSpider"[QuantumBasis[basis, QuantumTensorProduct[basis, basis["Conjugate"]]]], {1, 2} -> {1}], opts, "Label" -> "Decohere"]]

QuantumOperator["Marginal"[args__ : 4], opts___] := With[{basis = QuditBasis[args]}, QuantumOperator[Sqrt[basis["Dimension"]] QuantumState["UniformSuperposition", basis]["Dagger"], opts, "Label" -> "Marginal"]]

QuantumOperator["Discard"[args__ : 4], opts___] := QuantumOperator[QuantumOperator["Spider"[QuantumBasis[QuditBasis[1], QuditBasis[args]]], {1} -> {}], opts, "Label" -> "Discard" ]

(* the matrix that a density matrix stores for the trace is the identity in every basis *)
QuantumOperator["Trace"[args__ : 2], opts___] := With[{basis = QuditBasis[args]}, With[{trace = QuantumOperator["Cap"[basis]]["Unbend"]},
    QuantumOperator[
        QuantumOperator[QuantumState[IdentityMatrix[basis["Dimension"], SparseArray], trace["Basis"]], trace["Order"]],
        opts, "Label" -> "Trace"
    ]
]]

(* A reset of n wires to a one-qudit state resets each of them to that state. *)
QuantumOperator["Reset"[args___ : "0"], order_ ? orderQ, opts___] /; Length[order] > 1 && QuantumState[args]["Qudits"] == 1 :=
    QuantumOperator["Reset"[QuantumTensorProduct[ConstantArray[QuantumState[args], Length[order]]]], order, opts]

(* A reset to an n-qudit state (n > 1) needs n output and n input wires, in any of the order forms. *)
resetWireLists[order_] := Replace[order, {(in_ -> out_) :> {out, in}, {out_ ? orderQ, in_ ? orderQ} :> {out, in}, wires_ :> {wires}}]

QuantumOperator["Reset"[args___ : "0"], order : (_ ? orderQ | {_ ? orderQ, _ ? orderQ} | (_ ? orderQ -> _ ? orderQ)), ___] /;
    With[{n = QuantumState[args]["Qudits"]}, n > 1 && AnyTrue[resetWireLists[order], Length[#] != n &]] :=
    With[{n = QuantumState[args]["Qudits"]},
        Message[QuantumOperator::resetwires, n, order];
        Failure["InvalidArguments", <|"MessageTemplate" :> QuantumOperator::resetwires, "MessageParameters" -> {n, order}|>]
    ]

(* rho -> Tr[rho] state: the trace runs over each qudit of the state separately, so the operator
   has as many input qudits as output qudits. The label stays "Reset"[...] even for an unlabeled
   state, so the operator is still recognized as a reset. *)
QuantumOperator["Reset"[args___ : "0"], opts___] := With[{state = QuantumState[args]},
    QuantumOperator[
        QuantumOperator[state] @ QuantumTensorProduct[MapIndexed[QuantumOperator[QuantumOperator["Trace"[#1]], {{}, #2}] &, state["Dimensions"]]],
        opts,
        "Label" -> "Reset"[state["Label"]]
    ]
]

QuantumOperator["Measurement"[args__ : "I"], opts___] := QuantumOperator[QuantumMeasurementOperator[args]["DiscardExtraQudits"], opts]

QuantumOperator["Channel"[args__ : "BitFlip"], opts___] := QuantumOperator[QuantumChannel[args]["DiscardExtraQudits"], opts]

QuantumOperator["Cup"[args__ : 2], order : _ ? orderQ : {1, 2}, opts___] /; Length[order] == 2 := With[{basis = QuditBasis[args]},
    QuantumOperator["SimpleSpider"[QuantumBasis[QuantumTensorProduct[basis, basis["Conjugate"]], QuditBasis[]]], {order, {}}, opts, "Label" -> "Cup"]
]

QuantumOperator["Cap"[args__ : 2], order : _ ? orderQ : {1, 2}, opts___] /; Length[order] == 2 := With[{basis = QuditBasis[args]},
    QuantumOperator["SimpleSpider"[QuantumBasis[QuditBasis[], QuantumTensorProduct[basis, basis["Conjugate"]]]], {{}, order}, opts, "Label" -> "Cap"]
]


QuantumOperator["Deutsch"[theta_ : Pi], order : _ ? orderQ : {1, 2, 3}] := With[{
    controlOrder = PadRight[Most[order], 2, Range[2] + Max[order]],
    targetOrder = {Last[order]}
},
    QuantumOperator["Controlled"[QuantumOperator[I QuantumOperator["XRotation"[theta], targetOrder], "Label" -> "D"[theta]],
        controlOrder
    ]]
]


QuantumOperator["Switch"[a_ ? QuantumOperatorQ, b_ ? QuantumOperatorQ], order : _ ? orderQ : {1, 2}, opts___] /;
    a["InputDimension"] == a["OutputDimension"] == b["InputDimension"] == b["OutputDimension"] && Length[order] == 2 := With[{q = Max[order] + 1, d = a["InputDimension"]},
QuantumPartialTrace[
	QuantumOperator[
        QuantumOperator["C0SWAP"[d], Append[order, q]] @
        QuantumOperator[b, order[[{2}]], order[[{2}]]] @
        QuantumOperator[a, {q}, {q}] @
        QuantumOperator["CSWAP"[d], Append[order, q]],
        opts,
        "Label" -> "\[ScriptCapitalS]"[a["Label"], b["Label"]]
    ],
	{q}
]]

QuantumOperator["Switch"[], order : _ ? orderQ : {1, 2}, opts___] :=
    QuantumOperator["Switch"[QuantumOperator["RandomUnitary", "Label" -> "A"], QuantumOperator["RandomUnitary", "Label" -> "B"]], order, opts]


QuantumOperator["HeisenbergWeyl"[p : (_Integer ? Positive) : 2, i_Integer : 0, a_ : \[FormalA]], order : _ ? orderQ : {1}, opts___] := QuantumOperator[
    QuantumOperator[
        With[{d = p ^ Length[order]},
            Total @ Table[Exp[I 2 Pi a l / d] KroneckerProduct[UnitVector[d, Mod[i + l, d] + 1], UnitVector[d, l + 1]] , {l, 0, d - 1}]
        ],
        p,
        Length[order]
    ],
    {order, order},
    opts,
    "Label" -> "HeisenbergWeyl"
]

wignerD[j_, {a_, b_, c_}] := Table[WignerD[{j, m1, m2}, a, b, c], {m1, -j, j}, {m2, -j, j}]

wignerD[j_, b_] := Table[WignerD[{j, m1, m2}, b], {m1, -j, j}, {m2, -j, j}]

jUp[j_] := Table[Sqrt[(j - m1) (j + m1 + 1)] KroneckerDelta[m1 + 1, m2], {m2, -j, j}, {m1, -j, j}]

jDown[j_] := Table[Sqrt[(j + m1) (j - m1 + 1)] KroneckerDelta[m1 - 1, m2], {m2, -j, j}, {m1, -j, j}]

jQ[j_] := j >= 0 && IntegerQ[2 j]

QuantumOperator["WignerD"[j : _ ? jQ : 1 / 2, {a_, b_, c_}], opts___] := QuantumOperator[QuantumOperator[wignerD[j, {a, b, c}], 2 j + 1], opts, "Label" -> "WignerD"[a, b, c]]

QuantumOperator["WignerD"[j : _ ? jQ : 1 / 2, b_ : 0], opts___] := QuantumOperator[QuantumOperator[wignerD[j, b], 2 j + 1], opts, "Label" -> "WignerD"[b]]

(* Each Cartesian component is stored in its own eigenbasis ("JX"[j] etc., elements
   ordered by ascending m), where its matrix is the diagonal of eigenvalues; the
   computational-basis matrices come from the basis change ("MatrixRepresentation"). *)
jMatrix[j_] := DiagonalMatrix[Range[- j, j], TargetStructure -> "Sparse"]

QuantumOperator[("JX" | "AngularMomentumX")[j : _ ? jQ : 1 / 2], opts___] := QuantumOperator[QuantumOperator[jMatrix[j], "JX"[j]], opts, "Label" -> "JX"]

QuantumOperator[("JY" | "AngularMomentumY")[j : _ ? jQ : 1 / 2], opts___] := QuantumOperator[QuantumOperator[jMatrix[j], "JY"[j]], opts, "Label" -> "JY"]

QuantumOperator[("JZ" | "AngularMomentumZ")[j : _ ? jQ : 1 / 2], opts___] := QuantumOperator[QuantumOperator[jMatrix[j], "JZ"[j]], opts, "Label" -> "JZ"]

QuantumOperator[(name : "JX+" | "JY+" | "JZ+" | "JI+" | "J+")[j : _ ? jQ : 1 / 2], opts___] := QuantumOperator[QuantumOperator[jUp[j], StringDrop[name, -1][j]], opts, "Label" -> name]

QuantumOperator[(name : "JX-" | "JY-" | "JZ-" | "JI-" | "J-")[j : _ ? jQ : 1 / 2], opts___] := QuantumOperator[QuantumOperator[jDown[j], StringDrop[name, -1][j]], opts, "Label" -> name]

QuantumOperator[("Up" | "+" | "I+")[args___], opts___] := With[{qb = QuantumBasis[args]}, QuantumOperator[QuantumOperator[DiagonalMatrix[Sqrt @ Range[qb["Dimension"] - 1], 1], qb], opts, "Label" -> "+"]]

QuantumOperator[("Down" | "-" | "I-")[args___], opts___] := QuantumOperator[QuantumOperator["+"[args]]["Dagger"], opts, "Label" -> "-"]


QuantumOperator["Double"[args___], opts___] := QuantumOperator[args, opts]["Double"]

QuantumOperator["Left"[a_], opts___] := Enclose @ Block[{A = QuantumOperator[a], B, d},
    d = A["Dimension"];
    ConfirmAssert[IntegerQ[Sqrt[d]]];
    B = QuantumOperator[A, {1}, d];
    QuantumOperator[QuantumState[ArrayReshape[Transpose[QuantumTensorProduct[B, QuantumOperator["I"[Sqrt[d]]]]["Tensor"], 2 <-> 3], {d, d}], A["Basis"]], opts, "Label" -> "Left"[A["Label"]]]
]

QuantumOperator["Right"[a_], opts___] := Enclose @ Block[{A = QuantumOperator[a], B, d},
    d = A["Dimension"];
    ConfirmAssert[IntegerQ[Sqrt[d]]];
    B = QuantumOperator[A, {1}, d];
    QuantumOperator[QuantumState[ArrayReshape[Transpose[QuantumTensorProduct[QuantumOperator["I"[Sqrt[d]]], Transpose[B]]["Tensor"], 2 <-> 3], {d, d}], A["Basis"]], opts, "Label" -> "Right"[A["Label"]]]
]


HamiltonianMixedOperator[h_QuantumOperator] := Block[{d = h["Dimension"], H},
    H = QuantumOperator[h, {1}, QuditBasis[Sqrt[d]]];
    QuantumOperator[QuantumState[ArrayReshape[Transpose[(H - QuantumOperator[Transpose[H], {2}])["Tensor"], 2 <-> 3], {d, d}], h["Dimension"]], h["Order"], h["Basis"]]
]

LindbladMixedOperator[l_QuantumOperator, ldg : _QuantumOperator | None : None] := Block[{d = l["Dimension"], L, Ldg, LL},
    L = QuantumOperator[l, {1}, QuditBasis[Sqrt[d]]];
    Ldg = If[ldg === None, L, QuantumOperator[ldg, {1}, QuditBasis[Sqrt[d]]]];
    LL = Ldg["Dagger"] @ L;
    QuantumOperator[
        QuantumState[
            ArrayReshape[Transpose[(L @ QuantumOperator[Ldg["Conjugate"], {2}] - (LL + QuantumOperator[Transpose[LL], {2}]) / 2)["Tensor"], 2 <-> 3], {d, d}],
            l["Dimension"]
        ],
        l["Order"],
        l["Basis"]
    ]
]

(* A jump operator is anything QuantumOperator builds a square operator on at least one qudit
   from: an operator, a name such as "Z" or "J-", or a matrix. A single one may be given
   without a list, and a matrix on its own is one jump operator, not a list of rows. *)
jumpOperatorList[ls_ ? MatrixQ] := {ls}
jumpOperatorList[ls_] := ToList[ls]

jumpOperator[l_] := With[{op = QuantumOperator[l]},
    If[ QuantumOperatorQ[op] && op["InputDimensions"] =!= {} && op["OutputDimensions"] === op["InputDimensions"],
        op,
        Message[QuantumOperator::jump, l];
        Failure["InvalidJumpOperator", <|"MessageTemplate" :> QuantumOperator::jump, "MessageParameters" -> {l}|>]
    ]
]

QuantumOperator["Liouvillian"[H_, Ls : _ : {}, Gammas : _ : {}], opts___] := Enclose @ Block[{ls, gammas = ToList[Gammas], h = If[H === None, None, QuantumOperator[H]], basis, parameterSpec},
    ls = Confirm[jumpOperator[#]] & /@ jumpOperatorList[Ls];
    If[ ! jumpRatesQ[ls, gammas],
        Message[QuantumOperator::rates, gammas, Length[ls]];
        Confirm[Failure["InvalidRates", <|"MessageTemplate" :> QuantumOperator::rates, "MessageParameters" -> {gammas, Length[ls]}|>]]
    ];
    (* a jump operator on some of the qudits acts as the identity on the rest *)
    {h, ls} = padJumpOperators[h, ls];
    If[ ! SameQ @@ Join[If[h === None, {}, {h["OutputDimension"], h["InputDimension"]}], Through[ls["OutputDimension"]], Through[ls["InputDimension"]]],
        Message[QuantumOperator::jumpdims, If[h === None, None, h["Dimensions"]], Through[ls["Dimensions"]]];
        Confirm[Failure["InvalidJumpDimensions", <|"MessageTemplate" :> QuantumOperator::jumpdims, "MessageParameters" -> {If[h === None, None, h["Dimensions"]], Through[ls["Dimensions"]]}|>]]
    ];
    parameterSpec = MergeParameterSpecs @@ DeleteCases[Prepend[ls, h], None];
    (* represent everything in one common basis (the Hamiltonian's output basis, or the computational
       basis when there is no Hamiltonian), so a named operator carrying its own basis (e.g. "J-")
       enters with its operator meaning rather than its raw matrix; QuantumEvolve's direct path
       changes basis the same way *)
    basis = If[h === None, If[ls === {}, None, QuantumBasis[First[ls]["OutputDimensions"]]], h["OutputBasis"]];
    If[ basis =!= None,
        If[h =!= None, h = QuantumOperator[h, basis]];
        ls = QuantumOperator[#, basis] & /@ ls
    ];
    QuantumOperator[
        If[H === None, 0, HamiltonianMixedOperator[h] / I] +
            Which[
                VectorQ[gammas],
                    PadRight[gammas, Length[ls], 1] . (LindbladMixedOperator /@ ls),
                MatrixQ[gammas],
                    (* the If only skips terms with a provably zero rate; symbolic rates fall through to the general term.
                       With all of them skipped the sum is the zero operator on the space of the jump operators *)
                    0 LindbladMixedOperator[First[ls]] + Total[MapThread[If[TrueQ[#1 == 0], 0, #1 * LindbladMixedOperator @@ #2] &, {PadRight[gammas, {Length[ls], Length[ls]}, 1], Outer[List, ls, ls, 1]}, 2], 2],
                True, Confirm[Failure["InvalidGammas", <|"MessageTemplate" -> "Gammas must be a vector or matrix."|>]]
            ],
        opts, "ParameterSpec" -> parameterSpec, "Label" -> "Liouvillian"
    ]
]

QuantumOperator["Liouvillian"[H_, ls_ -> gammas_], opts___] := Enclose @ QuantumOperator["Liouvillian"[H, ls, gammas], opts]

QuantumOperator["Hamiltonian"[args___], opts___] := Enclose @ QuantumOperator[I ConfirmBy[QuantumOperator["Liouvillian"[args]], QuantumOperatorQ], opts, "Label" -> "Hamiltonian"]


QuantumOperator[chain_String /; StringLength[chain] > 1, opts___] := With[{chars = Characters[chain]},
    QuantumOperator[QuantumTensorProduct[MapIndexed[QuantumOperator, chars]], opts] /;
        ContainsOnly[chars, {"I", "X", "Y", "Z", "H", "S", "T", "V", "P"}]
]

$upperCasesOperatorNames := AssociationThread[ToUpperCase @ $QuantumOperatorNames, $QuantumOperatorNames]

(* Case-insensitive alias: a spelling that carries a lowercase letter, is not
   itself a registered name, but whose uppercasing matches one, dispatches to the
   registered spelling. The MemberQ guard keeps mixed-case registered names (e.g.
   "Fourier") on their own rules instead of looping back through this one. *)
QuantumOperator[name_String, opts___] /; ToUpperCase[name] =!= name && ! MemberQ[$QuantumOperatorNames, name] && KeyExistsQ[$upperCasesOperatorNames, ToUpperCase[name]] :=
    QuantumOperator[$upperCasesOperatorNames[ToUpperCase[name]], opts]

QuantumOperator[name_String[params___], opts___] /; ToUpperCase[name] =!= name && ! MemberQ[$QuantumOperatorNames, name] && KeyExistsQ[$upperCasesOperatorNames, ToUpperCase[name]] :=
    QuantumOperator[$upperCasesOperatorNames[ToUpperCase[name]][params], opts]

QuantumOperator[name_String, opts___] /; MemberQ[$QuantumOperatorNames, name] :=
    QuantumOperator[name[], opts]

QuantumOperator[rule : _Rule, opts___] := QuantumOperator[FromOperatorShorthand[Unevaluated[rule]], opts]

(* A NumericFunction expression is convertible only while some argument is an operator
   shorthand (FromOperatorShorthand lifts one such argument per pass). With none left,
   FromOperatorShorthand's catch-all would hand the expression straight back to this
   constructor, so it fails loudly here instead of recursing. *)
QuantumOperator[expr : (f_Symbol ? numericFunctionQ)[___], opts___] /;
    MatchQ[Unevaluated[expr], _[___, $ShorthandOperatorPattern, ___]] :=
    QuantumOperator[FromOperatorShorthand[Unevaluated[expr]], opts]

(* A fully numeric compound (Pi/2, Sqrt[2], 1 + Pi, E^2) is a scalar, and builds the
   same scalar-eigenvalue diagonal operator an atomic scalar does. *)
QuantumOperator[expr : (f_Symbol ? numericFunctionQ)[___], opts___] /; NumericQ[Unevaluated[expr]] :=
    QuantumOperator["Diagonal"[expr], opts]

(* Operators inside the reported expression show as their labels; splatting the
   full internal state into the message buries the shape of the bad input. *)
QuantumOperator[expr : (f_Symbol ? numericFunctionQ)[___], ___] := With[{
    shown = HoldForm[Evaluate[expr /. qo_QuantumOperator :> qo["Label"]]]
},
    Message[QuantumOperator::invalidArgs, shown];
    Failure["InvalidArguments", <|"MessageTemplate" :> QuantumOperator::invalidArgs, "MessageParameters" :> {shown}|>]
]

QuantumOperator[ops : {Except[_QuantumOperator], ___}, opts___] /; AllTrue[ops, MatchQ[_Rule | _Integer | (name_String | name_String[___] /; MemberQ[$QuantumOperatorNames, name]) | _QuantumOperator]] :=
    Enclose @ QuantumOperator[
        QuantumCircuitOperator[Flatten[ConfirmBy[FromOperatorShorthand[#], QuantumOperatorQ] & /@ ops]]["QuantumOperator", Method -> "Schrodinger"],
        opts
    ]

QuantumOperator[SuperDagger[arg_], opts___] := QuantumOperator[arg, opts]["Dagger"]

QuantumOperator[name_String[args___], ___] /; ! MemberQ[$QuantumOperatorNames, name] := (
    Message[QuantumOperator::invalidName, Defer[name[args]]];
    Failure["InvalidName", <|"MessageTemplate" :> QuantumOperator::invalidName, "MessageParameters" :> {Defer[name[args]]}|>]
)

QuantumOperator[name_String, ___] /; ! MemberQ[$QuantumOperatorNames, name] := (
    Message[QuantumOperator::invalidName, name];
    Failure["InvalidName", <|"MessageTemplate" :> QuantumOperator::invalidName, "MessageParameters" :> {name}|>]
)

(* Last-resort fallback for known names with unmatched call shape; see the
   matching block in NamedCircuits.m for rationale. *)
QuantumOperator[name_String[args___], ___] /; MemberQ[$QuantumOperatorNames, name] := (
    Message[QuantumOperator::invalidArgs, Defer[name[args]]];
    Failure["InvalidArguments", <|"MessageTemplate" :> QuantumOperator::invalidArgs, "MessageParameters" :> {Defer[name[args]]}|>]
)


