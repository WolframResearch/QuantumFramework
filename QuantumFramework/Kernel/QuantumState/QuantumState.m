Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageExport["QuantumState"]

PackageScope["quantumStateQ"]
PackageScope["QuantumStateQ"]
PackageScope["addQuantumStates"]
PackageScope["doubledReducedMatrix"]
PackageScope["productState"]


QuantumState::invalidName = "`1` is not a recognized QuantumState constructor"
QuantumState::invalidArgs = "QuantumState constructor `1` did not match any rule"
QuantumState::padded = "state of length `1` is zero-padded to dimension `2` (`3` qudits); use a length that is a power of the qudit dimension, or \"Register\"[n] for an n-qudit register"


(* Validity is a shape contract, not a container contract: the amplitudes may
   be held in any array container whose leading dimension matches the basis. *)

quantumStateQ[QuantumState[state_ ? stateQ, qb_QuantumBasis /; QuantumBasisQ[Unevaluated[qb]]]] := First[ArrayDimensions[state]] === qb["Dimension"]

quantumStateQ[___] := False


QuantumStateQ[qs_QuantumState] := System`Private`HoldValidQ[qs] || quantumStateQ[Unevaluated[qs]]

QuantumStateQ[___] := False


qs_QuantumState /; System`Private`HoldNotValidQ[qs] && quantumStateQ[Unevaluated[qs]] := System`Private`HoldSetValid[qs]


(* basis argument input *)

QuantumState[state_ ? stateQ] := QuantumState[state, QuantumBasis[primeFactors[First @ ArrayDimensions[state]]]]

QuantumState[state_ ? stateQ, basisArgs__] /; ! QuantumBasisQ[basisArgs] := Enclose @ Block[{
    basis, multiplicity, dim = First @ ArrayDimensions[state]
},
    basis = ConfirmBy[QuantumBasis[basisArgs], QuantumBasisQ];
    multiplicity = basisMultiplicity[dim, basis["Dimension"]];
    basis = ConfirmBy[QuantumBasis[basis, multiplicity], QuantumBasisQ];
    (* a multi-qudit pad means the qudit count was inferred by rounding up,
       not given exactly; the single-qudit amplitude-prefix pad stays silent *)
    If[ multiplicity > 1 && dim =!= basis["Dimension"],
        Message[QuantumState::padded, dim, basis["Dimension"], basis["Qudits"]]
    ];
    QuantumState[
        If[dim === basis["Dimension"], state, padState[state, basis["Dimension"]]],
        basis
    ]
]


(* association input *)

QuantumState[state_ ? AssociationQ, basisArgs___] /; VectorQ[Values[state]] := Enclose @ Module[{
    basis = ConfirmBy[QuantumBasis[basisArgs], QuantumBasisQ], multiplicity},
    multiplicity = basisMultiplicity[Length[state], basis["Dimension"]];
    basis = ConfirmBy[QuantumBasis[basis, multiplicity], QuantumBasisQ];
    ConfirmAssert[ContainsOnly[QuditName /@ Keys[state], basis["ElementNames"]], "Association keys and basis names don't match"];
    QuantumState[
        Values @ KeyMap[QuditName, state][[Key /@ basis["ElementNames"]]] /. _Missing -> 0,
        basis
    ]
]


(* eigenvalues input *)

QuantumState["Eigenvalues" -> eigenvalues_ ? VectorQ, basisArgs___] := With[{
    basis = QuantumBasis[basisArgs]
},
    QuantumState[
        Total @ MapThread[#1 #2 &, {eigenvalues, basis["Projectors"]}],
        basis
    ] /; Length[eigenvalues] == basis["Dimension"]
]

(* conversion *)

QuantumState[obj : _QuantumOperator | _QuantumMeasurementOperator | _QuantumMeasurement | _QuantumChannel | _QuantumCircuitOperator, opts___] :=
    QuantumState[obj["State"], opts]


(* active basis transform *)

QuantumState[qb_QuditBasis, opts___] := QuantumState[QuantumBasis[qb], opts]

QuantumState[qb_ ? QuantumBasisQ, opts___] := Enclose @ If[
    qb["Picture"] === "PhaseSpace",

    With[{dims = Sqrt[qb["Dimensions"]], n = qb["Qudits"]},
        ConfirmAssert[AllTrue[dims, IntegerQ]];
        QuantumState[
            ArrayReshape[
                Transpose[
                    ArrayReshape[Inverse[qb["Matrix"]], Join[#, #] & @ Catenate[{#, #} & /@ dims]],
                    If[ n > 1,
                        PermutationProduct[
                            Cycles[NestList[# + 2 &, {2, 2 n + 1 }, n - 1]],
                            Cycles[NestList[# + 4 &, {2, 3}, n - 1]]
                        ],
                        Cycles[{{2, 3}}]
                    ]
                ],
                {#, #} & @ qb["Dimension"]
            ],
            QuantumBasis[dims, dims, opts, qb["Options"]]
        ]
    ],

    QuantumState[Flatten[Inverse[qb["Matrix"]]], QuantumBasis[qb["QuditBasis"], qb["Dimensions"], opts, qb["Options"]]]
]


(* number *)

QuantumState[x : Except[_ ? QuantumStateQ | _ ? stateQ], basisArgs___] := QuantumState[{x}, QuantumBasis[basisArgs]]


(* expand basis *)

QuantumState[state : Except[_ ? QuantumStateQ], args : Except[_ ? QuantumBasisQ]] :=
    Enclose @ QuantumState[state, ConfirmBy[QuantumBasis[args], QuantumBasisQ]]

QuantumState[state_ ? stateQ, basis_ ? QuantumBasisQ] := QuantumState[
    state,
    QuantumTensorProduct[basis, QuantumBasis[Max[2, First @ ArrayDimensions[state] - basis["Dimension"]]]]
] /; First[ArrayDimensions[state]] > basis["Dimension"] > 0


(* pad state *)

(* Zero-padding to the basis dimension is defined only where the zeros can be
   written: a lazy or symbolic container has no elements to pad, so an
   under-dimensioned one is left for validity to reject rather than being
   grown into something whose amplitudes do not exist. *)

padState[state_ ? ArrayExplicitQ, dim_Integer] := PadRight[state, Table[dim, ArrayRank[state]]]

QuantumState[state_ ? stateQ, basis_ ? QuantumBasisQ] := QuantumState[
    padState[state, basis["Dimension"]],
    basis
] /; ArrayExplicitQ[state] && First[ArrayDimensions[state]] < basis["Dimension"]


(* Mutation *)

(* A list of amplitudes is normalized to a SparseArray on intake; any other
   container is stored as it arrived. *)

QuantumState[state_List ? stateQ, basis_ ? QuantumBasisQ] /; state =!= {} :=
    Enclose @ QuantumState[ConfirmBy[SparseArray[state, Length[state]], SparseArrayQ], basis]

QuantumState[qs_ ? QuantumStateQ, args : Except[_ ? QuantumBasisQ, Except[Alternatives @@ $QuantumBasisPictures, _ ? nameQ | _Integer]]] :=
    Enclose @ QuantumState[qs, ConfirmBy[QuantumBasis[args], QuantumBasisQ]]

QuantumState[qs_ ? QuantumStateQ, args : PatternSequence[Except[_ ? QuantumBasisQ | _ ? QuantumStateQ], ___]] :=
    Enclose @ QuantumState[qs, ConfirmBy[QuantumBasis[qs["Basis"], args], QuantumBasisQ]]


(* change of basis *)

(* row-side transform of a doubled (density-matrix) state: the flattened (output, input)
   index transforms as Out (x) (In^-1)^T, the vec image of Out . S . In^-1, so a dual
   input qudit enters through the inverse transpose (conjugated for a unitary basis);
   with no input qudits this is the basis ReducedMatrix itself *)
doubledReducedMatrix[qb_] := If[ qb["InputDimension"] === 1,
    qb["ReducedMatrix"],
    KroneckerProduct[qb["Output"]["ReducedMatrix"], Transpose[MatrixInverse[qb["Input"]["ReducedMatrix"]]]]
]

QuantumState[qs_ ? QuantumStateQ, newBasis_ ? QuantumBasisQ] /; ! newBasis["SortedQ"] := QuantumState[qs, newBasis["Sort"]]

QuantumState[qs_ ? QuantumStateQ, newBasis_ ? QuantumBasisQ] /; qs["Basis"] == newBasis || qs["ComputationalQ"] && newBasis["ComputationalQ"] := QuantumState[qs["State"], newBasis]

QuantumState[qs_ ? QuantumStateQ, newBasis_ ? QuantumBasisQ] /; qs["Dimension"] == newBasis["Dimension"] :=
    Enclose[Which[
        qs["Dimension"] == 0,
        QuantumState[qs["State"], newBasis],
        nearlyParallelChangeQ[qs["State"], qs["Basis"], newBasis],
        QuantumState[changedFrame[qs["State"], qs["Basis"], newBasis], newBasis],
        qs["VectorQ"],
        QuantumState[
            (* TODO: ConfirmQuiet hides Dot::dotsh from shape mismatches; precompute shapes via Dimensions and assert before Dot *)
            ArrayVector @ ConfirmQuiet[
                Dot[
                    MatrixInverse[newBasis["Output"]["ReducedMatrix"]],
                    qs["Output"]["ReducedMatrix"] . qs["StateMatrix"] . MatrixInverse[qs["Input"]["ReducedMatrix"]],
                    newBasis["Input"]["ReducedMatrix"]
                ],
                Dot::dotsh
            ],
            newBasis
        ],
        qs["MatrixQ"],
        With[{oldMatrix = doubledReducedMatrix[qs["Basis"]], newMatrix = doubledReducedMatrix[newBasis]},
            QuantumState[
                (* TODO: ConfirmQuiet hides Dot::dotsh from shape mismatches; precompute shapes via Dimensions and assert before Dot *)
                ConfirmQuiet[
                    Dot[
                        MatrixInverse[newMatrix],
                        oldMatrix . qs["DensityMatrix"] . MatrixInverse[oldMatrix],
                        newMatrix
                    ],
                    Dot::dotsh
                ],
                newBasis
            ]
        ],
        True,
        $Failed
    ],
    (ReleaseHold[#["HeldMessageCall"]]; Throw[$Failed]) &
]

QuantumState[qs_ ? QuantumStateQ, newBasis_ ? QuantumBasisQ] := Switch[
    qs["StateType"],
    "Vector",
    QuantumState[PadRight[qs["State"], newBasis["Dimension"]], newBasis],
    "Matrix",
    QuantumState[PadRight[qs["State"], {newBasis["Dimension"], newBasis["Dimension"]}], newBasis]
]

QuantumState[qs_ ? QuantumStateQ, newBasis_ ? QuantumBasisQ, opts__] :=
    QuantumState[qs, QuantumBasis[newBasis, opts]]


(* equality *)

QuantumState /: Equal[qs__QuantumState] :=
    Which[
        And @@ (#["VectorStateQ"] & /@ {qs}),
        Thread[Equal @@ (Chop @ SetPrecisionNumeric[#["Computational"]["CanonicalStateVector"]] & /@ {qs})],
        And @@ (#["MatrixStateQ"] & /@ {qs}),
        Thread[Equal @@ (Chop @ SetPrecisionNumeric[ArrayVector @ #["NormalizedMatrixRepresentation"]] & /@ {qs})],
        True,
        Thread[Equal @@ Through[{qs}["MatrixState"]]]
    ]

QuantumState /: Unequal[qs__QuantumState] := ! Equal[qs]


(* numeric function *)

QuantumState /: (f_Symbol ? numericFunctionQ)[left : Except[_QuantumState] ..., qs_QuantumState, right : Except[_QuantumState | OptionsPattern[]] ..., opts : OptionsPattern[]] :=
    Enclose @ QuantumState[
        ConfirmBy[If[MatchQ[f, Times | Conjugate] && qs["VectorQ"], f[left, qs["StateVector"], right], scaledOrMapped[f, qs["MatrixState"]["DensityMatrix"], qs["Basis"], {left}, {right}, opts]], stateQ],
        qs["Basis"]
    ]

(* a multiple of a matrix that keeps its digits in nearly parallel elements keeps them too *)
scaledOrMapped[Times, d_, qb_, {left___}, {right___}, ___] := Times @@ sameDigits[Append[{#, None} & /@ {left, right}, {d, qb}]]

scaledOrMapped[f_, d_, _, args___] := matrixFunction[f, d, args]

(* Trace *)

QuantumState /: Tr[qs_QuantumState] := Tr @ qs["DensityMatrix"]


(* addition *)

addQuantumStates[qs1_QuantumState ? QuantumStateQ, qs2_QuantumState ? QuantumStateQ] /; qs1["Dimension"] == qs2["Dimension"] :=
    QuantumState[
        If[ qs1["StateType"] === qs2["StateType"] === "Vector",
            qs1["StateVector"] + QuantumState[qs2, qs1["Basis"]]["StateVector"],
            Plus @@ sameDigits[{#["MatrixState"]["DensityMatrix"], qs1["Basis"]} & /@ {qs1, QuantumState[qs2, qs1["Basis"]]}]
        ],
        qs1["Basis"],
        "ParameterSpec" -> MergeParameterSpecs[qs1, qs2]
    ]

QuantumState /: HoldPattern[Plus[states__QuantumState]] /; Length[{states}] > 1 :=
    If[ Equal @@ (#["Dimension"] & /@ {states}), Fold[addQuantumStates, {states}],
        Failure["QuantumState", <|"MessageTemplate" -> "Incompatible dimensions"|>]
    ]


(* multiplication *)

multiplyQuantumStates[qs1_QuantumState, qs2_QuantumState] /; qs1["Dimension"] == qs2["Dimension"] :=
    QuantumState[
        QuantumState[
            If[ qs1["StateType"] === qs2["StateType"] === "Vector",
                qs1["VectorRepresentation"] * qs2["VectorRepresentation"],
                qs1["MatrixRepresentation"] * ArrayReshape[qs2["MatrixRepresentation"], Dimensions @ qs1["MatrixRepresentation"]]
            ],
            QuantumBasis[qs1["Dimensions"]]
        ],
        qs1["Basis"],
        "ParameterSpec" -> MergeParameterSpecs[qs1, qs2]
    ]

QuantumState /: HoldPattern[Times[states : _QuantumState ? QuantumStateQ ...]] :=
    If[ Equal @@ (#["Dimension"] & /@ {states}), Fold[multiplyQuantumStates, {states}],
        Failure["QuantumState", <|"MessageTemplate" -> "Incompatible dimensions"|>]
    ]


(* differentiation *)

QuantumState /: D[qs : _QuantumState, args___] := QuantumState[D[qs["State"], args], qs["Basis"]]


(* duals *)

SuperDagger[qs_QuantumState] ^:= qs["Dagger"]

SuperStar[qs_QuantumState] ^:= qs["Conjugate"]

Transpose[qs_QuantumState, args___] ^:= qs["Transpose", args]

Inverse[qs_QuantumState] ^:= qs ^ -1


(* simplify *)

Scan[
    (Symbol[#][qs_QuantumState, args___] ^:= qs[#, args]) &,
    {"Simplify", "FullSimplify", "Chop", "ComplexExpand"}
]


(* join *)

QuantumState[qs_QuantumState ? QuantumStateQ] := qs

(* the matrix whose row n is the unit vector at the place, in the direct sum, of the n-th component of the summands *)
directSumPlacement[states_] := With[{
    blocks = ArrayVector @ blockDiagonalMatrix[ConstantArray[1, {#["OutputDimension"], #["InputDimension"]}, SparseArray] & /@ states]
},
    IdentityMatrix[Length[blocks], SparseArray][[Catenate @ ArrayExplicitPositions[blocks]]]
]

(* The direct sum of the states as maps from their inputs to their outputs, the rule "Multiplexer" has for operators. The
   component of a summand at output o and input i moves to the output and the input of its own block. The rows and the
   columns of a density matrix both move that way, and the elements between two summands are zero. *)
QuantumState[qs__QuantumState ? QuantumStateQ] := QuantumState[
    If[ And @@ (#["VectorQ"] & /@ {qs}),
        ArrayVector[blockDiagonalMatrix[#["StateMatrix"] & /@ {qs}]],
        With[{place = directSumPlacement[{qs}]},
            Transpose[place] . blockDiagonalMatrix[#["MatrixState"]["DensityMatrix"] & /@ {qs}] . place
        ]
    ],
    QuantumBasis[
        "Output" -> directSumQuditBases @@ (#["Output"] & /@ {qs}),
        "Input" -> directSumQuditBases @@ (#["Input"] & /@ {qs})
    ],
    "Label" -> CirclePlus @@ (#["Label"] & /@ {qs}),
    "ParameterSpec" -> MergeParameterSpecs[qs]
]


(* composition *)


(* A state applied to another contracts its first input qudits with the other's first output
   qudits and leaves the rest alone. The result has top's outputs, then the outputs of bot that
   top leaves alone; and bot's inputs, then the inputs of top that bot leaves open. When bot has
   no output or top no input there is nothing to contract, and the result is their tensor
   product in that order. *)
(top_QuantumState ? QuantumStateQ)[(bot_QuantumState ? QuantumStateQ)] /; bot["OutputQudits"] == 0 :=
    productState[bot, top,
        "Label" -> top["Label"] @* bot["Label"],
        "Picture" -> If[MemberQ[{top["Picture"], bot["Picture"]}, "PhaseSpace"], "PhaseSpace", top["Picture"]],
        "ParameterSpec" -> MergeParameterSpecs[top, bot]
    ]

(top_QuantumState ? QuantumStateQ)[(bot_QuantumState ? QuantumStateQ)] /; top["InputQudits"] == 0 :=
    productState[top, bot, "ParameterSpec" -> MergeParameterSpecs[top, bot]]

(* Vectors in the Schrodinger picture, and such a top on a density matrix with no fewer outputs
   than top has inputs, are contracted directly below. In the other cases with unequal qudit
   counts, the one with fewer is extended by the identity on the qudits left alone, so that top's
   inputs and bot's outputs match one to one, unless the operator route gives the same state. *)
(top_QuantumState ? QuantumStateQ)[(bot_QuantumState ? QuantumStateQ)] /; (
    ! (schrodingerVectorsQ[top] && bot["Picture"] === "Schrodinger") && 1 <= top["InputQudits"] < bot["OutputQudits"] &&
    Take[bot["OutputDimensions"], top["InputQudits"]] === top["InputDimensions"] &&
    ! operatorRouteQ[top, bot]
) := composeState[productState[top, identityState[Drop[bot["Output"]["Decompose"], top["InputQudits"]]]], bot, top["Label"] @* bot["Label"]]

(top_QuantumState ? QuantumStateQ)[(bot_QuantumState ? QuantumStateQ)] /; (
    ! schrodingerVectorsQ[top, bot] && 1 <= bot["OutputQudits"] < top["InputQudits"] &&
    Take[top["InputDimensions"], bot["OutputQudits"]] === bot["OutputDimensions"] &&
    ! operatorRouteQ[top, bot]
) := composeState[top, productState[bot, identityState[#["Dual"] & /@ Drop[top["Input"]["Decompose"], bot["OutputQudits"]]]], top["Label"] @* bot["Label"]]

(* Whether composing the two as operators gives their composition as states. The operators
   number the qudits as wires from 1, which puts the extra outputs of top, or the extra inputs
   of bot, on wires of qudits left alone. They do not convert between different bases of the
   contracted qudits for density matrices in phase space. A vector and a density matrix take
   this route in the computational basis only. *)
operatorRouteQ[top_, bot_] :=
    top["OutputQudits"] <= top["InputQudits"] && bot["InputQudits"] <= bot["OutputQudits"] &&
    (top["VectorQ"] === bot["VectorQ"] || top["ComputationalQ"] && bot["ComputationalQ"]) &&
    sharedBasesQ[top["Input"], bot["Output"]]

composeState[top_, bot_, label_] := QuantumState[top[bot], "Label" -> label]

(* The tensor product, taken in the bases the states carry. The rows of a Kronecker product of
   density matrices are numbered by (out1, in1, out2, in2), those of the density matrix of the
   product by (out1, out2, in1, in2). *)
productState[qs1_, qs2_, opts___] := QuantumState[
    Which[
        qs1["Dimension"] * qs2["Dimension"] == 0,
            {},
        qs1["VectorQ"] && qs2["VectorQ"],
            ArrayVector @ KroneckerProduct[qs1["StateMatrix"], qs2["StateMatrix"]],
        True,
            With[{dims = {qs1["OutputDimension"], qs1["InputDimension"], qs2["OutputDimension"], qs2["InputDimension"]}},
                kroneckerInFrame[
                    {#["MatrixState"]["DensityMatrix"], #["Basis"]} & /@ {qs1, qs2},
                    QuantumTensorProduct[qs1["Basis"], qs2["Basis"]],
                    If[ dims[[2]] == 1 || dims[[3]] == 1,
                        Identity,
                        With[{order = Flatten[Transpose[ArrayReshape[Range[Times @@ dims], dims], 2 <-> 3]]}, #[[order, order]] &]
                    ]
                ]
            ]
    ],
    QuantumBasis[QuantumTensorProduct[qs1["Basis"], qs2["Basis"]], opts]
]

schrodingerVectorsQ[states__] := AllTrue[{states}, #["VectorQ"] && #["Picture"] === "Schrodinger" &]

(* whether the qudits these two have in common carry the same bases, as kets or as bras *)
sharedBasesQ[in_, out_] := With[{n = Min[in["Qudits"], out["Qudits"]]},
    AllTrue[Transpose[{Take[in["Decompose"], n], Take[out["Decompose"], n]}], #[[1]] === #[[2]] || #[[1]]["Dual"] === #[[2]] &]
]

(* the identity whose outputs have these bases; its inputs have their duals *)
identityState[bases_] := QuantumOperator["I"[QuantumTensorProduct @@ bases]]["State"]

(top_QuantumState ? QuantumStateQ)[(bot_QuantumState ? QuantumStateQ)] := (QuantumOperator[top] @ QuantumOperator[bot])["Sort"]["State"]


(qs1_QuantumState ? QuantumStateQ)[(qs2_QuantumState ? QuantumStateQ)] /; (
    qs1["InputQudits"] >= 1 && qs2["OutputQudits"] >= 1 && (
        (qs1["InputQudits"] <= qs2["OutputQudits"] && Take[qs2["OutputDimensions"], qs1["InputQudits"]] === qs1["InputDimensions"]) ||
        (qs2["OutputQudits"] <= qs1["InputQudits"] && Take[qs1["InputDimensions"], qs2["OutputQudits"]] === qs2["OutputDimensions"])
    ) && (
        qs1["OutputDimension"] * qs2["InputDimension"] == 0 ||
        (
            qs1["VectorQ"] && qs1["Picture"] === "Schrodinger" && qs2["Picture"] === "Schrodinger" &&
            (qs2["VectorQ"] || qs1["InputQudits"] <= qs2["OutputQudits"])
        ) || qs1["InputQudits"] == qs2["OutputQudits"]
    )
) := Block[{
    kMin = Min[qs1["InputQudits"], qs2["OutputQudits"]],
    inDim = qs2["InputDimension"],
    restOut, restOutDim, restIn, restInDim,
    q1, q2, q1Mat, q1ConjMat, liftedQ1, liftedQ1Dag, q2Mat, liftedQ2, state, outBasis, inBasis, resBasis
},
    restOut = qs2["Output"]["Decompose"][[kMin + 1 ;;]];
    restOutDim = Times @@ Drop[qs2["OutputDimensions"], kMin];
    restIn = qs1["Input"]["Decompose"][[kMin + 1 ;;]];
    restInDim = Times @@ Drop[qs1["InputDimensions"], kMin];
    outBasis = Which[
        restOut === {}, qs1["Output"],
        qs1["OutputDimension"] == 1, QuantumTensorProduct @ restOut,
        True, QuantumTensorProduct @ Join[qs1["Output"]["Decompose"], restOut]
    ];
    inBasis = Which[
        restIn === {}, qs2["Input"],
        inDim == 1, QuantumTensorProduct @ restIn,
        True, QuantumTensorProduct @ Join[qs2["Input"]["Decompose"], restIn]
    ];
    Which[
        qs1["OutputDimension"] * restOutDim * inDim * restInDim == 0,
            QuantumState[{},
                QuantumBasis[
                    "Output" -> outBasis, "Input" -> inBasis,
                    "Label" -> qs1["Label"] @* qs2["Label"],
                    "Picture" -> If[MemberQ[{qs1["Picture"], qs2["Picture"]}, "PhaseSpace"], "PhaseSpace", qs1["Picture"]],
                    "ParameterSpec" -> MergeParameterSpecs[qs1, qs2]
                ]
            ],
        qs1["VectorQ"] && qs1["Picture"] === "Schrodinger" && qs2["Picture"] === "Schrodinger",
            q1 = qs1["Computational"]; q2 = qs2["Computational"];
            q1Mat = q1["Matrix"];
            liftedQ1 = If[restOutDim == 1, q1Mat, KroneckerProduct[q1Mat, IdentityMatrix[restOutDim, SparseArray]]];
            state = If[TrueQ[q2["VectorQ"]],
                q2Mat = q2["Matrix"];
                liftedQ2 = If[restInDim == 1, q2Mat, KroneckerProduct[q2Mat, IdentityMatrix[restInDim, SparseArray]]];
                ArrayVector[liftedQ1 . liftedQ2],
                q1ConjMat = ConjugateTranspose[q1Mat];
                liftedQ1Dag = If[restOutDim == 1, q1ConjMat, KroneckerProduct[q1ConjMat, IdentityMatrix[restOutDim, SparseArray]]];
                If[inDim == 1,
                    liftedQ1 . q2["DensityMatrix"] . liftedQ1Dag,
                    KroneckerProduct[liftedQ1, IdentityMatrix[inDim, SparseArray]] . q2["DensityMatrix"] . KroneckerProduct[liftedQ1Dag, IdentityMatrix[inDim, SparseArray]]
                ]
            ];
            resBasis = QuantumBasis[
                "Output" -> outBasis, "Input" -> inBasis,
                "Label" -> qs1["Label"] @* qs2["Label"],
                "ParameterSpec" -> MergeParameterSpecs[qs1, qs2]
            ];
            If[ resBasis["ComputationalQ"],
                QuantumState[state, resBasis],
                (* the product data is in the computational basis; change it into the basis the result carries *)
                QuantumState[
                    QuantumState[state,
                        "Output" -> QuditBasis[resBasis["OutputDimensions"]],
                        "Input" -> QuditBasis[resBasis["InputDimensions"]]
                    ],
                    resBasis
                ]
            ],
        True,
            (* The bent states multiply as maps from (in, in') to (out, out'), the primed index
               being the conjugate side; a density matrix has (out, in) as rows and (out', in')
               as columns, so the two middle indices change places. *)
            q1 = qs1["Computational"]["Bend"]; q2 = qs2["Computational"]["Bend"];
            state = ArrayReshape[
                Transpose[
                    ArrayReshape[q1["StateMatrix"] . q2["StateMatrix"], {qs1["OutputDimension"], qs1["OutputDimension"], inDim, inDim}],
                    2 <-> 3
                ],
                Table[qs1["OutputDimension"] inDim, 2]
            ];
            With[{
                s = QuantumState[state, "Output" -> QuditBasis @ qs1["OutputDimensions"], "Input" -> QuditBasis @ qs2["InputDimensions"]],
                b = QuantumBasis[
                    "Output" -> qs1["Output"], "Input" -> qs2["Input"],
                    "Label" -> qs1["Label"] @* qs2["Label"],
                    "Picture" -> If[MemberQ[{qs1["Picture"], qs2["Picture"]}, "PhaseSpace"], "PhaseSpace", qs1["Picture"]],
                    "ParameterSpec" -> MergeParameterSpecs[qs1, qs2]
                ]
            },
                QuantumState[s, b]
            ]
    ]
]


(* parameterization *)

(qs_QuantumState ? QuantumStateQ)[ps : PatternSequence[p : Except[_Association], ___]] /; ! MemberQ[QuantumState["Properties"], p] && Length[{ps}] <= qs["ParameterArity"] :=
    qs[AssociationThread[Take[qs["Parameters"], UpTo[Length[{ps}]]], {ps}]]

(* Substitution goes through the container rather than over its elements: a
   lazy container binds all its parameters in one whole-array evaluation, where
   an element-wise map would call the underlying function once per amplitude. *)

(* Values that leave an amplitude without a value give a Failure rather than a state
   with such amplitudes: Indeterminate where a closed form divides by a difference of
   eigenvalues that the values make vanish, or where they fall outside every case of
   a Piecewise closed form, as in that of 0^op. *)
(qs_QuantumState ? QuantumStateQ)[rules_ ? AssociationQ] /; ContainsOnly[Keys[rules], qs["Parameters"]] :=
    Enclose @ With[{state = Confirm[substituteAmplitudes[qs["State"], Normal[rules]]]},
        ConfirmAssert[! newlyValuelessQ[qs["State"], state], "The values leave an amplitude without a value."];
        QuantumState[state, qs["Basis"][rules]]
    ]

(* True when an amplitude that had a value before the substitution has none after it,
   read amplitude by amplitude. Before and after it, an amplitude that has not chosen a
   case of a Piecewise has a value, whatever its cases hold, and one without a value
   outside any Piecewise has none. *)
newlyValuelessQ[before_, after_] := valuelessEntriesQ[after] && If[
    ArrayQ[before] && Dimensions[before] === Dimensions[after],
    Or @@ MapThread[! valuelessOutsidePiecewiseQ[#1] && valuelessOutsidePiecewiseQ[#2] &, Flatten /@ Normal /@ {before, after}],
    AnyTrue[Flatten[{Normal[after]}], valuelessOutsidePiecewiseQ]
]

valuelessOutsidePiecewiseQ[x_] := ! FreeQ[x /. HoldPattern[Piecewise[___]] :> 0, Indeterminate | Undefined | _DirectedInfinity]

(* The amplitudes of f[qo] for an operator with declared parameters, a Function of
   the parameters whose body is matrixMapAmplitudes, are substituted through
   the unevaluated body: binding every parameter calls it, binding some writes the
   values into the held body and keeps the rest as its parameters. ArrayReplaceAll
   curries through the body evaluated at the parameters instead, which is the
   closed form the Function exists to avoid substituting into. *)
substituteAmplitudes[state_ ? lazyMatrixMapAmplitudesQ, rules_List] := With[{
    parameters = Flatten[{First[state]}]
},
    With[{free = DeleteCases[parameters, Alternatives @@ Keys[rules]]},
        If[ free === {},
            state @@ Replace[parameters, rules, {1}],
            With[{curried = Function @@ Prepend[Extract[state, {2}, Hold] /. rules, free]},
                ArrayDeclareShape[curried, ArrayDimensions[state]];
                curried
            ]
        ]
    ]
]

substituteAmplitudes[state_, rules_] := ArrayReplaceAll[state, rules]

