Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageImport["Wolfram`TensorNetworks`"]

PackageExport["TensorNetworkQuantumCircuit"]

PackageScope[tensorNetworkIndexSort]

PackageScope["TensorNetworkApply"]
PackageScope["TensorNetworkCompile"]
PackageScope["QuantumTensorNetworkGraph"]
PackageScope["QuantumTensorNetwork"]
PackageScope["QuantumCircuitHypergraph"]


tensorNetworkIndexSort[indices_List] := Catenate[Lookup[GroupBy[indices, MatchQ[_Superscript], SortBy[Last]], {True, False}]]

Options[QuantumTensorNetwork] = {"PrependInitial" -> True, "Computational" -> True, "ReturnIndices" -> False}

Options[QuantumTensorNetworkGraph] = Join[Options[QuantumTensorNetwork], Options[Graph]]

(* An operator's state holds its qudits in the operator's own order, and its tensor in sorted
   qudit order is that state's tensor transposed by the rank of each qudit; reading it this way
   spares building the sorted operator. *)
sortedTensor[op_ ? QuantumOperatorQ] := With[{out = op["OutputQudits"], rank = op["OutputQudits"] + op["InputQudits"]},
    If[ op["VectorQ"] && op["Order"] === op["FullOrder"] && rank > 0,
        With[{
            perm = Join[Ordering[Ordering[op["OutputOrder"]]], Ordering[Ordering[op["InputOrder"]]] + out],
            dims = op["State"]["Dimensions"],
            v = op["StateVector"]
        },
            If[ Length[dims] === rank && packedTensorQ[v, rank],
                sortedLevels[ArrayReshape[Developer`ToPackedArray[Normal[v + 0.]], dims], perm],
                With[{t = op["StateTensor"]},
                    If[ArrayDepth[t] === rank, sortedLevels[t, perm], operatorTensor[op]]
                ]
            ]
        ],
        operatorTensor[op]
    ]
]

sortedTensor[op_] := operatorTensor[op]

operatorTensor[op_] := If[op["MatrixQ"], op["Double"], op]["Tensor"]

(* A rank-r SparseArray stores each nonzero entry with its r positions, about 16 + 8 r bytes,
   against 16 bytes for every entry of a packed array. A vector of machine numbers dense
   enough that its packed tensor is no larger is passed to the network packed: for a full
   state on n qubits that is 16 bytes per amplitude instead of 16 + 8 n. Exact and symbolic
   entries stay as they are, since packing would turn them into machine numbers. The array
   is read from v + 0., a new SparseArray, since Normal of v itself keeps a dense copy in v
   for as long as the state lives. *)
packedTensorQ[v_SparseArray, rank_Integer] := With[{values = v["NonzeroValues"]},
    NumericQ[v["Background"]] && v["Background"] == 0 && Length[values] > 0 && VectorQ[values, MachineNumberQ] &&
        16 Length[v] <= (16 + 8 rank) Length[values]
]

packedTensorQ[___] := False

sortedLevels[tensor_, perm_] /; perm === Range[Length[perm]] := tensor

sortedLevels[tensor_, perm_] := Transpose[tensor, perm]

QuantumTensorNetworkGraph[qco_QuantumCircuitOperator, opts : OptionsPattern[]] := Enclose @ Block[{
    circuit = qco["Sort"], width, min, ops, orders, arity, vertices, edges, tensors
},
	ConfirmAssert[AllTrue[circuit["Operators"], #["Order"] === #["FullOrder"] &]];
    width = circuit["Width"];
    min = circuit["Min"];
    ops = circuit["NormalOperators"];
    If[ TrueQ[OptionValue["Computational"]],
        ops = Splice[{
            If[#["InputQudits"] > 0 && ! #["Input"]["ComputationalQ"], QuantumOperator[MatrixInverse[#["Input"]["ReducedMatrix"]], {#, #} & @ #["InputOrder"], QuantumBasis[#, #] & @ #["InputDimensions"], "Label" -> "I"[#["Label"]]], Nothing],
            #,
            If[#["OutputQudits"] > 0 && ! #["Output"]["ComputationalQ"], QuantumOperator[#["Output"]["ReducedMatrix"], {#, #} & @ #["OutputOrder"], QuantumBasis[#, #] & @ #["OutputDimensions"], "Label" -> "I"[#["Label"]]], Nothing]
        }] & /@ ops
    ];
    arity = circuit["Arity"];
    MapThread[
        PrependTo[ops, QuantumOperator[QuantumState[{1}, #2, "Label" -> "0"], {#1}]] &,
        Reverse /@ {circuit["InputOrder"], PadLeft[circuit["InputDimensions"], arity, 2]}
    ];
	orders = #["Order"] & /@ ops;
    vertices = Range[Length[ops]] - arity;
	edges = Catenate @ FoldPairList[
		{nprev, order} |-> Block[{output, input, n, prev, next, indices},
            {n, prev} = nprev;
            n += 1;
            next = prev;
			{output, input} = order;
            next[[ output - min + 1 ]] = n;
			next[[ Complement[input, output] - min + 1 ]] = None[n];
            indices = {Superscript[prev[[# - min + 1]], #], Subscript[next[[# - min + 1]], #]} & /@ input;
			{
                Replace[
                    Thread[DirectedEdge[prev[[ input - min + 1 ]], next[[ input - min + 1]], indices]],
                    {
                        DirectedEdge[None[_], ___] :> Nothing,
                        DirectedEdge[from_, None[to_], tag_] :> DirectedEdge[from, to, tag /. None[i_] :> i]
                    },
                    {1}
                ],
                {n, next}
            }
		],
		{1 - arity, Table[1 - arity, width]},
		Rest[orders]
	];
	tensors = If[#["MatrixQ"], #["Double"], #]["Tensor"] & /@ ops;
	ConfirmBy[
        If[TrueQ[OptionValue["PrependInitial"]] && circuit["Arity"] > 0, Identity, VertexDelete[#, _ ? NonPositive] &] @ Graph[
            vertices,
            edges,
            FilterRules[{opts}, Options[Graph]],
            AnnotationRules ->
                MapThread[#1 -> {
                        "Tensor" -> #2,
                        "Index" -> Join[OperatorApplied[Superscript, 2][#1] /@ Sort[#3[[1]]], OperatorApplied[Subscript, 2][#1] /@ Sort @ #3[[2]]]
                    } &,
                    {vertices, tensors, orders}
                ],
            VertexLabels ->
                Thread[vertices -> (Replace[#["Label"], {
                    label : Subscript["C", cop_][__] :> Interpretation[Row[{"C", cop}], label],
                    label : Subscript["R", rops__][angle_] :> Interpretation[Subscript["R", rops][angle], label]
                }] & /@ ops)],
            GraphLayout -> {"LayeredDigraphEmbedding", "Orientation" -> Left}
        ],
        TensorNetworkGraphQ
    ]
]

(* TODO: refactor with above *)
QuantumTensorNetwork[qco_QuantumCircuitOperator, OptionsPattern[]] := Enclose @ Block[{
    circuit = qco, width, min, ops, orders, arity, vertices, rules, tensors, indices
},
	ConfirmAssert[AllTrue[circuit["Operators"], #["Order"] === #["FullOrder"] &]];
    width = circuit["Width"];
    min = circuit["Min"];
    ops = circuit["NormalOperators"];
    If[ TrueQ[OptionValue["Computational"]],
        ops = With[{basis = #["Basis"]}, Splice[{
            If[basis["InputQudits"] > 0 && ! basis["Input"]["ComputationalQ"], QuantumOperator[MatrixInverse[basis["Input"]["ReducedMatrix"]], {#, #} & @ #["InputOrder"], QuantumBasis[#, #] & @ basis["InputDimensions"], "Label" -> "I"[#["Label"]]], Nothing],
            #,
            If[basis["OutputQudits"] > 0 && ! basis["Output"]["ComputationalQ"], QuantumOperator[basis["Output"]["ReducedMatrix"], {#, #} & @ #["OutputOrder"], QuantumBasis[#, #] & @ basis["OutputDimensions"], "Label" -> "I"[#["Label"]]], Nothing]
        }]] & /@ ops
    ];
    arity = circuit["Arity"];
    MapThread[
        PrependTo[ops, QuantumOperator[QuantumState[{1}, #2, "Label" -> "0"], {#1}]] &,
        Reverse /@ {circuit["InputOrder"], PadLeft[circuit["InputDimensions"], arity, 2]}
    ];
	orders = #["Order"] & /@ ops;
    vertices = Range[Length[ops]] - arity;
	rules = Catenate @ FoldPairList[
		{nprev, order} |-> Block[{output, input, n, prev, next, indexRules},
            {n, prev} = nprev;
            n += 1;
            next = prev;
			{output, input} = order;
            next[[ output - min + 1 ]] = n;
			next[[ Complement[input, output] - min + 1 ]] = None[n];
            indexRules = Superscript[prev[[# - min + 1]], #] -> Subscript[next[[# - min + 1]], #] & /@ input;
			{
                Replace[
                    Thread[DirectedEdge[prev[[ input - min + 1 ]], next[[ input - min + 1]], indexRules]],
                    {
                        DirectedEdge[None[_], ___] :> Nothing,
                        DirectedEdge[_, None[_], tag_] :> (tag /. None[i_] :> i),
                        DirectedEdge[_, _, tag_] :> tag
                    },
                    1
                ],
                {n, next}
            }
            
		],
		{1 - arity, Table[1 - arity, width]},
		Rest[orders]
	];
    If[ ! TrueQ[OptionValue["PrependInitial"]],
        vertices = Drop[vertices, arity];
        orders = Drop[orders, arity];
        ops = Drop[ops, arity];
    ];
    indices = Replace[
        MapThread[
            Join[Thread[Superscript[#1, Sort[#2[[1]]]]], Thread[Subscript[#1, Sort[#2[[2]]]]]] &,
            {vertices, orders}
        ],
        Dispatch[rules],
        {2}
    ];
    If[ TrueQ[OptionValue["ReturnIndices"]],
        Return[indices];
    ];
	tensors = sortedTensor /@ ops;
	ConfirmBy[
        TensorNetwork[
            tensors, indices,
            With[{free = Keys[Select[Counts[Catenate[indices]], # == 1 &]]},
                FindPermutation[
                    free, tensorNetworkIndexSort[free]
                ]
            ]
        ],
        TensorNetworkQ
    ]
]


QuantumCircuitHypergraph[qc_ ? QuantumCircuitOperatorQ, opts : OptionsPattern[]] := Enclose @ Block[{
    net = QuantumTensorNetworkGraph[qc["Flatten"], FilterRules[{opts}, Except[Options[Graph], Options[QuantumTensorNetworkGraph]]]], vs, indices, labels, edges
},
	Confirm[Needs["WolframInstitute`Hypergraph`" -> "H`"], "Hypergraph paclet is not installed."];
	vs = Developer`FromPackedArray @ VertexList[net];
	indices = TensorNetworkIndices[net];
	labels = AnnotationValue[{net, vs}, VertexLabels];
	edges = Replace[indices, Rule @@@ Reverse /@ EdgeTags[net], {2}];
	H`Hypergraph[Union @@ edges, edges, FilterRules[{opts}, Options[H`Hypergraph]], EdgeLabels -> Thread[edges -> labels]]
]


Options[TensorNetworkCompile] = Join[{"ReturnCircuit" -> False, "ReturnTensorNetwork" -> False, "Trace" -> True, "Path" -> Automatic}, Options[QuantumTensorNetworkGraph], Options[TensorNetworkContract]]

TensorNetworkCompile[qco_QuantumCircuitOperator, opts : OptionsPattern[]] := Enclose @ Block[{
    circuit = qco["Normal"], width, net, phaseSpaceQ, bendQ, order, res,
    traceOrder, eigenOrder, computationalQ, info, basis, openBasis
},
    width = circuit["Width"];
    info = Confirm @ circuit["TensorNetworkInfo"];
    basis = If[AssociationQ[info], Confirm @ tensorNetworkBasis[circuit, info], Confirm @ circuit["TensorNetworkBasis"]];
    phaseSpaceQ = basis["Picture"] === "PhaseSpace";
    (* each contracted index names two legs, the output of one operator and the input of the next:
       the network needs the computational basis unless the bases at the two ends are equal,
       and bases with symbolic vectors whose equality is undecided count as different *)
    computationalQ = TrueQ[OptionValue["Computational"]] || ! phaseSpaceQ &&
        AnyTrue[
            ConfirmBy[
                Select[Values @ GroupBy[info["QuditBases"], First -> Last], Length[#] == 2 &],
                AllTrue[Equal @@ Through[#["Dimension"]] &]
            ],
            ! TrueQ[Equal @@ #] &
        ];
    traceOrder = circuit["TraceOrder"];
    eigenOrder = circuit["Eigenorder"];
    order = Sort /@ circuit["Order"];
    bendQ = (AnyTrue[circuit["Operators"], #["MatrixQ"] &] || circuit["TraceQudits"] > 0) && ! phaseSpaceQ;
    (* the open indices of the network contracted below: those of this circuit, unless it is bent *)
    openBasis = basis;
    If[ bendQ,
        (* TODO: handle this case somehow *)
        (* ConfirmAssert[AllTrue[Join[DeleteElements[order[[1]], Join[traceOrder, eigenOrder]], order[[2]]], Positive]]; *)
        circuit = circuit["Bend"];
        openBasis = Automatic;
        If[ TrueQ[OptionValue["Trace"]] && circuit["TraceQudits"] > 0,
            (* a bent wire holds the ket and bra components, whose trace takes the inner products of the elements *)
            circuit = circuit /* MapThread[If[skewFrameQ[QuantumBasis[#2]], QuantumOperator["Trace"[#2]]["Bend"], "Cap"[#2]] -> {#1, #1 + width} &, {circuit["TraceOrder"], circuit["TraceBasis"]["Decompose"]}];
        ]
    ];
    If[TrueQ[OptionValue["ReturnCircuit"]], Return[circuit]];
    net = ConfirmBy[QuantumTensorNetwork[circuit, "Computational" -> computationalQ, FilterRules[{opts}, Options[QuantumTensorNetwork]], "PrependInitial" -> False], TensorNetworkQ];
    If[TrueQ[OptionValue["ReturnTensorNetwork"]], Return[net]];
    res = Confirm @ TensorNetworkContract[net, OptionValue["Path"], FilterRules[{opts}, Options[TensorNetworkContract]]];
    (* A network with no open indices contracts to a single number. It is wrapped as a
       one-element vector directly: asking for the array dimensions of a large symbolic
       formula walks the whole expression, which takes seconds on a closed parametrized circuit. *)
    res = With[{basis = If[openBasis === Automatic, Confirm @ circuit["TensorNetworkBasis"], openBasis]},
        QuantumState[
            If[ basis["OutputDimensions"] === {} && basis["InputDimensions"] === {} && ! MatchQ[res, _List | _SparseArray],
                {res},
                ArrayVector[res]
            ],
            If[computationalQ, QuantumBasis[QuditBasis[basis["OutputDimensions"]], QuditBasis[basis["InputDimensions"]]], basis]
        ]
    ];
    If[ TrueQ[OptionValue["Trace"]] && traceOrder =!= {},
        If[ bendQ,
            basis = QuantumPartialTrace[basis, traceOrder - qco["Min"] + 1],

            res = QuantumPartialTrace[res, traceOrder - qco["Min"] + 1]
        ];
        order = {DeleteElements[order[[1]], traceOrder], order[[2]]};
    ];
    If[ bendQ,
        (* the measurement records keep their order on the wires just below 1, with no wire
           left between them where a traced environment was *)
        If[ eigenOrder =!= {},
            order = {Join[Range[1 - Length[eigenOrder], 0], Select[order[[1]], Positive]], order[[2]]};
        ];
        res = QuantumState[If[computationalQ, res, res["State"]], QuantumBasis[{basis, basis["Conjugate"]}]]["Unbend"]
        ,
        res = QuantumState[If[computationalQ, res, res["State"]], basis];
    ];
    res = Which[
        eigenOrder =!= {},
        QuantumMeasurementOperator[QuantumOperator[res, order], qco["Targets"]],
        ! TrueQ[OptionValue["Trace"]] && traceOrder =!= {},
        QuantumChannel[QuantumOperator[res, order]],
        True,
        QuantumOperator[res, order]
    ];
    res
]

Options[TensorNetworkApply] = Options[TensorNetworkCompile]

(* A state whose container is not explicit - a VectorSymbol, a deferred
   contraction, a net - cannot go through the tensor-network contraction: the
   network's einsum treats a symbolic tensor as a SCALAR and multiplies, and
   the unevaluated result reads downstream as one amplitude of a state with
   the right dimension and wrong contents.  Such a state is folded through
   direct operator composition instead, which contracts through the
   ArrayContract mixing point and keeps the container's tier. *)
TensorNetworkApply[qco_QuantumCircuitOperator, qs_QuantumState, opts : OptionsPattern[]] /; (
    qs["Qudits"] > 0 && ! ArrayExplicitQ[qs["State"]] &&
    AllTrue[qco["Flatten"]["NormalOperators"], QuantumOperatorQ[#] && #["VectorQ"] &]
) := Fold[
    #2[#1] &,
    QuantumOperator[qs, {qco["Sort"]["FullInputOrder"]}],
    qco["Flatten"]["NormalOperators"]
]["State"]

TensorNetworkApply[qco_QuantumCircuitOperator, qs_QuantumState, opts : OptionsPattern[]] := Block[{
    circuit = qco, res
},
    If[ qs["Qudits"] > 0,
        circuit = QuantumCircuitOperator[<|
            "Elements" -> Join[QuantumCircuitOperator[{qs -> circuit["FullInputOrder"]}]["Elements"], circuit["Elements"]],
            "Label" -> None
        |>]
    ];
    res = TensorNetworkCompile[circuit, opts];
    Which[
        QuantumMeasurementOperatorQ[res],
        If[ContainsAll[res["OutputOrder"], res["TargetOrder"]], QuantumMeasurement[res], res],
        QuantumOperatorQ[res],
        res["State"],
        True,
        res
    ]
]


TensorNetworkQuantumCircuit[tn_ ? TensorNetworkGraphQ] := QuantumCircuitOperator @ MapThread[{label, tensor, indices} |->
    With[{
        order = Lookup[GroupBy[indices, Head -> Last], {Superscript, Subscript}, {}]
    },
        QuantumOperator[
            QuantumState[Flatten[tensor]]["SplitDual", Length[order[[1]]]],
            order,
            "Label" -> label
        ]
    ] // Replace[label, {Subscript["Measurement", target___] :> (QuantumMeasurementOperator[#, {target}] &), _ -> Identity}],
    AnnotationValue[{tn, Developer`FromPackedArray[VertexList[tn]]}, #] & /@ {VertexLabels, "Tensor", "Index"}
]
