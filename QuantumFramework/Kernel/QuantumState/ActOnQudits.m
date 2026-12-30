Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["actOnQudits"]
PackageScope["computationalInputs"]



(* A gate, a channel or a measurement on some qudits of a matrix state, for a basis that is not orthonormal. Those qudits
   are written in the computational basis. The others keep their numbers, which any map on the first ones acts on as it does
   in the computational basis, and act gets a state that is labelled as computational on every qudit. wires holds the wire
   of each output qudit of qs, touched the wires that are acted on, and outputs the wires of the output qudits of a
   result that is a state; a measurement has them in its own order. The qudits left alone get their basis back. Where the wires
   do not account for the qudits of the result, or the result is an operator or a channel, every qudit is written in the
   computational basis.

   A matrix that keeps its digits in nearly parallel elements would lose them to the machine numbers of a gate. It is written
   in the computational basis on every qudit, where machine numbers do hold the state, and the qudits left alone are
   written in their basis again afterwards. *)
actOnQudits[act_, qs_, wires_, touched_, outputs_] := With[{
    alone = Select[Range[qs["OutputQudits"]], ! MemberQ[touched, wires[[#]]] &],
    qb = qs["Basis"],
    keptQ = MatchQ[Precision[qs["DensityMatrix"]], _Real] && nearlyParallelQ[qs["DensityMatrix"], qs["Basis"], All]
},
    With[{result = act @ If[keptQ, qs["Computational"], computationalOn[qs, Complement[Range[qs["OutputQudits"]], alone]]]},
        Which[
            alone =!= {} && QuantumStateQ[result] && ! (SubsetQ[outputs, wires[[alone]]] && Length[outputs] == result["OutputQudits"]),
            act @ qs["Computational"],
            QuantumStateQ[result],
            basisRestored[result, qb, wires[[alone]] -> alone, outputs, keptQ],
            QuantumMeasurementQ[result],
            With[{state = basisRestored[result["State"], qb, wires[[alone]] -> alone, First @ result["Operator"]["Order"], keptQ]},
                measurementWithState[result, state]
            ],
            alone === {} && (qb["InputQudits"] == 0 || qb["Input"]["ComputationalQ"]),
            result,
            True,
            act @ qs["Computational"]
        ]
    ]
]

computationalOn[qs_, qudits_] := With[{skew = Select[qudits, ! TrueQ[qs["Output"]["Decompose"][[#]]["ComputationalQ"]] &]},
    QuantumState[
        If[ skew === {},
            qs["DensityMatrix"],
            computationalFrame[qs["DensityMatrix"], qs["Basis"], skew]
        ],
        QuantumBasis[qs["Basis"], "Output" -> QuditBasis[qs["OutputDimensions"]], "Input" -> QuditBasis[qs["InputDimensions"]]["Dual"]]
    ]
]

(* the state with the inputs whose elements are not orthonormal written in the computational basis *)
computationalInputs[qs_] := With[{skew = Select[skewQudits[qs["Basis"], All], GreaterThan[qs["OutputQudits"]]]},
    If[ skew === {},
        qs,
        QuantumState[
            If[ qs["VectorQ"],
                frameMatrix[qs["Basis"], skew] . qs["StateVector"],
                computationalFrame[qs["DensityMatrix"], qs["Basis"], skew]
            ],
            QuantumBasis[qs["Basis"], "Input" -> QuantumTensorProduct @@
                ReplacePart[qs["Input"]["Decompose"], (# - qs["OutputQudits"] -> QuditBasis[qs["Dimensions"][[#]]]["Dual"]) & /@ skew]]
        ]
    ]
]

(* The state with the bases that qb has on the given qudits, found in the result by their wires, and on the inputs. Its matrix
   holds numbers of those bases already, or is written in them when convertQ is True. *)
basisRestored[state_, qb_, wires_ -> qudits_, outputs_, convertQ_] := With[{
    old = qb["Output"]["Decompose"],
    new = state["Output"]["Decompose"]
},
    QuantumState[
        If[convertQ, state["MatrixState"], state["MatrixState"]["DensityMatrix"]],
        QuantumBasis[state["Basis"], Sequence @@ {
            If[ qudits === {},
                Nothing,
                "Output" -> QuantumTensorProduct @@ ReplacePart[new, Thread[Flatten[Position[outputs, #, {1}] & /@ wires] -> old[[qudits]]]]
            ],
            If[qb["InputQudits"] == 0, Nothing, "Input" -> qb["Input"]]
        }]
    ]
]
