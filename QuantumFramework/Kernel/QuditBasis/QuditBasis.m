Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageExport["QuditBasis"]
PackageExport["QuditName"]

PackageScope["QuditBasisQ"]
PackageScope["directSumQuditBases"]



QuditBasis::inconsistentNames = "element names should have the same length";

QuditBasis::inconsistentElements = "elements should have the same dimensions";

QuditBasis::dependentElements = "elements should be linearly independent";

QuditBasis::invalidName = "`1` is not a recognized QuditBasis constructor"
QuditBasis::invalidArgs = "QuditBasis constructor `1` did not match any rule"



quditBasisQ[QuditBasis[representations : HoldPattern[Association[({_QuditName, _Integer ? Positive} -> _) ...]]]] :=
    And @@ keyGroupBy[
        Select[representations, tensorRank[#] > 0 &],
        Last,
        Apply[Equal] @* Map[Dimensions]
    ]

quditBasisQ[___] := False


QuditBasisQ[qb : QuditBasis[_]] := System`Private`HoldValidQ[qb] || quditBasisQ[Unevaluated @ qb]

QuditBasisQ[___] := False

qb_QuditBasis /; System`Private`HoldNotValidQ[qb] && quditBasisQ[Unevaluated @ qb] := System`Private`HoldSetValid[qb]


QuditBasis[] := QuditBasis[{QuditName[]}, {1}]

QuditBasis[$QuditZero] := QuditBasis[0]

QuditBasis[{}] := QuditBasis[]

QuditBasis[qb_QuditBasis] := qb

QuditBasis[assoc_Association] /; ! AllTrue[Keys[assoc], MatchQ[{_QuditName, _Integer ? Positive}]] :=
    QuditBasis[
        KeyMap[{QuditName[#], 1} &, assoc]
    ]

QuditBasis[elements_ /; ArrayQ[elements, d_ /; d > 1, NumericQ]] := QuditBasis[Range[0, Length[elements] - 1], elements]

QuditBasis[names : {Except[_Integer | (name_String | name_String[___] /; MemberQ[$QuditBasisNames, name])] ..}] :=
    QuditBasis[names, If[Length[names] == 1, {1}, identityMatrix[Length[names]]]]

QuditBasis[names_List, elements_ ? ArrayQ] /; Length[names] == Length[elements] := QuditBasis[AssociationThread[names, Normal @ elements]]

QuditBasis[elements_Association] /; Not @ AllTrue[elements, SparseArrayQ[#] || AtomQ[#] || emptyTensorQ[#] &] :=
    QuditBasis[Map[If[AtomQ[#], #, SparseArray[#]] &, elements]]

QuditBasis[qb_ ? QuantumBasisQ] := qb["Output"]

(* tensor product of multiple parameter basis *)

QuditBasis[name_String[params_List]] /; MemberQ[$QuditBasisNames, name] :=
    Enclose[QuantumTensorProduct @@ (ConfirmBy[QuditBasis[name[#]], QuditBasisQ] & /@ params)]

QuditBasis[params_List] := Enclose[QuantumTensorProduct @@ (ConfirmBy[QuditBasis[#], QuditBasisQ] & /@ params)]


(* multiplicity *)

QuditBasis[
    name : _String | _String[PatternSequence[] | PatternSequence[Except[_List], ___]] | _Integer | _Association,
    multiplicity_Integer ? NonNegative, args___] :=
    QuditBasis[QuditBasis[name, args], multiplicity, args]

QuditBasis[dimension_Integer, multiplicity_Integer ? NonNegative] := QuditBasis[QuditBasis[dimension], multiplicity]

QuditBasis[qb_QuditBasis ? QuditBasisQ, multiplicity_Integer ? NonNegative] :=
    If[multiplicity > 0, QuantumTensorProduct[Table[qb, multiplicity]], QuditBasis[]]


(* basis cast *)

QuditBasis[source_QuditBasis, target_QuditBasis] := If[
    target["Dimension"] >= source["Dimension"],
    target["TakeDimension", source["Dimension"]],
    QuantumTensorProduct[target, source["DropDimension", target["Dimension"]]]
]

QuditBasis[source_QuditBasis -> target_QuditBasis] := QuditBasis[
    AssociationThread[Keys @ target["Representations"],
    Values @ source["Representations"]]
]


(* equality *)

QuditBasis /: Equal[qb__QuditBasis] :=
    Thread[Equal @@ (Chop @ SetPrecision[ArrayVector @ Values @ #["Canonical"]["Sort"]["Representations"], $MachinePrecision - 2] & /@ {qb})]

QuditBasis /: Unequal[qb__QuditBasis] := ! Equal[qb]


(* addition *)

QuditBasis /: Plus[qb__QuditBasis ? QuditBasisQ] := Module[{
    repr = MapIndexed[{b, i} |-> KeyValueMap[#1[[2]] -> {#1[[1]], ArrayVector @ #2, First[i]} &, b["Representations"]], {qb}],
    dims = #["Shape"] & /@ {qb},
    maxRank
},
    maxRank = Max[Length /@ dims, 1];
    dims = PadRight[#, maxRank, 1] & /@ dims;
    QuditBasis @ Association @ KeyValueMap[
        {k, vs} |-> MapThread[{QuditName[#1], k} -> #2 &] @ {
            Thread[Subscript[vs[[All, 1]], vs[[All, 3]]]],
            MapThread[
                PadRight[
                    PadLeft[
                        Replace[#1, x_ ? NumericQ :> {x}],
                        Total @ Take[dims, #2][[All, k]]
                    ],
                    Total @ dims[[All, k]]
                ] &,
                {vs[[All, 2]], vs[[All, 3]]}
            ]
        },
        Merge[repr, Identity]
    ]
]


(* direct sum *)

(* One qudit for the direct sum of the whole spaces. The elements of each basis have their own block, in the order given, and
   the number of the basis as the subscript of their names. The addition above adds the dimensions qudit by qudit instead, and
   Plus sorts the bases. *)
directSumQuditBases[qb__QuditBasis ? QuditBasisQ] := With[{
    elements = blockDiagonalMatrix[SparseArray[Transpose[#["ReducedMatrix"]]] & /@ {qb}]
},
    QuditBasis @ AssociationThread[
        Catenate @ MapIndexed[Thread[Subscript[#1["Names"], First[#2]]] &, {qb}],
        Table[elements[[n]], {n, Length[elements]}]
    ]
]


(* multiplication *)

QuditBasis /: HoldPattern[Times[qb__QuditBasis ? QuditBasisQ]] /; Length[{qb}] > 1 := QuditBasis @ Association @ Values @ Merge[
    keyGroupBy[#["Canonical"]["Representations"], Last] & /@ {qb},
    {QuantumTensorProduct[#[[All, 1, 1]]], #[[1, 1, -1]]} -> TensorProduct @@ #[[All, 2]] & /@ Tuples[Normal[#]] &
]


(* numeric function *)

QuditBasis /: (f_Symbol ? numericFunctionQ)[left : Except[_QuditBasis] ..., qb_QuditBasis, right : Except[_QuditBasis | OptionsPattern[]] ..., opts : OptionsPattern[]] :=
    Enclose @ QuditBasis[
        qb["Names"],
        ArrayReshape[
            Transpose @ ConfirmBy[
                matrixFunction[f, qb["Matrix"], {left}, {right}, opts],
                MatrixQ
            ],
            Prepend[qb["Dimension"]] @ qb["ElementDimensions"]
        ]
    ]


(* N *)

N[qb_QuditBasis, n_] := QuditBasis[N[#, n] & /@ qb["Representations"]]

SetAttributes[QuditBasis, NHoldAll]


(* simplify *)

Scan[
    (Symbol[#][qb_QuditBasis, args___] ^:= qb[#, args]) &,
    {"Simplify", "FullSimplify", "Chop", "ComplexExpand"}
]

(* other up-values *)

Inverse[qb_QuditBasis] ^:= qb["Inverse"]

Conjugate[qb_QuditBasis] ^:= qb["Conjugate"]


(* formatting *)

QuditBasis /: MakeBoxes[qb_QuditBasis /; QuditBasisQ[Unevaluated[qb]], format : TraditionalForm] := With[{boxes = ToBoxes[Normal /@ qb["Association"], format]},
    InterpretationBox[boxes, qb]
]

QuditBasis /: MakeBoxes[qb_QuditBasis /; QuditBasisQ[Unevaluated[qb]], format_] := With[{
    icon = If[
        qb["ElementDimension"] < 2 ^ 9,
        ComplexArrayPlot[
            Map[Replace[{x_ ? (Not @* NumericQ) :> BlockRandom[RandomComplex[], RandomSeeding -> Hash[x]], x_ :> N[x]}], qb["Matrix"], {2}],
            ImageSize -> Dynamic @ {Automatic, 3.5 CurrentValue["FontCapHeight"] / AbsoluteCurrentValue[Magnification]},
            Frame -> False,
            FrameTicks -> None
        ],
        RawBoxes @ $SparseArrayBox
    ]
},
    BoxForm`ArrangeSummaryBox["QuditBasis", qb, icon,
    {
        {
            BoxForm`SummaryItem[{"Qudits: ", qb["Qudits"]}]
        },
        {
            BoxForm`SummaryItem[{"Dimension: ", qb["Dimension"]}]
        }
    },
    {
        {
            BoxForm`SummaryItem[{"Shape: ", qb["Shape"]}]
        },
        {
            BoxForm`SummaryItem[{"Element dimensions: ", qb["ElementDimensions"]}]
        }
    },
    format,
    "Interpretable" -> Automatic
    ]
]

