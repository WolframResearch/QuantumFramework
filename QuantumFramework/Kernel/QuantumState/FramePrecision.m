Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["sequentialFrameQ"]
PackageScope["nearlyParallelQ"]
PackageScope["guarded"]
PackageScope["sameDigits"]
PackageScope["kroneckerInFrame"]
PackageScope["withEnoughDigits"]
PackageScope["nearlyParallelChangeQ"]
PackageScope["changedFrame"]
PackageScope["guardedFrame"]
PackageScope["guardedIn"]



(* The products with the frame are taken one after the other when the elements are approximate, or numeric with an
   approximate array, which keeps digits that the inner products of nearly parallel elements lose. Elements 10^-8 apart have
   components C near 10^16, which machine numbers cannot carry as a state vector: a density matrix that is bent there and
   unbent is not the same. *)
sequentialFrameQ[array_, qb_] := With[{elements = quditElements[qb]},
    Precision[elements] < Infinity || Precision[array] < Infinity && AllTrue[elements, MatrixQ[#, NumericQ] &]
]

(* In nearly parallel elements the products with the frame cancel digits. Those of an approximate array are then taken with
   many digits. An exact array in exact elements stays exact, whatever numbers the elements of the other qudits are. The
   condition number is that of the elements of all the qudits, also where an operation changes the numbers of some only: the
   array holds the numbers of the others, and loses digits to them as well. An array that has digits of its own counts in any
   elements that are not orthonormal, as a sequence of operations would use its digits up there too. *)
nearlyParallelQ[array_, qb_, qudits_, condition_ : 10 ^ 2] :=
    Precision[{array, #["ReducedMatrix"] & /@ Join[qb["Output"]["Decompose"], qb["Input"]["Decompose"]]}] < Infinity &&
        ArrayQ[array, _, NumericQ] && With[{skew = skewQudits[qb, qudits]},
            skew =!= {} && With[{elements = quditElements[qb][[skew]]},
                Precision[{array, elements}] < Infinity && AllTrue[elements, MatrixQ[#, NumericQ] &] &&
                    (MatchQ[Precision[array], _Real] || TrueQ[elementsCondition[{qb}] > condition])
            ]
        ]

(* The ratio of the largest to the smallest singular value of the matrix of the elements of all the qudits, those without
   numeric elements left out, for the bases given. Elements that 60 digits do not tell apart are read with more. *)
elementsCondition[bases_] := Times @@ (matrixCondition /@ Select[skewElements[# -> All & /@ bases], MatrixQ[#, NumericQ] &])

matrixCondition[w_, digits_ : 60] := With[{values = SingularValueList[SetPrecision[w, digits], Tolerance -> 0]},
    Which[
        Length[values] == Length[w] && Last[values] > 0 && Precision[Last[values]] > 1, First[values] / Last[values],
        digits > 1000, 10 ^ digits,
        True, matrixCondition[w, 2 digits]
    ]
]

(* Nearly parallel elements with the condition number c give a state entries up to c^4 times larger than those it has in the
   computational basis, after a split or a transpose. Machine numbers, which carry 16 digits, then keep no digits of the
   state, and the operation that leads back cannot restore them. A result that machine numbers do not hold is therefore
   kept with 20 digits beyond those c^4 takes away. The digits that an operation cancels are made up again in the next one,
   which reads its input with at least 60 digits, as it reads machine numbers: a long sequence of operations does
   not use them up.

   guarded gives f of the function that reads a number with many digits, for an f that acts on the given array and on the
   elements in frames, a list of rules from a basis to qudits of it. Machine numbers give machine numbers, those below their
   range 0. An array with more digits gives a result with more digits. *)
guarded[f_, array_, frames_] := With[{x = manyDigits[f, array, frames]}, If[machineInputQ[array, frames], machineRounded[x], x]]

manyDigits[f_, array_, frames_] := With[{goal = keptDigits[Keys[frames]]},
    withEnoughDigits[digits |-> f[SetPrecision[#, digits] &], Max[60, goal + 20, Ceiling[Cases[Precision /@ {array, skewElements[frames]}, _Real]]], goal]
]

keptDigits[bases_] := 20 + Ceiling[4 Log10[elementsCondition[bases]]]

machineInputQ[array_, frames_] := Precision[array] === MachinePrecision ||
    Precision[array] === Infinity && Precision[skewElements[frames]] === MachinePrecision

skewElements[frames_] := Join @@ KeyValueMap[quditElements[#1][[skewQudits[#1, #2]]] &, Association[frames]]

machineRounded[x_] := N @ Chop[x, 2 ^ -1022]

(* The state vector or the matrix d of the basis old in the basis new, where one of the two has nearly parallel elements. The
   products of an array with many digits are taken with as many also between elements that machine numbers do well in, as
   approximate elements would round it. *)
nearlyParallelChangeQ[d_, old_, new_] := nearlyParallelQ[d, old, All, 10 ^ 5] || nearlyParallelQ[d, new, All, 10 ^ 5]

changedFrame[v_ ? VectorQ, old_, new_] := With[{
    f = read |-> timesElements[
        timesElements[ArrayReshape[read[v], {1, Length[v]}], old, Range[old["Qudits"]], Transpose, read],
        new, Range[new["Qudits"]], Transpose @* MatrixInverse, read
    ],
    frames = {old -> All, new -> All}
},
    With[{x = First @ manyDigits[f, v, frames]}, {m = machineRounded[x]},
        If[machineInputQ[v, frames] && vectorHeldByMachineNumbersQ[m, x, new], m, x]
    ]
]

changedFrame[d_, old_, new_] := guardedIn[
    read |-> conjugatedByElements[
        conjugatedByElements[read[d], old, Range[old["Qudits"]], Identity, MatrixInverse, read],
        new, Range[new["Qudits"]], MatrixInverse, Identity, read
    ],
    d, {old -> All, new -> All}, new -> All, MatrixInverse
]

guardedFrame[qb_, qudits_, f_ : Identity] := frameMatrix[qb, skewQudits[qb, qudits], f, SetPrecision[#, 60] &]

(* f[digits], or f of twice as many digits until goal digits are left of the largest entry of the result. A result that is 0
   is never left with any, and is returned at the end. *)
withEnoughDigits[f_, digits_ : 60, goal_ : 20] := With[{x = f[digits]},
    If[ digits > 1000 + goal || TrueQ[Max[Abs[x]] > 0] && Accuracy[Normal[x] / Max[Abs[x]]] > goal,
        x,
        withEnoughDigits[f, 2 digits, goal]
    ]
]

(* guarded[f, array, frames] for a matrix f that is stored in the elements of the given qudits of the basis qb, where it
   stands for W . f . g[W], g being MatrixInverse for a matrix state and ConjugateTranspose for the components C. The
   result for machine numbers is rounded to machine numbers only where they hold that matrix to 10^-8 of its largest entry,
   and keeps its digits otherwise. A split or a transpose leaves the components C as they are and exchanges W for W^-1^T on
   some qudits, which makes another matrix of them. The rounded result has to hold that one too, with the exchange on all
   the qudits and, up to 2^6 dimensions, on each one of them. *)
guardedIn[f_, array_, frames_, qb_ -> qudits_, g_] := With[{x = manyDigits[f, array, frames]}, {m = machineRounded[x]},
    If[machineInputQ[array, frames] && heldByMachineNumbersQ[m, x, qb, qudits, g], m, x]
]

heldByMachineNumbersQ[m_, x_, qb_, qudits_, g_] := With[{skew = skewQudits[qb, qudits], read = With[{digits = Max[60, 20 + keptDigits[{qb}]]}, SetPrecision[#, digits] &]}, {
    error = read[m] - x,
    size = {d, exchanged} |-> Max[Abs[conjugatedByElements[
        conjugatedByElements[d, qb, Complement[skew, exchanged], Identity, g, read],
        qb, exchanged,
        Transpose @* MatrixInverse,
        If[g === MatrixInverse, inverseGram[#] . Conjugate[MatrixInverse[#]] &, Conjugate @* MatrixInverse],
        read
    ]]]
},
    AllTrue[
        DeleteDuplicates @ Join[{{}, skew}, If[Length[x] <= 2 ^ 6, List /@ skew, {}]],
        TrueQ[size[error, #] <= 10 ^ -8 size[x, #]] &
    ]
]

(* the same for a state vector x, which stands for W . x *)
vectorHeldByMachineNumbersQ[m_, x_, qb_] := With[{read = With[{digits = Max[60, 20 + keptDigits[{qb}]]}, SetPrecision[#, digits] &]}, {
    size = v |-> Max[Abs[timesElements[ArrayReshape[v, {1, Length[v]}], qb, skewQudits[qb, All], Transpose, read]]]
},
    TrueQ[size[read[m] - x] <= 10 ^ -8 size[x]]
]

(* The product of two matrices, in the basis qb of the product, whose rows and columns arrange puts in the order of qb.
   Machine numbers can hold two states each and not their product, whose elements have the product of the two condition
   numbers. *)
kroneckerInFrame[pairs : {{_, _}, {_, _}}, qb_, arrange_] := With[{arrays = sameDigits[pairs]},
    If[ Precision[arrays] =!= MachinePrecision || ! AllTrue[arrays, ArrayQ[#, 2, NumericQ] &] || ! AnyTrue[arrays, nearlyParallelQ[#, qb, All, 10 ^ 4] &],
        arrange[KroneckerProduct @@ arrays],
        With[{m = arrange[KroneckerProduct @@ arrays], x = arrange[KroneckerProduct @@ (SetPrecision[#, 20 + keptDigits[{qb}]] & /@ arrays)]},
            If[heldByMachineNumbersQ[m, x, qb, All, MatrixInverse], m, x]
        ]
    ]
]

(* The first parts of the pairs {array, basis}, those with machine numbers read with many digits where another one keeps its
   digits in nearly parallel elements: a sum or a product with machine numbers would round that one to machine numbers,
   which do not hold it. A number stands for itself. *)
sameDigits[pairs : {{_, _} ..}] := With[{precisions = Precision /@ pairs[[All, 1]]}, {digits = Max[Cases[precisions, _Real]]},
    If[ MemberQ[precisions, MachinePrecision] && AnyTrue[pairs, Apply[{array, qb} |-> qb =!= None && MatchQ[Precision[array], _Real] && nearlyParallelQ[array, qb, All]]],
        MapThread[If[#2 === MachinePrecision, SetPrecision[#1, Max[60, digits]], #1] &, {pairs[[All, 1]], precisions}],
        pairs[[All, 1]]
    ]
]
