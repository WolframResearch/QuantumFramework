Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["machineSkewStateQ"]
PackageScope["guardedPurity"]
PackageScope["unitPurityQ"]
PackageScope["orthonormalFrameMatrix"]
PackageScope["exactSkewStateQ"]
PackageScope["hermitianStateType"]
PackageScope["entropyEigenvalues"]



(* Nearly parallel elements multiply the roundoff in eigenvalues that are found with machine numbers. Those of a mixture are
   read in the computational basis, where the matrix is Hermitian and values below 0 are roundoff, unless the matrix is
   diagonal as stored. *)
entropyEigenvalues[qs_] := If[
    machineSkewStateQ[qs] && ! DiagonalMatrixQ[qs["DensityMatrix"], Tolerance -> 0] && qs["MixedStateQ"],
    With[{m = N[Normal[qs["Computational"]["DensityMatrix"]]]}, Select[Re[Eigenvalues[(m + ConjugateTranspose[m]) / 2]], Positive]],
    densityMatrixEigenvalues[qs["DensityMatrix"]]
]

machineSkewStateQ[qs_] := skewMatrixStateQ[qs] && MatrixQ[qs["DensityMatrix"], NumericQ] &&
    (Precision[qs["DensityMatrix"]] === MachinePrecision || qs["Dimension"] >= 2 ^ 10) && Tr[qs["DensityMatrix"]] != 0

guardedPurity[matrix_] := withEnoughDigits[digits |-> With[{d = SetPrecision[matrix, digits]}, Total[d Transpose[d], 2] / Tr[d] ^ 2]]

(* Tr[rho^2] == Tr[rho]^2 for an exact matrix, which is the same in every frame, read with 500 digits: a mixture with a
   weight far below the error above is not pure *)
unitPurityQ[matrix_] := With[{m = SetPrecision[matrix, 500]}, Abs[Total[m Transpose[m], 2] / Tr[m] ^ 2 - 1] < 10 ^ -250]

(* The matrix of an exact state in a basis that is orthonormal on every qudit, to 35 digits of its largest entry. Nearly
   parallel elements cancel digits, and the products are then taken again with more of them. *)
orthonormalFrameMatrix[qs_, digits_] := With[{
    qb = qs["Basis"], d = SetPrecision[qs["DensityMatrix"], digits], read = SetPrecision[#, digits] &
},
    With[{m = Normal @ Transpose @ timesFrames[Transpose @ timesFrames[d, qb, All, MatrixInverse @* read], qb, All, Transpose @* read]},
        Which[
            TrueQ[Max[Abs[m]] > 0] && Accuracy[m / Max[Abs[m]]] > 35, m,
            digits < 500, orthonormalFrameMatrix[qs, 3 digits],
            True, $Failed
        ]
    ]
]

exactSkewStateQ[qs_] := qs["MatrixQ"] && MatrixQ[qs["DensityMatrix"], NumericQ] && Precision[qs["DensityMatrix"]] === Infinity &&
    skewMatrixStateQ[qs] && AllTrue[quditElements[qs["Basis"]], MatrixQ[#, NumericQ] && Precision[#] === Infinity &]

(* Whether Tr[rho^2] is Tr[rho]^2 to the given error, that of machine numbers also for a matrix with more digits, which can
   come from them. A larger defect is taken for roundoff, which nearly parallel elements
   multiply, under three conditions: the products in the purity cancel that many digits, the matrix is that of a ket within
   the roundoff of its largest entry, and the matrix in the computational basis, which roundoff leaves not quite Hermitian,
   departs from a Hermitian one by a similar amount. A mixture that is stored accurately fails the last one. The matrix of a ket v is the product of a column
   W^-1.v and a row Conjugate[v].W, so that a column and a row through the largest entry give it, and give v twice. The
   roundoff of the two is followed with 60 digits. *)
unitPurityQ[qs_, error_] := With[{d = SetPrecision[Normal[qs["DensityMatrix"]], 60]},
    With[{defect = Abs[guardedPurity[qs["DensityMatrix"]] - 1]},
        defect <= error ||
            defect <= 4 $MachineEpsilon Total[Abs[d] Transpose[Abs[d]], 2] / Abs[Tr[d]] ^ 2 && ketMatrixQ[d, qs["Basis"], error] &&
                With[{m = guardedFrame[qs["Basis"], All] . d . guardedFrame[qs["Basis"], All, Inverse]},
                    defect <= 10 Max[Abs[m - ConjugateTranspose[m]]] / Abs[Tr[d]]
                ]
    ]
]

ketMatrixQ[d_, qb_, error_] := With[{largest = Max[Abs[d]]}, With[{position = First @ Position[Abs[d], largest, {2}, 1]},
    With[{column = d[[All, Last[position]]], row = d[[First[position]]]},
        Max[Abs[d - KroneckerProduct[column, row] / Extract[d, position]]] <= error largest &&
            With[{w = guardedFrame[qb, All], inverse = Transpose[guardedFrame[qb, All, Inverse]]},
                With[{v = w . column, u = Conjugate[inverse . row], bound = error largest ConstantArray[1, Length[d]]},
                    Sqrt[Abs[1 - Abs[Conjugate[u] . v] ^ 2 / (Norm[u] Norm[v]) ^ 2]] <=
                        Min[10 ^ -6, Norm[Abs[w] . bound] / Norm[v] + Norm[Abs[inverse] . bound] / Norm[u]]
                ]
            ]
    ]
]]

(* the type of the matrix m, known to the given error relative to its trace, and type for one that is not a density matrix *)
hermitianStateType[m_, error_, type_] := With[{values = Re[Eigenvalues[(m + ConjugateTranspose[m]) / 2]], trace = Re[Tr[m]]},
    Which[
        trace <= 0 || Max[Abs[m - ConjugateTranspose[m]]] > error trace || Min[values] < - error trace, type,
        Abs[Total[(values / trace) ^ 2] - 1] <= error, "Pure",
        True, "Mixed"
    ]
]
