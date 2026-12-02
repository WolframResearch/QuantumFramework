(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[gf2Basis]
PackageScope[gf2Rank]
PackageScope[gf2NullSpace]
PackageScope[gf2Solve]
PackageScope[gf2Reduce]
PackageScope[gf2MemberQ]
PackageScope[gf2IndependentQ]
PackageScope[gf2Zero]
PackageScope[bitParity]
PackageScope[bitRowsToIntegers]
PackageScope[integersToBitRows]


(* ============================================================================ *)
(* Linear algebra over GF(2), written once.                                     *)
(*                                                                              *)
(* The prototype called MatrixRank[Append[rows, v], Modulus -> 2] every time it *)
(* needed to ask "is this Pauli in the stabilizer group?", re-reducing the whole *)
(* check matrix per query.  Here a matrix is reduced to a row-echelon basis once *)
(* (gf2Basis) and every later membership / residual query reduces the vector     *)
(* against that basis in O(rank * n) with no further elimination.  QECCode caches *)
(* the basis of its check matrix, so the cost is paid once per code.             *)
(*                                                                              *)
(* A "basis" here is the pair {rows, pivots}: rows is the reduced matrix with    *)
(* zero rows dropped, pivots[[i]] is the column of the leading 1 of rows[[i]].   *)
(* ============================================================================ *)

gf2Zero[n_Integer] := ConstantArray[0, n]


(* ---- reduction to an echelon basis ---- *)

gf2Basis[{}] := {{}, {}}

gf2Basis[m_ ? MatrixQ] := With[{rows = Developer`ToPackedArray @ DeleteCases[RowReduce[m, Modulus -> 2], {0 ..}]},
    {rows, Flatten[FirstPosition[#, 1] & /@ rows]}
]


gf2Rank[{}] := 0

gf2Rank[m_ ? MatrixQ] := MatrixRank[m, Modulus -> 2]


(* ---- queries against a precomputed basis ---- *)

(* Residual of v after subtracting off every basis row whose pivot v occupies. *)
gf2Reduce[{rows_, pivots_}, v_List] := Fold[
    If[#1[[Last[#2]]] == 1, BitXor[#1, First[#2]], #1] &,
    v,
    Transpose[{rows, pivots}]
]

gf2MemberQ[basis_, v_List] := FreeQ[gf2Reduce[basis, v], 1]

(* True if v is outside the span, i.e. it would extend the basis. *)
gf2IndependentQ[basis_, v_List] := ! gf2MemberQ[basis, v]


(* ---- kernel and solving ---- *)

gf2NullSpace[{}] := {}

gf2NullSpace[m_ ? MatrixQ] := NullSpace[m, Modulus -> 2]

(* One elimination of [m | b]: the system is inconsistent exactly when a reduced row
   has its leading 1 in the b column.  Otherwise the solution with every free
   variable 0 reads off the b column at the pivots.  An inconsistent system is an
   ordinary outcome here (the encoder asks whether a sign pattern is reachable), so
   it returns $Failed with no message. *)
gf2Solve[{}, b_List] := If[FreeQ[b, 1], {}, $Failed]

gf2Solve[m_ ? MatrixQ, b_List] := With[
    {c = Last[Dimensions[m]], rows = DeleteCases[RowReduce[Join[m, Transpose[{b}], 2], Modulus -> 2], {0 ..}]},
    With[{pivots = Flatten[FirstPosition[#, 1] & /@ rows]},
        If[ MemberQ[pivots, c + 1],
            $Failed,
            ReplacePart[ConstantArray[0, c], Thread[pivots -> rows[[All, -1]]]]
        ]
    ]
]


(* ---- bit vectors carried as integers, a whole list at a time ---- *)

(* Parity of the set bits of every integer in a list.  Folding each word onto its
   lower half with BitXor leaves the parity in bit 0; on a packed list of
   non-negative machine integers that is a handful of whole-list operations.  Any
   other list goes integer by integer. *)
bitParity[v_List] := With[{p = Developer`ToPackedArray[v]},
    If[ Developer`PackedArrayQ[p, Integer] && (p === {} || Min[p] >= 0),
        BitAnd[Fold[BitXor[#1, BitShiftRight[#1, #2]] &, p, {32, 16, 8, 4, 2, 1}], 1],
        Mod[DigitCount[v, 2, 1], 2]
    ]
]

(* 0/1 rows, most significant bit first, to one integer each.  Rows of up to 62
   bits are one matrix product; longer rows go row by row and give exact big
   integers. *)
bitRowsToIntegers[rows_List] := Which[
    rows === {}, {},
    MatrixQ[rows] && Last[Dimensions[rows]] === 0, ConstantArray[0, Length[rows]],
    MatrixQ[rows] && Last[Dimensions[rows]] <= 62, Normal[rows] . 2^Range[Last[Dimensions[rows]] - 1, 0, -1],
    True, If[# === {}, 0, FromDigits[#, 2]] & /@ Normal[rows]
]

(* The inverse, least significant bit first: row i holds the w low bits of the
   i-th integer, bit 0 in column 1. *)
integersToBitRows[v_List, w_Integer] := If[
    0 < w <= 62 && Developer`PackedArrayQ[Developer`ToPackedArray[v], Integer],
    Transpose[BitAnd[BitShiftRight[ConstantArray[v, w], Range[0, w - 1]], 1]],
    Reverse /@ IntegerDigits[v, 2, w]
]
