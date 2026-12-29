(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[pauliQ]
PackageScope[pauliVector]
PackageScope[pauliString]
PackageScope[pauliWeight]
PackageScope[pauliCommuteQ]
PackageScope[pauliProduct]
PackageScope[pauliPhase]

PackageScope[pauliQubits]
PackageScope[xzParts]
PackageScope[symplecticPart]
PackageScope[phasePart]
PackageScope[symplecticProduct]
PackageScope[pauliIdentity]
PackageScope[weightKVectors]
PackageScope[weightOneVectors]
PackageScope[$pauliLetterXZ]
PackageScope[$xzPauliLetter]
PackageScope[$oneQubitPaulis]
PackageScope[$twoQubitPaulis]
PackageScope[pauliRowMatrix]
PackageScope[rowSupport]
PackageScope[xzWeight]
PackageScope[rowWeight]
PackageScope[rowProfile]
PackageScope[swapHalves]
PackageScope[rowProducts]


(* ============================================================================ *)
(* The Pauli layer: rows of the form  {x1..xn, z1..zn, e}.                      *)
(*                                                                              *)
(* The layout is the one the stabilizer engine already uses (see PauliRow in    *)
(* Kernel/Stabilizer/Conversions.m, which returns Join[xbits, zbits, {phase}]), *)
(* so codes and the engine share a row format and the bit-packed fast path of   *)
(* Kernel/Stabilizer/Packed.m stays available to us later without a rewrite.    *)
(*                                                                              *)
(* One deliberate generalisation: the engine's phase column is a single bit,    *)
(* because a stabilizer tableau only ever holds Hermitian rows.  Here e lives   *)
(* in Z4 and means an overall factor i^e, with the per-qubit convention         *)
(*                                                                              *)
(*     E(x, z) = i^(x z) X^x Z^z    so that  E(1,1) = Y  is Hermitian.          *)
(*                                                                              *)
(* Z4 is what makes the Pauli group closed under multiplication: X.Z = -i Y is  *)
(* not expressible with a sign bit.  The prototype carried signs as a "-" prefix *)
(* parsed off the string and never multiplied Paulis at all, which is why its   *)
(* CorrectionCycle could only certify residuals up to phase.  Hermitian rows    *)
(* have even e, and e/2 is exactly the engine's phase bit.                      *)
(* ============================================================================ *)

$pauliLetterXZ = <|"I" -> {0, 0}, "X" -> {1, 0}, "Y" -> {1, 1}, "Z" -> {0, 1}|>;

$xzPauliLetter = AssociationMap[Reverse, $pauliLetterXZ];

(* The errors of one qubit, X, Y and Z, and the fifteen of two. *)
$oneQubitPaulis = Rest[Values[$pauliLetterXZ]];

$twoQubitPaulis = Rest[Tuples[Values[$pauliLetterXZ], 2]];

$phasePrefix = <|"" -> 0, "i" -> 1, "-" -> 2, "-i" -> 3|>;

$prefixPhase = AssociationMap[Reverse, $phasePrefix];


(* ---- row accessors ---- *)

pauliQubits[v_List] := (Length[v] - 1) / 2

symplecticPart[v_List] := Most[v]

phasePart[v_List] := Last[v]

pauliIdentity[n_Integer] := Append[gf2Zero[2 n], 0]

(* {x, z}: the two halves of a row (both empty for a Pauli on no qubits), or of every row
   of a matrix.  The phase entry may be left out: 2n+1 and 2n entries both mean n qubits. *)
xzParts[rows_ ? MatrixQ] := With[{n = Quotient[Last[Dimensions[rows]], 2]}, {rows[[All, 1 ;; n]], rows[[All, n + 1 ;; 2 n]]}]
xzParts[v_List] := With[{n = Quotient[Length[v], 2]}, {v[[1 ;; n]], v[[n + 1 ;; 2 n]]}]


(* ---- where a Pauli acts ---- *)

(* The rules below take one row, or a matrix of rows and answer row by row.  A qubit is
   acted on when either of its bits is 1. *)
xzWeight[x_List, z_List] := Total[BitOr[x, z], {-1}]

rowWeight[rows_List] := xzWeight @@ xzParts[rows]

rowSupport[v_List] := Flatten[Position[BitOr @@ xzParts[v], 1]]

(* {number of X, number of Y, number of Z} *)
rowProfile[rows_ ? MatrixQ] := Transpose[letterCounts @@ xzParts[rows]]
rowProfile[v_List] := letterCounts @@ xzParts[v]

letterCounts[x_List, z_List] := {Total[x (1 - z), {-1}], Total[x z, {-1}], Total[(1 - x) z, {-1}]}


(* ---- a row as a matrix ---- *)

(* i^e times the tensor product of E(x, z) = i^(x z) X^x Z^z, qubit 1 most significant,
   which is the framework's own ordering.  Sparse, since every Pauli is. *)
pauliRowMatrix[row_List] := I^Last[row] Fold[
    KroneckerProduct,
    MapThread[
        SparseArray[I^(#1 #2) MatrixPower[PauliMatrix[1], #1] . MatrixPower[PauliMatrix[3], #2]] &,
        xzParts[row]
    ]
]


(* ---- strings in, strings out ---- *)

QECCode::pauli = "`1` is not a Pauli string: expected an optional -, i or -i followed by letters I, X, Y, Z.";

QECCode::paulirow = "`1` is not a Pauli row: expected a list of an odd number of integers, {x1..xn, z1..zn, e}.";

pauliVector[s_String ? pauliQ] := First @ StringCases[s,
    StartOfString ~~ prefix : ("-i" | "-" | "i" | "") ~~ body__ :>
        Append[Flatten[Transpose[Lookup[$pauliLetterXZ, Characters[body]]]], $phasePrefix[prefix]]
]

pauliVector[s_String] := qecMessageFailure[QECCode::pauli, s]

pauliVector[v : {__Integer} ? pauliQ] := MapAt[Mod[#, 4] &, v, -1]

pauliVector[v : {__Integer}] := qecMessageFailure[QECCode::paulirow, v]

pauliVector[ps : {__String}] := pauliVector /@ ps


pauliString[v : {__Integer}] :=
    $prefixPhase[Mod[Last[v], 4]] <> StringJoin[Lookup[$xzPauliLetter, Transpose[xzParts[v]]]]

pauliString[s_String] := s

pauliString[l : {__List}] := pauliString /@ l


(* Whether p is a Pauli string or a Pauli row, checked structurally rather than by parsing and silencing the message. *)
pauliQ[s_String] := StringMatchQ[s, ("-i" | "-" | "i" | "") ~~ ("I" | "X" | "Y" | "Z") ..]

pauliQ[v : {__Integer}] := OddQ[Length[v]] && SubsetQ[{0, 1}, DeleteDuplicates[Most[v]]]

pauliQ[_] := False


(* ---- the algebra ---- *)

pauliWeight[p_] := Replace[pauliVector[p], v_List :> rowWeight[v]]


(* The symplectic form  x.z' + z.x'  mod 2: zero exactly when the two Paulis commute.
   With the halves of one of them exchanged, one dot product gives both terms. *)
swapHalves[mat_ ? MatrixQ] := RotateLeft[mat, {0, Last[Dimensions[mat]] / 2}]
swapHalves[v_List] := RotateLeft[v, Length[v] / 2]

symplecticProduct[u_List, v_List] := Mod[Most[u] . swapHalves[Most[v]], 2]

(* The same for a list of rows, with or without their phases, against a matrix whose halves
   are already exchanged: one row of products for each row, from one matrix product. *)
rowProducts[rows_List, swapped_List] := Mod[rows[[All, 1 ;; Last[Dimensions[swapped]]]] . Transpose[swapped], 2]

QECCode::paulisize = "Paulis act on different numbers of qubits.";

pauliCommuteQ[p_, q_] := With[{u = pauliVector[p], v = pauliVector[q]},
    Which[
        FailureQ[u], u,
        FailureQ[v], v,
        Length[u] =!= Length[v], qecMessageFailure[QECCode::paulisize],
        True, symplecticProduct[u, v] === 0
    ]
]

(* E(x1,z1) E(x2,z2) = i^c E(x3,z3) with x3 = x1+x2, z3 = z1+z2 mod 2 and
   c = x1 z1 + x2 z2 - x3 z3 + 2 z1 x2, summed over qubits.  Derivation: commute
   Z^z1 past X^x2 (the factor (-1)^(z1 x2)), then re-Hermitise the result. *)
pauliTimes[u_List, v_List] := With[{a = xzParts[u], b = xzParts[v]},
    With[{c = BitXor[a, b]},
        Append[
            Flatten[c],
            Mod[Last[u] + Last[v] + Total[Times @@ a + Times @@ b - Times @@ c + 2 Last[a] First[b]], 4]
        ]
    ]
]


pauliProduct[ps__] := With[{vs = pauliVector /@ {ps}},
    Which[
        AnyTrue[vs, FailureQ], SelectFirst[vs, FailureQ],
        SameQ @@ (Length /@ vs), Fold[pauliTimes, vs],
        True, qecMessageFailure[QECCode::paulisize]
    ]
]

pauliPhase[p_] := Mod[Last[pauliVector[p]], 4]


(* ---- enumeration of low-weight errors ---- *)

(* All Pauli rows of weight exactly k on n qubits, phase 0. Generated as vectors
   rather than strings: the distance search calls this on every weight. *)
weightKVectors[n_Integer, k_Integer] := weightKVectors[n, k, $oneQubitPaulis]
weightKVectors[n_Integer ? Positive, 0, _] := {pauliIdentity[n]}

weightKVectors[n_Integer ? Positive, k_Integer ? Positive, paulis_List] /; k <= n := Catenate @ Table[
    Normal @ SparseArray[Join[Thread[pos -> letters[[All, 1]]], Thread[(pos + n) -> letters[[All, 2]]]], 2 n + 1],
    {pos, Subsets[Range[n], {k}]},
    {letters, Tuples[paulis, k]}
]

weightKVectors[_Integer, _Integer, _] := {}

weightOneVectors[n_Integer ? Positive] := weightKVectors[n, 1]
