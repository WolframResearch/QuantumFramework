(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECStabilizerGroupLimit]

PackageScope[codeStabilizerGroup]
PackageScope[codeWeightEnumerator]
PackageScope[codeSignedWeightEnumerator]
PackageScope[codeDualWeightEnumerator]
PackageScope[codeCodespaceProbability]


(* WEIGHT ENUMERATORS (Got26 sec. 7.4.1-7.4.2).  A_j is the number of stabilizer elements of
   weight j and B_j that of normalizer elements (Props. 7.5, 7.6).  The code has distance d if
   and only if A_j = B_j for j < d (Theorem 7.7(c)).  B follows from A, without listing the
   2^(n+k) elements of the normalizer, by the quantum MacWilliams identity (Thm 7.8)

       B(x) = (K / 2^n) (1 + 3x)^n A((1 - x) / (1 + 3x)).

   WITH SIGNS.  The probability that n copies of a one-qubit state are found in the code space is
   (sec. 13.4, eq. 13.36)

       tr[rho^(x)n Pi] = 2^-(n-k) Sum_{M in S} phase(M) Prod_q tr(rho M_q).

   The book drops phase(M), since every element of the 5-qubit code's stabilizer has the sign +1.
   In general it is needed, so "SignedWeightEnumerator" is Sum phase(M) x^wt M, and
   "CodespaceProbability" gives the trace for any one-qubit state without a 2^n matrix.

   The group is listed once for each code, and $QECStabilizerGroupLimit bounds its size. *)

$QECStabilizerGroupLimit::usage = "$QECStabilizerGroupLimit is the largest stabilizer group, in elements, that a code enumerates to compute its weight enumerators and code-space probabilities.";

$QECStabilizerGroupLimit = 2^20;

QECCode::groupbig = "The stabilizer group has 2^`1` elements, above $QECStabilizerGroupLimit = `2`. Raise the limit to enumerate it.";
QECCode::blochstate = "`1` is not a one-qubit state. Give a one-qubit QuantumState that is not zero, or a Bloch vector {x, y, z} of real numbers with length at most 1.";


(* ---- the group ---- *)

(* Every element of S as a row with its true phase: each generator doubles the list.
   2^(n-k) products, no search. *)
codeStabilizerGroup[a_Association] := qecMemoKey[codeStabilizerGroup[a]] = Fold[
    Function[{elements, g}, Join[elements, pauliProduct[#, g] & /@ elements]],
    {pauliIdentity[a["Qubits"]]},
    codeVectors[a]
]

stabilizerGroupAllowedQ[a_Association] := 2^codeStabilizerCount[a] <= $QECStabilizerGroupLimit

(* Hermitian elements only have phase 0 or 2; i^e is then +1 or -1. *)
rowSigns[rows_List] := I^rows[[All, -1]]


(* ---- the three enumerators, as coefficient lists {c_0, ..., c_n} ---- *)

codeWeightEnumerator[a_Association] := BinCounts[rowWeight[codeStabilizerGroup[a]], {0, a["Qubits"] + 1, 1}]

codeSignedWeightEnumerator[a_Association] := With[
    {rows = codeStabilizerGroup[a]},
    {w = rowWeight[rows], s = rowSigns[rows]},
    Total[Pick[s, w, #]] & /@ Range[0, a["Qubits"]]
]

(* The MacWilliams identity, applied to A.  Exact integers come out because the
   identity is exact; Expand is enough, no simplification is guessed at. *)
codeDualWeightEnumerator[a_Association] := With[
    {n = a["Qubits"], k = codeLogicalQubits[a], x = \[FormalX]},
    CoefficientList[
        Expand[Together[2^k / 2^n (1 + 3 x)^n enumeratorPolynomial[codeWeightEnumerator[a], (1 - x) / (1 + 3 x)]]],
        x,
        n + 1
    ]
]

enumeratorPolynomial[coeffs_List, x_] := coeffs . x^Range[0, Length[coeffs] - 1]


(* ---- the probability that n copies of a state land in the code space ---- *)

(* The Pauli matrices are written in the computational basis, so the state is read there,
   whatever basis it carries, and divided by its trace.  A Bloch vector is real and no longer
   than one.  Decimals rounded in the seventh digit can make that of a pure state longer; it is
   then taken with length one.  A vector with symbols is taken as it is. *)
blochVector[s_Wolfram`QuantumFramework`QuantumState] /; s["Qudits"] === 1 && s["Dimensions"] === {2} := With[
    {rho = Normal[s["Computational"]["DensityMatrix"]]},
    If[PossibleZeroQ[Tr[rho]], $Failed, blochVector[Simplify[Tr[rho . PauliMatrix[#]] / Tr[rho] & /@ {1, 2, 3}]]]
]
blochVector[r : {_, _, _}] /; ! VectorQ[r, NumericQ] := r
blochVector[r : {_, _, _}] /; Im[r] == {0, 0, 0} && r . r <= 1 + If[Precision[r] === Infinity, 0, 10^-6] := r / Max[1, Norm[r]]
blochVector[_] := $Failed

(* tr[rho^(x)n Pi] = 2^-(n-k) Sum_M sign(M) Prod_q r_(M_q), with r_I = 1, r_X = x,
   r_Y = y, r_Z = z.  The row stores E(x, z) = i^(x z) X^x Z^z, which for x = z = 1 is
   Y itself, so the letter is read straight off the two bits. *)
codeCodespaceProbability[a_Association, r_List] := With[
    {rows = codeStabilizerGroup[a],
     letter = AssociationThread[Values[$pauliLetterXZ] -> Prepend[r, 1]]},
    Simplify[
        Total[MapThread[#2 Times @@ Lookup[letter, Transpose[xzParts[#1]]] &, {rows, rowSigns[rows]}]] / Length[rows]
    ]
]


(* ---- properties ---- *)

(* The enumerators, refused when the stabilizer group is too big to list. *)
QECCode[a_Association]["WeightEnumerator"] := groupProperty[a, "WeightEnumerator"]
QECCode[a_Association]["WeightEnumerator", x_] := groupProperty[a, "WeightEnumerator", x]
QECCode[a_Association]["SignedWeightEnumerator"] := groupProperty[a, "SignedWeightEnumerator"]
QECCode[a_Association]["SignedWeightEnumerator", x_] := groupProperty[a, "SignedWeightEnumerator", x]
QECCode[a_Association]["DualWeightEnumerator"] := groupProperty[a, "DualWeightEnumerator"]
QECCode[a_Association]["DualWeightEnumerator", x_] := groupProperty[a, "DualWeightEnumerator", x]

groupProperty[a_Association, prop_String, args___] := If[
    stabilizerGroupAllowedQ[a],
    enumerator[a, prop, args],
    qecMessageFailure[QECCode::groupbig, codeStabilizerCount[a], $QECStabilizerGroupLimit]
]

(* the coefficients, or with a variable the polynomial *)
enumerator[a_, "WeightEnumerator"] := codeWeightEnumerator[a]
enumerator[a_, "SignedWeightEnumerator"] := codeSignedWeightEnumerator[a]
enumerator[a_, "DualWeightEnumerator"] := codeDualWeightEnumerator[a]
enumerator[a_, prop_String, x_] := enumeratorPolynomial[enumerator[a, prop], x]

QECCode[a_Association]["CodespaceProbability", state_] := With[{r = blochVector[state]},
    Which[
        FailureQ[r], qecMessageFailure[QECCode::blochstate, state],
        ! stabilizerGroupAllowedQ[a], qecMessageFailure[QECCode::groupbig, codeStabilizerCount[a], $QECStabilizerGroupLimit],
        True, codeCodespaceProbability[a, r]
    ]
]
