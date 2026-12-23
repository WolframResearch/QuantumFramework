(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[QECConcatenate]
PackageExport[QECRemoveQubit]
PackageExport[QECPasteCodes]

PackageScope[pauliTensor]
PackageScope[embedPauli]


(* ============================================================================ *)
(* Constructions that build codes out of codes.                                 *)
(* Gottesman thesis sec. 3.5 (concatenation, qubit removal, pasting) and sec.    *)
(* 8.6 / QECC book ch. 5 (CSS).                                                 *)
(*                                                                              *)
(* All of these are row operations and block embeddings on Pauli rows, and here  *)
(* they carry phases through: a generator product is taken with pauliProduct  *)
(* instead of adding symplectic vectors and discarding the sign.  It matters     *)
(* because S and -S are different codes, and the prototype's string surgery      *)
(* silently dropped the distinction.                                            *)
(* ============================================================================ *)


(* ---- block algebra on rows ---- *)

(* Tensor product of Paulis on disjoint registers: the halves concatenate and the
   phases add, because the factors act on different qubits and so commute. *)
pauliTensor[u_List, v_List] := With[{a = xzParts[u], b = xzParts[v]},
    Join[First[a], First[b], Last[a], Last[b], {Mod[Last[u] + Last[v], 4]}]
]

pauliTensor[u_List, v_List, rest__List] := Fold[pauliTensor, u, {v, rest}]

(* v placed on qubits before+1 .. before+n of a register with `after` more qubits. *)
embedPauli[v_List, before_Integer, after_Integer] :=
    pauliTensor[pauliIdentity[before], v, pauliIdentity[after]]


(* ---- CSS ---- *)

QECCode::cssdims = "HX and HZ must have the same number of columns (qubits).";
QECCode::cssorth = "HX and HZ must satisfy HX.Transpose[HZ] = 0 (mod 2) so that X-type and Z-type stabilizers commute.";

QECCode["CSS"[hx_ ? MatrixQ, hz_ ? MatrixQ]] := Which[
    Last[Dimensions[hx]] =!= Last[Dimensions[hz]], qecFailure["InvalidArguments", QECCode::cssdims],
    MemberQ[Mod[hx . Transpose[hz], 2], 1, {2}], qecFailure["InvalidArguments", QECCode::cssorth],
    True, With[{zeros = gf2Zero[Last[Dimensions[hx]]]},
        QECCode[Join[Join[#, zeros, {0}] & /@ hx, Join[zeros, #, {0}] & /@ hz]]
    ]
]

QECCode["CSS"[h_ ? MatrixQ]] := QECCode["CSS"[h, h]]


(* ---- tensor product ---- *)

(* Two codes side by side, each on its own qubits: the framework's QuantumTensorProduct,
   which already joins bases, states, operators and channels, joins codes too.  The
   check matrix is block diagonal, the parameters are [[n1 + n2, k1 + k2, min(d1, d2)]],
   and an extraction order carries over when both codes have one.  The rule hangs on
   QECCode (an upvalue), so the framework's own definitions of QuantumTensorProduct are
   left as they are; with three or more codes the framework folds them pairwise. *)
QECCode /: Wolfram`QuantumFramework`QuantumTensorProduct[QECCode[a1_Association], QECCode[a2_Association]] := Replace[
    QECCode[Join[
        pauliTensor[#, pauliIdentity[a2["Qubits"]]] & /@ codeVectors[a1],
        pauliTensor[pauliIdentity[a1["Qubits"]], #] & /@ codeVectors[a2]
    ]],
    QECCode[a_Association] /; KeyExistsQ[a1, "CheckOrder"] && KeyExistsQ[a2, "CheckOrder"] :>
        QECCode[Append[a, "CheckOrder" -> Join[a1["CheckOrder"], a2["CheckOrder"] + a1["Qubits"]]]]
]


(* ---- concatenation ---- *)

QECConcatenate::usage = "QECConcatenate[outer, inner] concatenates two codes, re-encoding each qubit of the outer code with the inner code. An [[n1,k,d1]] outer and an [[n2,1,d2]] inner give an [[n1 n2, k, d1 d2]] code.";

QECConcatenate::inner = "The inner code must encode exactly one logical qubit.";

QECConcatenate[QECCode[outer_Association], QECCode[inner_Association]] := If[
    codeLogicalQubits[inner] =!= 1,
    qecMessageFailure[QECConcatenate::inner],
    With[
        {n1 = outer["Qubits"], n2 = inner["Qubits"],
         xbar = First[codeLogicalVectors[inner]["X"]], zbar = First[codeLogicalVectors[inner]["Z"]]},
        (* One qubit of the outer code becomes one inner block: I is the identity on
           the block, X and Z become the inner logical operators, and Y = i X Z becomes
           i Xbar Zbar, which is Hermitian again because Xbar and Zbar anticommute. *)
        {translate = <|
            {0, 0} -> pauliIdentity[n2], {1, 0} -> xbar, {0, 1} -> zbar,
            {1, 1} -> MapAt[Mod[# + 1, 4] &, pauliProduct[xbar, zbar], -1]
        |>},
        QECCode[Join[
            Catenate @ Table[embedPauli[g, (b - 1) n2, (n1 - b) n2], {b, n1}, {g, codeVectors[inner]}],
            Function[g,
                MapAt[Mod[# + Last[g], 4] &, Fold[pauliTensor, Lookup[translate, Transpose[xzParts[g]]]], -1]
            ] /@ codeVectors[outer]
        ]]
    ]
]


(* ---- qubit removal ---- *)

QECRemoveQubit::usage = "QECRemoveQubit[code] removes one qubit, turning an [[n,k,d]] code into an [[n-1,k+1,d-1]] code.\nQECRemoveQubit[code, q] removes the given qubit.";

QECRemoveQubit::nopivot = "No qubit admits the removal surgery: some qubit must carry both an X-type and a Z-type generator tail.";

QECRemoveQubit::nocheck = "The code has `1` checks and removing a qubit uses up two, so none would be left: the result is the whole space of the other qubits, not a stabilizer code.";

(* Two generators are used up, so a code with no more than two has no check left. *)
QECRemoveQubit[QECCode[a_Association], ___] /; codeStabilizerCount[a] <= 2 :=
    qecMessageFailure[QECRemoveQubit::nocheck, codeStabilizerCount[a]]

(* Recombine the generators so that exactly one ends in X and one ends in Z at the
   removed qubit and all the others end in I; drop those two (they become the new
   logical pair) and truncate the rest.  Row operations are Pauli products, so the
   surviving generators keep their correct signs. *)
(* The first row (outside skip) with a 1 in column c, multiplied into every other row
   with a 1 there so that it is the only one left: {rows, that row}, or Missing. *)
eliminateColumn[rows_List, c_Integer, skip_List : {}] := Replace[
    SelectFirst[Complement[Range[Length[rows]], skip], rows[[#, c]] === 1 &],
    p_Integer :> {MapIndexed[If[First[#2] =!= p && #1[[c]] === 1, pauliProduct[#1, rows[[p]]], #1] &, rows], p}
]

removeQubitAt[a_Association, q_Integer] := With[{n = a["Qubits"]},
    Replace[eliminateColumn[codeVectors[a], q], {
        {xRows_, xrow_} :> Replace[eliminateColumn[xRows, n + q, {xrow}], {
            {zRows_, zrow_} :> QECCode[
                zRows[[Complement[Range[Length[zRows]], {xrow, zrow}], Delete[Range[2 n + 1], {{q}, {n + q}}]]]
            ],
            _ -> Missing["NoPivot"]
        }],
        _ -> Missing["NoPivot"]
    }]
]

QECRemoveQubit[QECCode[a_Association], q_Integer] :=
    Replace[removeQubitAt[a, q], Except[_QECCode] :> qecMessageFailure[QECRemoveQubit::nopivot]]

QECRemoveQubit[QECCode[a_Association]] := Replace[
    SelectFirst[Reverse[Range[a["Qubits"]]], MatchQ[removeQubitAt[a, #], _QECCode] &],
    {q_Integer :> removeQubitAt[a, q], _ :> qecMessageFailure[QECRemoveQubit::nopivot]}
]


(* ---- pasting ---- *)

QECPasteCodes::usage = "QECPasteCodes[code1, code2, solo1, solo2] pastes two codes together, keeping the first solo1 generators of code1 and the first solo2 of code2 acting alone and pairing the rest across the two blocks.";

QECPasteCodes::pairing = "Both codes must leave the same number of generators to pair: `1` against `2`.";
QECPasteCodes::solo = "Solo counts must lie between 0 and the number of generators of each code.";

QECPasteCodes[QECCode[a1_Association], QECCode[a2_Association], solo1_Integer, solo2_Integer] := With[
    {m1 = codeStabilizerCount[a1], m2 = codeStabilizerCount[a2]},
    Which[
        ! (0 <= solo1 <= m1 && 0 <= solo2 <= m2), qecMessageFailure[QECPasteCodes::solo],
        m1 - solo1 =!= m2 - solo2, qecMessageFailure[QECPasteCodes::pairing, m1 - solo1, m2 - solo2],
        True, With[{g1 = codeVectors[a1], g2 = codeVectors[a2]},
            QECCode[Join[
                pauliTensor[#, pauliIdentity[a2["Qubits"]]] & /@ Take[g1, solo1],
                pauliTensor[pauliIdentity[a1["Qubits"]], #] & /@ Take[g2, solo2],
                MapThread[pauliTensor, {Drop[g1, solo1], Drop[g2, solo2]}]
            ]]
        ]
    ]
]


(* ---- the same constructions, asked of a code ---- *)

(* Sugar, not a replacement (decision B of the redesign plan).  The constructions are
   morphisms between codes -- Cowtan-Burton -- and a function of two codes is their
   natural spelling; these let a code be asked for them as well, which is where a
   reader looking at a code's properties will look first.  The argument order is the
   function's, with the code in the first slot. *)
QECCode[a_Association]["Concatenate", inner_QECCode] := QECConcatenate[QECCode[a], inner]
QECCode[a_Association]["RemoveQubit"] := QECRemoveQubit[QECCode[a]]
QECCode[a_Association]["RemoveQubit", q_Integer] := QECRemoveQubit[QECCode[a], q]
QECCode[a_Association]["Paste", other_QECCode, solo1_Integer, solo2_Integer] :=
    QECPasteCodes[QECCode[a], other, solo1, solo2]
