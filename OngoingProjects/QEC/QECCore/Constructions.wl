(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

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


(* ---- the order of the gates of a check ---- *)

(* A check that a construction takes over unchanged is measured with its gates in the same
   order as before.  "orders" has one entry for each check of the new code: the order, or
   Automatic for a check with none of its own, which gets its qubits in increasing order. *)
keepOrders[QECCode[a_Association], orders_List] /; MemberQ[orders, _List] :=
    QECCode[Append[a, "CheckOrder" -> MapThread[Replace[#1, Automatic :> rowSupport[#2]] &, {orders, a["CheckMatrix"]}]]]
keepOrders[code_, _] := code

(* the orders of the checks of one code, placed after the first "before" qubits of the new one *)
placedOrders[a_Association, before_Integer : 0] := If[KeyExistsQ[a, "CheckOrder"],
    a["CheckOrder"] + before, ConstantArray[Automatic, codeStabilizerCount[a]]]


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
   and each check keeps the order of its gates.  The rule hangs on
   QECCode (an upvalue), so the framework's own definitions of QuantumTensorProduct are
   left as they are; with three or more codes the framework folds them pairwise. *)
QECCode /: Wolfram`QuantumFramework`QuantumTensorProduct[QECCode[a1_Association], QECCode[a2_Association]] := keepOrders[
    QECCode[Join[
        pauliTensor[#, pauliIdentity[a2["Qubits"]]] & /@ codeVectors[a1],
        pauliTensor[pauliIdentity[a1["Qubits"]], #] & /@ codeVectors[a2]
    ]],
    Join[placedOrders[a1], placedOrders[a2, a1["Qubits"]]]
]


(* ---- concatenation ---- *)

(* Each qubit of the outer code is encoded again with the inner code.  An [[n1,k,d1]] outer
   and an [[n2,1,d2]] inner code give an [[n1 n2, k]] code of distance at least d1 d2. *)
QECCode::inner = "The inner code must encode exactly one logical qubit.";

QECCode["Concatenated"[QECCode[outer_Association], QECCode[inner_Association]]] := If[
    codeLogicalQubits[inner] =!= 1,
    qecMessageFailure[QECCode::inner],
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
        keepOrders[
            QECCode[Join[
                codeVectors[blockCode[inner, n1]],
                Function[g,
                    MapAt[Mod[# + Last[g], 4] &, Fold[pauliTensor, Lookup[translate, Transpose[xzParts[g]]]], -1]
                ] /@ codeVectors[outer]
            ]],
            Join[Catenate[placedOrders[inner, #] & /@ (n2 Range[0, n1 - 1])], ConstantArray[Automatic, codeStabilizerCount[outer]]]
        ]
    ]
]


(* ---- qubit removal ---- *)

(* Removing a qubit turns an [[n,k,d]] code into an [[n-1,k+1]] code.  Its distance is at
   least d-1 when no element of the stabilizer is lighter than d; otherwise a light element
   on that qubit can become a logical operator lighter still.  With no qubit given, it is
   the last one that can be removed. *)
QECCode::nopivot = "No qubit admits the removal surgery: some qubit must carry both an X-type and a Z-type generator tail.";

QECCode::nocheck = "The code has `1` checks and removing a qubit uses up two, so none would be left: the result is the whole space of the other qubits, not a stabilizer code.";

(* Two generators are used up, so a code with no more than two has no check left. *)
QECCode["QubitRemoved"[QECCode[a_Association], _Integer | PatternSequence[]]] /; codeStabilizerCount[a] <= 2 :=
    qecMessageFailure[QECCode::nocheck, codeStabilizerCount[a]]

QECCode::noqubit = "`1` is not a qubit of this code; the qubits are 1 to `2`.";

QECCode["QubitRemoved"[QECCode[a_Association], q_Integer]] /; ! 1 <= q <= a["Qubits"] :=
    qecMessageFailure[QECCode::noqubit, q, a["Qubits"]]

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
            {zRows_, zrow_} :> With[{kept = Complement[Range[Length[zRows]], {xrow, zrow}]}, keepOrders[
                QECCode[zRows[[kept, Delete[Range[2 n + 1], {{q}, {n + q}}]]]],
                (* a generator that was not multiplied by another is the same check, on renumbered qubits *)
                MapThread[If[#1 === #2 && ListQ[#3], #3 - UnitStep[#3 - q], Automatic] &,
                    {zRows[[kept]], codeVectors[a][[kept]], placedOrders[a][[kept]]}]
            ]],
            _ -> Missing["NoPivot"]
        }],
        _ -> Missing["NoPivot"]
    }]
]

QECCode["QubitRemoved"[QECCode[a_Association], q_Integer]] :=
    Replace[removeQubitAt[a, q], Except[_QECCode] :> qecMessageFailure[QECCode::nopivot]]

QECCode["QubitRemoved"[QECCode[a_Association]]] := Replace[
    SelectFirst[Reverse[Range[a["Qubits"]]], MatchQ[removeQubitAt[a, #], _QECCode] &],
    {q_Integer :> removeQubitAt[a, q], _ :> qecMessageFailure[QECCode::nopivot]}
]


(* ---- pasting ---- *)

(* Two codes side by side: the first solo1 generators of the first and the first solo2 of
   the second act alone, and the rest are multiplied in pairs across the two blocks. *)
QECCode::pairing = "Both codes must leave the same number of generators to pair: `1` against `2`.";
QECCode::solo = "Solo counts must lie between 0 and the number of generators of each code.";

QECCode["Pasted"[QECCode[a1_Association], QECCode[a2_Association], solo1_Integer, solo2_Integer]] := With[
    {m1 = codeStabilizerCount[a1], m2 = codeStabilizerCount[a2]},
    Which[
        ! (0 <= solo1 <= m1 && 0 <= solo2 <= m2), qecMessageFailure[QECCode::solo],
        m1 - solo1 =!= m2 - solo2, qecMessageFailure[QECCode::pairing, m1 - solo1, m2 - solo2],
        True, With[{g1 = codeVectors[a1], g2 = codeVectors[a2]},
            keepOrders[
                QECCode[Join[
                    pauliTensor[#, pauliIdentity[a2["Qubits"]]] & /@ Take[g1, solo1],
                    pauliTensor[pauliIdentity[a1["Qubits"]], #] & /@ Take[g2, solo2],
                    MapThread[pauliTensor, {Drop[g1, solo1], Drop[g2, solo2]}]
                ]],
                Join[Take[placedOrders[a1], solo1], Take[placedOrders[a2, a1["Qubits"]], solo2], ConstantArray[Automatic, m1 - solo1]]
            ]
        ]
    ]
]
