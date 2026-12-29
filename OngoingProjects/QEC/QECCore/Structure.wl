(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[codeSpanData]
PackageScope[swapPermutation]
PackageScope[codeStabilizerElement]
PackageScope[codeLogicalVectors]
PackageScope[codeMinimumLogical]
PackageScope[codeTypeDistances]
PackageScope[codeCheckTypes]
PackageScope[typedChecksQ]
PackageScope[cssForm]
PackageScope[cssChecks]


(* ============================================================================ *)
(* Structure of the code: standard form, logical operators, distance.           *)
(*                                                                              *)
(* Gottesman's thesis sec. 4.1 for the standard form and the closed formulas for *)
(* the logical operators; sec. 3.2 for the distance as the minimum weight in     *)
(* N(S) \ S.  The mathematics is the prototype's, which was checked by hand;     *)
(* what changes is the bookkeeping around it.                                    *)
(* ============================================================================ *)


(* ---- membership, with signs ---- *)

(* [M | I] reduced over GF(2) gives [R | T] with R = T.M in echelon form.  T is
   what lets us name the actual product of generators behind a membership, and
   therefore its phase -- the prototype could only answer membership up to sign.
   The result is a basis gf2Reduce takes as it is: the augmented rows, with their
   pivots in the symplectic part only. *)
codeSpanData[a_Association] := qecMemoKey[codeSpanData[a]] = With[
    {red = RowReduce[Join[a["CheckMatrix"], IdentityMatrix[codeStabilizerCount[a]], 2], Modulus -> 2]},
    {red, Flatten[FirstPosition[#, 1] & /@ red[[All, ;; 2 a["Qubits"]]]]}
]

(* The stabilizer group element whose symplectic part is v, as a full Pauli row
   with its true phase, or Missing if v is not in the span. *)
codeStabilizerElement[a_Association, v_List] := With[{m = codeStabilizerCount[a]},
    (* reducing [v | 0] against [R | T] gives the residual and the generators used at once *)
    With[{rc = gf2Reduce[codeSpanData[a], Join[symplecticPart[pauliVector[v]], gf2Zero[m]]]},
        Which[
            MemberQ[Drop[rc, -m], 1], Missing["NotInStabilizerGroup"],
            FreeQ[Take[rc, -m], 1], pauliIdentity[a["Qubits"]],
            True, pauliProduct @@ Pick[codeVectors[a], Take[rc, -m], 1]
        ]
    ]
]

(* THE ONE TEST that a row is a Pauli on the qubits of the code; a failure is not. *)
codePauliQ[a_Association, v_] := ListQ[v] && pauliQubits[v] === a["Qubits"]

(* Membership in the stabilizer group proper: the symplectic part must be in the
   span AND the phase must agree.  -M for a stabilizer M is in N(S) but not in S. *)
codeStabilizerMemberQ[a_Association, p_] := With[{v = pauliVector[p]},
    codePauliQ[a, v] && Replace[codeStabilizerElement[a, v], {_Missing -> False, el_ :> phasePart[el] === phasePart[v]}]
]

(* In the normaliser but not the stabilizer group: a logical operator.  Sign is
   irrelevant here -- P and -P are logical together -- so this compares spans. *)
codeLogicalPauliQ[a_Association, p_] := With[{v = pauliVector[p]},
    codePauliQ[a, v] &&
    FreeQ[codeSyndromeVector[a, v], 1] &&
    MissingQ[codeStabilizerElement[a, v]]
]


(* ---- completion to a full stabilizer state ---- *)

(* The m code generators fix a 2^k-dimensional space; adding the k logical Z operators at
   eigenvalue +1 pins the logical zero |0...0_L> of the code's own logical basis.  They
   commute with the generators and with each other and are independent of both, by the
   standard form that gives them. *)
codeCompletedGenerators[a_Association] := Join[codeVectors[a], codeLogicalVectors[a]["Z"]]


(* ---- standard form (thesis sec. 4.1) ---- *)

(* Gaussian elimination over GF(2) with generator products as row operations and
   qubit relabelling as paired column swaps (column q and column n+q move
   together), bringing the check matrix to
       [ I  A1 A2 | B  C1 C2 ]
       [ 0  0  0  | D  I  E  ]
   and returning the qubit permutation used and r, the rank of the X block. *)
codeStandardForm[a_Association] := qecMemoKey[codeStandardForm[a]] = With[
    {n = a["Qubits"], m = codeStabilizerCount[a]},
    With[{x = standardFormBlock[{a["CheckMatrix"], Range[n], 0}, m, n, 0, 0]},
        With[{z = standardFormBlock[x, m, n, n, Last[x]]},
            <|"Matrix" -> First[z], "QubitPermutation" -> z[[2]], "XRank" -> Last[x]|>
        ]
    ]
]

(* Pivots in one half until none is left: the X half (offset 0) over all rows, then the
   Z half (offset n) below the X rank. *)
standardFormBlock[state_, m_, n_, offset_, top_] :=
    Most @ NestWhile[standardFormStep[#, m, n, offset, top] &, Append[state, False], ! Last[#] &]

(* One pivot of the elimination.  The state is {matrix, qubit permutation, pivots placed, done}.
   The next pivot is moved to the diagonal by swapping its row and its qubit (both halves),
   and its column is cleared from every other row below top. *)
standardFormStep[{mat_, perm_, t_, _}, m_, n_, offset_, top_] := Replace[firstPivot[mat, t + 1, m, t + 1, n, offset], {
    _Missing :> {mat, perm, t, True},
    {p_, c_} :> With[
        {moved = mat[[swapPermutation[m, {{p, t + 1}}], swapPermutation[2 n, {{t + 1, c}, {n + t + 1, n + c}}]]]},
        {
            MapIndexed[
                If[First[#2] =!= t + 1 && First[#2] > top && #1[[offset + t + 1]] == 1, BitXor[#1, moved[[t + 1]]], #1] &,
                moved
            ],
            perm[[swapPermutation[n, {{t + 1, c}}]]],
            t + 1,
            False
        }
    ]
}]

(* The permutation of 1..len that swaps each pair in pairs. *)
swapPermutation[len_, pairs_] := ReplacePart[Range[len], Catenate[{#1 -> #2, #2 -> #1} & @@@ pairs]]

(* First {row, column} with a 1, scanning columns outermost as the thesis procedure
   requires; offset selects the X half (0) or the Z half (n).  Transposing the block
   makes FirstPosition scan column by column. *)
firstPivot[mat_, rowFrom_, rowTo_, colFrom_, colTo_, offset_] := Replace[
    FirstPosition[Transpose[mat[[rowFrom ;; rowTo, offset + colFrom ;; offset + colTo]]], 1, Missing["NoPivot"], {2}],
    {c_, i_} :> {rowFrom + i - 1, colFrom + c - 1}
]


(* ---- logical operators (thesis sec. 4.1, closed form on the standard form) ---- *)

(* Xbar = (0 E^T I | E^T C1^T + C2^T 0 0),  Zbar = (0 0 0 | A2^T 0 I), then undo
   the qubit permutation the standard form introduced. *)
codeLogicalVectors[a_Association] /; codeLogicalQubits[a] === 0 := <|"X" -> {}, "Z" -> {}|>

(* Undoing the qubit permutation is indexing by its inverse, Ordering[perm]. *)
codeLogicalVectors[a_Association] := qecMemoKey[codeLogicalVectors[a]] = With[
    {n = a["Qubits"], m = codeStabilizerCount[a], k = codeLogicalQubits[a], sf = codeStandardForm[a]},
    With[{mat = sf["Matrix"], r = sf["XRank"], mid = m - sf["XRank"], inv = Ordering[sf["QubitPermutation"]]},
        With[{
            a2 = mat[[1 ;; r, r + mid + 1 ;; n]],
            c1 = mat[[1 ;; r, n + r + 1 ;; n + r + mid]],
            c2 = mat[[1 ;; r, n + r + mid + 1 ;; 2 n]],
            e = mat[[r + 1 ;; m, n + r + mid + 1 ;; 2 n]],
            unpermute = Append[Catenate[Partition[#, n][[All, inv]]], 0] &
        },
            <|
                "X" -> Table[unpermute @ Join[gf2Zero[r], e[[All, i]], IdentityMatrix[k][[i]],
                    Table[Mod[c1[[j]] . e[[All, i]] + c2[[j, i]], 2], {j, r}], gf2Zero[mid + k]], {i, k}],
                "Z" -> Table[unpermute @ Join[gf2Zero[n], a2[[All, i]], gf2Zero[mid], IdentityMatrix[k][[i]]], {i, k}]
            |>
        ]
    ]
]

codeLogicalOperators[a_Association] := Map[pauliString, codeLogicalVectors[a], {2}]


(* ---- distance ---- *)

(* The minimum weight over N(S) \ S, with its witness.
   Two things the prototype did not do.  First, the logical operators from the
   standard form are themselves in N(S) \ S, so their minimum weight is an upper
   bound and the search never has to run past it -- on the Steane code that stops
   the scan at weight 3 instead of walking to 7.  Second, the syndromes of a whole
   weight class are computed as one matrix product rather than one call per
   candidate, and only the zero-syndrome survivors are tested for membership. *)
codeMinimumLogical[a_Association] /; codeLogicalQubits[a] === 0 := {Infinity, Missing["NoLogicalOperators"]}

codeMinimumLogical[a_Association] := qecMemoKey[codeMinimumLogical[a]] =
    minimumLogical[a, Catenate[Values[codeLogicalVectors[a]]], $oneQubitPaulis]

(* The distances of a CSS code against X errors alone and against Z errors alone; the distance is
   the smaller one. *)
codeTypeDistances[a_Association] := With[{css = cssForm[a]}, {typeDistance[css, "X", "Z"], typeDistance[css, "Z", "X"]}]

(* Errors of one type are seen by the checks of the other.  Where every qubit is in at most two of
   these, an error that no check sees is a set of closed paths through the checks and the
   boundary, a step for each qubit; otherwise the weights are searched from one up. *)
typeDistance[a_Association, type_, other_] := With[{checks = cssChecks[a, other], known = codeLogicalVectors[a]},
    If[ Max[0, Total[checks]] <= 2,
        Min[shortestOddPath[checks, #] & /@ xzParts[known[other]][[other /. {"X" -> 1, "Z" -> 2}]]],
        First[minimumLogical[a, known[type], {type /. {"X" -> {1, 0}, "Z" -> {0, 1}}}]]]
]

(* The fewest qubits on a closed path that meets a logical operator an odd number of times: the
   distance between the two copies of a check, where a qubit of that operator leads from one copy
   of the checks to the other. *)
shortestOddPath[checks_List, logical_List] := With[{m = Length[checks] + 1, n = Length[logical]},
    {ends = If[m === 1, ConstantArray[{1, 1}, n], PadRight[Flatten[Position[#, 1]], 2, m] & /@ Transpose[checks]]},
    {graph = Graph[Range[2 m], DeleteDuplicates[Catenate[MapThread[
        {UndirectedEdge[#1[[1]], #1[[2]] + m #2], UndirectedEdge[#1[[1]] + m, #1[[2]] + m (1 - #2)]} &, {ends, logical}]]]]},
    Min[GraphDistance[graph, #, # + m] & /@ DeleteDuplicates[Pick[ends[[All, 1]], logical, 1]]]]

(* the search among the operators made of the given one-qubit Paulis *)
minimumLogical[a_Association, known_List, paulis_List] := With[
    {witness = First[MinimalBy[known, pauliWeight]]},
    With[{bound = pauliWeight[witness]},
        Replace[
            NestWhile[{First[#] + 1, lowWeightLogical[a, First[#] + 1, paulis]} &, {0, Missing[]}, MissingQ[Last[#]] && First[#] < bound - 1 &],
            {{_, _Missing} :> {bound, witness}, found_ :> found}
        ]
    ]
]

(* A logical operator of weight exactly w, or Missing: the zero-syndrome candidates of
   that weight, as one matrix product, then the first outside the stabilizer group. *)
lowWeightLogical[a_Association, w_Integer, paulis_List] := With[{candidates = weightKVectors[a["Qubits"], w, paulis]},
    SelectFirst[
        Pick[candidates, Total[codeSyndromes[a, candidates], {2}], 0],
        MissingQ[codeStabilizerElement[a, #]] &
    ]
]

codeDistance[a_Association] := First[codeMinimumLogical[a]]

codeMinimumWeightLogical[a_Association] := Replace[Last[codeMinimumLogical[a]], v_List :> pauliString[v]]


(* ---- CSS ---- *)

(* The type of each generator, in their order: "X" when it has no Z part, "Z" when it has
   no X part, None when it mixes them.  The generators are the checks that are measured. *)
codeCheckTypes[a_Association] := checkType[Total[xzParts[#], {2}]] & /@ a["CheckMatrix"]

checkType[{_, 0}] := "X"
checkType[{0, _}] := "Z"
checkType[_] := None

(* Whether every measured check has a type, which a calculation that reads the results of
   one type needs. *)
typedChecksQ[a_Association] := FreeQ[codeCheckTypes[a], None]

(* THE CODE WITH X CHECKS AND Z CHECKS.  A code is CSS when its stabilizer group is generated
   by its elements without a Z part and its elements without an X part, whatever generators
   were given: YYYY and ZZZZ generate the same group as XXXX and ZZZZ.  The constructions that
   need the two kinds apart take the code from here: as it was given when each generator has a
   type, and otherwise with the row-reduced generators of the two kinds, which carry the signs
   they have in the group.  Missing when the two kinds do not generate the group. *)
cssForm[a_Association ? typedChecksQ] := a

cssForm[a_Association] := qecMemoKey[cssForm[a]] = With[{parts = xzParts[a["CheckMatrix"]]},
    {x = pureRows[parts], z = pureRows[Reverse[parts]]},
    If[ Length[x] + Length[z] < codeStabilizerCount[a],
        Missing["NotCSS"],
        rowsCode[codeStabilizerElement[a, Append[#, 0]] & /@ Join[Join[#, 0 #] & /@ x, Join[0 #, #] & /@ z]]
    ]
]

(* the products of generators in which the second half cancels, as a reduced basis of what is
   left in the first half *)
pureRows[{kept_, cancelled_}] := Replace[gf2NullSpace[Transpose[cancelled]],
    products : {__} :> First[gf2Basis[Mod[products . kept, 2]]]]

codeCSSQ[a_Association] := ! MissingQ[cssForm[a]]

(* The X parts of the X checks, or the Z parts of the Z checks, of a code in that form. *)
cssChecks[a_Association, type : "X" | "Z"] :=
    Pick[xzParts[a["CheckMatrix"]][[type /. {"X" -> 1, "Z" -> 2}]], codeCheckTypes[a], type]
