(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[cliffordGateQ]
PackageScope[gateMatrix]
PackageScope[gateTable]
PackageScope[carryBits]
PackageScope[carryPaulis]
PackageScope[carryPaulisBack]


(* ============================================================================ *)
(* What a gate does to Paulis: one table for each gate, read by every file that  *)
(* carries a Pauli through a circuit.                                           *)
(*                                                                              *)
(* A Clifford gate U takes each Pauli P of its qubits to U P U^dagger = i^e P'.  *)
(* The table is calculated from the matrix of the gate in the framework, so a    *)
(* sign is never typed.  Errors, stabilizers and logical operators are carried   *)
(* forward by U P U^dagger.  An observable is carried back by U^dagger P U,      *)
(* which is the same rule for the inverse gate.                                  *)
(*                                                                              *)
(* Without signs the rule is a matrix C of bits, whose rows are the images of    *)
(* X_1..X_k and Z_1..Z_k:  (x|z) -> (x|z) C.  Signs matter for stabilizers and   *)
(* logical operators.  An error has no use for one: a phase in front of it       *)
(* changes no result.                                                           *)
(*                                                                              *)
(* A reset and a measurement are not gates.  What they do to a parity that is    *)
(* carried back is in Circuit.wl.                                               *)
(* ============================================================================ *)

$cliffordGates = {"I", "X", "Y", "Z", "H", "S", "Sdg", "V", "Vdg", "CNOT", "CZ", "SWAP"};

cliffordGateQ[gate_] := MemberQ[$cliffordGates, gate]

$inverseGates = <|"S" -> "Sdg", "Sdg" -> "S", "V" -> "Vdg", "Vdg" -> "V"|>;

(* V is the square root of X. *)
gateMatrix[gate : "Sdg" | "Vdg"] := ConjugateTranspose[gateMatrix[$inverseGates[gate]]]
gateMatrix[gate_String] := Normal[Wolfram`QuantumFramework`QuantumOperator[gate]["MatrixRepresentation"]]

(* The table of a gate on k qubits.  A Pauli {x1..xk, z1..zk} is entry 1 + x1 + 2 x2 + 4 x3 + ...
   "Bits" holds the 2k bits of the images, one line for each bit, and "Phase" their powers of i.
   "Rows" and "Parities" are the rule without signs as sums of bits, for the bits that change. *)
gateTable[gate_ ? cliffordGateQ] := gateTable[gate] = With[{u = gateMatrix[gate]},
    {k = Log2[Length[u]]},
    {patterns = Reverse /@ Tuples[{0, 1}, 2 k]},
    {paulis = Normal[pauliRowMatrix[Append[#, 0]]] & /@ patterns},
    (* row by row the coefficients of the images: one entry in each row is a power of i, the others are 0 *)
    {images = Simplify[(Flatten[u . # . ConjugateTranspose[u]] & /@ paulis) . ConjugateTranspose[Flatten /@ paulis] / 2^k]},
    {bits = Abs[images] . patterns},
    {c = bits[[1 + 2^Range[0, 2 k - 1]]]},
    <|
        "Bits" -> Transpose[bits],
        "Phase" -> Replace[Total[images, {2}], {1 -> 0, I -> 1, -1 -> 2, -I -> 3}, {1}],
        "Rows" -> changedSums[Transpose[c]],
        "Parities" -> changedSums[c]
    |>
]

(* j -> {i, ...} for each line j that becomes the sum of the lines i, except where it stays itself *)
changedSums[m_List] := DeleteCases[MapIndexed[First[#2] -> Flatten[Position[#1, 1]] &, m], j_ -> {j_}]


(* ---- without signs ---- *)

(* The state is a list of 2n lines, one for the x bit of each of the n qubits and then one for each z
   bit.  With "Rows" the lines are the columns of a matrix of Paulis, and the gate takes P to
   U P U^dagger.  With "Parities" a line says which parities an X, or a Z, on that qubit flips, and the
   gate takes the answer after it to the answer before it.  A line is a list of bits, or one integer
   with a bit for each Pauli or parity. *)
carryBits[lines_List, {gate_, qs__Integer}, as_String] := With[{at = Join[{qs}, Length[lines] / 2 + {qs}]},
    ReplacePart[lines, at[[First[#]]] -> BitXor @@ lines[[at[[Last[#]]]]] & /@ gateTable[gate][as]]
]


(* ---- with signs ---- *)

(* The rows of a matrix of Paulis {x, z, e} carried through gates, the first gate first.  A gate is
   {name, qubit} or {name, first qubit, second qubit}, or has a list in place of each qubit and acts
   on all of them at once, as in {"CNOT", {1, 2, 3}, {4, 5, 6}}. *)
carryPaulis[{}, _] := {}
carryPaulis[rows_List, gates_List] := With[
    {end = Fold[carryStep, {Transpose[rows[[All, ;; -2]]], rows[[All, -1]]}, gates]},
    Join[Transpose[First[end]], Transpose[{Mod[Last[end], 4]}], 2]
]

(* U^dagger P U for the whole circuit U: the inverse gates from the last to the first *)
carryPaulisBack[rows_List, gates_List] :=
    carryPaulis[rows, MapAt[Lookup[$inverseGates, #, #] &, Reverse[gates], {All, 1}]]

carryStep[{lines_, e_}, {gate_, qs__}] := With[
    {table = gateTable[gate], at = Flatten[Join[{qs}, Length[lines] / 2 + {qs}]], size = Length[Flatten[{First[{qs}]}]], m = Length[e]},
    {bits = ArrayReshape[lines[[at]], {Length[table["Bits"]], size m}]},
    {entry = 1 + 2^Range[0, Length[bits] - 1] . bits},
    {
        ReplacePart[lines, Thread[at -> ArrayReshape[table["Bits"][[All, entry]], {Length[at], m}]]],
        e + Total[ArrayReshape[table["Phase"][[entry]], {size, m}]]
    }
]
