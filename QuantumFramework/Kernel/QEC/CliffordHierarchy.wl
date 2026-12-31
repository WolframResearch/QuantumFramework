(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[cliffordHierarchyLevel]
PackageScope[cliffordHierarchyMemberQ]
PackageScope[proportionalToPauliQ]
PackageScope[hierarchyPaulis]


(* THE CLIFFORD HIERARCHY (Got26 sec. 13.2.2, Def 13.1, eqs. 13.2-13.11).

       C_1 = the Pauli group,    C_k = { U : U P U^dagger in C_(k-1) for every Pauli P }

   C_2 is the Clifford group, and C_3 contains the gates that a magic state and Cliffords can
   teleport (T, Toffoli, CCZ, controlled-S).  The level of a gate is the least k with U in C_k.

   The definition is applied recursively to the matrix.  A Pauli X^x Z^z has one nonzero entry in
   each column, at row i XOR x, so the first row gives x, and U X^x has to be diagonal with the
   signs (-1)^(z.i) of some z.  Global phases are ignored.  For k <= 3 the 2n generators X_j, Z_j
   are enough, because C_1 and C_2 are groups.  C_3 is not, so from k = 4 on every Pauli is
   checked, at a cost of 4^n for each level.  A gate in no level would never stop, hence
   "MaxLevel".

   Exact entries are compared exactly, machine numbers within Chop's tolerance, and numbers of
   stated precision to their digits.

   QuantumOperator[...]["CliffordHierarchyLevel"] asks for the level.  It is 1 for a Pauli, 2 for a Clifford
   gate, 3 for T, Toffoli, CCZ or controlled-S, and so on.  If the gate is in no level up to
   "MaxLevel" (default 4), the result is Missing["AboveLevel", max]. *)


Wolfram`QuantumFramework`QuantumOperator::cliffordlevel = "Only a unitary operator on qubits has a level in the Clifford hierarchy.";

Options[cliffordHierarchyLevel] = {"MaxLevel" -> 4};


(* ---- the input, as an exact unitary matrix on n qubits ---- *)

(* The levels are defined by the Paulis of n qubits, so an operator has to act on qubits:
   a four-level system is not two of them. *)
gateMatrix[op_Wolfram`QuantumFramework`QuantumOperator] := If[
    MatchQ[op["InputDimensions"], {2 ..}] && op["InputDimensions"] === op["OutputDimensions"],
    asRootsOfUnity[Normal[op["MatrixRepresentation"]]],
    $Failed
]

qubitUnitaryQ[m_] := SquareMatrixQ[m] && With[{d = Length[m]},
    d >= 2 && IntegerQ[Log2[d]] && AllTrue[Flatten[asRootsOfUnity[m . ConjugateTranspose[m]] - IdentityMatrix[d]], zeroQ]
]


(* Exact entries written as sums of roots of unity.  Products of products of sines and cosines grow with every
   level, and their sums that vanish are hard to recognize; expanded they are short sums. *)
asRootsOfUnity[m_List] := If[Precision[m] === Infinity, Expand[TrigToExp[m]], m]


(* ---- level 1: proportional to a Pauli ---- *)

(* Exact entries are decided exactly: those of a rotation by a rational part of Pi are algebraic numbers,
   for which the method named here proves the answer.  Machine-precision ones are decided to Chop's
   tolerance, so a numerically built gate is not refused for rounding in its last digit, and entries
   given to a stated number of digits to those digits. *)
zeroQ[x_] := PossibleZeroQ[If[Precision[x] === MachinePrecision, Chop[x], x], Method -> "ExactAlgebraics"]

(* The first nonzero entry of row 1 says which X string the matrix carries; with it
   divided out what is left has to be diagonal, and that diagonal a Z string. *)
proportionalToPauliQ[m_List] := With[{c = SelectFirst[Range[Length[m]], ! zeroQ[m[[1, #]]] &, None]},
    (* U X^x, with X^x the permutation |i> -> |i XOR x> *)
    c =!= None && diagonalPauliQ[m[[All, BitXor[Range[0, Length[m] - 1], c - 1] + 1]]]
]

diagonalPauliQ[xm_List] :=
    AllTrue[Flatten[xm - DiagonalMatrix[Diagonal[xm]]], zeroQ] && zStringQ[Diagonal[xm] / xm[[1, 1]]]

zStringQ[diag_List] := With[{d = Length[diag], n = Log2[Length[diag]]},
    (* qubit 1 is the most significant bit, so qubit j sits at 2^(n - j) *)
    {z = Boole[! zeroQ[diag[[2^(n - #) + 1]] - 1]] & /@ Range[n],
     bits = If[IntegerQ[n], Tuples[{0, 1}, n], IntegerDigits[Range[0, d - 1], 2, n]]},
    AllTrue[diag - (-1)^(bits . z), zeroQ]
]


(* ---- level k, by the definition ---- *)

hierarchyPaulis[n_Integer, k_Integer] := qecMemoKey[hierarchyPaulis[n, k]] =
    Normal[pauliRowMatrix[#]] & /@ hierarchyRows[n, k]

(* X_1..X_n then Z_1..Z_n up to level 3; every non-identity Pauli beyond *)
hierarchyRows[n_Integer, k_Integer /; k <= 3] := Append[#, 0] & /@ IdentityMatrix[2 n]
hierarchyRows[n_Integer, _Integer] := Rest[Append[#, 0] & /@ Tuples[{0, 1}, 2 n]]

cliffordHierarchyMemberQ[m_List, 1] := proportionalToPauliQ[m]

cliffordHierarchyMemberQ[m_List, k_Integer /; k >= 2] := With[{md = ConjugateTranspose[m]},
    AllTrue[hierarchyPaulis[Log2[Length[m]], k], cliffordHierarchyMemberQ[asRootsOfUnity[m . # . md], k - 1] &]
]


(* ---- the function ---- *)

cliffordHierarchyLevel[u_Wolfram`QuantumFramework`QuantumOperator, opts : OptionsPattern[]] := With[
    {m = gateMatrix[u], max = OptionValue["MaxLevel"]},
    If[ FailureQ[m] || ! qubitUnitaryQ[m],
        qecMessageFailure[Wolfram`QuantumFramework`QuantumOperator::cliffordlevel],
        Replace[SelectFirst[Range[max], cliffordHierarchyMemberQ[m, #] &, None], None -> Missing["AboveLevel", max]]
    ]
]
