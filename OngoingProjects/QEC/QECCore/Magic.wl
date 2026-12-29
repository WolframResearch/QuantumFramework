(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[magicGate]
PackageScope[magicStateInstructions]
PackageScope[magicTestInstructions]
PackageScope[magicTestHeraldChecks]
PackageScope[$nonCliffordOps]


(* ============================================================================ *)
(* The pi/8 gate: a magic state, tested, and injected (Got26 sec. 13.3-13.4,    *)
(* figs. 13.7, 14.8b, 14.9).                                                    *)
(*                                                                              *)
(* Transversal gates are Clifford, and the Clifford group is not universal.     *)
(* The missing gate is R_pi/8 = T = diag(1, e^(i pi/4)), and it is done without  *)
(* a transversal T at all: prepare an encoded MAGIC STATE |A_L> = T_L |+_L>,     *)
(* check it, and spend it.  Spending it is fig. 13.7 -- a transversal CNOT from  *)
(* the magic block into the data, a transversal Z measurement of the data, and  *)
(* when the outcome is 1 the Clifford correction S X on the output -- so every  *)
(* gate the injection uses is one the protocol already has.                     *)
(*                                                                              *)
(* PREPARING |A_L> (fig. 14.8b) is the CSS encoder of |0_L> with one more wire:  *)
(* a qubit carrying a representative of logical X, chosen to avoid every pivot  *)
(* of the X checks, is put in T|+> = T H|0> and fanned out over that            *)
(* representative's support, which makes a|0_L> + b|1_L> from a|0> + b|1>.  For   *)
(* the 7-qubit code: 4 Hadamards, one T, 11 CNOTs, the book's counts.  It is not *)
(* fault tolerant, so the state is CHECKED rather than trusted.                 *)
(*                                                                              *)
(* TESTING it (fig. 14.9, sec. 13.4).  |A> is the +1 eigenstate of             *)
(* U = T X T^dagger, a Hermitian Clifford up to phase, so it can be measured    *)
(* with a cat state: a controlled-U from each cat qubit to its block qubit,      *)
(* broken into T^dagger = T S^dagger, CNOT, T as the book does, then the cat is   *)
(* read in X and its parity is the eigenvalue.  The run is kept when the cat's  *)
(* own checks pass and the eigenvalue is +1.  An EC step on the magic block      *)
(* comes first, because a single error on the block can fool the measurement.   *)
(*                                                                              *)
(* WHAT THE PAULI FRAME CANNOT DO.  A Pauli pushed through T is not a Pauli, so  *)
(* framePropagate refuses T, and the pi/8 exRec is counted -- bad sets, the     *)
(* book's own treatment in sec. 14.5.3 -- but not searched for malignant sets.  *)
(* Its correctness is checked instead on state vectors: the encoder makes        *)
(* exactly T_L|+_L>, and that state passes the test with certainty.             *)
(* ============================================================================ *)

$nonCliffordOps = {"T", "Tdg"};


(* ---- the magic state ---- *)

(* A logical X representative with no support on the pivots of the row-reduced X
   checks, so the fan-out never writes into a qubit the checks still need in |0>. *)
magicWire[a_Association] := qecMemoKey[magicWire[a]] = With[
    {n = a["Qubits"]},
    {basis = gf2Basis[cssChecks[a, "X"]],
     xbar = First[codeLogicalVectors[a]["X"]][[1 ;; n]]},
    Flatten @ Position[gf2Reduce[basis, xbar], 1]
]

(* T|+> (or T^dagger|+> for "Tdg") on the first qubit of that support, fanned out,
   then the X checks added as in cssZeroInstructions.  The two commute: the fan-out
   touches no pivot, and each check's CNOTs copy a pivot that nothing else writes. *)
magicStateInstructions[a_Association, offset_Integer, gate_String : "T"] := With[
    {support = magicWire[a]},
    Join[
        {{"H", offset + First[support]}, {gate, offset + First[support]}},
        Thread[{"CNOT", offset + First[support], offset + Rest[support]}],
        cssZeroInstructions[a, offset]
    ]
]


(* ---- the test ---- *)

(* The cat, its checks, the controlled-U's and the readout, on block qubits
   block + 1 .. block + n, cat qubits cat + 1 .. cat + n and one check qubit.  The
   readout is n heralds whose parity is the eigenvalue. *)
magicTestInstructions[a_Association, block_Integer, cat_Integer, check_Integer] := With[
    {n = a["Qubits"]},
    {cq = Range[cat + 1, cat + n]},
    Join[
        catInstructions[cq, check, catCheckPairs[n], 1],
        Catenate @ Table[
            {{"Sdg", block + i}, {"T", block + i}, {"CNOT", cat + i, block + i}, {"T", block + i}},
            {i, n}
        ],
        Thread[{"H", cq}],
        Thread[{"MH", cq}]
    ]
]

(* The cat's checks read zero one by one; the readout's parity must be even, i.e.
   the eigenvalue +1. *)
magicTestHeraldChecks[a_Association] := With[
    {n = a["Qubits"]},
    {k = Length[catCheckPairs[n]]},
    Join[
        Table[{{j}, {{1}}}, {j, k}],
        {{Range[k + 1, k + n], {ConstantArray[1, n]}}}
    ]
]


(* ---- which gate the construction performs ---- *)

(* "T" or "Tdg", or Missing when the construction does not work on this code.

   The correction after the injection is a transversal S, so transversal S has to be a
   logical gate, S or S^dagger; the magic state is then T|+_L> or T^dagger|+_L>, for the
   gate of the same sense.  The injection also needs the transversal CNOT to be the logical
   one, and the test has to accept the state every time. *)
magicGate[a_Association] := qecMemoKey[magicGate[a]] = With[
    {gate = If[ transversalValidQ[a, "CNOT", 2] && transversalValidQ[a, "S", 1],
        Lookup[<|"S" -> "T", "Sdg" -> "Tdg"|>, transversalName[transversalLogicalAction[a, "S", 1], 1], None],
        None]},
    If[gate =!= None && magicStateAcceptedQ[a, gate], gate, Missing["NoGadget", "T"]]
]

(* Whether the operator the test measures, U = T X T^dagger on every qubit of the block,
   leaves the magic state alone.  U = exp(-i Pi/4) S X on a qubit, so on the block

       U |0_L> = exp(-i n Pi/4) i^|x| |1_L>,    U |1_L> = exp(-i n Pi/4) |0_L>,

   with x the support of logical X, provided X on every qubit is a logical X; the powers of
   i are the same on every term of a codeword because transversal S is logical.  The state
   |0_L> + exp(i s Pi/4) |1_L>, s = 1 for T and -1 for T^dagger, is then fixed exactly when
   both phases below are multiples of 2 Pi.  They are counted in units of Pi/4. *)
magicStateAcceptedQ[a_Association, gate_String] := With[
    {n = a["Qubits"], s = If[gate === "T", 1, -1], xbar = First[codeLogicalVectors[a]["X"]][[1 ;; a["Qubits"]]],
     basis = gf2Basis[cssChecks[a, "X"]]},
    Total[gf2Reduce[basis, BitXor[xbar, 1]]] === 0 &&
        Divisible[2 Total[xbar] - n - s, 8] && Divisible[s - n, 8]
]
