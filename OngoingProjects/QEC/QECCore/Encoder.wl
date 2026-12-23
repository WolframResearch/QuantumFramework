(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[codeReductionGates]
PackageScope[invertGate]
PackageScope[signFixup]


(* ============================================================================ *)
(* The encoder.                                                                 *)
(*                                                                              *)
(* Gottesman, QECC book sec. 6.4.1 (Procedure 6.6) with Table 6.1.  The m        *)
(* generators are the columns of a 2n x m symplectic matrix G, rows 1..n the X   *)
(* part and rows n+1..2n the Z part.  Left multiplication by a Clifford gate is  *)
(* a row operation on G (H swaps the two rows of a qubit, S adds the X row into  *)
(* the Z row, CNOT and CZ combine rows across qubits, SWAP exchanges qubits);    *)
(* relabelling generators is a free column operation.  Reduce G to the initial   *)
(* all-Z stabilizer form while recording the gates, and the encoder is the       *)
(* inverse of that sequence.                                                     *)
(* ============================================================================ *)


(* ---- applying Paulis and gate lists to an engine state ---- *)

(* The phase of v is dropped: a stabilizer state carries no global phase, and a
   Pauli's overall factor is exactly that. *)
applyPauliVector[ps_Wolfram`QuantumFramework`PauliStabilizer, v_List] := Fold[
    #1[First[#2], Last[#2]] &,
    ps,
    DeleteCases[Transpose[{Lookup[$xzPauliLetter, Transpose[xzParts[v]]], Range[pauliQubits[v]]}], {"I", _}]
]

applyPauliVector[ps_Wolfram`QuantumFramework`PauliStabilizer, s_String] := applyPauliVector[ps, pauliVector[s]]

(* The engine's compiled bulk fold, not a gate-by-gate object fold.  Every gate the
   reduction emits is an arrow `name -> order` over {H, S, X, Y, Z, CNOT, CZ, SWAP},
   which is exactly the spec shape "ApplyCircuit" takes, so this is a straight
   delegation.  Folding one object-gate at a time pays object wrap/unwrap and measures
   ~25x slower than the compiled route; the difference is invisible on a 7-qubit
   encoder and decisive once a noise model runs the same circuit thousands of times. *)
applyGates[ps_Wolfram`QuantumFramework`PauliStabilizer, {}] := ps

applyGates[ps_Wolfram`QuantumFramework`PauliStabilizer, gates_List] := ps["ApplyCircuit", gates]


(* ---- reduction ---- *)

(* A gate on G (the generators as columns, rows 1..n X and n+1..2n Z) is the row
   operation it stands for; the gate itself is sown, and codeReductionGates reaps them
   in order. *)
reduceWith[g_, gate_, n_] := (Sow[gate]; gateRows[gate, g, n])

gateRows["H" -> q_, g_, n_] := g[[swapPermutation[2 n, {{q, n + q}}]]]
gateRows["S" -> q_, g_, n_] := ReplacePart[g, n + q -> BitXor[g[[n + q]], g[[q]]]]
gateRows["CNOT" -> {c_, t_}, g_, n_] := ReplacePart[g, {t -> BitXor[g[[t]], g[[c]]], n + c -> BitXor[g[[n + c]], g[[n + t]]]}]
gateRows["CZ" -> {c_, t_}, g_, n_] := ReplacePart[g, {n + t -> BitXor[g[[n + t]], g[[c]]], n + c -> BitXor[g[[n + c]], g[[t]]]}]
gateRows["SWAP" -> {u_, v_}, g_, n_] := g[[swapPermutation[2 n, {{u, v}, {n + u, n + v}}]]]

(* Generator p gets an X on qubit p: the first qubit from p on with an X, or with a Z
   turned into an X by a Hadamard, swapped into place. *)
pivotToX[g_, p_, n_] := Replace[SelectFirst[Range[p, n], g[[#, p]] === 1 &], {
    _Missing :> With[{q = SelectFirst[Range[p, n], g[[n + #, p]] === 1 &]}, swapInto[reduceWith[g, "H" -> q, n], p, q, n]],
    q_ :> swapInto[g, p, q, n]
}]

swapInto[g_, p_, p_, _] := g
swapInto[g_, p_, q_, n_] := reduceWith[g, "SWAP" -> {p, q}, n]

(* CNOTs (row = i) or CZs (row = n + i) from qubit p clear generator p's other X or Z entries. *)
clearOthers[g_, p_, n_, gate_, row_] :=
    Fold[If[#2 =!= p && #1[[row[#2], p]] === 1, reduceWith[#1, gate -> {p, #2}, n], #1] &, g, Range[n]]

(* The other generators lose their X_p by adding generator p to them; all at once,
   since none of these additions changes generator p. *)
clearGeneratorRow[g_, p_] := BitXor[g, Outer[Times, g[[All, p]], ReplacePart[g[[p]], p -> 0]]]

reductionPivot[g0_, p_, n_] := With[
    {g1 = clearOthers[pivotToX[g0, p, n], p, n, "CNOT", Identity]},
    {g2 = If[g1[[n + p, p]] === 1, reduceWith[g1, "S" -> p, n], g1]},
    {g3 = clearOthers[g2, p, n, "CZ", n + # &]},
    clearGeneratorRow[g3, p]
]

(* Every generator in turn, then a Hadamard on each of the first m qubits.  The matrix
   is packed so that each gate's new matrix is a cheap copy. *)
codeReductionGates[a_Association] := With[{n = a["Qubits"], m = codeStabilizerCount[a]},
    Catenate @ Last @ Reap[
        Fold[
            reduceWith[#1, "H" -> #2, n] &,
            Fold[reductionPivot[#1, #2, n] &, Developer`ToPackedArray[Transpose[a["CheckMatrix"]]], Range[m]],
            Range[m]
        ]
    ]
]

(* H, CNOT, CZ and SWAP are their own inverses; S^-1 = S^3. *)
invertGate["H" -> q_] := {"H" -> q}
invertGate["CNOT" -> qs_] := {"CNOT" -> qs}
invertGate["CZ" -> qs_] := {"CZ" -> qs}
invertGate["SWAP" -> qs_] := {"SWAP" -> qs}
invertGate["S" -> q_] := {"S" -> q, "S" -> q, "S" -> q}


(* ---- the encoder itself ---- *)

(* The reduction run backwards, plus a Pauli fixup.  Inverting the reduction
   prepares a state stabilized by +-each generator; the fixup solves over GF(2)
   for the Pauli whose symplectic products with the completed generators match the
   pattern of wrong signs, and applying it flips exactly those. *)
codeEncodingGates[a_Association] := qecMemoKey[codeEncodingGates[a]] = With[
    {encoder = Catenate[invertGate /@ Reverse[codeReductionGates[a]]]},
    Replace[signFixup[a, encoder], fix_List :> Join[encoder, fix]]
]

(* The single-qubit Paulis that turn the state an encoder leaves, right up to signs,
   into |0_L> of the code: every generator and every logical Z at +1. *)
signFixup[a_Association, encoder_List] := With[{n = a["Qubits"], completed = codeCompletedGenerators[a]},
    {prepared = applyGates[Wolfram`QuantumFramework`PauliStabilizer[n], encoder]},
    {signs = prepared["Expectation", #] & /@ (pauliString /@ completed)},
    If[ AllTrue[signs, MatchQ[1 | -1]],
        encodingFixup[completed, Boole[# === -1] & /@ signs, n],
        qecMessageFailure[QECCode::encoder]
    ]
]

QECCode::encoder = "The encoding circuit does not leave an eigenstate of every generator and every logical Z of the code.";

(* The Pauli that flips exactly the wrong signs: its symplectic products with the
   completed generators (their halves swapped) are the pattern of wrong signs.  Nothing
   to fix, or no solution, gives no gates. *)
encodingFixup[_, wrong_, _] /; FreeQ[wrong, 1] := {}

encodingFixup[completed_, wrong_, n_] := Replace[gf2Solve[RotateLeft[symplecticPart /@ completed, {0, n}], wrong], {
    fix_List :> Catenate @ MapThread[
        {If[#1 === 1, "X" -> #3, Nothing], If[#2 === 1, "Z" -> #3, Nothing]} &,
        {Take[fix, n], Drop[fix, n], Range[n]}
    ],
    _ -> {}
}]

codeEncodingValidQ[a_Association] := With[
    {prepared = applyGates[Wolfram`QuantumFramework`PauliStabilizer[a["Qubits"]], codeEncodingGates[a]]},
    AllTrue[pauliString /@ codeCompletedGenerators[a], prepared["Expectation", #] === 1 &]
]
