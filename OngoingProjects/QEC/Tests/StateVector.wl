(* ::Package:: *)

(* The state a list of gates makes from |0...0>, as a vector over the 2^n basis states with qubit 1 most
   significant.  Written apart from the package, with its own matrices, so that the tests can compare the
   package with it.  An instruction is {gate, qubit} or {gate, qubit, qubit}; a reset is allowed only on a
   qubit still in |0>, where it does nothing, and there are no measurements. *)

vectorGates = <|
    "H" -> {{1, 1}, {1, -1}} / Sqrt[2.], "X" -> {{0, 1}, {1, 0}}, "Y" -> {{0, -I}, {I, 0}}, "Z" -> {{1, 0}, {0, -1}},
    "S" -> {{1, 0}, {0, I}}, "Sdg" -> {{1, 0}, {0, -I}}, "T" -> {{1, 0}, {0, Exp[I Pi / 4.]}}, "Tdg" -> {{1, 0}, {0, Exp[-I Pi / 4.]}}|>;

stateVector[gates_List, n_Integer] := Fold[vectorStep[n], N[UnitVector[2^n, 1]] + 0. I, gates]

vectorStep[_][v_, {"R", _}] := v
vectorStep[n_][v_, {"CNOT", c_, t_}] := With[{basis = Range[0, 2^n - 1]}, v[[BitXor[basis, 2^(n - t) BitGet[basis, n - c]] + 1]]]
vectorStep[n_][v_, {"CZ", c_, t_}] := With[{basis = Range[0, 2^n - 1]}, v (1 - 2 BitGet[basis, n - c] BitGet[basis, n - t])]
(* the gate sums over the middle index of the vector read as {qubits before q, q, qubits after q} *)
vectorStep[n_][v_, {gate_, q_}] :=
    Flatten[Transpose[vectorGates[gate] . Transpose[ArrayReshape[v, {2^(q - 1), 2, 2^(n - q)}], {2, 1, 3}], {2, 1, 3}]]
