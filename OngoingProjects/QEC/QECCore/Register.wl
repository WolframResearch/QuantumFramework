(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[blockQubits]
PackageScope[blockPauli]
PackageScope[blockCode]
PackageScope[blockLogicals]


(* SEVERAL BLOCKS OF ONE CODE, and gates between them (Got26 sec. 11.2, Theorem 13.2).  Block b
   owns the qubits (b-1)n+1 .. bn.  What a gate does between two blocks is found in
   Transversal.wl by carrying the operators given here through it.  For a CSS code whose checks
   all have the sign +1, CNOT on every qubit is the logical CNOT, on which Steane error
   correction rests (sec. 12.3.1):

       Xbar_c -> Xbar_c Xbar_t        Zbar_c -> Zbar_c
       Xbar_t -> Xbar_t               Zbar_t -> Zbar_c Zbar_t *)

(* ---- the layout ---- *)

blockQubits[n_Integer, b_Integer] := (b - 1) n + Range[n]


(* ---- several blocks as one code ---- *)

(* A Pauli on the n qubits of one block, sign included, as a Pauli on the whole register:
   the identity on every other block. *)
blockPauli[row_List, n_Integer, b_Integer, blocks_Integer] := embedPauli[row, (b - 1) n, (blocks - b) n]

(* The rows placed in block 1, then in block 2, and so on. *)
onEveryBlock[rows_List, n_Integer, blocks_Integer] := Catenate @ Table[blockPauli[#, n, b, blocks] & /@ rows, {b, blocks}]

(* The stabilizer of several blocks is the direct sum.  Built as an ordinary code
   association, it lets the code's own functions answer for the register, signs and all. *)
blockCode[a_Association, 1] := a
blockCode[a_Association, blocks_Integer] := qecMemoKey[blockCode[a, blocks]] =
    rowsCode[onEveryBlock[codeVectors[a], a["Qubits"], blocks]]

(* The logical operators of the blocks, block by block rather than from the standard form
   of the whole: a gate between blocks is read by what it does to THIS block's logical
   qubit and THAT block's. *)
blockLogicals[a_Association, 1] := codeLogicalVectors[a]
blockLogicals[a_Association, blocks_Integer] := qecMemoKey[blockLogicals[a, blocks]] =
    onEveryBlock[#, a["Qubits"], blocks] & /@ codeLogicalVectors[a]
