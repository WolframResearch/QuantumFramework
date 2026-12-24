(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Transversal.wlt

   Transversal gates: which Cliffords a code performs by acting qubit by qubit.

   Got26 sec. 11.2 gives the criterion -- U applied to every qubit separately is
   a gate gadget exactly when it maps the stabilizer to itself -- and sec. 11.3
   works it out for the 7-qubit code.  The load-bearing test here is
   QEC-Transversal-S-on-the-7-qubit-code-is-the-logical-Sdg, because it is the
   one a sign-blind conjugation gets wrong: Y^7 = -Ybar (eq. 11.22), so the
   transversal S performs the logical S^dagger and not the logical S.  Its
   companion is QEC-Transversal-matrices-match-the-engine, which pins the
   convention every sign below is read in.

   The negative cases carry as much as the positive ones.  On the 5-qubit code
   neither H nor S nor the transversal CNOT is a gate gadget at all, and yet the
   code is not gateless: the cyclic Clifford SH is transversal on it, and exactly
   twelve of the twenty-four one-qubit Cliffords are.  A scan that reported
   "none" would be as wrong as one that reported "all".
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

(* The row functions and helpers that Pauli strings and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliString = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];
qecPauliProduct = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliProduct"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";

qecAction     = Symbol[qecScope <> "transversalAction"];
qecMatrix     = Symbol[qecScope <> "transversalMatrix"];
qecConjugate  = Symbol[qecScope <> "transversalConjugate"];
qecImages     = Symbol[qecScope <> "transversalGeneratorImages"];
qecEngineGates = Symbol[qecScope <> "instructionEngineGates"];
qecEncoding   = Symbol[qecScope <> "codeEncodingGates"];
qecApplyGates = Symbol[qecScope <> "applyGates"];
qecCodeData   = Symbol[qecScope <> "codeData"];
qecOneQubitOps = Symbol[qecScope <> "$circuitOneQubitOps"];

steane = QECCode["SteaneCode"];
five = QECCode["5QubitCode"];
four = QECCode["DistanceTwo"[4]];

(* Two matrices are the same gate when they differ by a global phase, which is all
   a gate gadget ever determines. *)
qecSamePhaseQ[m1_, m2_] := With[{p = Simplify[m1 . ConjugateTranspose[m2]]},
    Simplify[p - p[[1, 1]] IdentityMatrix[Length[p]]] === ConstantArray[0, Dimensions[p]]
]

(* The action table read as strings: the image of X, of Z, of Y. *)
qecActionStrings[gate_] := qecPauliString /@ Lookup[qecAction[gate, 1], {{1, 0}, {0, 1}, {1, 1}}]


(* ============================================================================
   The action tables, and the convention they are read in
   ============================================================================ *)

(* Not typed in: computed from the gate's matrix.  These are the engine's matrices,
   compared here so that a drift in either convention fails loudly rather than
   quietly changing every sign in the file. *)
VerificationTest[
    AllTrue[
        {"H", "S", "V", "X", "Y", "Z", "CNOT", "CZ", "SWAP"},
        qecSamePhaseQ[qecMatrix[#], Normal[QuantumOperator[#]["MatrixRepresentation"]]] &
    ],
    True,
    TestID -> "QEC-Transversal-matrices-match-the-engine"
]

(* H: X <-> Z and Y -> -Y. *)
VerificationTest[
    qecActionStrings["H"],
    {"Z", "X", "-Y"},
    TestID -> "QEC-Transversal-H-exchanges-X-and-Z"
]

(* S: X -> Y, Z -> Z, Y -> -X.  The sign on Y is the one that matters later. *)
VerificationTest[
    qecActionStrings["S"],
    {"Y", "Z", "-X"},
    TestID -> "QEC-Transversal-S-sends-X-to-Y"
]

(* Sdg is S run backwards, and the two differ ONLY in phases -- which is exactly
   why the frame propagator, which drops phases, cannot tell them apart. *)
VerificationTest[
    {qecActionStrings["Sdg"], qecActionStrings[{"S", "Sdg"}]},
    {{"-Y", "Z", "X"}, {"X", "Z", "Y"}},
    TestID -> "QEC-Transversal-Sdg-undoes-S"
]

(* V is Sqrt[X] in the engine's convention, so it fixes X and sends Z to -Y. *)
VerificationTest[
    qecActionStrings["V"],
    {"X", "-Y", "Z"},
    TestID -> "QEC-Transversal-V-is-the-square-root-of-X"
]

(* A list is a sequence in time order: H then S is not S then H. *)
VerificationTest[
    {qecActionStrings[{"H", "S"}], qecActionStrings[{"S", "H"}]},
    {{"Z", "Y", "X"}, {"-Y", "X", "-Z"}},
    TestID -> "QEC-Transversal-a-list-is-a-sequence-in-time-order"
]


(* ============================================================================
   The 7-qubit code (sec. 11.3)
   ============================================================================ *)

(* Eq. 11.22, on its own, because everything below turns on it: Y^7 is MINUS the
   logical Y, since Xbar Zbar = i Y^7 and Ybar = i Xbar Zbar. *)
VerificationTest[
    {qecPauliString[qecPauliProduct["XXXXXXX", "ZZZZZZZ"]],
     qecPauliString[qecPauliProduct[{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1}, qecPauliProduct["XXXXXXX", "ZZZZZZZ"]]]},
    {"iYYYYYYY", "-YYYYYYY"},
    TestID -> "QEC-Transversal-Y-to-the-seven-is-minus-the-logical-Y"
]

(* Eq. 11.18-11.19: the transversal Hadamard is the logical Hadamard. *)
VerificationTest[
    With[{g = steane["TransversalGate", "H"]},
        {g["TransversalQ"], g["LogicalGate"], Values[g["LogicalAction"]]}
    ],
    {True, "H", {"Z", "X"}},
    TestID -> "QEC-Transversal-H-on-the-7-qubit-code-is-the-logical-H"
]

(* THE test, eq. 11.20-11.22.  Xbar -> -Ybar and Zbar -> Zbar is the action of
   S^dagger, not of S: the transversal S performs the INVERSE of the gate it is
   made of.  A conjugation that dropped signs would report "S" here. *)
VerificationTest[
    With[{g = steane["TransversalGate", "S"]},
        {g["TransversalQ"], g["LogicalGate"], Values[g["LogicalAction"]]}
    ],
    {True, "Sdg", {"-Y", "Z"}},
    TestID -> "QEC-Transversal-S-on-the-7-qubit-code-is-the-logical-Sdg"
]

(* Being a gate gadget is the other half: every generator has to come back a
   stabilizer WITH ITS SIGN, or the gate takes the state out of the code space.
   All six do, because every element of this stabilizer has weight 4. *)
VerificationTest[
    With[{g = steane["TransversalGate", "S"]},
        Normal[g["StabilizerImages"][All, "StabilizerQ"]]
    ],
    ConstantArray[True, 6],
    TestID -> "QEC-Transversal-S-keeps-every-generator-a-stabilizer"
]

(* Sec. 11.3's conclusion: U^7 is a gadget for EVERY one-qubit Clifford, all
   twenty-four of them, which is what makes this code the chapter's favourite. *)
VerificationTest[
    Length[steane["TransversalGate", All]],
    24,
    TestID -> "QEC-Transversal-the-7-qubit-code-admits-every-one-qubit-Clifford"
]

(* The book's own explanation of the S^dagger: the transversal U performs the
   logical U*, the complex conjugate.  Checked for every one-qubit gate, up to the
   global phase a gate gadget never fixes. *)
VerificationTest[
    AllTrue[
        {"I", "X", "Y", "Z", "H", "S", "Sdg", "V", "Vdg"},
        qecSamePhaseQ[
            qecMatrix[steane["TransversalGate", #]["LogicalGate"]],
            Conjugate[qecMatrix[#]]
        ] &
    ],
    True,
    TestID -> "QEC-Transversal-the-logical-gate-is-the-complex-conjugate"
]

(* Eq. 11.23-11.26, now with the signs the phase-blind version could not see. *)
VerificationTest[
    With[{g = steane["TransversalGate", "CNOT"]},
        {g["TransversalQ"], g["LogicalGate"], Values[g["LogicalAction"]]}
    ],
    {True, "CNOT", {"XX", "IX", "ZI", "ZZ"}},
    TestID -> "QEC-Transversal-CNOT-between-two-blocks-is-the-logical-CNOT"
]

(* And the other two two-block gates, which come free with the same symmetry. *)
VerificationTest[
    {steane["TransversalGate", "CZ"]["LogicalGate"],
     steane["TransversalGate", "SWAP"]["LogicalGate"]},
    {"CZ", "SWAP"},
    TestID -> "QEC-Transversal-CZ-and-SWAP-are-also-transversal-on-the-7-qubit-code"
]

(* The engine's opinion, on the state rather than on the algebra: transversal H
   applied to the encoded |0> leaves the state in the code space -- every generator
   still has expectation 1 -- and turns Zbar = +1 into Xbar = +1, which is the
   logical Hadamard acting on the encoded qubit. *)
VerificationTest[
    Module[{data = qecCodeData[steane], state},
        state = qecApplyGates[
            qecApplyGates[PauliStabilizer[7], qecEncoding[data]],
            qecEngineGates[steane["TransversalGate", "H"]["Instructions"]]
        ];
        {AllTrue[steane["Generators"], state["Expectation", #] === 1 &],
         state["Expectation", First[steane["LogicalOperators"]["X"]]] === 1}
    ],
    {True, True},
    TestID -> "QEC-Transversal-H-takes-the-encoded-zero-to-the-encoded-plus"
]


(* ============================================================================
   The 5-qubit code: different symmetry, different gates
   ============================================================================ *)

(* Neither H nor S is a gadget here, and a gate that is not one has no logical
   action to report -- the images are still there to look at. *)
VerificationTest[
    With[{g = five["TransversalGate", "H"]},
        {g["TransversalQ"], g["LogicalAction"], g["LogicalGate"]}
    ],
    {False, Missing["NotTransversal"], Missing["NotTransversal"]},
    TestID -> "QEC-Transversal-H-is-not-a-gadget-on-the-5-qubit-code"
]

(* Sec. 11.4: transversal CNOT forces the generators to split into X-only and
   Z-only, which is what it means to be CSS.  Register.wl found this modulo sign;
   this is the same conclusion with the phases carried. *)
VerificationTest[
    {five["TransversalGate", "CNOT"]["TransversalQ"], five["CSSQ"]},
    {False, False},
    TestID -> "QEC-Transversal-CNOT-needs-a-CSS-code"
]

(* And yet the code is not gateless: the cyclic Clifford X -> Y -> Z -> X is
   transversal on it, and exactly half the one-qubit Cliffords are. *)
VerificationTest[
    With[{scan = five["TransversalGate", All]},
        {five["TransversalGate", {"S", "H"}]["TransversalQ"],
         Length[scan],
         SubsetQ[Keys[scan], {"I", "X", "Y", "Z"}]}
    ],
    {True, 12, True},
    TestID -> "QEC-Transversal-the-5-qubit-code-admits-the-cyclic-Clifford"
]


(* ============================================================================
   More than one logical qubit in a block
   ============================================================================ *)

(* On the [[4,2,2]] code of sec. 11.2 the transversal H acts on BOTH logical
   qubits at once -- it is a Hadamard on each followed by a swap of the two -- so
   there is no one-qubit gate to name it with, and the action is the answer. *)
VerificationTest[
    With[{g = four["TransversalGate", "H"]},
        {g["TransversalQ"], Values[g["LogicalAction"]], g["LogicalGate"]}
    ],
    {True, {"IZ", "ZI", "IX", "XI"}, Missing["NotNamed"]},
    TestID -> "QEC-Transversal-H-on-the-4-qubit-code-swaps-the-logical-pair"
]


(* ============================================================================
   The circuit
   ============================================================================ *)

(* Qubit by qubit, which is the definition; a sequence is gate-major, so its depth
   is the length of the sequence and not the number of qubits. *)
VerificationTest[
    With[{g = steane["TransversalGate", {"H", "S"}]},
        {Take[g["Instructions"], 2], Length[g["Instructions"]], g["Depth"], g["Qubits"]}
    ],
    {{"H" -> 1, "H" -> 2}, 14, 2, 7},
    TestID -> "QEC-Transversal-instructions-are-qubit-by-qubit"
]

(* A two-block gate is emitted on the register layout of Register.wl: qubit q of
   block 1 with qubit q of block 2. *)
VerificationTest[
    {steane["TransversalGate", "CNOT"]["Instructions"],
     steane["TransversalGate", "I"]["Instructions"]},
    {Table["CNOT" -> {q, q + 7}, {q, 7}], {}},
    TestID -> "QEC-Transversal-two-block-instructions-use-the-register-layout"
]

(* Sdg had to join the circuit vocabulary for this file, and the engine has no
   inverse-S of its own, so it is emitted as three S -- the same treatment Vdg
   already had. *)
VerificationTest[
    {MemberQ[qecOneQubitOps, "Sdg"], qecEngineGates[{{"Sdg", 3}}]},
    {True, {"S" -> 3, "S" -> 3, "S" -> 3}},
    TestID -> "QEC-Transversal-Sdg-is-three-S-for-the-engine"
]


(* ============================================================================
   Refusals
   ============================================================================ *)

VerificationTest[
    FailureQ[steane["TransversalGate", "T"]],
    True,
    {QECCircuit::transversal},
    TestID -> "QEC-Transversal-refuses-a-gate-it-cannot-build"
]

VerificationTest[
    MatchQ[steane["TransversalGate", "H"]["Nonsense"], _[_]["Nonsense"]],
    True,
    {QECCircuit::undefprop},
    TestID -> "QEC-Transversal-unknown-property-is-refused"
]


(* ---- the signs of the images, on one block and on two ---- *)

(* H takes XXXX to ZZZZ with no sign, so it keeps the code space when both checks carry
   the same sign and not when they differ. *)
VerificationTest[
    Function[gens, With[{g = QECCode[gens]["TransversalGate", "H"]}, {#["Image"], #["StabilizerQ"]} & /@ Normal[g["StabilizerImages"]]]] /@
        {{"-XXXX", "-ZZZZ"}, {"-XXXX", "ZZZZ"}},
    {{{"-ZZZZ", True}, {"-XXXX", True}}, {{"-ZZZZ", False}, {"XXXX", False}}},
    TestID -> "QEC-Transversal-images-carry-their-sign"
]

(* CNOT copies X from the first block to the second and Z back.  It takes -XXXX on the
   first block to -XXXXXXXX, but the product of the two checks -XXXX is +XXXXXXXX, so
   with that sign CNOT does not keep the code space of the pair. *)
VerificationTest[
    Function[gens, With[{g = QECCode[gens]["TransversalGate", "CNOT"]}, {#["Generator"], #["Image"], #["StabilizerQ"]} & /@ Normal[g["StabilizerImages"]]]] /@
        {{"XXXX", "ZZZZ"}, {"-XXXX", "ZZZZ"}},
    {
        {{"XXXXIIII", "XXXXXXXX", True}, {"ZZZZIIII", "ZZZZIIII", True}, {"IIIIXXXX", "IIIIXXXX", True}, {"IIIIZZZZ", "ZZZZZZZZ", True}},
        {{"-XXXXIIII", "-XXXXXXXX", False}, {"ZZZZIIII", "ZZZZIIII", True}, {"-IIIIXXXX", "-IIIIXXXX", True}, {"IIIIZZZZ", "ZZZZZZZZ", True}}
    },
    TestID -> "QEC-Transversal-pair-images-carry-their-sign"
]


(* The package reads the action of a Clifford gate in four places: the signed action used
   for transversal gates, the frame rules that carry faults, the rules of the encoder, and
   the framework's stabilizer states.  Each is compared with the gate's matrix, on every
   Pauli of two qubits: the first and the last with the sign, the other two without, since
   those rules carry none.  The entries are one list of four per gate. *)
VerificationTest[
    With[{
        sym = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> #] &,
        h = {{1, 1}, {1, -1}} / Sqrt[2], s = DiagonalMatrix[{1, I}],
        paulis = Append[#, 0] & /@ Rest[Tuples[{0, 1}, 4]],
        matrix = Normal[Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliRowMatrix"][#]] &,
        frame = Function[row, DeleteCases[{{0, 1, row[[{1, 3}]]}, {0, 2, row[[{2, 4}]]}}, {_, _, {0, 0}}]]},
        {conj = sym["transversalConjugate"], prop = sym["framePropagate"], rows = Symbol["Wolfram`QuantumFramework`QEC`Encoder`PackagePrivate`gateRows"], apply = sym["applyGates"],
         string = sym["pauliString"], commuteQ = Function[{u, v}, EvenQ[u[[{1, 2}]] . v[[{3, 4}]] + u[[{3, 4}]] . v[[{1, 2}]]]]},
        Table[
            With[{u = gate[[2]], rule = gate[[3]], instr = List @@ Flatten[{gate[[3]]} /. Rule -> List]},
                {image = Function[row, SelectFirst[
                    Join[paulis, ReplacePart[#, -1 -> 2] & /@ paulis],
                    Simplify[matrix[#] - u . matrix[row] . ConjugateTranspose[u]] === ConstantArray[0, {4, 4}] &]]},
                {images = image /@ paulis},
                {
                    If[ Length[instr] === 3,
                        conj[gate[[1]], #, 1, {1, 2}] & /@ paulis,
                        conj[gate[[1]], #, 1, {1}] & /@ paulis] === images,
                    (Flatten[prop[{instr}, 2, frame[#]]["Frame"]] & /@ paulis) === images[[All, ;; 4]],
                    (rows[rule, Most[#], 2] & /@ paulis) === images[[All, ;; 4]],
                    AllTrue[Transpose[{paulis, images}], Function[pair, With[
                        {partner = SelectFirst[paulis, # =!= pair[[1]] && commuteQ[#, pair[[1]]] &]},
                        apply[PauliStabilizer[string /@ {pair[[1]], partner}], {rule}]["Expectation", string[pair[[2]]]] === 1]]]
                }
            ],
            {gate, {
                {"H", KroneckerProduct[h, IdentityMatrix[2]], "H" -> 1},
                {"S", KroneckerProduct[s, IdentityMatrix[2]], "S" -> 1},
                {"CNOT", {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}}, "CNOT" -> {1, 2}},
                {"CZ", DiagonalMatrix[{1, 1, 1, -1}], "CZ" -> {1, 2}},
                {"SWAP", {{1, 0, 0, 0}, {0, 0, 1, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}}, "SWAP" -> {1, 2}}
            }}
        ]
    ],
    ConstantArray[True, {5, 4}],
    TestID -> "QEC-Transversal-four-gate-rules-against-the-matrices"
]


(* ---- a gate is a circuit like the others, and the code answers for its action ---- *)

(* "CNOT" -> {3, 1} runs from the third block to the first: the pairs of qubits, and the
   images of the logical operators of those two blocks, X copied from the third to the
   first and Z from the first to the third. *)
VerificationTest[
    With[{g = QECCircuit[QECCode[{"ZZ"}], "TransversalGate"["CNOT" -> {3, 1}]]},
        {g["Instructions"], g["Blocks"], g["Qubits"], g["LogicalQubits"], g["LogicalOperatorImages"]}],
    {{"CNOT" -> {5, 1}, "CNOT" -> {6, 2}}, 3, 6, 3,
     <|{"X", 3, 1} -> "XXIIXX", {"X", 1, 1} -> "XXIIII", {"Z", 3, 1} -> "IIIIIZ", {"Z", 1, 1} -> "IZIIIZ"|>},
    TestID -> "QEC-Transversal-gate-on-chosen-blocks"
]

(* The action asked of the code, for one gate and for every one-qubit Clifford gate that is
   transversal; nothing is done to the logical operators outside the code space. *)
VerificationTest[
    {steane["LogicalAction", "S"], five["LogicalAction", "H"], Length[steane["LogicalAction", All]], steane["TransversalGate", All] === steane["LogicalAction", All]},
    {<|{"X", 1} -> "-Y", {"Z", 1} -> "Z"|>, Missing["NotTransversal"], 24, True},
    TestID -> "QEC-Transversal-logical-action-of-a-code"
]


(* A CNOT from the second block to the first: X of the first block, the target, stays, its Z
   spreads to the control, and the check ZZ of the target spreads with it.  The blocks are
   counted in the order of the circuit. *)
VerificationTest[
    With[{g = QECCode[{"ZZ"}]["TransversalGate", "CNOT" -> {2, 1}]},
        {Values[g["LogicalAction"]], #["Image"] & /@ Normal[g["StabilizerImages"]], g["LogicalGate"]}],
    {{"XI", "XX", "ZZ", "IZ"}, {"ZZZZ", "IIZZ"}, "CNOT"},
    TestID -> "QEC-Transversal-the-direction-of-a-gate-between-blocks"
]

(* A third block that the gate leaves alone. *)
VerificationTest[
    With[{g = QECCode[{"ZZ"}]["TransversalGate", "CNOT" -> {1, 2}, "Blocks" -> 3]},
        {g["Blocks"], g["Qubits"], g["LogicalQubits"], g["LogicalOperatorImages"][{"X", 1, 1}], Values[g["LogicalAction"]]}],
    {3, 6, 3, "XXXXII", {"XXI", "IXI", "IIX", "ZII", "ZZI", "IIZ"}},
    TestID -> "QEC-Transversal-a-block-left-alone"
]

VerificationTest[
    First /@ {QECCode[{"ZZ"}]["TransversalGate", "CNOT", "Blocks" -> 1], QECCode[{"ZZ"}]["TransversalGate", "H" -> 3, "Blocks" -> 2]},
    {"blockcount", "blockcount"},
    {QECCircuit::blockcount, QECCircuit::blockcount},
    TestID -> "QEC-Transversal-too-few-blocks"
]


(* The circuit of a gate on two of three blocks acts on all six qubits, and the idle block
   stays in the state it had. *)
VerificationTest[
    With[{u = QECCode[{"ZZ"}]["TransversalGate", "CNOT" -> {1, 2}, "Blocks" -> 3]["QuantumCircuitOperator"]},
        {u["InputQudits"], u["OutputQudits"], Sort[u[Method -> "Stabilizer"]["Stabilizers"]]}],
    {6, 6, Sort[{"ZIIIII", "IZIIII", "ZIZIII", "IZIZII", "IIIIZI", "IIIIIZ"}]},
    TestID -> "QEC-Transversal-the-circuit-holds-the-idle-block"
]


(* The drawing has the wires of the circuit, the idle block's included. *)
VerificationTest[
    With[{g = QECCode[{"ZZ"}]["TransversalGate", "CNOT" -> {1, 2}, "Blocks" -> 3]},
        Union[Cases[g["Diagram"], Text[Style[j_Integer, ___], ___] :> j, Infinity]]],
    Range[6],
    TestID -> "QEC-Transversal-the-drawing-holds-the-idle-block"
]
