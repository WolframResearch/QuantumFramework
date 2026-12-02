(* Noisy circuits on the "Schrodinger" route: each element acts on the state in turn, so a
   channel's Kraus qudits are traced out as soon as the channel has acted. The reference is
   the operator sum rho -> Sum_k K_k rho K_k^dagger, written out here from textbook Kraus
   matrices on the full register, independently of QuantumFramework. *)

BeginTestSection["Noisy circuits on the Schrodinger route"]

(* K, given on its wires in that order, as a matrix on all n qubits *)
ncsEmbed[k_, wires_, n_] := With[{perm = Join[wires, Complement[Range[n], wires]]},
    ArrayReshape[
        Transpose[ArrayReshape[KroneckerProduct[k, IdentityMatrix[2 ^ (n - Length[wires])]], ConstantArray[2, 2 n]], Join[perm, perm + n]],
        {2 ^ n, 2 ^ n}
    ]
]

ncsKrausSum[rho_, {ks_, wires_}] := With[{n = Log2[Length[rho]]},
    Total[# . rho . ConjugateTranspose[#] & /@ (ncsEmbed[#, wires, n] & /@ ks)]
]

ncsAD[g_] := {{{1, 0}, {0, Sqrt[1 - g]}}, {{0, Sqrt[g]}, {0, 0}}}
ncsPD[l_] := {{{1, 0}, {0, Sqrt[1 - l]}}, {{0, 0}, {0, Sqrt[l]}}}
ncsReset[p0_, p1_] := {Sqrt[1 - p0 - p1] IdentityMatrix[2], Sqrt[p0] {{1, 0}, {0, 0}}, Sqrt[p0] {{0, 1}, {0, 0}}, Sqrt[p1] {{0, 0}, {1, 0}}, Sqrt[p1] {{0, 0}, {0, 1}}}
ncsDep[p_] := {Sqrt[1 - 3 p / 4] IdentityMatrix[2], Sqrt[p] / 2 PauliMatrix[1], Sqrt[p] / 2 PauliMatrix[2], Sqrt[p] / 2 PauliMatrix[3]}
(* two-qubit depolarizing on the pair jointly, and a flip by X on the first wire and Z on the
   second, which tells the order of the wires apart *)
ncsDep2[l_] := Prepend[Sqrt[l / 16] Rest[Catenate[Outer[KroneckerProduct, #, #, 1]] &[PauliMatrix /@ Range[0, 3]]], Sqrt[1 - 15 l / 16] IdentityMatrix[4]]
ncsXZ[p_] := {Sqrt[1 - p] IdentityMatrix[4], Sqrt[p] KroneckerProduct[PauliMatrix[1], PauliMatrix[3]]}

ncsCZ = DiagonalMatrix[{1, 1, 1, -1}];
ncsV = {{1 + I, 1 - I}, {1 - I, 1 + I}} / 2;
ncsRZ[t_] := DiagonalMatrix[{Exp[- I t / 2], Exp[I t / 2]}];

(* each element of the circuit with its Kraus matrices and wires *)
ncsElements = {
    {QuantumOperator["RZ"[0.7], {2}], {{ncsRZ[0.7]}, {2}}},
    {QuantumOperator["V", {1}], {{ncsV}, {1}}},
    {QuantumOperator["CZ", {1, 3}], {{ncsCZ}, {1, 3}}},
    {QuantumChannel["AmplitudeDamping"[0.2] -> {2}], {ncsAD[0.2], {2}}},
    {QuantumChannel["PhaseDamping"[0.3] -> {1}], {ncsPD[0.3], {1}}},
    {QuantumChannel["ResetError"[0.1, 0.05] -> {3}], {ncsReset[0.1, 0.05], {3}}},
    {QuantumChannel["Depolarizing"[0.15] -> {2}], {ncsDep[0.15], {2}}},
    {QuantumChannel[ncsDep2[0.2], {1, 3}], {ncsDep2[0.2], {1, 3}}},
    {QuantumOperator["CZ", {2, 3}], {{ncsCZ}, {2, 3}}},
    {QuantumChannel[ncsXZ[0.25], {3, 1}], {ncsXZ[0.25], {3, 1}}},
    {QuantumChannel["AmplitudeDamping"[0.1] -> {1}], {ncsAD[0.1], {1}}},
    {QuantumOperator["V", {3}], {{ncsV}, {3}}},
    {QuantumChannel[ncsXZ[0.4], {2, 1}], {ncsXZ[0.4], {2, 1}}},
    {QuantumOperator["RZ"[1.3], {3}], {{ncsRZ[1.3]}, {3}}},
    {QuantumChannel["PhaseDamping"[0.05] -> {2}], {ncsPD[0.05], {2}}}
};

ncsCircuit = QuantumCircuitOperator[ncsElements[[All, 1]]];

ncsReference[rho_] := Fold[ncsKrausSum, rho, ncsElements[[All, 2]]]

(* a channel followed by more channels was applied with a gap between its Kraus wire and the
   circuit's wires: the gap read as a fresh |0> input, which the next element acted on instead *)
VerificationTest[
    SeedRandom[3];
    With[{qs = QuantumState["RandomMixed"[3]]},
        Max[Abs[Normal[ncsCircuit[qs, Method -> "Schrodinger"]["DensityMatrix"]] - ncsReference[Normal[qs["DensityMatrix"]]]]] < 10 ^ -12
    ],
    True,
    TestID -> "Schrodinger-noisy-circuit-equals-Kraus-sum-mixed-input"
]

VerificationTest[
    SeedRandom[4];
    With[{qs = QuantumState["RandomPure"[3]]},
        Max[Abs[Normal[ncsCircuit[qs, Method -> "Schrodinger"]["DensityMatrix"]] - ncsReference[Normal[qs["DensityMatrix"]]]]] < 10 ^ -12
    ],
    True,
    TestID -> "Schrodinger-noisy-circuit-equals-Kraus-sum-pure-input"
]

(* the default tensor-network route already agreed with the operator sum; the two routes agree *)
VerificationTest[
    SeedRandom[5];
    With[{qs = QuantumState["RandomMixed"[3]]},
        Max[Abs[Normal[ncsCircuit[qs, Method -> "Schrodinger"]["DensityMatrix"]] - Normal[ncsCircuit[qs]["DensityMatrix"]]]] < 10 ^ -12
    ],
    True,
    TestID -> "Schrodinger-and-TensorNetwork-routes-agree-on-noisy-circuit"
]

(* the result is a state of the three qubits, Hermitian, of unit trace and positive *)
VerificationTest[
    SeedRandom[6];
    With[{rho = Normal[ncsCircuit[QuantumState["RandomMixed"[3]], Method -> "Schrodinger"]["DensityMatrix"]]},
        {
            Dimensions[rho],
            Max[Abs[rho - ConjugateTranspose[rho]]] < 10 ^ -14,
            Abs[Tr[rho] - 1] < 10 ^ -12,
            Min[Eigenvalues[(rho + ConjugateTranspose[rho]) / 2]] > - 10 ^ -12
        }
    ],
    {{8, 8}, True, True, True},
    TestID -> "Schrodinger-noisy-circuit-trace-preserving-and-positive"
]

(* Fifty channels on three qubits: each one's Kraus qudit was added to the state and kept, so
   the state grew with every channel until the kernel ran out of memory. Traced out at once,
   the state stays a three-qubit density matrix and the run takes a fraction of a second. *)
VerificationTest[
    SeedRandom[7];
    With[{
        spec = Table[
            RandomChoice[{
                {QuantumChannel["AmplitudeDamping"[#2] -> {#1}], {ncsAD[#2], {#1}}} &,
                {QuantumChannel["PhaseDamping"[#2] -> {#1}], {ncsPD[#2], {#1}}} &,
                {QuantumChannel["Depolarizing"[#2] -> {#1}], {ncsDep[#2], {#1}}} &
            }][RandomInteger[{1, 3}], RandomReal[{0.01, 0.3}]],
            50
        ],
        qs = QuantumState["RandomPure"[3]]
    },
        With[{result = MemoryConstrained[TimeConstrained[QuantumCircuitOperator[spec[[All, 1]]][qs, Method -> "Schrodinger"], 60], 2 * 10 ^ 8]},
            {
                result["OutputDimensions"],
                Max[Abs[Normal[result["DensityMatrix"]] - Fold[ncsKrausSum, Normal[qs["DensityMatrix"]], spec[[All, 2]]]]] < 10 ^ -12
            }
        ]
    ],
    {{2, 2, 2}, True},
    TestID -> "Schrodinger-fifty-channels-stay-on-three-qubits"
]

(* Amplitude damping n times on |+>, with a symbolic damping probability: the excited
   population falls as (1 - g)^n and the coherence as (1 - g)^(n/2), the T1 = 2 T2 limit.
   Symbolic entries go element by element, not through the numeric shortcut. *)
VerificationTest[
    With[{rho = QuantumCircuitOperator[{"H" -> 1, QuantumChannel["AmplitudeDamping"[g] -> {1}], QuantumChannel["AmplitudeDamping"[g] -> {1}], QuantumChannel["AmplitudeDamping"[g] -> {1}]}][QuantumState["0"], Method -> "Schrodinger"]["DensityMatrix"]},
        FullSimplify[Normal[rho] - {{1 - (1 - g) ^ 3 / 2, (1 - g) ^ (3 / 2) / 2}, {(1 - g) ^ (3 / 2) / 2, (1 - g) ^ 3 / 2}}, 0 < g < 1]
    ],
    {{0, 0}, {0, 0}},
    TestID -> "Schrodinger-repeated-amplitude-damping-symbolic"
]

(* A measurement after a channel: |+> damped with probability 3/10 reads 0 with probability
   1/2 + 3/20. The measurement's record wire was placed below the channel's Kraus wire, which
   left a gap that became an extra qubit, and the measurement read eight outcomes. *)
VerificationTest[
    QuantumCircuitOperator[{"H" -> 1, QuantumChannel["AmplitudeDamping"[3 / 10] -> {1}], {1}}][QuantumState["0"], Method -> "Schrodinger"]["ProbabilitiesList"],
    {13 / 20, 7 / 20},
    TestID -> "Schrodinger-measurement-after-channel"
]

(* measure, damp, measure another qubit: the second record sits next to the first *)
VerificationTest[
    With[{qc = QuantumCircuitOperator[{"H" -> 1, "H" -> 2, {1}, QuantumChannel["AmplitudeDamping"[3 / 10] -> {2}], {2}}]},
        qc[QuantumState["00"], Method -> "Schrodinger"]["ProbabilitiesList"] == qc[QuantumState["00"]]["ProbabilitiesList"] == {13, 7, 13, 7} / 40
    ],
    True,
    TestID -> "Schrodinger-measurement-channel-measurement"
]

EndTestSection[]


BeginTestSection["Noisy circuits on the default route, and one element at a time"]

(* With numeric entries the default route acts on the density matrix directly, as the
   "Schrodinger" route does; it built one tensor network holding every channel's Kraus qudit,
   several times slower *)
VerificationTest[
    SeedRandom[8];
    With[{qs = QuantumState["RandomMixed"[3]]},
        Max[Abs[Normal[ncsCircuit[qs]["DensityMatrix"]] - ncsReference[Normal[qs["DensityMatrix"]]]]] < 10 ^ -12
    ],
    True,
    TestID -> "Default-route-noisy-circuit-equals-Kraus-sum"
]

VerificationTest[
    SeedRandom[9];
    With[{qs = QuantumState["RandomMixed"[3]], qc = QuantumCircuitOperator[Flatten[Table[ncsElements[[All, 1]], 3]]]},
        qc[qs]; qc[qs, Method -> "Schrodinger"];
        With[{
            default = Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[qc[qs]], 3],
            schrodinger = Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[qc[qs, Method -> "Schrodinger"]], 3]
        },
            default / schrodinger < 2
        ]
    ],
    True,
    TestID -> "Default-route-noisy-circuit-cost"
]

(* a numeric circuit with exact gates such as H among them takes the same route once anything in
   it is inexact, and agrees with the tensor network *)
VerificationTest[
    SeedRandom[13];
    With[{qs = QuantumState["RandomMixed"[3]], qc = QuantumCircuitOperator[Join[{"H" -> 1, "CNOT" -> {1, 2}, "T" -> 3}, Flatten[Table[ncsElements[[All, 1]], 3]]]]},
        qc[qs]; qc[qs, Method -> "Schrodinger"];
        {
            Max[Abs[Normal[qc[qs]["DensityMatrix"]] - Normal[qc[qs, Method -> "TensorNetwork"]["DensityMatrix"]]]] < 10 ^ -12,
            Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[qc[qs]], 3] / Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[qc[qs, Method -> "Schrodinger"]], 3] < 2
        }
    ],
    {True, True},
    TestID -> "Default-route-exact-gates-in-numeric-circuit"
]

(* A state given to 30 digits keeps them through gates with exact radical entries: arbitrary-
   precision states stay on the tensor network. H twice on |+> returns |+>; the first H leaves
   an amplitude 0 of precision 0, which, read as the state's precision, erased the state. *)
VerificationTest[
    {
        Precision[QuantumOperator["H"][QuantumState[N[{3, 4} / 5, 30]]]["StateVector"]] > 25,
        With[{plus = QuantumState[N[{1, 1} / Sqrt[2], 30]]},
            Max[Abs[Normal[QuantumOperator["H"][QuantumOperator["H"][plus]]["StateVector"]] - Normal[plus["StateVector"]]]] < 10 ^ -25
        ],
        Precision[QuantumCircuitOperator[{"H" -> 1, QuantumChannel["BitFlip"[N[1 / 10, 30]] -> {1}]}][QuantumState[N[{3, 4} / 5, 30]]]["DensityMatrix"]] > 25
    },
    {True, True, True},
    TestID -> "Default-route-keeps-precision"
]

(* exact circuits keep the tensor-network result, form and all *)
VerificationTest[
    With[{qc = QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}, "T" -> 2, "CZ" -> {2, 3}}]},
        qc[QuantumState["000"]] === qc[QuantumState["000"], Method -> "TensorNetwork"]
    ],
    True,
    TestID -> "Default-route-exact-circuit-unchanged"
]

(* Each element applied to the state on its own gives the operator sum element by element.
   Every application built a one-element circuit and its tensor network, about 20 ms on three
   qubits, several times the cost per element of the whole circuit at once. *)
VerificationTest[
    SeedRandom[10];
    With[{qs = QuantumState["RandomMixed"[3]]},
        Max[Abs[Normal[Fold[#2[#1] &, qs, ncsElements[[All, 1]]]["DensityMatrix"]] - ncsReference[Normal[qs["DensityMatrix"]]]]] < 10 ^ -12
    ],
    True,
    TestID -> "Element-by-element-equals-Kraus-sum"
]

VerificationTest[
    SeedRandom[11];
    With[{qs = QuantumState["RandomMixed"[3]], els = Flatten[Table[ncsElements[[All, 1]], 3]]},
        Fold[#2[#1] &, qs, els]; QuantumCircuitOperator[els][qs, Method -> "Schrodinger"];
        With[{
            oneByOne = Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[Fold[#2[#1] &, qs, els]], 3],
            circuit = Min @ Table[ClearSystemCache[]; First @ AbsoluteTiming[QuantumCircuitOperator[els][qs, Method -> "Schrodinger"]], 3]
        },
            oneByOne / circuit < 2
        ]
    ],
    True,
    TestID -> "Element-by-element-cost"
]

(* a global phase acts on no wires: it multiplies the state, applied alone or within a circuit
   on every route *)
VerificationTest[
    SeedRandom[12];
    With[{qs = QuantumState["RandomPure"[2]], qc = QuantumCircuitOperator[{"H" -> 1, QuantumOperator["GlobalPhase"[0.7]], "CNOT" -> {1, 2}}]},
        {
            Max[Abs[Normal[QuantumOperator["GlobalPhase"[0.7]][qs]["StateVector"]] - Exp[0.7 I] Normal[qs["StateVector"]]]] < 10 ^ -12,
            Max[Abs[Normal[qc[qs]["StateVector"]] - Normal[qc[qs, Method -> "TensorNetwork"]["StateVector"]]]] < 10 ^ -12,
            Max[Abs[Normal[qc[qs, Method -> "Schrodinger"]["StateVector"]] - Normal[qc[qs, Method -> "TensorNetwork"]["StateVector"]]]] < 10 ^ -12
        }
    ],
    {True, True, True},
    TestID -> "Global-phase-on-every-route"
]

(* one gate on a pure state of more qudits keeps the state pure and the rest untouched *)
VerificationTest[
    With[{qs = QuantumState["RandomPure"[3]]},
        {
            QuantumOperator["X", {2}][qs]["VectorQ"],
            Normal[QuantumOperator["X", {2}][qs]["StateVector"]] == Normal[KroneckerProduct[IdentityMatrix[2], PauliMatrix[1], IdentityMatrix[2]] . qs["StateVector"]]
        }
    ],
    {True, True},
    TestID -> "Element-gate-on-pure-state"
]

EndTestSection[]
