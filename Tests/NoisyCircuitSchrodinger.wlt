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
