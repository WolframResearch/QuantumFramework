BeginTestSection["Liouvillian - Hamiltonian relationship"]

(* For purely-coherent dynamics (no Lindblad operators), the Hamiltonian
   super-operator and the Liouvillian super-operator are related by
   ℋ == I ℒ. *)

VerificationTest[
    Block[{d = {3, "X"[2]}, h, hh, ll},
        SeedRandom[42];
        h = QuantumOperator["RandomHermitian"[d]];
        hh = QuantumOperator["Hamiltonian"[h, {}, {}]];
        ll = QuantumOperator["Liouvillian"[h, {}, {}]];
        hh == I ll
    ],
    True,
    TestID -> "ℋ-eq-I-ℒ-no-decoherence"
];

(* The same structural identity holds with Lindblad terms present. *)
VerificationTest[
    Block[{d = 2, h, ls, γs, hh, ll},
        SeedRandom[7];
        h = QuantumOperator["RandomHermitian"[d]];
        ls = {QuantumOperator["RandomHermitian"[d]]};
        γs = {0.3};
        hh = QuantumOperator["Hamiltonian"[h, ls, γs]];
        ll = QuantumOperator["Liouvillian"[h, ls, γs]];
        hh == I ll
    ],
    True,
    TestID -> "ℋ-eq-I-ℒ-with-Lindblad"
];

EndTestSection[]


BeginTestSection["Liouvillian - evolution equivalence"]

(* All eight evolution forms must yield the same final density matrix at t=1.
   The tolerance is loose because some routes go through numerical ODE
   integration while others use direct matrix exponentiation. *)

cmpEvolve[ref_, other_] := Chop @ Norm @ Flatten[N @ ref["DensityMatrix"] - N @ other["DensityMatrix"]]

With[{tol = 1*^-4},
    Block[{d, n, h, ls, γs, ρ, hh, ll, fA, fB, fC, fD, fE, fF, fG, fH},
        SeedRandom[1];
        d = 2;
        n = 0;
        h  = QuantumOperator["RandomHermitian"[d]];
        ls = Table[QuantumOperator["RandomHermitian"[d]], n];
        γs = RandomReal[1, n];
        ρ  = QuantumState["RandomMixed", d];
        hh = QuantumOperator["Hamiltonian"[h, ls, γs]];
        ll = QuantumOperator["Liouvillian"[h, ls, γs]];

        fA = Chop @ QuantumEvolve[hh, ρ, {t, 0, 2}][1];
        fB = Chop @ QuantumEvolve[hh, ρ, t][1];
        fC = Chop[QuantumEvolve[hh, None, {t, 0, 2}][1][ρ]];
        fD = Chop[QuantumEvolve[hh, None, t][1][ρ]];
        fE = Chop[Exp[-I hh][ρ]];
        fF = Chop[Exp[ll][ρ]];
        fG = Chop @ QuantumEvolve[h, ls -> γs, ρ, {t, 0, 2}][1];
        fH = Chop[QuantumEvolve[h, ls -> γs, None, {t, 0, 2}][1][ρ]];

        VerificationTest[cmpEvolve[fA, fB] < tol, True, TestID -> "Evolve-state-symbolic-t"];
        VerificationTest[cmpEvolve[fA, fC] < tol, True, TestID -> "Evolve-op-then-state"];
        VerificationTest[cmpEvolve[fA, fD] < tol, True, TestID -> "Evolve-op-symbolic-then-state"];
        VerificationTest[cmpEvolve[fA, fE] < tol, True, TestID -> "Evolve-Exp-Iℋ"];
        VerificationTest[cmpEvolve[fA, fF] < tol, True, TestID -> "Evolve-Exp-ℒ"];
        VerificationTest[cmpEvolve[fA, fG] < tol, True, TestID -> "Evolve-bare-Lindblad-form"];
        VerificationTest[cmpEvolve[fA, fH] < tol, True, TestID -> "Evolve-bare-Lindblad-op-then-state"];
    ]
]

(* Named jump operators carry their own basis ("J-"/"J+" live in the spin-J basis,
   whose element ordering is reversed relative to the computational basis). Both
   Lindblad paths must rebase them into the Hamiltonian's basis the same way: with
   unequal rates on an adjoint pair, an orientation flip in either path swaps the
   steady-state populations. cmpEvolve compares raw density matrices, so these
   tests also pin that every route returns its state in the same basis. *)

With[{tol = 1*^-4},
    Block[{h, ls, γs, ρ, ll, hh, gA, gB, gC, gD, gE, gF},
        h  = 0.35 QuantumOperator["Z"];
        ls = {QuantumOperator["J-"], QuantumOperator["J+"]};
        γs = {4, 3};
        ρ  = QuantumState[{{0.25, 0.1 + 0.05 I}, {0.1 - 0.05 I, 0.75}}];
        ll = QuantumOperator["Liouvillian"[h, ls, γs]];
        hh = QuantumOperator["Hamiltonian"[h, ls, γs]];

        gA = Chop @ QuantumEvolve[h, ls -> γs, ρ, {t, 0, 2}][2];
        gB = Chop @ QuantumEvolve[h, Sqrt[γs] ls, ρ, {t, 0, 2}][2];
        gC = Chop[QuantumEvolve[I ll, None, {t, 0, 2}][2][ρ]];
        gD = Chop[Exp[2 ll][ρ]];
        gE = Chop @ QuantumEvolve[hh, ρ, {t, 0, 2}][2];
        gF = Chop[QuantumEvolve[h, ls -> γs, None, {t, 0, 2}][2][ρ]];

        VerificationTest[cmpEvolve[gA, gB] < tol, True, TestID -> "Named-J-folded-rates"];
        VerificationTest[cmpEvolve[gA, gC] < tol, True, TestID -> "Named-J-Liouvillian-op-then-state"];
        VerificationTest[cmpEvolve[gA, gD] < tol, True, TestID -> "Named-J-Exp-ℒ"];
        VerificationTest[cmpEvolve[gA, gE] < tol, True, TestID -> "Named-J-Hamiltonian-form"];
        VerificationTest[cmpEvolve[gA, gF] < tol, True, TestID -> "Named-J-evolution-op-then-state"];
    ]
]

(* Orientation pin: "J-" lowers the spin projection m, so with J- at rate 4 and
   J+ at rate 3 the populations relax to {3/7, 4/7} in the computational basis
   (|1⟩ is m = -1/2). A raw-matrix reading of "J-" would give the transpose and
   swap the diagonal. *)
VerificationTest[
    Block[{ll, ρ},
        ll = QuantumOperator["Liouvillian"[0 QuantumOperator["Z"], {QuantumOperator["J-"], QuantumOperator["J+"]}, {4, 3}]];
        ρ = Exp[2 ll][QuantumState[{{0, 0}, {0, 1}}]];
        Norm[Flatten[N[ρ["Computational"]["DensityMatrix"]] - DiagonalMatrix[{3/7, 4/7}]]] < 1*^-4
    ],
    True,
    TestID -> "Named-J-orientation-Jminus-lowers-toward-ket1"
];

EndTestSection[]


BeginTestSection["Liouvillian - Kossakowski matrix rates"]

(* A symbolic rate matrix must build: the zero-rate skip in the matrix branch
   applies only to provably zero entries, so undecidable comparisons like
   γ == 0 fall through to the general term instead of leaving an If behind. *)
VerificationTest[
    Block[{σm, id, l1, l2, h, ll},
        σm = QuantumOperator[{{0, 1}, {0, 0}}];
        id = QuantumOperator["I"];
        l1 = QuantumTensorProduct[σm, id];
        l2 = QuantumTensorProduct[id, σm];
        h = QuantumOperator["ZI"] + QuantumOperator["IZ"];
        ll = QuantumOperator["Liouvillian"[h, {l1, l2}, {{\[FormalG], \[FormalC]}, {\[FormalC], \[FormalG]}}]];
        MatchQ[ll, _QuantumOperator] && FreeQ[ll["Matrix"], If]
    ],
    True,
    TestID -> "Kossakowski-symbolic-rates-build"
];

(* QuantumEvolve accepts a rate matrix; a diagonal one must reproduce the
   vector-rate evolution. *)
VerificationTest[
    Block[{σm, id, l1, l2, h, ρ, fVec, fMat},
        SeedRandom[3];
        σm = QuantumOperator[{{0, 1}, {0, 0}}];
        id = QuantumOperator["I"];
        l1 = QuantumTensorProduct[σm, id];
        l2 = QuantumTensorProduct[id, σm];
        h = 0.35 (QuantumOperator["ZI"] + QuantumOperator["IZ"]);
        ρ = QuantumState["RandomMixed", {2, 2}];
        fVec = QuantumEvolve[h, {l1, l2} -> {0.8, 0.5}, ρ, {t, 0, 1}][1];
        fMat = QuantumEvolve[h, {l1, l2} -> {{0.8, 0.}, {0., 0.5}}, ρ, {t, 0, 1}][1];
        Norm[Flatten[N[fVec["DensityMatrix"]] - N[fMat["DensityMatrix"]]]] < 1*^-4
    ],
    True,
    TestID -> "Kossakowski-diagonal-equals-vector-rates"
];

(* Same identity with named-basis jump operators: the matrix-rate route goes
   through the "Hamiltonian" superoperator, the vector-rate route through the
   direct master equation, so this catches any basis-handling drift between them. *)
VerificationTest[
    Block[{ls, h, ρ, fVec, fMat},
        ls = {QuantumOperator["J-"], QuantumOperator["J+"]};
        h = 0.35 QuantumOperator["Z"];
        ρ = QuantumState[{{0.25, 0.1 + 0.05 I}, {0.1 - 0.05 I, 0.75}}];
        fVec = QuantumEvolve[h, ls -> {4, 3}, ρ, {t, 0, 1}][1];
        fMat = QuantumEvolve[h, ls -> {{4, 0}, {0, 3}}, ρ, {t, 0, 1}][1];
        Norm[Flatten[N[fVec["DensityMatrix"]] - N[fMat["DensityMatrix"]]]] < 1*^-4
    ],
    True,
    TestID -> "Kossakowski-named-J-diagonal-equals-vector-rates"
];

(* Full off-diagonal rate matrix against a hand-written master equation
   dρ/dt = -i[H,ρ] + Σ_jk β_jk (L_j ρ L_k† - {L_k† L_j, ρ}/2). *)
VerificationTest[
    Block[{σm, id, l1, l2, lm, h, hm, β, ρ, f, rhs, ref},
        SeedRandom[3];
        σm = QuantumOperator[{{0, 1}, {0, 0}}];
        id = QuantumOperator["I"];
        l1 = QuantumTensorProduct[σm, id];
        l2 = QuantumTensorProduct[id, σm];
        lm = Normal /@ {l1["Matrix"], l2["Matrix"]};
        h = 0.35 (QuantumOperator["ZI"] + QuantumOperator["IZ"]);
        hm = Normal[h["Matrix"]];
        β = {{0.8, 0.3}, {0.3, 0.5}};
        ρ = QuantumState["RandomMixed", {2, 2}];
        f = QuantumEvolve[h, {l1, l2} -> β, ρ, {t, 0, 1}][1];
        rhs[m_] := -I (hm . m - m . hm) + Sum[
            β[[j, k]] (lm[[j]] . m . ConjugateTranspose[lm[[k]]] -
                (ConjugateTranspose[lm[[k]]] . lm[[j]] . m + m . ConjugateTranspose[lm[[k]]] . lm[[j]]) / 2),
            {j, 2}, {k, 2}];
        ref = NDSolveValue[{\[FormalR]'[t] == rhs[\[FormalR][t]], \[FormalR][0] == Normal[ρ["DensityMatrix"]]}, \[FormalR][1], {t, 0, 1}];
        Norm[Flatten[N[f["Computational"]["DensityMatrix"]] - ref]] < 1*^-4
    ],
    True,
    TestID -> "Kossakowski-matrix-rates-vs-master-equation"
];

EndTestSection[]


BeginTestSection["QuantumEvolve - DSolve options"]

(* DSolve-only options (notably Assumptions) must be forwarded to DSolveValue
   on the symbolic branch instead of being filtered against NDSolveValue. *)
VerificationTest[
    Block[{captured = $Failed, dsvOpts = Options[DSolveValue]},
        Block[{DSolveValue},
            Options[DSolveValue] = dsvOpts;
            DSolveValue[_, ret_, _, o___] := (captured = Flatten[{o}]; ret);
            QuantumEvolve[QuantumOperator["Z"], {QuantumOperator[{{0, 1}, {0, 0}}]} -> {\[FormalG]},
                QuantumState["1"], t, "ReturnSolution" -> True, Assumptions -> \[FormalG] > 0]
        ];
        MemberQ[captured, Assumptions -> \[FormalG] > 0]
    ],
    True,
    TestID -> "Evolve-Assumptions-reaches-DSolveValue"
];

EndTestSection[]


BeginTestSection["Liouvillian - phase-space (Wootters)"]

With[{d = 2},
    Block[{h, ll, mat, sf, tf, sopS, sopT, daggerLeft, daggerRight, denom},
        SeedRandom[1];
        h = QuantumOperator["RandomHermitian"[d]];
        ll = QuantumOperator["Liouvillian"[h, {}, {}]];

        (* Dagger commutes with the Wootters phase-space transform of Exp[ℒ]. *)
        daggerLeft = QuantumPhaseSpaceTransform[Exp[ll]["Dagger"], "Wootters"[d]]["StateVector"];
        daggerRight = QuantumPhaseSpaceTransform[Exp[ll], "Wootters"[d]]["Dagger"]["StateVector"];
        VerificationTest[
            Chop @ Norm @ Flatten[daggerLeft - daggerRight],
            0,
            SameTest -> (Chop[#1 - #2] === 0 &),
            TestID -> "Phase-space-Dagger-commutes"
        ];

        mat = Chop[Exp[QuantumPhaseSpaceTransform[ll, "Wootters"[d]]]]["Matrix"];
        denom = 1 - d^2 Min[mat];
        sf = (mat - Min[mat]) / denom;
        tf = (1 / denom) IdentityMatrix[d^2] + (1 - 1 / denom) (1 / d^2);

        (* Doubly-stochastic-style decomposition: sf . Inverse[tf] reproduces mat. *)
        VerificationTest[
            Chop @ Norm @ Flatten[sf . Inverse[tf] - mat],
            0,
            SameTest -> (Chop[#1 - #2] === 0 &),
            TestID -> "S-InvT-equals-M"
        ];

        (* The factors commute at d = 2. *)
        VerificationTest[
            Chop @ Norm @ Flatten[sf . Inverse[tf] - Inverse[tf] . sf],
            0,
            SameTest -> (Chop[#1 - #2] === 0 &),
            TestID -> "S-InvT-commute-d2"
        ];

        (* Operators reconstructed from sf and Inverse[tf] compose to Exp[QPST[ℒ]]. *)
        sopS = QuantumOperator[QuantumState[Flatten @ sf, QuantumPhaseSpaceTransform[ll, "Wootters"[d]]["Basis"]]];
        sopT = QuantumOperator[QuantumState[Flatten @ Inverse[tf], QuantumPhaseSpaceTransform[ll, "Wootters"[d]]["Basis"]]];
        VerificationTest[
            Chop[sopS[sopT] == Exp[QuantumPhaseSpaceTransform[ll, "Wootters"[d]]]],
            True,
            TestID -> "S-T-compose-equals-Exp-QPST-ℒ"
        ];
    ]
]

EndTestSection[]


BeginTestSection["Liouvillian - jump operators on a subsystem"]

(* A jump operator on some of the qudits acts as the identity on the rest, in the
   superoperators as in QuantumEvolve: cavity loss written on the cavity alone builds
   the same Liouvillian as loss written on the full space. *)
VerificationTest[
    Module[{n = 4, a, aFull, sm, h},
        a = QuantumOperator[DiagonalMatrix[Sqrt[Range[n - 1]], 1], {2}, n];
        aFull = QuantumTensorProduct[QuantumOperator[IdentityMatrix[2], {1}], a];
        sm = QuantumOperator[{{0, 1}, {0, 0}}, {1}];
        h = SuperDagger[sm] @ a + sm @ SuperDagger[a];
        {
            Normal[QuantumOperator["Liouvillian"[h, {a}, {1 / 20}]]["Matrix"]] === Normal[QuantumOperator["Liouvillian"[h, {aFull}, {1 / 20}]]["Matrix"]],
            Normal[QuantumOperator["Hamiltonian"[h, {a}, {1 / 20}]]["Matrix"]] === Normal[QuantumOperator["Hamiltonian"[h, {aFull}, {1 / 20}]]["Matrix"]]
        }
    ],
    {True, True},
    TestID -> "Liouvillian-jump-on-a-subsystem"
]

(* Without a Hamiltonian, jump operators on different modes act on their union. *)
VerificationTest[
    With[{c = QuantumOperator[DiagonalMatrix[Sqrt[Range[2]], 1], {1}, 3], d = QuantumOperator[DiagonalMatrix[Sqrt[Range[2]], 1], {2}, 3]},
        QuantumOperator["Liouvillian"[None, {c, d}, {1, 1}]]["Order"]
    ],
    {{1, 2}, {1, 2}},
    TestID -> "Liouvillian-jumps-on-two-modes"
]

EndTestSection[]


BeginTestSection["Liouvillian - rates"]

(* A rate list of the wrong length is refused, neither padded with unit rates nor cut. *)
VerificationTest[
    With[{l = QuantumOperator[{{0, 1}, {0, 0}}]},
        FailureQ @ QuantumOperator["Liouvillian"[QuantumOperator["Z"], {l, l}, {\[FormalG]}]]
    ],
    True,
    {QuantumOperator::rates},
    TestID -> "Liouvillian-too-few-rates-fail"
]

VerificationTest[
    FailureQ @ QuantumOperator["Hamiltonian"[QuantumOperator["Z"], {QuantumOperator[{{0, 1}, {0, 0}}]}, {{1, 0}, {0, 1}}]],
    True,
    {QuantumOperator::rates},
    TestID -> "Hamiltonian-rate-matrix-of-the-wrong-size-fails"
]

(* No rates means a unit rate for each jump operator. *)
VerificationTest[
    With[{l = QuantumOperator[{{0, 1}, {0, 0}}]},
        Normal[QuantumOperator["Liouvillian"[QuantumOperator["Z"], {l}]]["Matrix"]] ===
            Normal[QuantumOperator["Liouvillian"[QuantumOperator["Z"], {l}, {1}]]["Matrix"]]
    ],
    True,
    TestID -> "Liouvillian-no-rates-are-unit-rates"
]

EndTestSection[]


BeginTestSection["Liouvillian - jump operators given by name or matrix"]

(* A qubit with H = w/2 Z, a lowering jump "J-" at rate g and a dephasing jump "Z" at rate k.
   The populations relax at g (T1 = 1/g) and the coherence at g/2 + 2 k (1/T2 = 1/(2 T1) + 2 k),
   rotating at w: the Liouvillian's eigenvalues are 0, -g and -(g/2 + 2 k) -+ i w. Jump
   operators given by name gave an operator with no matrix. *)
VerificationTest[
    With[{l = QuantumOperator["Liouvillian"[QuantumOperator[\[Omega] / 2 PauliMatrix[3]], {"J-", "Z"}, {\[Gamma], k}]]},
        Simplify[CharacteristicPolynomial[Normal[l["Matrix"]], x] - x (x + \[Gamma]) ((x + \[Gamma] / 2 + 2 k) ^ 2 + \[Omega] ^ 2)]
    ],
    0,
    TestID -> "Liouvillian-named-jumps-T1-T2-spectrum"
]

(* every spelling of the same jump operators gives the same superoperator *)
VerificationTest[
    With[{h = QuantumOperator[\[Omega] / 2 PauliMatrix[3]]},
        SameQ @@ (Normal[QuantumOperator["Liouvillian"[h, Sequence @@ #]]["Matrix"]] & /@ {
            {{QuantumOperator["J-"], QuantumOperator["Z"]}, {\[Gamma], k}},
            {{"J-", "Z"}, {\[Gamma], k}},
            {{"J-", QuantumOperator["Z"]}, {\[Gamma], k}},
            {{{{0, 0}, {1, 0}}, PauliMatrix[3]}, {\[Gamma], k}},
            {{"J-", "Z"} -> {\[Gamma], k}}
        })
    ],
    True,
    TestID -> "Liouvillian-jump-spellings-agree"
]

(* one jump operator may be given without a list: a name, or a matrix, which is not a list of rows *)
VerificationTest[
    With[{h = QuantumOperator[\[Omega] / 2 PauliMatrix[3]]},
        {
            Normal[QuantumOperator["Liouvillian"[h, "Z", k]]["Matrix"]] === Normal[QuantumOperator["Liouvillian"[h, {QuantumOperator["Z"]}, {k}]]["Matrix"]],
            Normal[QuantumOperator["Liouvillian"[h, PauliMatrix[3], k]]["Matrix"]] === Normal[QuantumOperator["Liouvillian"[h, {QuantumOperator["Z"]}, {k}]]["Matrix"]]
        }
    ],
    {True, True},
    TestID -> "Liouvillian-single-jump-without-list"
]

(* Dephasing alone at rate k, from |+>: the populations stay 1/2 and the coherence decays as
   exp(-2 k t) while it turns at w, the evolution of the named-jump Liouvillian at time t. *)
VerificationTest[
    With[{\[Omega]0 = 1.3, k0 = 0.2, t0 = 1.7},
        With[{rho = (Exp[t0 QuantumOperator["Liouvillian"[QuantumOperator[\[Omega]0 / 2 PauliMatrix[3]], {"Z"}, {k0}]]])[QuantumState["+"]]["DensityMatrix"]},
            Max[Abs[Normal[rho] - {{1 / 2, Exp[- 2 k0 t0 - I \[Omega]0 t0] / 2}, {Exp[- 2 k0 t0 + I \[Omega]0 t0] / 2, 1 / 2}}]] < 10 ^ -10
        ]
    ],
    True,
    TestID -> "Liouvillian-named-dephasing-coherence-decay"
]

(* the "Hamiltonian" form takes the same names *)
VerificationTest[
    With[{h = QuantumOperator[\[Omega] / 2 PauliMatrix[3]]},
        Normal[QuantumOperator["Hamiltonian"[h, {"J-", "Z"}, {\[Gamma], k}]]["Matrix"]] === Normal[QuantumOperator["Hamiltonian"[h, {QuantumOperator["J-"], QuantumOperator["Z"]}, {\[Gamma], k}]]["Matrix"]]
    ],
    True,
    TestID -> "Hamiltonian-named-jumps"
]

(* a jump operator that cannot be built fails with a message, not with a silent Failure *)
VerificationTest[
    QuantumOperator["Liouvillian"[QuantumOperator["Z"], {"NotAnOperatorName"}, {k}]],
    _Failure,
    {QuantumOperator::invalidName, QuantumOperator::jump},
    SameTest -> MatchQ,
    TestID -> "Liouvillian-unknown-jump-name-message"
]

(* a matrix that is not square is no jump operator: it fails with a message rather than
   dropping out of the dissipator *)
VerificationTest[
    QuantumOperator["Liouvillian"[QuantumOperator["Z"], {{1, 2, 3}}, k]],
    _Failure,
    {QuantumOperator::jump},
    SameTest -> MatchQ,
    TestID -> "Liouvillian-non-square-jump-message"
]

(* a number is read as QuantumOperator reads it, here c times the identity, and a jump
   proportional to the identity leaves the state alone: only the Hamiltonian part remains *)
VerificationTest[
    Normal[QuantumOperator["Liouvillian"[QuantumOperator[\[Omega] / 2 PauliMatrix[3]], 5 / 2, k]]["Matrix"]] -
        Normal[QuantumOperator["Liouvillian"[QuantumOperator[\[Omega] / 2 PauliMatrix[3]]]]["Matrix"]] // Simplify,
    ConstantArray[0, {4, 4}],
    TestID -> "Liouvillian-identity-jump-no-dissipation"
]

(* a qutrit Hamiltonian with a qubit jump operator fails with a message *)
VerificationTest[
    QuantumOperator["Liouvillian"[QuantumOperator[DiagonalMatrix[{1, 0, -1}]], {"Z"}, {k}]],
    _Failure,
    {QuantumOperator::jumpdims},
    SameTest -> MatchQ,
    TestID -> "Liouvillian-jump-dimension-mismatch-message"
]

EndTestSection[]


BeginTestSection["QuantumEvolve - jump operators given by name"]

(* Dephasing at rate k from |+> under H = w/2 Z: the populations stay 1/2 and the coherence is
   exp(-2 k t -+ i w t)/2. Jump operators given by name failed with QuantumEvolve::jump. *)
VerificationTest[
    With[{w = 1.3, k = 0.2, t0 = 1.7},
        With[{rho = QuantumEvolve[QuantumOperator[w / 2 PauliMatrix[3]], {"Z"} -> {k}, QuantumState["+"], {t, 0, 2}][t0]["DensityMatrix"]},
            Max[Abs[Normal[rho] - {{1 / 2, Exp[- 2 k t0 - I w t0] / 2}, {Exp[- 2 k t0 + I w t0] / 2, 1 / 2}}]] < 10 ^ -5
        ]
    ],
    True,
    TestID -> "QuantumEvolve-named-dephasing"
]

(* named and built jump operators give the same evolution, with rates and without *)
VerificationTest[
    With[{h = QuantumOperator[1.1 / 2 PauliMatrix[3]], qs = QuantumState["+"]},
        {
            Max[Abs[Normal[QuantumEvolve[h, {"J-", "Z"} -> {0.3, 0.1}, qs, {t, 0, 2}][1.5]["DensityMatrix"]] -
                Normal[QuantumEvolve[h, {QuantumOperator["J-"], QuantumOperator["Z"]} -> {0.3, 0.1}, qs, {t, 0, 2}][1.5]["DensityMatrix"]]]] < 10 ^ -6,
            Max[Abs[Normal[QuantumEvolve[h, {"J-", PauliMatrix[3]}, qs, {t, 0, 2}][1.5]["DensityMatrix"]] -
                Normal[QuantumEvolve[h, {QuantumOperator["J-"], QuantumOperator["Z"]}, qs, {t, 0, 2}][1.5]["DensityMatrix"]]]] < 10 ^ -6
        }
    ],
    {True, True},
    TestID -> "QuantumEvolve-named-jumps-agree"
]

(* a jump operator of another dimension than the Hamiltonian's qudits fails with a message *)
VerificationTest[
    QuantumEvolve[QuantumOperator[0.7 PauliMatrix[3]], {IdentityMatrix[3]}, QuantumState["+"], {t, 0, 1}],
    _Failure,
    {QuantumEvolve::jumpdims},
    SameTest -> MatchQ,
    TestID -> "QuantumEvolve-jump-dimension-message"
]

(* a jump operator that is not square fails with the message the "Liouvillian" constructor gives *)
VerificationTest[
    QuantumEvolve[QuantumOperator["Z"], {{{1, 0}}} -> {0.1}, QuantumState["+"], {t, 0, 1}],
    _Failure,
    {QuantumOperator::jump},
    SameTest -> MatchQ,
    TestID -> "QuantumEvolve-non-square-jump-message"
]

(* a name that builds no operator fails with the message the "Liouvillian" constructor gives *)
VerificationTest[
    QuantumEvolve[QuantumOperator["Z"], {"NotAnOperatorName"} -> {0.1}, QuantumState["+"], {t, 0, 1}],
    _Failure,
    {QuantumOperator::invalidName, QuantumOperator::jump},
    SameTest -> MatchQ,
    TestID -> "QuantumEvolve-unknown-jump-name-message"
]

EndTestSection[]
