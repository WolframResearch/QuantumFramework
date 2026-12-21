
Needs["Wolfram`QuantumFramework`"]
Needs["Wolfram`QuantumFramework`SecondQuantization`"]

(* The summation index of a "Series" result is owned by the paclet and prints as a
   plain letter; rename it to a local symbol so the expected values below do not
   pin an internal name. *)
normalizeIndex[expr_, s_] :=
    expr /. Inactive[Sum][b_, {i_, lo_, hi_}] :> Inactive[Sum][b /. i -> s, {s, lo, hi}]

$v1 = {{SuperDagger[\[FormalA]]}, {\[FormalA]}};
$v2 = {{SuperDagger[\[FormalA]], SuperDagger[\[FormalB]]}, {\[FormalA], \[FormalB]}};

(* The anti-normal rule set is the image of rulesNO under the automorphism
   a -> a^dagger, a^dagger -> -a, which carries creator-left words to annihilator-left
   ones and sends a^dagger a to -(a a^dagger + 1).  Each expected form below was checked
   against a truncated Fock-space evaluation of both sides before being recorded here. *)


BeginTestSection["BosonicExpOrder - Ordering option"]

(* the default must remain the normal-ordering behaviour that predates the option *)
VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*SuperDagger[\[FormalA]]**\[FormalA]], $v1] ===
        BosonicExpOrder[Exp[\[Lambda]*SuperDagger[\[FormalA]]**\[FormalA]],
            $v1, "Ordering" -> "Normal"],
    True,
    TestID -> "BosonicExpAnti-DefaultIsNormal"
]

(* "Normal" and "Antinormal" are the only accepted settings; anything else must fail
   loudly rather than fall through to one of them *)
VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*SuperDagger[\[FormalA]]**\[FormalA]],
        $v1, "Ordering" -> "NotAnOrdering"],
    $Failed,
    {BosonicExpOrder::ordering},
    TestID -> "BosonicExpAnti-RejectsUnknownOrdering"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - anti-normal number-operator exponentials"]

(* e^(l a a^dag) = A[e^((1 - e^-l) a a^dag)], the mirror of the Stirling/Touchard form.
   Equivalently (1-c)^-(n+1) with c = 1 - e^-l, which is where the sign flip comes from. *)
VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*\[FormalA]**SuperDagger[\[FormalA]]],
        $v1, "Ordering" -> "Antinormal"],
    AntinormalOrdered[E^((1 - E^(-\[Lambda]))*\[FormalA]**SuperDagger[\[FormalA]]), $v1],
    TestID -> "BosonicExpAnti-NumberOperatorAAdag"
]

(* the same expansion for a^dag a picks up the scalar e^-l, which the Times UpValue
   absorbs into the AntinormalOrdered argument *)
VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*SuperDagger[\[FormalA]]**\[FormalA]],
        $v1, "Ordering" -> "Antinormal"],
    AntinormalOrdered[
        E^(-\[Lambda] + (1 - E^(-\[Lambda]))*\[FormalA]**SuperDagger[\[FormalA]]), $v1],
    TestID -> "BosonicExpAnti-NumberOperatorAdagA"
]

(* "Series" resolves the marker into annihilator-left monomials a^k (a^dag)^k *)
VerificationTest[
    normalizeIndex[
        BosonicExpOrder[Exp[\[Lambda]*\[FormalA]**SuperDagger[\[FormalA]]],
            $v1, "Ordering" -> "Antinormal"]["Series"], k],
    Inactive[Sum][
        ((1 - E^(-\[Lambda]))^k*GeneralizedPower[NonCommutativeMultiply, \[FormalA], k]**
            GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], k])/k!,
        {k, 0, Infinity}],
    TestID -> "BosonicExpAnti-NumberOperatorResolving"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - anti-normal linear and quadratic rules"]

(* Weyl splitting: the Gaussian prefactor flips sign and the factors swap order *)
VerificationTest[
    BosonicExpOrder[Exp[\[Alpha]*SuperDagger[\[FormalA]] + \[Beta]*\[FormalA]],
        $v1, "Ordering" -> "Antinormal"],
    E^(\[FormalA]*\[Beta])**E^(\[Alpha]*SuperDagger[\[FormalA]])/E^((\[Alpha]*\[Beta])/2),
    TestID -> "BosonicExpAnti-WeylSplitting"
]

(* the reordering rule matches the opposite input shape to its normal counterpart *)
VerificationTest[
    BosonicExpOrder[Exp[\[Beta]*SuperDagger[\[FormalA]]]**Exp[\[Alpha]*\[FormalA]],
        $v1, "Ordering" -> "Antinormal"],
    E^(\[FormalA]*\[Alpha])**E^(\[Beta]*SuperDagger[\[FormalA]])/E^(\[Alpha]*\[Beta]),
    TestID -> "BosonicExpAnti-ReorderProduct"
]

(* squeeze from a factored input; the middle factor becomes (1-4ab)^(a a^dag) rather
   than (1-4ab)^-(a^dag a) *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Beta]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]]**
            Exp[\[Alpha]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]],
        $v1, "Ordering" -> "Antinormal"],
    E^((\[Alpha]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2])/
            (1 - 4*\[Alpha]*\[Beta]))**
        (1 - 4*\[Alpha]*\[Beta])^(\[FormalA]**SuperDagger[\[FormalA]])**
        E^((\[Beta]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2])/
            (1 - 4*\[Alpha]*\[Beta]))/Sqrt[1 - 4*\[Alpha]*\[Beta]],
    TestID -> "BosonicExpAnti-SqueezeFactored"
]

(* squeeze from a summed input; 1/2 + a^dag a becomes 1/2 - a a^dag *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Alpha]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
            \[Beta]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]],
        $v1, "Ordering" -> "Antinormal"],
    E^((\[Alpha]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]*
            Tan[2*Sqrt[\[Alpha]*\[Beta]]])/(2*Sqrt[\[Alpha]*\[Beta]]))**
        Sec[2*Sqrt[\[Alpha]*\[Beta]]]^(1/2 - \[FormalA]**SuperDagger[\[FormalA]])**
        E^((\[Beta]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]*
            Tan[2*Sqrt[\[Alpha]*\[Beta]]])/(2*Sqrt[\[Alpha]*\[Beta]])),
    TestID -> "BosonicExpAnti-SqueezeSummed"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - anti-normal shift rules"]

(* P(a,a^dag) e^(a a) = e^(a a) A[P(a, a^dag - a)]: the exponential migrates left and the
   shift changes sign, with BosonicAntinormalOrder reducing the shifted polynomial *)
VerificationTest[
    BosonicExpOrder[
        (SuperDagger[\[FormalA]]**SuperDagger[\[FormalA]]**\[FormalA])**
            Exp[\[Alpha]*\[FormalA]],
        $v1, "Ordering" -> "Antinormal"],
    E^(\[FormalA]*\[Alpha])**(2*\[Alpha] + \[FormalA]*\[Alpha]^2 +
        \[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2] -
        2*\[Alpha]*\[FormalA]**SuperDagger[\[FormalA]] - 2*SuperDagger[\[FormalA]]),
    TestID -> "BosonicExpAnti-ShiftRight"
]

(* e^(b a^dag) P(a,a^dag) = A[P(a - b, a^dag)] e^(b a^dag) *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Beta]*SuperDagger[\[FormalA]]]**
            (SuperDagger[\[FormalA]]**\[FormalA]**\[FormalA]),
        $v1, "Ordering" -> "Antinormal"],
    (-2*\[FormalA] + 2*\[Beta] - 2*\[Beta]*\[FormalA]**SuperDagger[\[FormalA]] +
        GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]**SuperDagger[\[FormalA]] +
        \[Beta]^2*SuperDagger[\[FormalA]])**E^(\[Beta]*SuperDagger[\[FormalA]]),
    TestID -> "BosonicExpAnti-ShiftLeft"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - anti-normal Blasiak Thm 4.4"]

(* The mirrored theorem governs one creator flanked by annihilators, e = L + R - 1:
   e^(l a^L a^dag a^R) = (1 + e l a^e)^(-R/e) A[exp((1 - (1 + e l a^e)^(-1/e)) a a^dag)] *)

(* L=2, R=1  ->  e=2, so the prefactor exponent is -R/e = -1/2 *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Lambda]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]**
            SuperDagger[\[FormalA]]**\[FormalA]],
        $v1, "Ordering" -> "Antinormal"],
    AntinormalOrdered[
        (1/Sqrt[1 + 2*\[Lambda]*
            GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]])**
        E^((1 - 1/Sqrt[1 + 2*\[Lambda]*
            GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]])**
            \[FormalA]**SuperDagger[\[FormalA]]), $v1],
    TestID -> "BosonicExpAnti-Thm44-L2R1"
]

(* L=0, R=2  ->  e=1, prefactor exponent -R/e = -2 *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Lambda]*SuperDagger[\[FormalA]]**
            GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]],
        $v1, "Ordering" -> "Antinormal"],
    AntinormalOrdered[
        (1 + \[FormalA]*\[Lambda])^(-2)**
        E^(((\[FormalA]*\[Lambda])/(1 + \[FormalA]*\[Lambda]))**
            \[FormalA]**SuperDagger[\[FormalA]]), $v1],
    TestID -> "BosonicExpAnti-Thm44-L0R2"
]

(* L=2, R=0  ->  e=1 and R=0, so the prefactor is the identity *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Lambda]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]**
            SuperDagger[\[FormalA]]],
        $v1, "Ordering" -> "Antinormal"],
    AntinormalOrdered[
        E^(((\[FormalA]*\[Lambda])/(1 + \[FormalA]*\[Lambda]))**
            \[FormalA]**SuperDagger[\[FormalA]]), $v1],
    TestID -> "BosonicExpAnti-Thm44-L2R0"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - anti-normal two mode"]

(* An exchange exponential e^(a^dagger W a) is anti-normally e^(a (1 - e^-W) a^dagger), with 1 - e^-W
   = (1 - Cos[mu]) + Sinc[mu] W for mu = Sqrt[-alpha beta]: one middle, annihilators left of both creators. *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Alpha]*SuperDagger[\[FormalA]]**\[FormalB] +
            \[Beta]*\[FormalA]**SuperDagger[\[FormalB]]],
        $v2, "Ordering" -> "Antinormal"],
    AntinormalOrdered[E^(-((-1 + Cos[Sqrt[-(\[Alpha]*\[Beta])]])*(\[FormalA]**SuperDagger[\[FormalA]] + \[FormalB]**SuperDagger[\[FormalB]])) +
        (\[Beta]*\[FormalA]**SuperDagger[\[FormalB]] + \[Alpha]*\[FormalB]**SuperDagger[\[FormalA]])*Sinc[Sqrt[-(\[Alpha]*\[Beta])]]), $v2],
    TestID -> "BosonicExpAnti-BeamSplitter"
]

(* the two-mode squeezer does come out strictly annihilator-left *)
VerificationTest[
    BosonicExpOrder[
        Exp[\[Alpha]*\[FormalA]**\[FormalB] +
            \[Beta]*SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]]],
        $v2, "Ordering" -> "Antinormal"],
    Sec[Sqrt[\[Alpha]*\[Beta]]]*(E^((\[Alpha]*\[FormalA]**\[FormalB]*Tan[Sqrt[\[Alpha]*\[Beta]]])/
            Sqrt[\[Alpha]*\[Beta]])**
        Sec[Sqrt[\[Alpha]*\[Beta]]]^(-\[FormalA]**SuperDagger[\[FormalA]] -
            \[FormalB]**SuperDagger[\[FormalB]])**
        E^((\[Beta]*SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]]*
            Tan[Sqrt[\[Alpha]*\[Beta]]])/Sqrt[\[Alpha]*\[Beta]])),
    TestID -> "BosonicExpAnti-TwoModeSqueezer"
]

(* mirror of TwoModeInterleavedExponentialsStayApart: another mode's exponentials are not
   a polynomial for the anti-normal shift rules either.  An anti-normal product is not exact
   on a truncated block (its middle sum runs past the cutoff), so each mode keeps 20 levels:
   the residue is then 1e-16, against 0.04 for the fused exponential *)
VerificationTest[
    Module[{s = 20, big = 40, am, idx, ord},
        am = Normal[AnnihilationOperator[big]["Matrix"]];
        idx = Flatten[Table[s i + j + 1, {i, 0, 2}, {j, 0, 2}]];
        ord = BosonicExpOrder[Exp[0.15 SuperDagger[\[FormalA]]]**Exp[-0.25 \[FormalB]]**
            Exp[0.3 SuperDagger[\[FormalB]]]**Exp[0.2 \[FormalA]], $v2, "Ordering" -> "Antinormal"];
        Max[Abs[Normal[ToTruncatedOperator[ord, {\[FormalA], \[FormalB]}, s]["Matrix"]][[idx, idx]] -
            KroneckerProduct[
                (MatrixExp[0.15 ConjugateTranspose[am]] . MatrixExp[0.2 am])[[;; 3, ;; 3]],
                (MatrixExp[-0.25 am] . MatrixExp[0.3 ConjugateTranspose[am]])[[;; 3, ;; 3]]
            ]]] < 10^-12
    ],
    True,
    TestID -> "BosonicExpAnti-TwoModeInterleavedExponentialsStayApart"
]

(* anti-normal order across modes: annihilators of any mode move left of creators of any other *)
VerificationTest[
    Module[{s = 20, big = 40, am, idx, in, ord, rank},
        am = Normal[AnnihilationOperator[big]["Matrix"]];
        idx = Flatten[Table[s i + j + 1, {i, 0, 2}, {j, 0, 2}]];
        rank = Which[FreeQ[#, SuperDagger], 3, FreeQ[# /. SuperDagger[_] -> 1, \[FormalA] | \[FormalB]], 1, True, 2] &;
        in = Exp[0.15 SuperDagger[\[FormalA]]]**Exp[0.3 SuperDagger[\[FormalB]]]**Exp[-0.25 \[FormalB]]**Exp[0.2 \[FormalA]];
        ord = BosonicExpOrder[in, $v2, "Ordering" -> "Antinormal"];
        {
            rank /@ List @@ Replace[ord, c_ m_NonCommutativeMultiply /; FreeQ[c, \[FormalA] | \[FormalB]] :> m],
            Max[Abs[Normal[ToTruncatedOperator[ord, {\[FormalA], \[FormalB]}, s]["Matrix"]][[idx, idx]] -
                KroneckerProduct[
                    (MatrixExp[0.15 ConjugateTranspose[am]] . MatrixExp[0.2 am])[[;; 3, ;; 3]],
                    (MatrixExp[0.3 ConjugateTranspose[am]] . MatrixExp[-0.25 am])[[;; 3, ;; 3]]
                ]]] < 10^-12
        }
    ],
    {{3, 3, 1, 1}, True},
    TestID -> "BosonicExpAnti-TwoModeInterleavedProductAntinormalOrders"
]

(* In anti-normal order the creators go right: e^{beta a^dagger} e^{sN} = e^{sN} e^{beta e^{-s} a^dagger}
   and e^{sN} e^{beta a} = e^{beta e^{-s} a} e^{sN}. The anti-normal factor is read on the Fock
   diagonal by hand, <n|AN[e^{k + c a a^dagger}]|n> = e^k (1 - c)^{-(n+1)}, and the ladder
   exponential by <m|e^{beta a}|n> = beta^(n-m) Sqrt[n!/m!]/(n-m)!; both products must give
   their plain-operator elements, for m, n <= 3. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        With[{low = If[#3 >= #2, #1^(#3 - #2) Sqrt[#3!/#2!]/(#3 - #2)!, 0] &,
              diag = Function[{f, j}, f /. AntinormalOrdered[Exp[k_. + c_. a ** ad], _] :> E^k (1 - c)^(-(j + 1))]},
            With[{r1 = BosonicExpOrder[Exp[be ad] ** Exp[s ad ** a], $v1, "Ordering" -> "Antinormal"],
                  r2 = BosonicExpOrder[Exp[s ad ** a] ** Exp[be a], $v1, "Ordering" -> "Antinormal"]},
                {MatchQ[r1, _AntinormalOrdered ** Power[E, _]], MatchQ[r2, Power[E, _] ** _AntinormalOrdered],
                 Simplify @ Table[diag[r1[[1]], m] (r1[[2]] /. Exp[x_ ad] :> low[x, n, m]) - low[be, n, m] E^(s n), {m, 0, 3}, {n, 0, 3}],
                 Simplify @ Table[(r2[[1]] /. Exp[x_ a] :> low[x, m, n]) diag[r2[[2]], n] - E^(s m) low[be, m, n], {m, 0, 3}, {n, 0, 3}]}
            ]
        ]
    ],
    {True, True, ConstantArray[0, {4, 4}], ConstantArray[0, {4, 4}]},
    TestID -> "BosonicExpAnti-LadderExponentialPastNumberExponential"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - number powers beside an anti-normal middle"]

(* x^(c.M) AN[s e^(k + d.M)] = AN[s x^m e^(k + (1 - (1 - d) x^-c).M)], M_i = a_i a_i^dagger, on either side;
   a power written with a^dagger a converts through a a^dagger = a^dagger a + 1. The merged middle is read
   on the Fock diagonal by hand, <n|AN[s e^(k + c.M)]|n> = s e^k Prod (1 - c_i)^-(n_i + 1). *)
anDiag[AntinormalOrdered[f_, _], ms_, ns_] :=
    With[{e = Expand[FirstCase[f, Power[E, x_] :> x, 0, {0, Infinity}]]},
        With[{c = Coefficient[e, #] & /@ ms}, (f /. Power[E, _] -> 1) Exp[e - c . ms] Times @@ ((1 - c)^-(ns + 1))]];

VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        With[{r1 = BosonicExpOrder[x^(ad ** a) ** AntinormalOrdered[Exp[d a ** ad], $v1], $v1, "Ordering" -> "Antinormal"],
              r2 = BosonicExpOrder[AntinormalOrdered[Exp[k + d a ** ad], $v1] ** x^(a ** ad), $v1, "Ordering" -> "Antinormal"]},
            {MatchQ[r1, _AntinormalOrdered], MatchQ[r2, _AntinormalOrdered],
             Simplify @ Table[anDiag[r1, {a ** ad}, {n}] - x^n (1 - d)^-(n + 1), {n, 0, 4}],
             Simplify @ Table[anDiag[r2, {a ** ad}, {n}] - E^k x^(n + 1) (1 - d)^-(n + 1), {n, 0, 4}]}
        ]
    ],
    {True, True, ConstantArray[0, 5], ConstantArray[0, 5]},
    TestID -> "BosonicExpAnti-NumberPowerIntoMiddle"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - anti-normal Gaussian middles"]

(* AN[e^(a C a^dagger)] = det(1 - C)^-1 :e^(a^dagger ((1 - C)^-T - 1) a):, C read as a_i C_ij a_j^dagger, so two
   such middles merge into one with 1 - C = (1 - C1)(1 - C2) and the determinants cancel; C1 and C2 do not commute *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]]},
        Replace[BosonicExpOrder[AntinormalOrdered[Exp[u a ** bd + v b ** ad], $v2] ** AntinormalOrdered[Exp[x a ** bd + y b ** ad], $v2], $v2, "Ordering" -> "Antinormal"],
            AntinormalOrdered[Exp[e_], _] :> Simplify[e - (-u y a ** ad + (u + x) a ** bd + (v + y) b ** ad - v x b ** bd)]]
    ],
    0,
    TestID -> "BosonicExpAnti-MiddleMerge"
]

(* the merge keeps prefactors and constants; on the Fock diagonal it is the product of the two diagonals,
   <n|AN[e^(k + c a a^dagger)]|n> = e^k (1 - c)^-(n + 1) *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        With[{r = BosonicExpOrder[AntinormalOrdered[2 Exp[s + c a ** ad], $v1] ** AntinormalOrdered[Exp[d a ** ad], $v1], $v1, "Ordering" -> "Antinormal"]},
            {MatchQ[r, _AntinormalOrdered], Simplify @ Table[anDiag[r, {a ** ad}, {n}] - 2 E^s (1 - c)^-(n + 1) (1 - d)^-(n + 1), {n, 0, 4}]}
        ]
    ],
    {True, ConstantArray[0, 5]},
    TestID -> "BosonicExpAnti-MiddleMergeFockDiagonal"
]

(* normal ordering a Gaussian anti-normal middle by the closed form above: the three-mode form was recorded from
   the Gaussian smoothing of the symbol, and a merged two-mode middle comes out within seconds, equal to normal
   ordering its two factors and merging them in normal order *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], cc = \[FormalC], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]], cd = SuperDagger[\[FormalC]],
          v3 = {{SuperDagger[\[FormalA]], SuperDagger[\[FormalB]], SuperDagger[\[FormalC]]}, {\[FormalA], \[FormalB], \[FormalC]}},
          coh = BosonicMatrixElement[{{u1, u2}, {w1, w2}}, #, $v2, "Basis" -> "Coherent"] &},
        {BosonicExpOrder[AntinormalOrdered[Exp[1/2 a ** ad + 1/3 a ** bd - 1/5 a ** cd + 1/7 b ** ad + 1/4 b ** bd + 2/9 b ** cd - 1/6 cc ** ad + 1/8 cc ** bd + 1/3 cc ** cd], v3], v3] ===
            NormalOrdered[22680/4429 Exp[(ad ** (12562 a + 2640 b - 4860 cc) + bd ** (8946 a + 4750 b + 315 cc) + cd ** (-3444 a + 3744 b + 5992 cc))/8858], v3],
         Simplify[coh[BosonicExpOrder[AntinormalOrdered[Exp[p a ** ad + (u - q u) a ** bd + (v - p v) b ** ad + q b ** bd], $v2], $v2, TimeConstraint -> 5]] -
            coh[BosonicExpOrder[AntinormalOrdered[Exp[u a ** bd + v b ** ad], $v2] ** AntinormalOrdered[Exp[p a ** ad + q b ** bd], $v2], $v2]]]}
    ],
    {True, 0},
    TestID -> "BosonicExpAnti-GaussianMiddleToNormal"
]

EndTestSection[]
