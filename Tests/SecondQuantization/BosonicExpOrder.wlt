
Needs["Wolfram`QuantumFramework`"]
Needs["Wolfram`QuantumFramework`SecondQuantization`"]

(* The summation index of a "Series" result is owned by the paclet and prints as a
   plain letter; rename it to a local symbol so the expected values below do not
   pin an internal name. *)
normalizeIndex[expr_, s_] :=
    expr /. Inactive[Sum][b_, {i_, lo_, hi_}] :> Inactive[Sum][b /. i -> s, {s, lo, hi}]

$vA = {{SuperDagger[\[FormalA]]}, {\[FormalA]}};
$vB = {{SuperDagger[\[FormalB]]}, {\[FormalB]}};
$vC = {{SuperDagger[\[FormalC]]}, {\[FormalC]}};
$vAB = {{SuperDagger[\[FormalA]], SuperDagger[\[FormalB]]}, {\[FormalA], \[FormalB]}};


BeginTestSection["BosonicExpOrder - independence from parallel sub-kernels"]

(* Ordering a sum must not depend on the parallel subsystem: sub-kernels do
   not load the paclet, and a parallel split tied the answer to kernel
   availability (a stalled auto-launch can consume BosonicExpOrder's
   TimeConstraint and hand back the input unchanged).  The known coherent
   shift is pinned in both kernel states, and the definitions are checked
   free of parallel constructs, which is the machine- and run-order-
   independent invariant.  This section stays first in the file so that a
   single-file TestReport catches a parallel split by value; in a shared
   suite session an earlier file may absorb the first call, and the
   undeclared ParallelMap message still fails the test.  The section owns
   the parallel pool: it closes any running kernels and ends with the pool
   empty. *)
VerificationTest[
    (CloseKernels[]; BosonicExpOrder[Exp[\[Alpha]*\[FormalA]]**SuperDagger[\[FormalA]], $vA]),
    (\[Alpha] + SuperDagger[\[FormalA]])**E^(\[FormalA]*\[Alpha]),
    TestID -> "PlusSplitZeroKernels"
]

VerificationTest[
    (LaunchKernels[2];
    With[{ordered = BosonicExpOrder[Exp[\[Alpha]*\[FormalA]]**SuperDagger[\[FormalA]], $vA]},
    CloseKernels[]; ordered]),
    (\[Alpha] + SuperDagger[\[FormalA]])**E^(\[FormalA]*\[Alpha]),
    TestID -> "PlusSplitLaunchedKernels"
]

(* The same contract at the source level, at no runtime cost on any machine:
   the ordering heads carry no parallel constructs in their definitions. *)
VerificationTest[
    FreeQ[{DownValues[BosonicNormalOrder], DownValues[BosonicAntinormalOrder]},
    ParallelMap | Parallelize | ParallelTable],
    True,
    TestID -> "OrderingHeadsFreeOfParallelConstructs"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - ordering sums"]

(* Both ordering heads are linear over sums.  A two-mode sum with a declared
   scalar shows what one mode cannot: cross-mode factors commute into
   creators-left order and each mode's [a, a\[Dagger]] = 1 contributes its own
   c-number. *)
VerificationTest[
    BosonicNormalOrder[\[FormalA]**SuperDagger[\[FormalA]] + \[FormalB]**SuperDagger[\[FormalB]] +
    \[FormalA]**SuperDagger[\[FormalB]] + \[Lambda]*SuperDagger[\[FormalA]]**\[FormalB],
    $vAB],
    2 + SuperDagger[\[FormalA]]**\[FormalA] + \[Lambda]*SuperDagger[\[FormalA]]**\[FormalB] +
    SuperDagger[\[FormalB]]**\[FormalA] + SuperDagger[\[FormalB]]**\[FormalB],
    TestID -> "TwoModeSumNormalOrders"
]

(* Reducing the sum whole collects scalar coefficients across summands. *)
VerificationTest[
    BosonicAntinormalOrder[SuperDagger[\[FormalA]]**\[FormalA] -
    4*\[Lambda]*SuperDagger[\[FormalA]]**\[FormalA],
    $vA],
    -1 + 4*\[Lambda] + (1 - 4*\[Lambda])*\[FormalA]**SuperDagger[\[FormalA]],
    TestID -> "AntinormalSumCollects"
]

(* The invariant itself: ordering a sum equals the sum of the ordered parts,
   for both heads, through degree two and a scalar-weighted term. *)
VerificationTest[
    With[{
        x = \[FormalA]**SuperDagger[\[FormalA]],
        y = GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]**\[FormalA],
        z = \[Lambda]*\[FormalA],
        vars = $vA
    },
        {
            Simplify[BosonicNormalOrder[x + y + z, vars] -
                Total[BosonicNormalOrder[#, vars] & /@ {x, y, z}]],
            Simplify[BosonicAntinormalOrder[x + y + z, vars] -
                Total[BosonicAntinormalOrder[#, vars] & /@ {x, y, z}]]
        }
    ],
    {0, 0},
    TestID -> "OrderingLinearOverSums"
]

(* An unknown method on a sum fails once, not once per summand; Automatic
   routes to the default reduction. *)
VerificationTest[
    BosonicNormalOrder[\[FormalA] + SuperDagger[\[FormalA]],
    $vA, Method -> "NoSuchMethod"],
    $Failed,
    {BosonicNormalOrder::unknownMethod},
    TestID -> "UnknownMethodOnSumFailsOnce"
]

VerificationTest[
    BosonicNormalOrder[\[FormalA]**SuperDagger[\[FormalA]],
    $vA, Method -> Automatic],
    1 + SuperDagger[\[FormalA]]**\[FormalA],
    TestID -> "AutomaticMethodRoutesToDefault"
]

(* A summand the Blasiak formula rejects fails the whole sum: no $Failed may
   survive inside a Plus. *)
VerificationTest[
    BosonicNormalOrder[\[FormalA]**SuperDagger[\[FormalA]] + Sin[\[FormalA]],
    $vA, Method -> "Blasiak"],
    $Failed,
    {BosonicNormalOrder::ladpoly},
    TestID -> "BlasiakPartialFailureCollapses"
]

(* The general-degree coherent shift: e^{\[Alpha] a} a\[Dagger]^m normal-orders
   to the binomial shift (\[Alpha] + a\[Dagger])^m e^{\[Alpha] a}, checked
   through degree six. *)
VerificationTest[
    Table[Simplify[BosonicExpOrder[Exp[\[Alpha]*\[FormalA]]**
        GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], m], $vA] -
        Sum[Binomial[m, j]*\[Alpha]^(m - j)*
            If[j === 0, 1, GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], j]],
            {j, 0, m}]**E^(\[FormalA]*\[Alpha])], {m, 1, 6}],
    {0, 0, 0, 0, 0, 0},
    TestID -> "GeneralDegreeShiftIsBinomial"
]

(* The Blasiak route agrees with the default reduction on a sum, not only on
   monomials. *)
VerificationTest[
    BosonicNormalOrder[\[FormalA]**SuperDagger[\[FormalA]] +
    SuperDagger[\[FormalA]]**\[FormalA]**SuperDagger[\[FormalA]],
    $vA, Method -> "Blasiak"],
    1 + GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]**\[FormalA] +
    SuperDagger[\[FormalA]]**\[FormalA] + SuperDagger[\[FormalA]],
    TestID -> "BlasiakSumMatchesDefaultRoute"
]

(* The reducer recovers its own canonical relation, and both orderings are
   idempotent on an already-ordered sum. *)
VerificationTest[
    With[{x = SuperDagger[\[FormalA]]**\[FormalA]**SuperDagger[\[FormalA]] + \[Lambda]*\[FormalA],
        vars = $vA},
        {
            BosonicNormalOrder[Commutator[\[FormalA], SuperDagger[\[FormalA]]], vars],
            Simplify[BosonicNormalOrder[BosonicNormalOrder[x, vars],
                vars] -
                BosonicNormalOrder[x, vars]],
            Simplify[BosonicAntinormalOrder[BosonicAntinormalOrder[x, vars],
                vars] -
                BosonicAntinormalOrder[x, vars]]
        }
    ],
    {1, 0, 0},
    TestID -> "OrderingIdempotentAndCanonical"
]

(* Arbitrary degree: the vacuum moments <0|a^m a\[Dagger]^m|0> = m! pin the
   ladder algebra at every degree up to ten operators. *)
VerificationTest[
    Table[BosonicVEV[GeneralizedPower[NonCommutativeMultiply, \[FormalA], m]**
    GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], m],
    $vA], {m, 1, 5}],
    {1, 2, 6, 24, 120},
    TestID -> "VacuumMomentsAreFactorials"
]

(* The beam-splitter generator conserves the total photon number and rotates
   the number difference: one commutator normal-orders to zero, the other to
   the orthogonal cross-mode pair. *)
VerificationTest[
    With[{
        gen = \[FormalA]**SuperDagger[\[FormalB]] + SuperDagger[\[FormalA]]**\[FormalB],
        vars = $vAB
    },
        {
            BosonicNormalOrder[Commutator[
                SuperDagger[\[FormalA]]**\[FormalA] + SuperDagger[\[FormalB]]**\[FormalB], gen], vars],
            BosonicNormalOrder[Commutator[
                SuperDagger[\[FormalA]]**\[FormalA] - SuperDagger[\[FormalB]]**\[FormalB], gen], vars]
        }
    ],
    {0, 2*SuperDagger[\[FormalA]]**\[FormalB] - 2*SuperDagger[\[FormalB]]**\[FormalA]},
    TestID -> "NumberConservationNormalOrders"
]

(* Independent numeric check against truncated Fock matrices, as in
   Antinormal.wlt: the realization map is validated on the number operator
   first, then each ordered sum must act identically to its original on a
   sub-block safely below the truncation edge. *)
VerificationTest[
    Module[{size = 12, block = 8, am, adm, toMatrix, pN, pA, vars},
        am = AnnihilationOperator[size]["Matrix"];
        adm = ConjugateTranspose[am];
        vars = $vA;
        toMatrix[e_Plus] := Total[toMatrix /@ (List @@ e)];
        toMatrix[e_ /; FreeQ[e, \[FormalA]]] := e IdentityMatrix[size, SparseArray];
        toMatrix[e_] := e /. {
            GeneralizedPower[NonCommutativeMultiply, op_, p_] :>
                MatrixPower[op /. {SuperDagger[\[FormalA]] -> adm, \[FormalA] -> am}, p],
            SuperDagger[\[FormalA]] -> adm,
            \[FormalA] -> am,
            NonCommutativeMultiply -> Dot
        };
        pN = \[FormalA]**\[FormalA]**SuperDagger[\[FormalA]]**SuperDagger[\[FormalA]] +
            \[FormalA]**SuperDagger[\[FormalA]];
        pA = SuperDagger[\[FormalA]]**\[FormalA] + SuperDagger[\[FormalA]];
        {
            Normal[Diagonal[Take[toMatrix[\[FormalA]**SuperDagger[\[FormalA]]], block, block]]],
            Max[Abs[Take[toMatrix[BosonicNormalOrder[pN, vars]] - toMatrix[pN], block, block]]],
            Max[Abs[Take[toMatrix[BosonicAntinormalOrder[pA, vars]] - toMatrix[pA], block, block]]]
        }
    ],
    {Range[8], 0, 0},
    TestID -> "SumRealizationMatchesTruncatedFock"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - number-operator exponentials"]

(* Exp[lambda a^dagger a] normal-orders to the Stirling/Touchard form
   NormalOrdered[Exp[(E^lambda - 1) a^dagger a]].  The "Series" property re-expresses
   that as an inactive sum over normally-ordered monomials. *)
VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*SuperDagger[\[FormalA]]**\[FormalA]], $vA],
    NormalOrdered[E^((-1 + E^\[Lambda])*SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "NormalOrderedRes1"
]

VerificationTest[
    normalizeIndex[
        BosonicExpOrder[Exp[\[Lambda]*SuperDagger[\[FormalA]]**\[FormalA]], $vA]["Series"], k],
    Inactive[Sum][
    ((-1 + E^\[Lambda])^k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], k]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], k])/k!, {k, 0, Infinity}],
    TestID -> "NormalOrderResolving"
]

VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*\[FormalA]**SuperDagger[\[FormalA]]], $vA],
    E^\[Lambda]*NormalOrdered[
    E^((-1 + E^\[Lambda])*SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "NormalOrderedRes2"
]

VerificationTest[
    normalizeIndex[
        BosonicExpOrder[Exp[\[Lambda]*\[FormalA]**SuperDagger[\[FormalA]]], $vA]["Series"], k],
    E^\[Lambda]*Inactive[Sum][
    ((-1 + E^\[Lambda])^k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], k]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], k])/k!, {k, 0, Infinity}],
    TestID -> "NormalOrderedResolving2"
]

VerificationTest[
    BosonicExpOrder[Exp[(3/10)*SuperDagger[\[FormalA]]**\[FormalA]], $vA],
    NormalOrdered[E^((-1 + E^(3/10))*SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "NormalOrderedResExactNumber"
]

VerificationTest[
    BosonicExpOrder[Exp[0.3*SuperDagger[\[FormalB]]**\[FormalB]], $vB],
    NormalOrdered[E^((Exp[0.3] - 1)*SuperDagger[\[FormalB]]**\[FormalB]), $vB],
    TestID -> "NormalOrderOtherVariableAndFloat"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - linear ladder combinations"]

(* A linear combination in a and a^dagger disentangles by the Weyl relation,
   picking up the Gaussian prefactor Exp[alpha beta / 2]. *)
VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*\[FormalA] + \[Beta]*SuperDagger[\[FormalA]]], $vA],
    Exp[(\[Beta]*\[Lambda])/2]*Exp[\[Beta]*SuperDagger[\[FormalA]]]**
    Exp[\[Lambda]*\[FormalA]],
    TestID -> "LinearCombinationLadder"
]

VerificationTest[
    BosonicExpOrder[Exp[\[Lambda]*\[FormalA] + \[Beta]*SuperDagger[\[FormalA]]], $vA, 
    Assumptions -> \[Beta] == 1/\[Lambda]],
    Sqrt[E]*E^(\[Beta]*SuperDagger[\[FormalA]])**E^(\[FormalA]*\[Lambda]),
    TestID -> "TestAssumptions"
]

VerificationTest[
    BosonicExpOrder[Exp[0.3*\[FormalA] + 0.5*SuperDagger[\[FormalA]]], $vA],
    1.0778841508846315*E^(0.5*SuperDagger[\[FormalA]])**E^(0.3*\[FormalA]),
    TestID -> "LinearCombinationLadderFloat"
]

VerificationTest[
    BosonicExpOrder[Exp[0.8*SuperDagger[\[FormalA]] + 0.5*\[FormalA]], $vA],
    E^((0.8*0.5)/2)*E^(0.8*SuperDagger[\[FormalA]])**E^(0.5*\[FormalA]),
    TestID -> "LinearCombinationLadderFloat2"
]

(* The symbolic displacement is written in the declared variables, FieldVariables[] by
   default, and normal-orders to its own "Normal" form in the same variables. *)
VerificationTest[
    {BosonicExpOrder[DisplacementOperator[\[Alpha], Infinity], FieldVariables[]] ===
        DisplacementOperator[\[Alpha], Infinity, "Ordering" -> "Normal"],
     BosonicExpOrder[DisplacementOperator[\[Alpha], Infinity, {\[FormalB]}], {\[FormalB]}] ===
        DisplacementOperator[\[Alpha], Infinity, {\[FormalB]}, "Ordering" -> "Normal"],
     And @@ Table[
        DisplacementOperator[\[Alpha], Infinity, {\[FormalB]}, "Ordering" -> o] === (DisplacementOperator[\[Alpha], Infinity, "Ordering" -> o] /. \[FormalA] -> \[FormalB]) &&
        SqueezeOperator[\[Xi], Infinity, {\[FormalB]}, "Ordering" -> o] === (SqueezeOperator[\[Xi], Infinity, "Ordering" -> o] /. \[FormalA] -> \[FormalB]),
        {o, {"Weak", "Normal", "Antinormal"}}]},
    {True, True, True},
    TestID -> "DisplacementOperatorNormal"
]

(* A displacement or squeeze acts on one mode; declaring two is refused. *)
VerificationTest[
    {DisplacementOperator[\[Alpha], Infinity, {\[FormalA], \[FormalB]}], SqueezeOperator[\[Xi], Infinity, {\[FormalA], \[FormalB]}]},
    {$Failed, $Failed},
    {DisplacementOperator::ladone, SqueezeOperator::ladone},
    TestID -> "SymbolicOperatorOneMode"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - SU(1,1) disentangling and squeezing"]

(* Quadratic (two-photon) generators close on su(1,1), so products and sums of
   Exp[alpha a a] and Exp[beta a^dagger a^dagger] disentangle into the
   Exp[a^dagger a^dagger] . (...)^(a^dagger a) . Exp[a a] disentangled form. *)
VerificationTest[
    BosonicExpOrder[Exp[k*\[FormalC]**\[FormalC]]**
    Exp[m*SuperDagger[\[FormalC]]**SuperDagger[\[FormalC]]], $vC, "Ordering" -> "Disentangled"],
    E^((m*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalC]], 2])/
    (1 - 4*k*m))**(1 - 4*k*m)^(-SuperDagger[\[FormalC]]**\[FormalC])**
    E^((k*GeneralizedPower[NonCommutativeMultiply, \[FormalC], 2])/(1 - 4*k*m))/Sqrt[1 - 4*k*m],
    TestID -> "SU11RuleApply"
]

VerificationTest[
    BosonicExpOrder[Exp[Conjugate[\[Lambda]]*\[FormalC]**\[FormalC]]**
    Exp[\[Lambda]*SuperDagger[\[FormalC]]**SuperDagger[\[FormalC]]], $vC, "Ordering" -> "Disentangled"],
    E^((\[Lambda]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalC]], 2])/
    (1 - 4*\[Lambda]*Conjugate[\[Lambda]]))**(1 - 4*\[Lambda]*Conjugate[\[Lambda]])^
    (-SuperDagger[\[FormalC]]**\[FormalC])**
    E^((Conjugate[\[Lambda]]*GeneralizedPower[NonCommutativeMultiply, \[FormalC], 2])/
    (1 - 4*\[Lambda]*Conjugate[\[Lambda]]))/Sqrt[1 - 4*\[Lambda]*Conjugate[\[Lambda]]],
    TestID -> "SU11ApplyConjugate"
]

(* The machine-float coefficients vary by an ulp across machines, so the
   comparison rounds every Real to twelve digits before matching. *)
VerificationTest[
    Evaluate[BosonicExpOrder[Exp[0.5*SuperDagger[\[FormalA]]**SuperDagger[\[FormalA]] -
    0.2*\[FormalA]**\[FormalA]], $vA, "Ordering" -> "Disentangled"]],
    E^(0.4425138959884551*GeneralizedPower[NonCommutativeMultiply,
    SuperDagger[\[FormalA]], 2])**(0.9103119246332295*
    0.8286678001294546^(SuperDagger[\[FormalA]]**\[FormalA]))**
    E^(-0.17700555839538204*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]),
    SameTest -> Function[{a, b},
        (a /. x_Real :> Round[x, 1.*^-12]) === (b /. x_Real :> Round[x, 1.*^-12])],
    TestID -> "DisentanglingWithFloats"
]

(* The same disentangling at exact rationals closes machine-independently,
   keeping the su(1,1) structure the float form collapses. *)
VerificationTest[
    BosonicExpOrder[Exp[(1/2)*SuperDagger[\[FormalA]]**SuperDagger[\[FormalA]] -
    (1/5)*\[FormalA]**\[FormalA]], $vA, "Ordering" -> "Disentangled"],
    E^((Sqrt[5/2]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]*
    Tanh[Sqrt[2/5]])/2)**Sech[Sqrt[2/5]]^(1/2 + SuperDagger[\[FormalA]]**\[FormalA])**
    E^(-((GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]*Tanh[Sqrt[2/5]])/Sqrt[10])),
    TestID -> "DisentanglingExactRationals"
]

VerificationTest[
    BosonicExpOrder[
    Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2] -
    \[Beta]*\[FormalA]**\[FormalA]], $vA, "Ordering" -> "Disentangled"],
    E^((k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]*
    Tan[2*Sqrt[(-k)*\[Beta]]])/(2*Sqrt[(-k)*\[Beta]]))**
    Sec[2*Sqrt[(-k)*\[Beta]]]^(1/2 + SuperDagger[\[FormalA]]**\[FormalA])**
    E^(-((\[Beta]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]*
    Tan[2*Sqrt[(-k)*\[Beta]]])/(2*Sqrt[(-k)*\[Beta]]))),
    TestID -> "DisentanglingSymbolicPassingGP"
]

VerificationTest[
    BosonicExpOrder[
    Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2] -
    \[Beta]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]], $vA, "Ordering" -> "Disentangled"],
    E^((k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]*
    Tan[2*Sqrt[(-k)*\[Beta]]])/(2*Sqrt[(-k)*\[Beta]]))**
    Sec[2*Sqrt[(-k)*\[Beta]]]^(1/2 + SuperDagger[\[FormalA]]**\[FormalA])**
    E^(-((\[Beta]*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]*
    Tan[2*Sqrt[(-k)*\[Beta]]])/(2*Sqrt[(-k)*\[Beta]]))),
    TestID -> "DisentanglingSymbolicPassingGP2"
]

VerificationTest[
    BosonicExpOrder[Exp[(1/2)*(r/E^(I*\[Theta]))*\[FormalA]**\[FormalA] - 
    (1/2)*(r*E^(I*\[Theta]))*SuperDagger[\[FormalA]]**SuperDagger[\[FormalA]]], $vA,
    "Ordering" -> "Disentangled", Assumptions -> r > 0],
    E^((-(1/2))*E^(I*\[Theta])*GeneralizedPower[NonCommutativeMultiply, 
    SuperDagger[\[FormalA]], 2]*Tanh[r])**Sech[r]^(SuperDagger[\[FormalA]]**\[FormalA] + 1/2)**
    E^(((1/2)*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]*Tanh[r])/E^(I*\[Theta])),
    TestID -> "SqueezeOperatorConvention1"
]

VerificationTest[
    BosonicExpOrder[
    Exp[(1/2)*(r*E^(I*\[Theta]))*GeneralizedPower[NonCommutativeMultiply,
    SuperDagger[\[FormalA]], 2] - (1/2)*(r/E^(I*\[Theta]))*
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]], $vA, "Ordering" -> "Disentangled", Assumptions -> r > 0],
    E^((1/2)*E^(I*\[Theta])*GeneralizedPower[NonCommutativeMultiply, 
    SuperDagger[\[FormalA]], 2]*Tanh[r])**Sech[r]^(1/2 + SuperDagger[\[FormalA]]**\[FormalA])**
    E^(((-(1/2))*GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]*Tanh[r])/E^(I*\[Theta])),
    TestID -> "SqueezeOperatorConvention2"
]

(* The polar form S(r e^{i th}) carries no Arg or Abs: its normal form is written in r and th, and
   BosonicExpOrder of its weak form gives the same product. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        {
            SqueezeOperator[{r, th}, Infinity, {a}, "Ordering" -> "Normal"],
            Simplify[BosonicExpOrder[SqueezeOperator[{r, th}, Infinity, {a}], $vA, "Ordering" -> "Disentangled", Assumptions -> r > 0 && th \[Element] Reals] -
                SqueezeOperator[{r, th}, Infinity, {a}, "Ordering" -> "Normal"], r > 0 && th \[Element] Reals]
        }
    ],
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        {Exp[-E^(I th) Tanh[r]/2 ad ** ad] ** Sech[r]^(ad ** a + 1/2) ** Exp[E^(-I th) Tanh[r]/2 a ** a], 0}
    ],
    TestID -> "SqueezeOperatorPolar"
]

(* The polar form also builds the truncated matrix: equal to the one from r e^{i th} in every ordering, and
   with symbolic r and th written in them alone, its normal-order entries the closed forms of BosonicMatrixElement. *)
VerificationTest[
    {
        Normal[SqueezeOperator[{1/2, Pi/3}, 4, "Ordering" -> #]["Matrix"]] == Normal[SqueezeOperator[E^(I Pi/3)/2, 4, "Ordering" -> #]["Matrix"]] & /@
            {"Normal", "Weak", "Antinormal"},
        FreeQ[Normal[SqueezeOperator[{r, th}, 4, "Ordering" -> #]["Matrix"]], Abs | Arg | Conjugate] & /@ {"Normal", "Weak", "Antinormal"},
        Simplify[Normal[SqueezeOperator[{r, th}, 4]["Matrix"]][[{1, 2, 3}, {1, 2, 1}]] -
            Outer[BosonicMatrixElement[{#1, #2}, SqueezeOperator[{r, th}, Infinity, FieldVariables[]], FieldVariables[], Assumptions -> r > 0] &, {0, 1, 2}, {0, 1, 0}], r > 0 && th \[Element] Reals]
    },
    {{True, True, True}, {True, True, True}, ConstantArray[0, {3, 3}]},
    TestID -> "SqueezeOperatorPolarTruncated"
]

(* A function of N left in front of the ladders is normal ordered through its normal symbol e^-z Sum f(n) z^n/n!:
   closed for Kerr conjugation, e^(c N^2) a e^(-c N^2) = e^-c :e^((e^(-2c) - 1) N): a, and an inactive series for
   a N^(1/3) whose "Series" to degree 4 is a + (2^(1/3) - 1) a^dagger a^2 + (3^(1/3) - 2 2^(1/3) + 1)/2 a^dagger^2 a^3. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]], p = GeneralizedPower[NonCommutativeMultiply, ##] &},
        {
            BosonicExpOrder[Exp[c p[ad ** a, 2]] ** a ** Exp[-c p[ad ** a, 2]], $vA],
            Simplify[BosonicNormalOrder[First[BosonicExpOrder[a ** Surd[ad ** a, 3], $vA]]["Series", 4] ** a -
                (a + (2^(1/3) - 1) ad ** p[a, 2] + (3^(1/3) - 2 2^(1/3) + 1)/2 p[ad, 2] ** p[a, 3]), $vA]]
        }
    ],
    {NormalOrdered[E^(-c + (-1 + E^(-2 c)) SuperDagger[\[FormalA]] ** \[FormalA]), $vA] ** \[FormalA], 0},
    TestID -> "NumberFunctionNormalSymbol"
]

(* A ladder word beside e^(-tau N) folds into one function of N, kept whole until it is normal ordered, from either side:
   N e^(-tau N) = e^-tau a^dagger :e^((e^-tau - 1) N): a; a sum of functions of N is normal ordered term by term. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        {
            BosonicExpOrder[ad ** a ** Exp[-tau ad ** a], $vA],
            BosonicExpOrder[Exp[-tau ad ** a] ** ad ** a, $vA],
            BosonicExpOrder[Exp[c ad ** a] + ad ** a, $vA],
            Table[BosonicMatrixElement[{k, k}, BosonicExpOrder[ad ** a ** Exp[-tau ad ** a], $vA], $vA] - k E^(-tau k), {k, 0, 3}]
        }
    ],
    With[{n = SuperDagger[\[FormalA]] ** \[FormalA]},
        {
            NormalOrdered[E^(-tau + (-1 + E^-tau) n) n, $vA],
            NormalOrdered[E^(-tau + (-1 + E^-tau) n) n, $vA],
            n + NormalOrdered[E^((-1 + E^c) n), $vA],
            {0, 0, 0, 0}
        }
    ],
    TestID -> "LadderWordBesideNumberExponential"
]

(* Any single-mode exponent of degree two, e^{t(q a^2 + p a^dagger^2 + w N + mu a^dagger + nu a)}, disentangles
   in either order: the general one, the parabolic (a + a^dagger)^2 + mu a^dagger + nu a where 4pq = w^2 and
   the coefficients are the l -> 0 limits, and a number term beside linear ones. An ordered product's
   symbol (a^dagger -> x, a -> y) is the product of its factors' symbols, the middle one read through
   e^{g N} = :e^{(e^g - 1) N}: and e^{g a a^dagger} = antinormal e^{(1 - e^-g) a a^dagger}; to order t^3 it
   matches sum_k t^k/k! times the symbol of the ordered H^k. Real coefficients let the root's branch Piecewise
   refine away; the complex-coefficient version is slow and kept outside the suite. *)
VerificationTest[
    Module[{p, q, w, mu, nu, t, x, y, sym, fac, assum},
        assum = Element[{p, q, w, mu, nu}, Reals] && t > 0;
        With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
            sym[e_] := e /. GeneralizedPower[NonCommutativeMultiply, o_, k_] :> o^k /. NonCommutativeMultiply -> Times /. {ad -> x, a -> y};
            fac[n_, mid_][f_] := With[{e = Expand[Replace[f, {Times[c__, Power[b_, z_ /; ! FreeQ[z, n]]] :> Log[Times[c]] + z Log[b], Power[b_, z_] :> z Log[b]}]]},
                Exp[sym[e - Coefficient[e, n] n] + mid[Coefficient[e, n]] x y]];
            Table[
                Simplify[Normal[Series[BosonicExpOrder[Exp[t h], $vA, "Ordering" -> o[[1]], Assumptions -> assum] /. c_. NonCommutativeMultiply[f__] :> c Times @@ (fac[o[[2]], o[[3]]] /@ {f}), {t, 0, 3}]] -
                    Sum[t^k/k! sym[o[[4]][If[k == 0, 1, NonCommutativeMultiply @@ ConstantArray[h, k]], $vA]], {k, 0, 3}], assum],
                {h, {q a ** a + p ad ** ad + w ad ** a + mu ad + nu a, (a + ad) ** (a + ad) + mu ad + nu a, w ad ** a + mu ad + nu a}},
                {o, {{"Disentangled", ad ** a, E^# - 1 &, BosonicNormalOrder}, {"Antinormal", a ** ad, 1 - E^-# &, BosonicAntinormalOrder}}}
            ]
        ]
    ],
    ConstantArray[0, {3, 2}],
    TestID -> "DisentanglingQuadraticPlusLinearRealCoefficients"
]

(* The root D^(-1/2) stays continuous where D crosses the negative real axis: for e^{-itH} with
   H = N + c a^dagger^2 + conj(c) a^2, c = 1/5 + i/10, D winds once per period 2 Pi/Omega, Omega = 2/Sqrt[5],
   and the vacuum element has one limit from both sides of the first crossing t = Pi Sqrt[5]/2. *)
VerificationTest[
    Module[{t},
        With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
            With[{v0 = BosonicMatrixElement[{0, 0}, BosonicExpOrder[Exp[-I t (ad ** a + (1/5 + I/10) ad ** ad + (1/5 - I/10) a ** a)], $vA], $vA]},
                Simplify[Limit[v0, t -> Pi Sqrt[5]/2, Direction -> "FromBelow"] - Limit[v0, t -> Pi Sqrt[5]/2, Direction -> "FromAbove"]]
            ]
        ]
    ],
    0,
    TestID -> "DisentanglingRootContinuousInTime"
]

(* With a symbolic frequency om the winding phase cannot be chosen, so the root stays principal and the
   vacuum element is regular at om = 0, where it is the pure squeezer's Sech[2 t/3]^(1/2). *)
VerificationTest[
    With[{b = \[FormalA], bd = SuperDagger[\[FormalA]]},
        With[{g = BosonicMatrixElement[{0, 0}, BosonicExpOrder[Exp[-I t (om bd ** b + 1/3 bd ** bd + 1/3 b ** b)], $vA], $vA]},
            FullSimplify[{g /. om -> 0, Limit[g, om -> 0]} - Sqrt[Sech[2 t/3]], t \[Element] Reals]
        ]
    ],
    {0, 0},
    TestID -> "DisentanglingRootRegularAtZeroFrequency"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - shift rules on exponential-polynomial products"]

(* Conjugating a polynomial by Exp[alpha a] / Exp[beta a^dagger] shifts the ladder
   operator it does not commute with: a^dagger -> a^dagger + alpha and a -> a + beta. *)
VerificationTest[
    BosonicExpOrder[Exp[\[Alpha]*\[FormalA]]**SuperDagger[\[FormalA]], $vA],
    (\[Alpha] + SuperDagger[\[FormalA]])**E^(\[FormalA]*\[Alpha]),
    TestID -> "CoherentStateShift"
]

VerificationTest[
    BosonicExpOrder[Exp[\[Alpha]*\[FormalA]]**(SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    (\[FormalA]*\[Alpha] + SuperDagger[\[FormalA]]**\[FormalA])**
    E^(\[FormalA]*\[Alpha]),
    TestID -> "NumberOperatorShift"
]

VerificationTest[
    BosonicExpOrder[Exp[\[Alpha]*\[FormalA]]**(SuperDagger[\[FormalA]]**
    SuperDagger[\[FormalA]]), $vA],
    (\[Alpha]^2 + GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 
    2] + 2*\[Alpha]*SuperDagger[\[FormalA]])**E^(\[FormalA]*\[Alpha]),
    TestID -> "TwoPhotonNormalShift"
]

VerificationTest[
    BosonicExpOrder[\[FormalA]**Exp[\[Beta]*SuperDagger[\[FormalA]]], $vA],
    E^(\[Beta]*SuperDagger[\[FormalA]])**(\[FormalA] + \[Beta]),
    TestID -> "SecondShiftAnnihilation"
]

VerificationTest[
    BosonicExpOrder[(SuperDagger[\[FormalA]]**\[FormalA])**
    Exp[\[Beta]*SuperDagger[\[FormalA]]], $vA],
    E^(\[Beta]*SuperDagger[\[FormalA]])**(SuperDagger[\[FormalA]]**\[FormalA] + 
    \[Beta]*SuperDagger[\[FormalA]]),
    TestID -> "NumberOperatorShift2"
]

VerificationTest[
    BosonicExpOrder[(SuperDagger[\[FormalA]]**\[FormalA]**\[FormalA])**
    Exp[\[Beta]*SuperDagger[\[FormalA]]], $vA],
    E^(\[Beta]*SuperDagger[\[FormalA]])**
    (2*\[Beta]*SuperDagger[\[FormalA]]**\[FormalA] + SuperDagger[\[FormalA]]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
    \[Beta]^2*SuperDagger[\[FormalA]]),
    TestID -> "MixedExpPolyCase"
]

VerificationTest[
    BosonicExpOrder[(SuperDagger[\[FormalA]]**\[FormalA]**\[FormalA] + y*\[FormalA])**
    Exp[\[Beta]*SuperDagger[\[FormalA]]], $vA],
    E^(\[Beta]*SuperDagger[\[FormalA]])**(y*\[FormalA] + y*\[Beta] + 
    2*\[Beta]*SuperDagger[\[FormalA]]**\[FormalA] + SuperDagger[\[FormalA]]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
    \[Beta]^2*SuperDagger[\[FormalA]]),
    TestID -> "MixedRuleExtraScalarCase"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - generalized normal ordering"]

(* Exp[lambda (a^dagger)^r a (a^dagger)^s] falls under the Blasiak-Penson-Solomon
   theorem, giving a NormalOrdered expression with a non-trivial (a^dagger)-dependent
   prefactor and exponent. *)
VerificationTest[
    BosonicExpOrder[
    Exp[\[Kappa]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5]**
    \[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 3]], $vA],
    NormalOrdered[
    (1/(1 - 7*\[Kappa]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 7])^
    (3/7))**
    E^((-1 + 1/(1 - 7*\[Kappa]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]],
    7])^(1/7))**SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "NormalOrderedExtraForms1"
]

VerificationTest[
    BosonicExpOrder[
    Exp[2*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5]**\[FormalA]**
    GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 4]], $vA],
    NormalOrdered[
    (1/Sqrt[1 - 16*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 8]])**
    E^((-1 + 1/(1 - 16*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 8])^
    (1/8))**SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "NormalOrderedExtraForms2"
]

VerificationTest[
    BosonicExpOrder[
    Exp[0.3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5]**\[FormalA]**
    GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]], $vA],
    NormalOrdered[
    (1/(1 - 1.5*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5])^(1/5))**
    E^((-1 + 1/(1 - 1.5*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5])^
    (1/5))**SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "NormalOrderedExtraFormFloat"
]

VerificationTest[
    BosonicExpOrder[
    Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]**\[FormalA]**
    GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]], $vA],
    NormalOrdered[(1/(1 - k*SuperDagger[\[FormalA]]))**
    E^((-1 + 1/(1 - k*SuperDagger[\[FormalA]]))**SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "NormalOrderedExtraForms3"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - series expansions"]

(* "Series"[lambda] returns the coefficient generator -- a DifferenceRoot when the
   recursion has no closed form.  "Series"[lambda, order] truncates at that order, and
   must agree with truncating the inactive sum. *)
VerificationTest[
    normalizeIndex[
        BosonicExpOrder[Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]**
        \[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]], $vA][
        "Series", k], n],
    NormalOrdered[Inactive[Sum][k^n*SuperDagger[\[FormalA]]^n*
    DifferenceRoot[Function[{\[FormalY], \[FormalN]},
    {(-\[FormalN])*\[FormalY][\[FormalN]] + (2 + \[FormalN])*\[FormalY][3 + \[FormalN]] +
    \[FormalY][2 + \[FormalN]]*(-4 - 3*\[FormalN] - \[FormalA]*SuperDagger[\[FormalA]]) +
    \[FormalY][1 + \[FormalN]]*(2 + 3*\[FormalN] + \[FormalA]*SuperDagger[\[FormalA]]) ==
    0, \[FormalY][-1] == 0, \[FormalY][0] == 0, \[FormalY][1] == 1}]][1 + n],
    {n, 0, Infinity}], $vA],
    TestID -> "ShowCoefficientGenerator"
]

VerificationTest[
    BosonicExpOrder[Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]**
    \[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]], $vA][
    "Series", k, 3],
    1 + k^2*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2] + 
    k^3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 3] +
    k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]**\[FormalA] +
    2*k^2*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 3]**\[FormalA] +
    3*k^3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 4]**\[FormalA] +
    (1/2)*k^2*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 4]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
    (3/2)*k^3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
    (1/6)*k^3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 6]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 3] + k*SuperDagger[\[FormalA]],
    TestID -> "SeriesTruncation"
]

VerificationTest[
    BosonicExpOrder[Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]**
    \[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]], $vA][
    "Series", k, 3],
    Activate[BosonicExpOrder[Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 
    1]**\[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]], $vA][
    "Series", k]] /. Infinity -> 3,
    TestID -> "ActivateSumEqualsExplicitTruncation"
]

VerificationTest[
    Collect[BosonicExpOrder[Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 
    2]**\[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 1]], $vA][
    "Series", k, 3], k],
    1 + k*(GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2] + 
    GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 3]**\[FormalA]) +
    k^2*((3/2)*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 4] +
    (5/2)*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5]**\[FormalA] +
    (1/2)*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 6]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]) +
    k^3*((5/2)*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 6] +
    (11/2)*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 7]**\[FormalA] +
    2*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 8]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
    (1/6)*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 9]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 3]),
    TestID -> "SeriesTruncation2"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - vanishing left ladder block"]

(* The r = 0 case, Exp[lambda a (a^dagger)^s], and its truncated expansions. *)
VerificationTest[
    BosonicExpOrder[
    Exp[k*\[FormalA]**GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]], $vA],
    NormalOrdered[(1/(-1 + k*SuperDagger[\[FormalA]])^2)**
    E^((-1 + 1/(1 - k*SuperDagger[\[FormalA]]))**SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "OtherCaseZeroALeft"
]

VerificationTest[
    Collect[BosonicExpOrder[Exp[k*\[FormalA]**GeneralizedPower[NonCommutativeMultiply, 
    SuperDagger[\[FormalA]], 2]], $vA]["Series", k, 2], k],
    1 + k*(GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]**
    \[FormalA] + 2*SuperDagger[\[FormalA]]) +
    k^2*(3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2] +
    3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 3]**\[FormalA] +
    (1/2)*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 4]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]),
    TestID -> "ZeroALeftExpansion"
]

(* The coefficient generator's DifferenceRoot shape is not unique: equivalent
   recurrences come back depending on the kernel session's history.  Assert
   the mathematical content instead: activating and truncating the inactive
   sum reproduces the explicit order-3 truncation. *)
VerificationTest[
    Activate[BosonicExpOrder[Exp[k*\[FormalA]**GeneralizedPower[NonCommutativeMultiply,
    SuperDagger[\[FormalA]], 2]], $vA]["Series", k]] /. Infinity -> 3,
    BosonicExpOrder[Exp[k*\[FormalA]**GeneralizedPower[NonCommutativeMultiply,
    SuperDagger[\[FormalA]], 2]], $vA]["Series", k, 3],
    TestID -> "ZeroALeftSeriesMatchesTruncation"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - vanishing right ladder block"]

(* The s = 0 case, Exp[lambda (a^dagger)^r a]. *)
VerificationTest[
    BosonicExpOrder[
    Exp[k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 5]**\[FormalA]], $vA],
    NormalOrdered[
    E^((-1 + 1/(1 - 4*k*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 4])^
    (1/4))**SuperDagger[\[FormalA]]**\[FormalA]), $vA],
    TestID -> "OtherCaseZeroARight"
]

VerificationTest[
    Activate[BosonicExpOrder[Exp[\[Lambda]*GeneralizedPower[NonCommutativeMultiply, 
    SuperDagger[\[FormalA]], 5]**\[FormalA]], $vA]["Series", \[Lambda]]] /. Infinity -> 3,
    1 + \[Lambda]*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 
    5]**\[FormalA] + (5/2)*\[Lambda]^2*GeneralizedPower[NonCommutativeMultiply,
    SuperDagger[\[FormalA]], 9]**\[FormalA] + (1/2)*\[Lambda]^2*
    GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 10]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
    (15/2)*\[Lambda]^3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 13]**
    \[FormalA] + (5/2)*\[Lambda]^3*GeneralizedPower[NonCommutativeMultiply,
    SuperDagger[\[FormalA]], 14]**GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] +
    (1/6)*\[Lambda]^3*GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 15]**
    GeneralizedPower[NonCommutativeMultiply, \[FormalA], 3],
    TestID -> "ZeroARightExpansionFromActivate"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - two modes"]

(* Cross-mode quadratic generators: the two-mode squeezer, and the beam-splitter-like
   a b^dagger + a^dagger b generator. *)
VerificationTest[
    BosonicExpOrder[Exp[(r*\[FormalA]**\[FormalB])/E^(I*\[Theta]) - 
    r*E^(I*\[Theta])*SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]]], $vAB, Assumptions -> r > 0],
    Sech[r]*(E^((-E^(I*\[Theta]))*SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]]*Tanh[r])**
    Sech[r]^(SuperDagger[\[FormalA]]**\[FormalA] + SuperDagger[\[FormalB]]**\[FormalB])**
    E^((\[FormalA]**\[FormalB]*Tanh[r])/E^(I*\[Theta]))),
    TestID -> "TwoModeSqueezeOperatorNormalOrder"
]

(* The disentangled squeezer must stay the same operator once numbers go in, before or after
   ordering, in both orderings.  A scalar left between two factors splits the product into an
   orderless Times of operator halves, which machine-number substitution re-sorts; that was
   0.19 off the exact exponential.  Each result is realized as a truncated operator and
   compared with MatrixExp of the generator on the n_a, n_b <= 2 block.  The anti-normal
   form sums over states above the block, so each mode keeps 25 levels.  The reference is
   built in machine numbers: exact 625 x 625 products took 28 s of the test's 31. *)
VerificationTest[
    Module[{s = 25, pars = {r -> 0.3, \[Theta] -> 0.7}, am, bm, idx, gen, exact},
        am = N @ KroneckerProduct[Normal[AnnihilationOperator[s]["Matrix"]], IdentityMatrix[s]];
        bm = N @ KroneckerProduct[IdentityMatrix[s], Normal[AnnihilationOperator[s]["Matrix"]]];
        idx = Flatten[Table[s i + j + 1, {i, 0, 2}, {j, 0, 2}]];
        gen = r E^(-I \[Theta]) \[FormalA]**\[FormalB] -
            r E^(I \[Theta]) SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]];
        exact = MatrixExp[(r E^(-I \[Theta]) /. pars) am . bm -
            (r E^(I \[Theta]) /. pars) ConjugateTranspose[am] . ConjugateTranspose[bm]][[idx, idx]];
        Max[Abs[Normal[ToTruncatedOperator[#, {\[FormalA], \[FormalB]}, s]["Matrix"]][[idx, idx]] - exact]] < 10^-12 & /@ {
            BosonicExpOrder[Exp[gen], $vAB, Assumptions -> r > 0] /. pars,
            BosonicExpOrder[Exp[gen], $vAB, Assumptions -> r > 0, "Ordering" -> "Antinormal"] /. pars,
            BosonicExpOrder[Exp[gen /. pars], $vAB],
            BosonicExpOrder[Exp[gen /. pars], $vAB, "Ordering" -> "Antinormal"]
        }
    ],
    {True, True, True, True},
    TestID -> "TwoModeSqueezerSurvivesNumericSubstitution"
]

(* An exchange exponential e^(a^dagger W a) is :e^(a^dagger (e^W - 1) a):, with e^W - 1 = (Cos[mu] - 1) + Sinc[mu] W
   for mu = Sqrt[-alpha beta]: one middle, creators left of the annihilators of both modes. *)
VerificationTest[
    Simplify[BosonicExpOrder[Exp[\[Alpha]*\[FormalA]**SuperDagger[\[FormalB]] + \[Beta]*SuperDagger[\[FormalA]]**\[FormalB]], $vAB]],
    NormalOrdered[E^((-1 + Cos[Sqrt[-(\[Alpha]*\[Beta])]])*(SuperDagger[\[FormalA]]**\[FormalA] + SuperDagger[\[FormalB]]**\[FormalB]) +
        (\[Beta]*SuperDagger[\[FormalA]]**\[FormalB] + \[Alpha]*SuperDagger[\[FormalB]]**\[FormalA])*Sinc[Sqrt[-(\[Alpha]*\[Beta])]]), $vAB],
    TestID -> "TwoModeCrossTermNormalOrder"
]

(* "Disentangled" factors the passive middle Gamma(M) = Gamma(U) Gamma(Lambda) Gamma(L), M = U Lambda L, so the beam
   splitter comes out as the SU(2) Gauss form e^(x tan w/w a^dagger b) cos^(N_b - N_a) e^(-y tan w/w b^dagger a), w = Sqrt[x y]. *)
VerificationTest[
    With[{d = BosonicExpOrder[Exp[x SuperDagger[\[FormalA]] ** \[FormalB] - y SuperDagger[\[FormalB]] ** \[FormalA]], $vAB, "Ordering" -> "Disentangled"],
            w = Sqrt[x y], na = SuperDagger[\[FormalA]] ** \[FormalA], nb = SuperDagger[\[FormalB]] ** \[FormalB]},
        {
            Head[d],
            Simplify[Coefficient[First @ Cases[d, Power[E, e_] /; ! FreeQ[e, SuperDagger[\[FormalA]] ** \[FormalB]] :> e, Infinity], SuperDagger[\[FormalA]] ** \[FormalB]] - x Tan[w]/w, x > 0 && y > 0],
            Simplify[Coefficient[First @ Cases[d, Power[E, e_] /; ! FreeQ[e, SuperDagger[\[FormalB]] ** \[FormalA]] :> e, Infinity], SuperDagger[\[FormalB]] ** \[FormalA]] + y Tan[w]/w, x > 0 && y > 0],
            Simplify[{Times @@ Cases[d, Power[c_, na] :> c, Infinity] - Sec[w], Times @@ Cases[d, Power[c_, nb] :> c, Infinity] - Cos[w]}, x > 0 && y > 0]
        }
    ],
    {NonCommutativeMultiply, 0, 0, {0, 0}},
    TestID -> "DisentangledBeamSplitterSU2"
]

(* The disentangled form is the same operator: realized on a truncation it matches MatrixExp exactly on the blocks with
   fewer photons than the cutoff, which passive evolutions never leave; a detuned splitter and a three-mode network. *)
VerificationTest[
    With[{sz = 6, bd = SuperDagger /@ {b1, b2, b3}, low = SparseArray[Band[{1, 2}] -> Sqrt[Range[5.]], {6, 6}]},
        Max[Function[{h, an},
            With[{n = Length[an], v = {bd[[;; Length[an]]], an}},
                With[{ops = Table[KroneckerProduct @@ ReplacePart[ConstantArray[IdentityMatrix[sz], n], j -> low], {j, n}],
                        idx = Flatten[Position[Tuples[Range[0, sz - 1], n], t_ /; Total[t] < sz, {1}, Heads -> False]]},
                    Max[Abs[(Normal[ToTruncatedOperator[BosonicExpOrder[Exp[-I h], v, "Ordering" -> "Disentangled"], v, sz]["Matrix"]] -
                        MatrixExp[-I Normal[h /. NonCommutativeMultiply -> Dot /. Join[Thread[v[[1]] -> (Transpose /@ ops)], Thread[an -> ops]]]])[[idx, idx]]]]
                ]
            ]
        ] @@@ {
            {0.8 (bd[[1]] ** b1 + 3/2 bd[[2]] ** b2 + 1/3 (bd[[1]] ** b2 + bd[[2]] ** b1)), {b1, b2}},
            {0.6 (bd[[1]] ** b1 + 1/2 bd[[3]] ** b3 + (1/3 + I/4) bd[[1]] ** b2 + (1/3 - I/4) bd[[2]] ** b1 + 1/5 (bd[[2]] ** b3 + bd[[3]] ** b2)), {b1, b2, b3}}
        }]
    ] < 10^-12,
    True,
    TestID -> "DisentangledPassiveMatchesMatrixExp"
]

(* The Gauss form is singular where its last pivot vanishes, the 50:50 point of a beam splitter; the middle stays normal ordered. *)
VerificationTest[
    ! FreeQ[BosonicExpOrder[Exp[-I Pi/2 (SuperDagger[\[FormalA]] ** \[FormalB] + SuperDagger[\[FormalB]] ** \[FormalA])], $vAB, "Ordering" -> "Disentangled"], NormalOrdered],
    True,
    TestID -> "DisentangledKeepsMiddleAtZeroPivot"
]

(* An exponential of one mode is not a polynomial in another, so the shift rules must
   leave it alone; once they treated E^(b^dagger)**E^b as a mode-a scalar and fused it
   into a single exponential with no Weyl factor.  Checked on the n_a, n_b <= 2 block
   against exact single-mode products: truncated MatrixExp of a ladder operator is exact
   there. *)
VerificationTest[
    Module[{s = 10, big = 40, am, idx, ord},
        am = Normal[AnnihilationOperator[big]["Matrix"]];
        idx = Flatten[Table[s i + j + 1, {i, 0, 2}, {j, 0, 2}]];
        ord = BosonicExpOrder[Exp[0.2 \[FormalA]]**Exp[0.3 SuperDagger[\[FormalB]]]**
            Exp[-0.25 \[FormalB]]**Exp[0.15 SuperDagger[\[FormalA]]], $vAB];
        Max[Abs[Normal[ToTruncatedOperator[ord, {\[FormalA], \[FormalB]}, s]["Matrix"]][[idx, idx]] -
            KroneckerProduct[
                (MatrixExp[0.2 am] . MatrixExp[0.15 ConjugateTranspose[am]])[[;; 3, ;; 3]],
                (MatrixExp[0.3 ConjugateTranspose[am]] . MatrixExp[-0.25 am])[[;; 3, ;; 3]]
            ]]] < 10^-12
    ],
    True,
    TestID -> "TwoModeInterleavedExponentialsStayApart"
]

(* Normal order across modes: an exponential of one mode commutes with every exponential of
   another, so creators of any mode move left of annihilators of any other at no cost.  The
   ranks are 1 for creator-only factors, 3 for annihilator-only, 2 otherwise. *)
VerificationTest[
    BosonicExpOrder[Exp[\[Alpha] \[FormalA]]**Exp[\[Beta] SuperDagger[\[FormalB]]]**Exp[\[Gamma] \[FormalB]], $vAB],
    Exp[\[Beta] SuperDagger[\[FormalB]]]**Exp[\[Alpha] \[FormalA]]**Exp[\[Gamma] \[FormalB]],
    TestID -> "TwoModeCreatorsMoveLeft"
]

(* An ordered factor is ranked by its content, not by the vars it carries, so it moves across
   modes like a bare exponential: creators left in normal order, annihilators left in antinormal. *)
VerificationTest[
    {
        BosonicExpOrder[NormalOrdered[Exp[\[Beta] \[FormalA] ** \[FormalA]], $vAB] **
            NormalOrdered[Exp[\[Alpha] SuperDagger[\[FormalB]] ** SuperDagger[\[FormalB]]], $vAB], $vAB],
        BosonicExpOrder[NormalOrdered[Exp[\[Beta] \[FormalA] ** \[FormalA]], $vAB] ** Exp[\[Alpha] SuperDagger[\[FormalB]]], $vAB],
        BosonicExpOrder[AntinormalOrdered[Exp[\[Alpha] SuperDagger[\[FormalA]] ** SuperDagger[\[FormalA]]], $vAB] **
            AntinormalOrdered[Exp[\[Beta] \[FormalB] ** \[FormalB]], $vAB], $vAB, "Ordering" -> "Antinormal"]
    },
    {
        NormalOrdered[Exp[\[Alpha] GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalB]], 2]], $vAB] **
            NormalOrdered[Exp[\[Beta] GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]], $vAB],
        Exp[\[Alpha] SuperDagger[\[FormalB]]] ** NormalOrdered[Exp[\[Beta] GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]], $vAB],
        AntinormalOrdered[Exp[\[Beta] GeneralizedPower[NonCommutativeMultiply, \[FormalB], 2]], $vAB] **
            AntinormalOrdered[Exp[\[Alpha] GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2]], $vAB]
    },
    TestID -> "TwoModeOrderedFactorsMoveAcrossModes"
]

VerificationTest[
    Module[{s = 10, big = 40, am, idx, in, ord, rank},
        am = Normal[AnnihilationOperator[big]["Matrix"]];
        idx = Flatten[Table[s i + j + 1, {i, 0, 2}, {j, 0, 2}]];
        rank = Which[FreeQ[#, SuperDagger], 3, FreeQ[# /. SuperDagger[_] -> 1, \[FormalA] | \[FormalB]], 1, True, 2] &;
        in = Exp[0.2 \[FormalA]]**Exp[0.3 SuperDagger[\[FormalB]]]**Exp[-0.25 \[FormalB]]**Exp[0.15 SuperDagger[\[FormalA]]];
        ord = BosonicExpOrder[in, $vAB];
        {
            rank /@ List @@ Replace[ord, c_ m_NonCommutativeMultiply /; FreeQ[c, \[FormalA] | \[FormalB]] :> m],
            Max[Abs[Normal[ToTruncatedOperator[ord, {\[FormalA], \[FormalB]}, s]["Matrix"]][[idx, idx]] -
                KroneckerProduct[
                    (MatrixExp[0.2 am] . MatrixExp[0.15 ConjugateTranspose[am]])[[;; 3, ;; 3]],
                    (MatrixExp[0.3 ConjugateTranspose[am]] . MatrixExp[-0.25 am])[[;; 3, ;; 3]]
                ]]] < 10^-12
        }
    ],
    {{1, 1, 3, 3}, True},
    TestID -> "TwoModeInterleavedProductNormalOrders"
]

(* The scalar of e^(-i t H), H = Na + 2 Nb + (ad bd + a b)/2, against its su(1,1) closed form: the vacuum
   amplitude in normal order, and in antinormal order the same with -3/2 for 3/2 in front of Sin, from
   a -> ad, ad -> -a.  Det[D] circles the origin with frequency 2 Sqrt[2], so the principal root alone flips
   sign on t in [1.11, 3.33], [5.55, 7.77], [9.99, 12.2]: t = 2, 6, 10 sit inside, t = 1, 4 outside. *)
VerificationTest[
    Module[{h},
        h = SuperDagger[\[FormalA]]**\[FormalA] + 2 SuperDagger[\[FormalB]]**\[FormalB] +
            (SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]] + \[FormalA]**\[FormalB])/2;
        Max[Abs[N[#1 /. (NormalOrdered | AntinormalOrdered)[_, _] -> 1 /. NonCommutativeMultiply -> Times /.
            Thread[Flatten[$vAB] -> 0] /. t -> {1, 2, 4, 6, 10}, 30] -
            N[E^(3 I t/2)/(Cos[Sqrt[2] t] + #2 3 I/(2 Sqrt[2]) Sin[Sqrt[2] t]) /. t -> {1, 2, 4, 6, 10}, 30]]] < 10^-25 & @@@ {
            {BosonicExpOrder[Exp[-I t h], $vAB], 1},
            {BosonicExpOrder[Exp[-I t h], $vAB, "Ordering" -> "Antinormal"], -1}
        }
    ],
    {True, True},
    TestID -> "TwoModeRootContinuousInTime"
]

(* A beam splitter on top of the squeezer, ordered at machine times: each vacuum amplitude matches the
   truncated evolution, where the principal root alone gave the opposite sign at t = 2, 6.5, 11. *)
VerificationTest[
    Module[{s = 20, h, am, bm, vals, vecs},
        h = SuperDagger[\[FormalA]]**\[FormalA] + 2 SuperDagger[\[FormalB]]**\[FormalB] +
            (1/2 + I/5) SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]] + (1/2 - I/5) \[FormalA]**\[FormalB] +
            (SuperDagger[\[FormalA]]**\[FormalB] + SuperDagger[\[FormalB]]**\[FormalA])/3;
        am = N @ KroneckerProduct[Normal[AnnihilationOperator[s]["Matrix"]], IdentityMatrix[s]];
        bm = N @ KroneckerProduct[IdentityMatrix[s], Normal[AnnihilationOperator[s]["Matrix"]]];
        {vals, vecs} = Eigensystem[h /. NonCommutativeMultiply -> Dot /.
            {SuperDagger[\[FormalA]] -> ConjugateTranspose[am], SuperDagger[\[FormalB]] -> ConjugateTranspose[bm], \[FormalA] -> am, \[FormalB] -> bm}];
        Max @ Table[Abs[(BosonicExpOrder[Exp[-I t h], $vAB] /. NormalOrdered[_, _] -> 1 /. NonCommutativeMultiply -> Times /.
            Thread[Flatten[$vAB] -> 0]) - Abs[vecs[[All, 1]]]^2 . Exp[-I t vals]], {t, {1., 2., 6.5, 11.}}] < 10^-6
    ],
    True,
    TestID -> "TwoModeRootContinuousAtMachineTime"
]

(* Coupled two-mode generators with linear terms through the multimode rule, hopping in normal order and
   squeezing plus a constant in antinormal order: the symbol of the ordered form (a^dagger -> x, a -> y, the
   number middle merged before it is read) equals the series of e^(t G) to t^2. *)
VerificationTest[
    Module[{ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]], a = \[FormalA], b = \[FormalB], deq, sym, series},
        deq = # //. {ad -> x1, bd -> x2, a -> y1, b -> y2, GeneralizedPower[NonCommutativeMultiply, u_, k_] :> u^k, NonCommutativeMultiply -> Times} &;
        sym[o_, ord_] := With[{nums = If[ord === "Normal", {ad ** a, bd ** b}, {a ** ad, b ** bd}]},
            deq[(o /. {(NormalOrdered | AntinormalOrdered)[f_, _] :> deq[f],
                    Power[base_, e_] /; ! FreeQ[e, Alternatives @@ nums] && FreeQ[Expand[e] /. Thread[nums -> 0], a | b] :> Inactive[Exp][Log[base] e]}) //.
                Inactive[Exp][u_] Inactive[Exp][w_] :> Inactive[Exp][u + w] /.
                Inactive[Exp][e_] :> With[{c = Coefficient[Expand[e], #] & /@ nums},
                    Exp[If[ord === "Normal", E^c - 1, 1 - E^-c] . {x1 y1, x2 y2} + (Expand[e] /. Thread[nums -> 0])]]]];
        series[g_, ord_] := 1 + Sum[t^j/j! deq[If[ord === "Normal", BosonicNormalOrder, BosonicAntinormalOrder][NonCommutativeMultiply @@ ConstantArray[g, j], $vAB]], {j, 2}];
        Simplify[Normal[Series[sym[BosonicExpOrder[Exp[t #1], $vAB, "Ordering" -> #2], #2] - series[#1, #2], {t, 0, 2}]]] & @@@ {
            {ad ** a/3 + (ad ** b + bd ** a)/7 + bd ** b/2 + ad/5 + b/6, "Normal"},
            {ad ** bd/2 + a ** b/7 + ad/4 + b/9 + 3/7, "Antinormal"}}
    ],
    {0, 0},
    TestID -> "TwoModeCoupledQuadraticAndLinearSeries"
]

(* A displaced two-mode squeezer, e^(r (a^dagger b^dagger - a b) + g a^dagger - conj(g) a), ordered with linear
   terms on a coupled pair, realized on 16 levels per mode against MatrixExp of the generator on n_a, n_b <= 2. *)
VerificationTest[
    Module[{s = 16, am, bm, idx, gen},
        am = N @ KroneckerProduct[Normal[AnnihilationOperator[s]["Matrix"]], IdentityMatrix[s]];
        bm = N @ KroneckerProduct[IdentityMatrix[s], Normal[AnnihilationOperator[s]["Matrix"]]];
        idx = Flatten[Table[s i + j + 1, {i, 0, 2}, {j, 0, 2}]];
        gen = 0.3 (ConjugateTranspose[am] . ConjugateTranspose[bm] - am . bm) + (0.2 + 0.1 I) ConjugateTranspose[am] - (0.2 - 0.1 I) am;
        Max[Abs[Normal[ToTruncatedOperator[
            BosonicExpOrder[Exp[r (SuperDagger[\[FormalA]]**SuperDagger[\[FormalB]] - \[FormalA]**\[FormalB]) + g SuperDagger[\[FormalA]] - Conjugate[g] \[FormalA]],
                $vAB, Assumptions -> r > 0] /. {r -> 0.3, g -> 0.2 + 0.1 I}, {\[FormalA], \[FormalB]}, s]["Matrix"]][[idx, idx]] - MatrixExp[gen][[idx, idx]]]] < 10^-10
    ],
    True,
    TestID -> "TwoModeDisplacedSqueezerMatchesMatrixExp"
]

(* Coupled generators with exact coefficients order inside the default TimeConstraint and give the same operator: a squeezer
   with unequal frequencies and a drive at t = 7/10, and a hopping-squeezing pair with a drive at symbolic t.  Exact numbers
   once blew MatrixExp up to 10^6 leaves and the final Simplify past the limit, so both came back unordered. *)
VerificationTest[
    Module[{s = 22, ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]], am, bm, ks = {{0, 0}, {1, 0}, {0, 1}}, idx},
        am = N @ KroneckerProduct[Normal[AnnihilationOperator[s]["Matrix"]], IdentityMatrix[s]];
        bm = N @ KroneckerProduct[IdentityMatrix[s], Normal[AnnihilationOperator[s]["Matrix"]]];
        idx = s #[[1]] + #[[2]] + 1 & /@ ks;
        Max @ Table[
            With[{h = c[[1]], o = N[BosonicExpOrder[Exp[-I c[[2]] c[[1]]], $vAB] /. t -> 7/10]},
                Max[Abs[Table[BosonicMatrixElement[{m, n}, o, $vAB], {m, ks}, {n, ks}] -
                    MatrixExp[-0.7 I (h /. NonCommutativeMultiply -> Dot /. {ad -> ConjugateTranspose[am], bd -> ConjugateTranspose[bm], \[FormalA] -> am, \[FormalB] -> bm})][[idx, idx]]]]],
            {c, {
                {ad ** \[FormalA] + 2 bd ** \[FormalB] + 1/2 (ad ** bd + \[FormalA] ** \[FormalB]) + 1/3 (ad + \[FormalA]), 7/10},
                {ad ** \[FormalA] + 3/2 bd ** \[FormalB] + 1/4 (ad ** \[FormalB] + bd ** \[FormalA]) + 1/5 (ad ** bd + \[FormalA] ** \[FormalB]) + 1/3 (ad + \[FormalA]), t}}}]
    ] < 10^-12,
    True,
    TestID -> "ExactCoupledWithDriveOrdersInTime"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - products of three or more exponentials"]

(* The rules repeat until nothing changes, so a reordering that exposes a new adjacent pair is
   followed through; a single pass left E^(gamma a) to the left of E^(beta a^dagger). *)
VerificationTest[
    BosonicExpOrder[Exp[\[Gamma] \[FormalA]]**Exp[\[Alpha] \[FormalA]]**Exp[\[Beta] SuperDagger[\[FormalA]]], $vA],
    E^(\[Beta] (\[Alpha] + \[Gamma])) Exp[\[Beta] SuperDagger[\[FormalA]]]**Exp[(\[Alpha] + \[Gamma]) \[FormalA]],
    TestID -> "ThreeFactorProductNormalOrders"
]

(* Exponentials of one mode that are both creator-only or both annihilator-only commute, so they
   merge exactly; across modes, and with anything mixed, they stay apart. *)
VerificationTest[
    {
        BosonicExpOrder[Exp[\[Alpha] \[FormalA]]**Exp[\[Beta] SuperDagger[\[FormalA]]]**Exp[\[Gamma] \[FormalA]], $vA],
        BosonicExpOrder[Exp[\[Alpha] \[FormalA]]**Exp[\[Gamma] \[FormalA]], $vA],
        BosonicExpOrder[Exp[\[Beta] SuperDagger[\[FormalB]]]**Exp[\[Delta] SuperDagger[\[FormalA]]], $vAB]
    },
    {
        E^(\[Alpha] \[Beta]) Exp[\[Beta] SuperDagger[\[FormalA]]]**Exp[(\[Alpha] + \[Gamma]) \[FormalA]],
        Exp[(\[Alpha] + \[Gamma]) \[FormalA]],
        Exp[\[Beta] SuperDagger[\[FormalB]]]**Exp[\[Delta] SuperDagger[\[FormalA]]]
    },
    TestID -> "SameModeCommutingExponentialsMerge"
]

(* A product of n displacements needs of order n^2 reorderings; it must run to the end and
   collapse to one creator and one annihilator exponential. *)
VerificationTest[
    Module[{size = 60, am, in, ord},
        am = Normal[AnnihilationOperator[size]["Matrix"]];
        in = NonCommutativeMultiply @@ Table[Exp[0.1 j SuperDagger[\[FormalA]] - 0.05 j \[FormalA]], {j, 8}];
        ord = BosonicExpOrder[in, $vA];
        {
            Length[Replace[ord, c_ m_NonCommutativeMultiply /; FreeQ[c, \[FormalA]] :> m]],
            Max[Abs[Normal[ToTruncatedOperator[ord, {\[FormalA]}, size]["Matrix"]][[;; 12, ;; 12]] -
                (Dot @@ Table[MatrixExp[0.1 j ConjugateTranspose[am] - 0.05 j am], {j, 8}])[[;; 12, ;; 12]]]] < 10^-10
        }
    ],
    {2, True},
    TestID -> "LongDisplacementChainCollapses"
]

(* Exact check, independent of the exponential rules: expand input and output to t^4 and
   normal-order both with BosonicNormalOrder. *)
VerificationTest[
    Module[{vars = $vAB,
            pars = {\[Alpha], \[Beta], \[Gamma], \[Delta]}, n = 4, t, nf},
        nf[e_] := Module[{x = e /. Thread[pars -> t pars]},
            x = x /. Power[E, g_] /; ! FreeQ[g, Alternatives @@ Flatten[vars]] :>
                Sum[If[k == 0, 1, NonCommutativeMultiply @@ ConstantArray[g, k]]/k!, {k, 0, n}];
            x = x /. Power[E, c_] /; FreeQ[c, Alternatives @@ Flatten[vars]] && ! FreeQ[c, t] :> Normal[Series[E^c, {t, 0, n}]];
            x = Expand[NonCommutativeExpand[x]] /. t^k_Integer /; k > n -> 0;
            Expand[BosonicNormalOrder[x, vars]] /. t^k_Integer /; k > n -> 0];
        Simplify[Expand[nf[#] - nf[BosonicExpOrder[#, vars]]]] & /@ {
            Exp[\[Alpha] \[FormalA]]**Exp[\[Beta] SuperDagger[\[FormalA]]]**Exp[\[Gamma] \[FormalA]],
            Exp[\[Alpha] \[FormalA]]**Exp[\[Beta] SuperDagger[\[FormalB]]]**Exp[\[Gamma] \[FormalB]]**Exp[\[Delta] SuperDagger[\[FormalA]]]
        }
    ],
    {0, 0},
    TestID -> "OrderingKeepsTheOperatorExactly"
]

(* the displacement group law D(alpha) D(beta) = e^((alpha beta* - alpha* beta)/2) D(alpha + beta),
   read off as <1| D(alpha) D(beta) |0> *)
VerificationTest[
    FullSimplify[
        BosonicMatrixElement[{1, 0},
            Exp[\[Alpha] SuperDagger[\[FormalA]] - Conjugate[\[Alpha]] \[FormalA]]**
                Exp[\[Beta] SuperDagger[\[FormalA]] - Conjugate[\[Beta]] \[FormalA]], $vA] -
        Exp[-(\[Alpha] Conjugate[\[Alpha]] + \[Beta] Conjugate[\[Beta]])/2 - Conjugate[\[Alpha]] \[Beta]] (\[Alpha] + \[Beta])
    ],
    0,
    TestID -> "DisplacementCompositionMatrixElement"
]

(* Repeating must not re-enter a marker: the number exponential gives one NormalOrdered, not a
   tower, and ordering an ordered product changes nothing. *)
VerificationTest[
    With[{d = Exp[\[Alpha] SuperDagger[\[FormalA]] - Conjugate[\[Alpha]] \[FormalA]]**
            Exp[\[Beta] SuperDagger[\[FormalA]] - Conjugate[\[Beta]] \[FormalA]]},
        {
            Count[BosonicExpOrder[Exp[\[Lambda] SuperDagger[\[FormalA]]**\[FormalA]], $vA], _NormalOrdered, {0, Infinity}],
            BosonicExpOrder[BosonicExpOrder[d, $vA], $vA] === BosonicExpOrder[d, $vA]
        }
    ],
    {1, True},
    TestID -> "RepeatedOrderingIsStableAndIdempotent"
]

(* The number operator rotates the ladder operators, e^{-sN} a e^{sN} = e^s a, so an
   exponential of a alone moves right past e^{sN} as e^{beta a} e^{sN} = e^{sN} e^{beta e^s a},
   and one of a^dagger moves left. Fock elements are compared with the hand-written
   <m|e^{beta a}|n> = beta^(n-m) Sqrt[n!/m!]/(n-m)! and the diagonal e^{sn}, for m, n <= 3. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        With[{low = If[#3 >= #2, #1^(#3 - #2) Sqrt[#3!/#2!]/(#3 - #2)!, 0] &},
            {Table[BosonicMatrixElement[{m, n}, BosonicExpOrder[Exp[be a] ** Exp[s ad ** a], $vA], $vA] - low[be, m, n] E^(s n), {m, 0, 3}, {n, 0, 3}],
             Table[BosonicMatrixElement[{m, n}, BosonicExpOrder[Exp[s ad ** a] ** Exp[be ad], $vA], $vA] - E^(s m) low[be, n, m], {m, 0, 3}, {n, 0, 3}]} // Simplify
        ]
    ],
    ConstantArray[0, {2, 4, 4}],
    TestID -> "LadderExponentialPastNumberExponential"
]

(* With the ladder exponentials moved past the number factor, D(-alpha) e^{-itN} is in
   normal order and its coherent element is read directly:
   <beta|D(-alpha) e^{-itN}|beta> = e^{-|alpha|^2/2 - alpha betabar + (e^{-it} - 1)|beta|^2 + alphabar e^{-it} beta}. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        Simplify[(BosonicMatrixElement[{be, be}, Exp[-al ad + Conjugate[al] a] ** Exp[-I t ad ** a], $vA, "Basis" -> "Coherent"] /.
            Abs[x_]^2 :> x Conjugate[x]) -
            Exp[-al Conjugate[al]/2 - al Conjugate[be] + (E^(-I t) - 1) be Conjugate[be] + Conjugate[al] E^(-I t) be]]
    ],
    0,
    TestID -> "DisplacementTimesNumberExponentialCoherentElement"
]

(* A wing of annihilators of any degree passes a number exponential, e^{P(a)} :e^{cN}: = :e^{cN}: e^{P((1+c)a)}:
   e^{a^2} e^{-2iN} orders to :e^{(e^{-2i}-1)N}: e^{e^{-4i}a^2}, and <0|e^{g a^2} :e^{cN}:|2> = (1+c)^2 Sqrt[2] g. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        {
            Replace[BosonicExpOrder[Exp[a ** a] ** Exp[-2 I ad ** a], $vA],
                NormalOrdered[Exp[n_], _] ** Exp[w_] :> Simplify[{n - (E^(-2 I) - 1) ad ** a, w - E^(-4 I) GeneralizedPower[NonCommutativeMultiply, a, 2]}]],
            Simplify[BosonicMatrixElement[{0, 2}, Exp[g GeneralizedPower[NonCommutativeMultiply, a, 2]] ** NormalOrdered[Exp[c ad ** a], $vA], $vA] - (1 + c)^2 Sqrt[2] g]
        }
    ],
    {{0, 0}, 0},
    TestID -> "QuadraticWingPastNumberExponential"
]

(* A squeezed vacuum written as S|0><0|S^dagger: both wings next to :e^{-N}: collapse,
   <0|.|0> = sech r and <2|.|0> = -tanh r sech r / Sqrt[2]. *)
VerificationTest[
    With[{sq = r/2 (GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2] - GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], 2])},
        With[{rho = Exp[sq] ** NormalOrdered[Exp[-SuperDagger[\[FormalA]] ** \[FormalA]], $vA] ** Exp[-sq]},
            Simplify[{BosonicMatrixElement[{0, 0}, rho, $vA] - Sech[r], BosonicMatrixElement[{2, 0}, rho, $vA] + Tanh[r] Sech[r]/Sqrt[2]}, r > 0]
        ]
    ],
    {0, 0},
    TestID -> "SqueezedVacuumProjector"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - anti-normal heads"]

(* AN[f] = Integral f(b) |b><b| d^2b/Pi, so normal ordering it is the Gaussian smoothing of its symbol:
   the thermal state from its P function e^(-|b|^2/nb)/(Pi nb) is :e^(-N/(1 + nb)):/(1 + nb). *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        Replace[BosonicExpOrder[AntinormalOrdered[Exp[-a ** ad/nb]/nb, $vA], $vA, Assumptions -> nb > 0],
            NormalOrdered[f_, _] :> Simplify[f - Exp[-ad ** a/(1 + nb)]/(1 + nb), nb > 0]]
    ],
    0,
    TestID -> "AntinormalThermalFromP"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - ladder operators around multimode exponentials"]

(* A wing in several modes shifts by its gradient: a_i e^(F(ad)) = e^F (a_i + dF/dad_i) and
   e^(G(a)) ad_j = (ad_j + dG/da_j) e^G, the shift landing on the other mode for F = x ad bd. *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]]},
        {
            BosonicExpOrder[a ** Exp[x ad ** bd], $vAB] === Exp[x ad ** bd] ** (a + x bd),
            BosonicExpOrder[Exp[y a ** b] ** ad, $vAB] === (ad + y b) ** Exp[y a ** b],
            BosonicExpOrder[a ** b ** Exp[x ad ** bd + z GeneralizedPower[NonCommutativeMultiply, ad, 2]], $vAB] ===
                Exp[x ad ** bd + z GeneralizedPower[NonCommutativeMultiply, ad, 2]] **BosonicNormalOrder[(a + x bd + 2 z ad) ** (b + x ad), $vAB]
        }
    ],
    {True, True, True},
    TestID -> "MultimodeWingShift"
]

(* Antinormal order mirrors the shift with the opposite sign: e^(x ad bd) a = (a - x bd) e^(x ad bd). *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]]},
        {
            BosonicExpOrder[Exp[x ad ** bd] ** a, $vAB, "Ordering" -> "Antinormal"] === (a - x bd) ** Exp[x ad ** bd],
            BosonicExpOrder[ad ** Exp[y a ** b], $vAB, "Ordering" -> "Antinormal"] === Exp[y a ** b] ** (ad - y b)
        }
    ],
    {True, True},
    TestID -> "MultimodeWingShiftAntinormal"
]

(* A ladder operator crosses a middle as a :e^(ad K a): = :e^(ad K a): (1 + K) a and
   :e^(ad K a): ad = ((1 + K)^T ad) :e^(ad K a):, for mixing and diagonal K. *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]]},
        With[{m = NormalOrdered[Exp[u (ad ** b + a ** bd)], $vAB],d = NormalOrdered[Exp[u ad ** a + w bd ** b], $vAB]},
            {
                BosonicExpOrder[a ** m, $vAB] === m ** a + u m ** b,
                BosonicExpOrder[m ** ad, $vAB] === ad ** m + u bd ** m,
                BosonicExpOrder[(a + bd) ** d, $vAB] === (1 + u) d ** a + bd ** d
            }
        ]
    ],
    {True, True, True},
    TestID -> "LadderThroughMiddle"
]

(* An exponential wing crosses a mixing middle M = :e^(u ad b + v bd a): the same way, e^(P(a)) M = M e^(P((1 + K) a)) and
   M e^(G(ad)) = e^(G((1 + K)^T ad)) M with K = {{0, u}, {v, 0}}. Since M|w> is proportional to |(1 + K) w>, the coherent
   element of the first is e^(P((1 + K) w)) <u|M|w>. *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]], sq = GeneralizedPower[NonCommutativeMultiply, #, 2] &},
        With[{m = NormalOrdered[Exp[u ad ** b + v bd ** a], $vAB]},
            {
                Replace[BosonicExpOrder[Exp[al a + be sq[a]] ** m, $vAB],
                    _NormalOrdered ** Exp[e_] :> Simplify[e - (al (a + u b) + be (sq[a] + 2 u a ** b + u^2 sq[b]))]],
                Replace[BosonicExpOrder[m ** Exp[ga bd + de sq[bd]], $vAB],
                    Exp[e_] ** _NormalOrdered :> Simplify[e - (ga (bd + u ad) + de (sq[bd] + 2 u ad ** bd + u^2 sq[ad]))]],
                Simplify[BosonicMatrixElement[{{u1, u2}, {w1, w2}}, Exp[al a + be sq[a]] ** m, $vAB, "Basis" -> "Coherent"] /
                    BosonicMatrixElement[{{u1, u2}, {w1, w2}}, m, $vAB, "Basis" -> "Coherent"] - Exp[al (w1 + u w2) + be (w1 + u w2)^2]]
            }
        ]
    ],
    {0, 0, 0},
    TestID -> "ExponentialWingThroughMixingMiddle"
]

(* The antinormal mirror, M = AN[e^(u a bd + v b ad)], K = {{0, v}, {u, 0}} read as creator-annihilator: a creator wing
   on the left leaves as e^(G((1 - K^T) ad)) and an annihilator wing on the right as e^(P((1 - K) a)). *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]], sq = GeneralizedPower[NonCommutativeMultiply, #, 2] &},
        With[{m = AntinormalOrdered[Exp[u a ** bd + v b ** ad], $vAB]},
            {
                Replace[BosonicExpOrder[Exp[ga ad + de sq[ad]] ** m, $vAB, "Ordering" -> "Antinormal"],
                    _AntinormalOrdered ** Exp[e_] :> Simplify[e - (ga (ad - u bd) + de (sq[ad] - 2 u ad ** bd + u^2 sq[bd]))]],
                Replace[BosonicExpOrder[m ** Exp[al b + be sq[b]], $vAB, "Ordering" -> "Antinormal"],
                    Exp[e_] ** _AntinormalOrdered :> Simplify[e - (al (b - u a) + be (sq[b] - 2 u a ** b + u^2 sq[a]))]]
            }
        ]
    ],
    {0, 0},
    TestID -> "ExponentialWingThroughMixingMiddleAntinormal"
]

(* e^(ga ad bd) e^(al a + be a^2) is already in normal order; its antinormal form has the wings on both sides of a mixing
   middle, and normal ordering that gives the product back *)
VerificationTest[
    With[{p = Exp[ga SuperDagger[\[FormalA]] ** SuperDagger[\[FormalB]]] ** Exp[al \[FormalA] + be GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]]},
        BosonicExpOrder[BosonicExpOrder[p, $vAB, "Ordering" -> "Antinormal"], $vAB] === p
    ],
    True,
    TestID -> "AntinormalWingsThroughMixingMiddleRoundTrip"
]

(* Around a coupled Gaussian the order is readable: <m|a U|n> = Sqrt[m_a + 1] <m + e_a|U|n> and
   <m|U bd|n> = Sqrt[n_b + 1] <m|U|n + e_b>, for a two-mode squeezer and a beamsplitter. *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]], ks = {{0, 0}, {1, 0}, {0, 1}, {1, 1}}},
        Union @ Flatten @ Table[
            {
                Simplify[BosonicMatrixElement[{m, n}, a ** Exp[g], $vAB] - Sqrt[m[[1]] + 1] BosonicMatrixElement[{m + {1, 0}, n}, Exp[g], $vAB], r > 0],
                Simplify[BosonicMatrixElement[{m, n}, Exp[g] ** bd, $vAB] - Sqrt[n[[2]] + 1] BosonicMatrixElement[{m, n + {0, 1}}, Exp[g], $vAB], r > 0]
            },
            {g, {r (ad ** bd - a ** b), I r (ad ** b + bd ** a)}}, {m, ks}, {n, ks}]
    ],
    {0},
    TestID -> "LadderAroundCoupledGaussian"
]

(* With ladder operators on both sides of a two-mode squeezer the word between them is sorted creators first,
   so the order stays readable: <m|a U bd|n> = Sqrt[m_a + 1] Sqrt[n_b + 1] <m + e_a|U|n + e_b>. *)
VerificationTest[
    With[{a = \[FormalA], b = \[FormalB], ad = SuperDagger[\[FormalA]], bd = SuperDagger[\[FormalB]], ks = {{0, 0}, {1, 0}, {0, 1}, {1, 1}}},
        With[{u = Exp[r (ad ** bd - a ** b)]},
            With[{o = BosonicExpOrder[a ** u ** bd, $vAB, Assumptions -> r > 0], ou = BosonicExpOrder[u, $vAB, Assumptions -> r > 0]},
                Union @ Flatten @ Table[
                    Simplify[BosonicMatrixElement[{m, n}, o, $vAB] - Sqrt[m[[1]] + 1] Sqrt[n[[2]] + 1] BosonicMatrixElement[{m + {1, 0}, n + {0, 1}}, ou, $vAB], r > 0],
                    {m, ks}, {n, ks}]
            ]
        ]
    ],
    {0},
    TestID -> "LadderBothSidesCoupledGaussian"
]

EndTestSection[]


BeginTestSection["BosonicExpOrder - Series"]

(* One index per monomial of the exponent, words with all creators left: :e^(x N_a + y N_b): has the
   diagonal (1 + x)^n (1 + y)^m, read here from the series cut at k1, k2 <= 2. *)
VerificationTest[
    With[{s = NormalOrdered[Exp[x SuperDagger[\[FormalA]] ** \[FormalA] + y SuperDagger[\[FormalB]] ** \[FormalB]], $vAB]["Series"]},
        Simplify @ Table[BosonicMatrixElement[{{n, m}, {n, m}}, Activate[s /. Infinity -> 2], $vAB] - (1 + x)^n (1 + y)^m, {n, 0, 1}, {m, 0, 1}]
    ],
    ConstantArray[0, {2, 2}],
    TestID -> "SeriesTwoModes"
]

(* Truncating at ladder degree 2 gives an operator; :D(al): has <m|.|n> = e^(-|al|^2/2) {{1, -Conjugate[al]}, {al, 1 - |al|^2}} for m, n <= 1. *)
VerificationTest[
    With[{s = NormalOrdered[Exp[-al Conjugate[al]/2 + al SuperDagger[\[FormalA]] - Conjugate[al] \[FormalA]], $vA]["Series", 2]},
        Simplify[Table[BosonicMatrixElement[{m, n}, s, $vA], {m, 0, 1}, {n, 0, 1}] - E^(-al Conjugate[al]/2) {{1, -Conjugate[al]}, {al, 1 - al Conjugate[al]}}]
    ],
    ConstantArray[0, {2, 2}],
    TestID -> "SeriesLadderDegree"
]

(* The general term in a parameter is written as words, not as a symbol inside the head. *)
VerificationTest[
    normalizeIndex[NormalOrdered[Exp[\[Lambda] SuperDagger[\[FormalA]] ** \[FormalB]], $vAB]["Series", \[Lambda]], n],
    Inactive[Sum][\[Lambda]^n GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalA]], n] **
        GeneralizedPower[NonCommutativeMultiply, \[FormalB], n]/n!, {n, 0, Infinity}],
    TestID -> "SeriesGeneralTermWords"
]

EndTestSection[]

BeginTestSection["BosonicExpOrder - wings with linear and square terms"]

(* e^(al a + be a^2) e^(ga ad + de ad^2) is ordered by one closed rule; its vacuum element is
   (1 - 4 be de)^(-1/2) e^((al ga + al^2 de + be ga^2)/(1 - 4 be de)). *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        Simplify[BosonicMatrixElement[{0, 0},
            BosonicExpOrder[Exp[al a + be GeneralizedPower[NonCommutativeMultiply, a, 2]] ** Exp[ga ad + de GeneralizedPower[NonCommutativeMultiply, ad, 2]], $vA], $vA] -
            (1 - 4 be de)^(-1/2) Exp[(al ga + al^2 de + be ga^2)/(1 - 4 be de)]]
    ],
    0,
    TestID -> "MixedWingPair"
]

(* In antinormal order the creator wing on the left is the one out of order: the result starts with
   the annihilator wing, and its coherent element is e^(ga ubar + de ubar^2 + al w + be w^2) <u|w>. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        With[{o = BosonicExpOrder[Exp[ga ad + de GeneralizedPower[NonCommutativeMultiply, ad, 2]] ** Exp[al a + be GeneralizedPower[NonCommutativeMultiply, a, 2]], $vA, "Ordering" -> "Antinormal"]},
            {MatchQ[o, _. NonCommutativeMultiply[Power[E, p_ /; FreeQ[p, ad]], ___]],
             Simplify[BosonicMatrixElement[{u, w}, o, $vA, "Basis" -> "Coherent"] -
                Exp[ga Conjugate[u] + de Conjugate[u]^2 + al w + be w^2] BosonicMatrixElement[{u, w}, 1, $vA, "Basis" -> "Coherent"]]}
        ]
    ],
    {True, 0},
    TestID -> "MixedWingPairAntinormal"
]

EndTestSection[]

BeginTestSection["BosonicExpOrder - adjacent normal-ordered middles"]

(* :e^(ad K a): :e^(ad L a): = :e^(ad ((1 + K)(1 + L) - 1) a):, so two coupled middles become one, whose coherent element
   is e^(ubar.((1 + K)(1 + L) - 1).w) <u|w> *)
VerificationTest[
    With[{ads = First[$vAB], as = Last[$vAB], k = {{1/5, 1/7}, {-1/6, 1/4}}, l = {{-1/3, 1/8}, {1/9, -1/5}}, u = {u1, u2}, w = {w1, w2}},
        With[{o = BosonicExpOrder[NormalOrdered[Exp[Total[Flatten[k Outer[NonCommutativeMultiply, ads, as]]]], $vAB] **
                NormalOrdered[Exp[Total[Flatten[l Outer[NonCommutativeMultiply, ads, as]]]], $vAB], $vAB]},
            {Head[o], Simplify[BosonicMatrixElement[{u, w}, o, $vAB, "Basis" -> "Coherent"] -
                Exp[Conjugate[u] . ((IdentityMatrix[2] + k) . (IdentityMatrix[2] + l) - IdentityMatrix[2]) . w] BosonicMatrixElement[{u, w}, 1, $vAB, "Basis" -> "Coherent"]]}
        ]
    ],
    {NormalOrdered, 0},
    TestID -> "NormalOrderedMiddlesMerge"
]

EndTestSection[]

BeginTestSection["BosonicExpOrder - exponents with a constant term"]

(* e^(c + X) = e^c e^X inside a product, so e^(d a^2) passes e^(-s - tau N) as it passes e^(-tau N), giving e^(d e^(-2 tau) a^2) *)
VerificationTest[
    BosonicExpOrder[Exp[d GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]] ** Exp[-s - tau SuperDagger[\[FormalA]] ** \[FormalA]], $vA],
    E^-s NormalOrdered[Exp[(E^-tau - 1) SuperDagger[\[FormalA]] ** \[FormalA]], $vA] ** Exp[d E^(-2 tau) GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]],
    TestID -> "ConstantTermBesideWing"
]

EndTestSection[]

BeginTestSection["BosonicExpOrder - wing pairs over several modes"]

(* e^(al a + be a^2) e^(ga ad bd): a -> a + ga bd under the pair wing, so the coherent element is
   e^(ga ubar1 ubar2 + al (w1 + ga ubar2) + be (w1 + ga ubar2)^2) <u|w>, symbolic and without a branch message *)
VerificationTest[
    With[{o = BosonicExpOrder[Exp[al \[FormalA] + be GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]] ** Exp[ga SuperDagger[\[FormalA]] ** SuperDagger[\[FormalB]]], $vAB]},
        {FreeQ[First[o] /. SuperDagger[_] -> 1, \[FormalA] | \[FormalB]], FreeQ[Last[o], _SuperDagger],
            Simplify[BosonicMatrixElement[{{u1, u2}, {w1, w2}}, o, $vAB, "Basis" -> "Coherent"] /
                (Exp[ga Conjugate[u1] Conjugate[u2] + al (w1 + ga Conjugate[u2]) + be (w1 + ga Conjugate[u2])^2] BosonicMatrixElement[{{u1, u2}, {w1, w2}}, 1, $vAB, "Basis" -> "Coherent"])]}
    ],
    {True, True, 1},
    TestID -> "MultimodeWingPair"
]

(* the antinormal mirror; this form was checked against the exact Gaussian integral of its antinormal symbol
   against <u|z><z|w> at al, be, ga = 1/3, 1/5, 1/6 *)
VerificationTest[
    BosonicExpOrder[Exp[ga SuperDagger[\[FormalA]] ** SuperDagger[\[FormalB]]] ** Exp[al \[FormalA] + be GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]], $vAB, "Ordering" -> "Antinormal"],
    Exp[al \[FormalA] + be GeneralizedPower[NonCommutativeMultiply, \[FormalA], 2]] ** AntinormalOrdered[Exp[-2 be ga \[FormalA] ** SuperDagger[\[FormalB]]], $vAB] **
        Exp[ga (-al SuperDagger[\[FormalB]] + be ga GeneralizedPower[NonCommutativeMultiply, SuperDagger[\[FormalB]], 2] + SuperDagger[\[FormalA]] ** SuperDagger[\[FormalB]])],
    TestID -> "MultimodeWingPairAntinormal"
]

(* the cross matrix of e^(a + a b) e^(ad bd) has eigenvalue 1, so the ordered form does not exist: the input comes
   back unchanged with ::sing and nothing else *)
VerificationTest[
    BosonicExpOrder[Exp[\[FormalA] + \[FormalA] ** \[FormalB]] ** Exp[SuperDagger[\[FormalA]] ** SuperDagger[\[FormalB]]], $vAB],
    Exp[\[FormalA] + \[FormalA] ** \[FormalB]] ** Exp[SuperDagger[\[FormalA]] ** SuperDagger[\[FormalB]]],
    {BosonicExpOrder::sing},
    TestID -> "MultimodeWingPairSingular"
]

EndTestSection[]

BeginTestSection["BosonicExpOrder - products of two Gaussians"]

(* a product of two general quadratic exponentials is one wing, one number middle and one wing in either order, and its
   low Fock elements are those of the truncated matrices; :e^(c + k ad a): is e^c (1 + k)^n on |n>, and the antinormal
   e^(c + k a ad) is e^c (1 - k)^-(n + 1) *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]], sq = GeneralizedPower[NonCommutativeMultiply, #, 2] &, dim = 60,
            g1 = {1/10, -I/9, 1/7 - I/3}, g2 = {1/8 + I/9, 1/10, -1/5}},
        With[{am = N @ DiagonalMatrix[Sqrt[Range[dim - 1]], 1], n = N @ Range[0, dim - 1]},
            With[{am2 = am . am, exact = Dot @@ (MatrixExp[N[#1] Transpose[am . am] + N[#2] am . am + N[#3] DiagonalMatrix[n]] & @@@ {g1, g2}),
                    middle = Function[{body, word, sg}, With[{r = N[body /. word -> 0], k = N[D[body /. word -> z, z] / body /. {word -> 0, z -> 0}]},
                        r DiagonalMatrix[If[sg > 0, (1 + k)^n, (1 - k)^-(n + 1)]]]]},
                Function[ord,
                    Replace[BosonicExpOrder[NonCommutativeMultiply @@ (Exp[#1 sq[ad] + #2 sq[a] + #3 ad ** a] & @@@ {g1, g2}), $vA, "Ordering" -> ord], {
                        s_. Exp[x_] ** NormalOrdered[m_, _] ** Exp[y_] :>
                            Max[Abs[(N[s] MatrixExp[N[Coefficient[x, sq[ad]]] Transpose[am2]] . middle[m, ad ** a, 1] . MatrixExp[N[Coefficient[y, sq[a]]] am2] - exact)[[;; 4, ;; 4]]]] < 10^-10,
                        s_. Exp[x_] ** AntinormalOrdered[m_, _] ** Exp[y_] :>
                            Max[Abs[(N[s] MatrixExp[N[Coefficient[x, sq[a]]] am2] . middle[m, a ** ad, -1] . MatrixExp[N[Coefficient[y, sq[ad]]] Transpose[am2]] - exact)[[;; 4, ;; 4]]]] < 10^-10
                    }]
                ] /@ {"Normal", "Antinormal"}
            ]
        ]
    ],
    {True, True},
    TestID -> "GaussianTimesGaussian"
]

EndTestSection[]

BeginTestSection["BosonicExpOrder - one-way hopping"]

(* ad and b commute, so e^(z ad b) is its own normal- and antinormal-ordered form, in either direction *)
VerificationTest[
    {BosonicExpOrder[Exp[z SuperDagger[\[FormalA]] ** \[FormalB]], $vAB],
     BosonicExpOrder[Exp[z SuperDagger[\[FormalB]] ** \[FormalA]], $vAB],
     BosonicExpOrder[Exp[z SuperDagger[\[FormalA]] ** \[FormalB]], $vAB, "Ordering" -> "Antinormal"]},
    {NormalOrdered[Exp[z SuperDagger[\[FormalA]] ** \[FormalB]], $vAB],
     NormalOrdered[Exp[z SuperDagger[\[FormalB]] ** \[FormalA]], $vAB],
     AntinormalOrdered[Exp[z \[FormalB] ** SuperDagger[\[FormalA]]], $vAB]},
    TestID -> "OneWayHopping"
]

EndTestSection[]
