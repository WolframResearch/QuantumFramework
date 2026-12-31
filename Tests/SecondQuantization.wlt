(* Regression tests for the SecondQuantization context, which had none: its
   operators exercise heavy composition - a displacement is a MatrixExp of
   ladder operators - so it doubles as a sweep of operator application. *)

Needs["Wolfram`QuantumFramework`"]
Needs["Wolfram`QuantumFramework`SecondQuantization`"]

BeginTestSection["SecondQuantization"]

SetFockSpaceSize[8]

VerificationTest[
    {$FockSize, FockState[2]["Dimension"], Normal[FockState[2]["ProbabilitiesList"]]},
    {8, 8, UnitVector[8, 3]},
    TestID -> "SQ-Fock-state-basics"
]

VerificationTest[
    Chop[Normal[(AnnihilationOperator[] @ FockState[2])["StateVector"]] -
        Sqrt[2] Normal[FockState[1]["StateVector"]]],
    ConstantArray[0, 8],
    TestID -> "SQ-annihilation-lowers-with-sqrt-n"
]

(* A coherent state has mean photon number and variance both |alpha|^2. *)
VerificationTest[
    With[{cs = CoherentState[][0.5], n = AnnihilationOperator[]["Dagger"] @ AnnihilationOperator[]},
        {
            Chop[(cs["Dagger"] @ n @ cs)["Scalar"] - 0.25, 1*^-6],
            Chop[OperatorVariance[cs, n] - 0.25, 1*^-6]
        }
    ],
    {0, 0},
    TestID -> "SQ-coherent-state-Poisson-statistics"
]

VerificationTest[
    Chop[(DisplacementOperator[0.3] @ FockState[0])["Norm"] - 1, 1*^-4],
    0,
    TestID -> "SQ-displacement-preserves-the-norm"
]

(* A list in the second argument is the mode, not the Fock size. *)
VerificationTest[
    Table[
        With[{op = f[0.2, {k}]}, {op["Order"], op == f[0.2, $FockSize, {k}]}],
        {f, {DisplacementOperator, SqueezeOperator}}, {k, 2}
    ],
    {{{{{1}, {1}}, True}, {{{2}, {2}}, True}}, {{{{1}, {1}}, True}, {{{2}, {2}}, True}}},
    TestID -> "SQ-displacement-squeeze-order-without-size"
]

VerificationTest[
    Chop[G2Coherence[CoherentState[][0.5]] - 1, 1*^-2],
    0,
    TestID -> "SQ-coherent-g2-is-one"
]

VerificationTest[
    With[{a = AnnihilationOperator[], ket = SqueezeOperator[0.4] @ CoherentState[][0.3 + 0.2 I]},
        Chop[
            {OperatorVariance[ket, #] & /@ {a["Dagger"] @ a, a + a["Dagger"], a}, G2Coherence[ket]} -
            {OperatorVariance[QuantumState[ket["DensityMatrix"], ket["Basis"]], #] & /@ {a["Dagger"] @ a, a + a["Dagger"], a}, G2Coherence[QuantumState[ket["DensityMatrix"], ket["Basis"]]]},
            1*^-10
        ]
    ],
    {{0, 0, 0}, 0},
    TestID -> "SQ-ket-and-density-matrix-moments-agree"
]

VerificationTest[
    {
        Simplify[OperatorVariance[QuantumState[{c0, c1, 0, 0, 0, 0, 0, 0}, 8], AnnihilationOperator[]["Dagger"] @ AnnihilationOperator[]], Element[c1, Reals]],
        G2Coherence[QuantumState[{c0, Sqrt[2]/2, 0, z, 0, 0, 0, 0}, 8]]
    },
    {c1^2 - c1^4, 6 z Conjugate[z] / (1/2 + 3 z Conjugate[z])^2},
    TimeConstraint -> 30,
    TestID -> "SQ-symbolic-ket-moments"
]

(* BosonicVEV with the annihilators alone as vars, {a}, must agree with the full form
   {{a^dag}, {a}}.  Single mode: [a, a^dag] = 1 gives <0|a a^dag|0> = 1, and a
   annihilates the vacuum so <0|a^dag a|0> = 0. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        {
            BosonicVEV[a ** ad, {a}],
            BosonicVEV[a ** ad, {a}] === BosonicVEV[a ** ad, {{ad}, {a}}],
            BosonicVEV[ad ** a, {a}]
        }
    ],
    {1, True, 0},
    TestID -> "SQ-BosonicVEV-single-mode-shorthand"
]

(* Two modes.  Independent modes commute, so <0|a a^dag b b^dag|0> = 1, while a fully
   normal-ordered product has no c-number part: <0|a^dag a b^dag b|0> = 0.  The
   shorthand must match the full form. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]], b = \[FormalB], bd = SuperDagger[\[FormalB]]},
        {
            BosonicVEV[a ** ad ** b ** bd, {a, b}],
            BosonicVEV[a ** ad ** b ** bd, {a, b}] === BosonicVEV[a ** ad ** b ** bd, {{ad, bd}, {a, b}}],
            BosonicVEV[ad ** a ** bd ** b, {a, b}]
        }
    ],
    {1, True, 0},
    TestID -> "SQ-BosonicVEV-multimode-shorthand"
]

(* Wick's theorem for the vacuum: <0|a^n (a^dag)^n|0> = n!, the shorthand agreeing
   with the full form on the whole family.  n is kept concrete: the reduction does not
   accept a symbolic exponent. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        With[{chains = Table[NonCommutativeMultiply @@ Join[ConstantArray[a, n], ConstantArray[ad, n]], {n, 5}]},
            {
                BosonicVEV[#, {a}] & /@ chains,
                (BosonicVEV[#, {a}] === BosonicVEV[#, {{ad}, {a}}] &) /@ chains
            }
        ]
    ],
    {{1, 2, 6, 24, 120}, {True, True, True, True, True}},
    TestID -> "SQ-BosonicVEV-Wick-n-factorial"
]

(* A symbolic scalar coefficient passes straight through the vacuum projection:
   <0| lambda (a a^dag) |0> = lambda.  Symbols outside vars are scalars. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        {
            BosonicVEV[\[Lambda] (a ** ad), {a}],
            BosonicVEV[\[Lambda] (a ** ad), {a}] === BosonicVEV[\[Lambda] (a ** ad), {{ad}, {a}}]
        }
    ],
    {\[Lambda], True},
    TestID -> "SQ-BosonicVEV-symbolic-coefficient"
]

(* Independent route: the symbolic normal-ordering result matches the finite-cutoff
   Fock-space matrix element <0|a a^dag|0> built from the ladder operators. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        BosonicVEV[a ** ad, {a}] ===
            (FockState[0]["Dagger"] @ (AnnihilationOperator[] @ AnnihilationOperator[]["Dagger"]) @ FockState[0])["Scalar"]
    ],
    True,
    TestID -> "SQ-BosonicVEV-matches-Fock-matrix-element"
]

(* Independent modes decouple.  [a, b] = [a, b^dag] = 0, so the VEV factorizes
   across modes and cross-mode interleaving leaves it unchanged: <0|a a^dag b b^dag|0>
   = <0|a a^dag|0> <0|b b^dag|0>, the interleaved <0|a b a^dag b^dag|0> = 1, and the
   reordered <0|a^dag b a b^dag|0> = 0. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]], b = \[FormalB], bd = SuperDagger[\[FormalB]]},
        {
            BosonicVEV[a ** ad ** b ** bd, {a, b}] === BosonicVEV[a ** ad, {a}] BosonicVEV[b ** bd, {b}],
            BosonicVEV[a ** b ** ad ** bd, {a, b}],
            BosonicVEV[ad ** b ** a ** bd, {a, b}]
        }
    ],
    {True, 1, 0},
    TestID -> "SQ-BosonicVEV-modes-decouple"
]

(* Number-conservation selection rule: the vacuum expectation vanishes unless the
   creation and annihilation counts balance.  Unbalanced monomials give 0, while
   the balanced a a a^dag a^dag follows Wick, <0|a^2 (a^dag)^2|0> = 2. *)
VerificationTest[
    With[{a = \[FormalA], ad = SuperDagger[\[FormalA]]},
        {BosonicVEV[a ** a ** ad, {a}], BosonicVEV[a ** ad ** ad, {a}], BosonicVEV[a ** a ** ad ** ad, {a}]}
    ],
    {0, 0, 2},
    TestID -> "SQ-BosonicVEV-number-selection-rule"
]

(* A c-number has no field operators, so it is its own vacuum expectation: <0|c|0> = c. *)
VerificationTest[
    {BosonicVEV[7, {\[FormalA]}], BosonicVEV[\[Lambda], {\[FormalA]}]},
    {7, \[Lambda]},
    TestID -> "SQ-BosonicVEV-cnumber-is-itself"
]

(* A vacuum expectation is read off the normal-ordered polynomial, so an
   expression that is not one has no answer to read. It stays unevaluated rather
   than reporting the absence of a c-number term as a confident 0: <0|Cosh[a]|0>
   is 1, not 0. Cosh here stands for any non-polynomial function of the
   operators. Returning the unevaluated call asserts nothing, where returning
   expr itself would claim <0|Cosh[a]|0> == Cosh[a]. *)
VerificationTest[
    BosonicVEV[Cosh[\[FormalA]], {\[FormalA]}],
    BosonicVEV[Cosh[\[FormalA]], {\[FormalA]}],
    {},
    TestID -> "SQ-BosonicVEV-nonpolynomial-stays-unevaluated"
]

(* The dangerous case: <0|D(\[Alpha])|0> = E^(-Abs[\[Alpha]]^2/2), so a silent 0 or 1 here
   would be indistinguishable from a real result. Unevaluated is safe. *)
VerificationTest[
    BosonicVEV[Exp[\[Alpha] SuperDagger[\[FormalA]] - Conjugate[\[Alpha]] \[FormalA]], {\[FormalA]}],
    BosonicVEV[Exp[\[Alpha] SuperDagger[\[FormalA]] - Conjugate[\[Alpha]] \[FormalA]], {\[FormalA]}],
    {},
    TestID -> "SQ-BosonicVEV-displacement-stays-unevaluated"
]

(* The full-form vars stays unevaluated in its own shape. *)
VerificationTest[
    BosonicVEV[Cosh[\[FormalA]], {{SuperDagger[\[FormalA]]}, {\[FormalA]}}],
    BosonicVEV[Cosh[\[FormalA]], {{SuperDagger[\[FormalA]]}, {\[FormalA]}}],
    {},
    TestID -> "SQ-BosonicVEV-explicit-vars-stays-unevaluated"
]

(* Naming the annihilator alone supplies its SuperDagger partner. *)
VerificationTest[
    BosonicVEV[\[FormalA] ** SuperDagger[\[FormalA]], {\[FormalA]}],
    1,
    {},
    TestID -> "SQ-BosonicVEV-completes-the-ladder-pair"
]

(* A creator cannot stand in the annihilator list. *)
VerificationTest[
    BosonicVEV[\[FormalA] ** SuperDagger[\[FormalA]], {SuperDagger[\[FormalA]]}],
    $Failed,
    {BosonicVEV::ladflat},
    TestID -> "SQ-BosonicVEV-rejects-creator-as-annihilator"
]

(* A c-number is already in normal and anti-normal order, whatever modes are declared. *)
VerificationTest[
    {BosonicNormalOrder[7, {\[FormalA]}], BosonicNormalOrder[\[Lambda], {\[FormalA]}],
     BosonicAntinormalOrder[7, {\[FormalA]}], BosonicAntinormalOrder[\[Lambda], {\[FormalA]}]},
    {7, \[Lambda], 7, \[Lambda]},
    TestID -> "SQ-ordering-cnumber-is-identity"
]

(* An empty declaration names no ladder operators and is rejected. *)
VerificationTest[
    {BosonicNormalOrder[7, {}], BosonicAntinormalOrder[7, {}]},
    {$Failed, $Failed},
    {BosonicNormalOrder::ladvars, BosonicAntinormalOrder::ladvars},
    TestID -> "SQ-ordering-empty-vars-rejected"
]

(* Assumptions given where the ladder operators belong are rejected, not read as operators: a list of them would
   otherwise declare r > 0 an annihilator and every operator in the expression a scalar. *)
VerificationTest[
    {BosonicVEV[Exp[c \[FormalA]], {r > 0, t > 0}], BosonicExpOrder[Exp[r \[FormalA] ** \[FormalA]], r > 0], BosonicMatrixElement[{0, 0}, 5, {r > 0}]},
    {$Failed, $Failed, $Failed},
    {NonCommutativeAlgebra::ivar, BosonicVEV::ladvars, BosonicExpOrder::ladvars, NonCommutativeAlgebra::ivar, BosonicMatrixElement::ladvars},
    TestID -> "SQ-assumptions-not-ladder-vars"
]

(* Phase-space functions at the origin alpha = 0. The closed-form kernels carry a
   base^(m - n) (Wigner) or base^n base^m (Husimi) factor; on the diagonal the
   exponent is 0, so the origin value is the limit base^0 = 1. W(0) = (2/pi) <parity>
   and Q(0) = rho00/pi: the vacuum gives 2/pi and 1/pi, Fock |1> gives -2/pi (parity
   -1) and 0. *)

VerificationTest[
    WignerFunction[FockState[0, 8], 0],
    2/Pi,
    TestID -> "SQ-Wigner-origin-vacuum-is-2overPi"
]

VerificationTest[
    HusimiQFunction[FockState[0, 8], 0],
    1/Pi,
    TestID -> "SQ-Husimi-origin-vacuum-is-1overPi"
]

VerificationTest[
    WignerFunction[FockState[1, 8], 0],
    -2/Pi,
    TestID -> "SQ-Wigner-origin-Fock1-is-negative-parity"
]

VerificationTest[
    HusimiQFunction[FockState[1, 8], 0],
    0,
    TestID -> "SQ-Husimi-origin-Fock1-vanishes"
]

(* The {x, p} quadrature entry points route through the alpha form, so they too are
   finite at the origin. *)
VerificationTest[
    WignerFunction[FockState[0, 8], {0, 0}],
    1/Pi,
    TestID -> "SQ-Wigner-origin-xp-entry"
]

VerificationTest[
    HusimiQFunction[FockState[0, 8], {0, 0}],
    1/(2 Pi),
    TestID -> "SQ-Husimi-origin-xp-entry"
]

(* Away from the origin the closed forms are untouched: numeric agreement with the
   Gaussian vacuum W(alpha) = (2/pi) e^{-2 |alpha|^2}, and the symbolic form itself. *)
VerificationTest[
    Chop[WignerFunction[FockState[0, 20], 0.5] - (2/Pi) Exp[-2 (0.5)^2], 1*^-10],
    0,
    TestID -> "SQ-Wigner-offorigin-numeric-preserved"
]

VerificationTest[
    Simplify[WignerFunction[FockState[0, 20], \[FormalAlpha]] - (2/Pi) Exp[-2 Abs[\[FormalAlpha]]^2]],
    0,
    TestID -> "SQ-Wigner-symbolic-form-preserved"
]

(* The origin value is the mean parity for ANY single-mode state,
   W(0) = (2/pi) Sum rho_nn (-1)^n, and Q(0) = rho00/pi. A superposition exercises
   the off-diagonal elements, which vanish at the origin, and the sign of the
   parity, neither of which a single Fock ket reaches: (|0>+|2>)/Sqrt[2] adds two
   even parities (rho02 drops out) while (|0>+|1>)/Sqrt[2] cancels to 0. *)
VerificationTest[
    WignerFunction[QuantumState[{1, 0, 1, 0, 0, 0, 0, 0}/Sqrt[2], 8], 0],
    2/Pi,
    TestID -> "SQ-Wigner-origin-superposition-even-parity"
]

VerificationTest[
    WignerFunction[QuantumState[{1, 1, 0, 0, 0, 0, 0, 0}/Sqrt[2], 8], 0],
    0,
    TestID -> "SQ-Wigner-origin-superposition-parity-cancels"
]

VerificationTest[
    HusimiQFunction[QuantumState[{1, 1, 0, 0, 0, 0, 0, 0}/Sqrt[2], 8], 0],
    1/(2 Pi),
    TestID -> "SQ-Husimi-origin-superposition-vacuum-weight"
]

(* All three SymbolicForm branches of WignerFunction are finite at the origin. *)
VerificationTest[
    WignerFunction[FockState[0, 8], 0, SymbolicForm -> "Wirtinger"],
    2/Pi,
    TestID -> "SQ-Wigner-origin-Wirtinger-form"
]

VerificationTest[
    Activate[WignerFunction[FockState[0, 8], 0, SymbolicForm -> "LaguerreForm"]],
    2/Pi,
    TestID -> "SQ-Wigner-origin-LaguerreForm"
]

(* The origin value is the alpha -> 0 limit: a tiny displacement reproduces it. *)
VerificationTest[
    Chop[WignerFunction[FockState[0, 20], 1.*^-6] - 2/Pi, 1.*^-8],
    0,
    TestID -> "SQ-Wigner-origin-is-the-limit"
]

(* Independent check of the fixed origin value against the numeric-grid route,
   which uses the Laguerre recurrence rather than the closed-form kernel. *)
VerificationTest[
    Chop[WignerFunction[FockState[0, 8], {0, 0}] -
        WignerRepresentation[FockState[0, 8], {-2, 2}, {-2, 2}][0, 0], 1.*^-4],
    0,
    TestID -> "SQ-Wigner-origin-matches-grid-route"
]

(* The numeric-grid Husimi route carries the same 0.25 g^2 = |d^2 alpha / d(x, p)|
   Jacobian as the {x, p} closed form, so its pure-state branch is a density over
   dx dp (unit integral), not over d^2 alpha. The pure branch had omitted it and
   ran a uniform factor 2 high: Q_grid(0, 0) = 1/pi against the closed 1/(2 pi). *)
VerificationTest[
    Chop[HusimiQFunction[FockState[0, 8], {0, 0}] -
        HusimiQRepresentation[FockState[0, 8], {-3, 3}, {-3, 3}][0, 0], 1.*^-4],
    0,
    TestID -> "SQ-Husimi-origin-matches-grid-route"
]

(* The Jacobian is uniform across phase space, so an off-origin pure coherent
   state agrees point by point too, not only at the origin. *)
VerificationTest[
    With[{cs = CoherentState[12][4/5]},
        Chop[HusimiQFunction[cs, {1, 1}] -
            HusimiQRepresentation[cs, {-3, 3}, {-3, 3}][1, 1], 1.*^-4]],
    0,
    TestID -> "SQ-Husimi-coherent-grid-matches-closed-offorigin"
]

(* The factor is 0.25 g^2 = (g/2)^2, not a bare 1/2: the two coincide only at the
   default g = Sqrt[2]. At "GaussianScaling" -> 2 the pure vacuum grid must track
   the analytic density (g^2/(4 pi)) Exp[-(g^2/4)(x^2 + p^2)], which at g = 2 is
   (1/pi) Exp[-(x^2 + p^2)]; a hardcoded 1/2 would sit a factor 2 low here. *)
VerificationTest[
    Chop[HusimiQRepresentation[FockState[0, 12], {-3, 3}, {-3, 3},
            "GaussianScaling" -> 2][1, 1] - (1/Pi) Exp[-(1^2 + 1^2)], 1.*^-4],
    0,
    TestID -> "SQ-Husimi-grid-nondefault-scaling-carries-g-squared"
]

(* A rank-2 mixed state (|0><0| + |2><2|)/2 exercises the mixed-state grid branch
   directly, not only transitively through the shared closed-form oracle, pinning
   the pure and mixed branches to the same normalization. *)
VerificationTest[
    With[{rho = QuantumState[SparseArray[{{1, 1} -> 1/2, {3, 3} -> 1/2}, {8, 8}], 8]},
        Chop[HusimiQRepresentation[rho, {-3, 3}, {-3, 3}][1, 0] -
            HusimiQFunction[rho, {1, 0}], 1.*^-4]],
    0,
    TestID -> "SQ-Husimi-mixed-grid-matches-closed"
]

(* The invariant the fix restores is a unit INTEGRAL over dx dp, not just a
   pointwise value: before the fix the pure vacuum grid integrated to 2. A Riemann
   sum over a box that captures essentially all the vacuum mass pins it directly.
   Kept at the default scaling: at "GaussianScaling" -> 2 the missing factor is
   exactly 1, so only the default g exposes the factor-2 error in the integral. *)
VerificationTest[
    With[{q = HusimiQRepresentation[FockState[0, 8], {-5, 5}, {-5, 5}]},
        Round[
            Total[Flatten[Table[q[x, p], {x, -5, 5, 0.1}, {p, -5, 5, 0.1}]]] 0.1^2,
            0.01]],
    1.,
    TestID -> "SQ-Husimi-pure-grid-integrates-to-one"
]

(* Husimi vacuum keeps its Gaussian closed form Q(alpha) = (1/pi) e^{-|alpha|^2}. *)
VerificationTest[
    Simplify[HusimiQFunction[FockState[0, 20], \[FormalAlpha]] - (1/Pi) Exp[-Abs[\[FormalAlpha]]^2]],
    0,
    TestID -> "SQ-Husimi-symbolic-form-preserved"
]

(* Multimode states fall outside the single-mode definition and guard to $Failed. *)
VerificationTest[
    WignerFunction[QuantumTensorProduct[FockState[0, 4], FockState[1, 4]], 0],
    $Failed,
    {WignerFunction::multimode},
    TestID -> "SQ-Wigner-multimode-guards-to-Failed"
]

(* Away from the origin a complex coherence separates alpha from its conjugate.
   For psi = (|0> + I |1>)/Sqrt[2] the Husimi function is Q(alpha) = (1/pi) |<alpha|psi>|^2;
   at alpha = 2/5 + 3/10 I this equals (37/(40 pi)) e^{-1/4}, distinct from the mirror
   Q(Conjugate[alpha]), so it pins the bra/ket ordering of the Husimi kernel. *)
VerificationTest[
    HusimiQFunction[QuantumState[{1, I, 0, 0, 0, 0, 0, 0}/Sqrt[2], 8], 2/5 + 3/10 I],
    (37/(40 Pi)) Exp[-1/4],
    TestID -> "SQ-Husimi-complex-coherence-pins-bra-ket-order"
]

(* A rank-2 mixed state with a complex coherence carries the fix past pure states:
   the origin gives the mean parity (2/pi) Sum rho_nn (-1)^n and rho00/pi, and
   off-origin the Husimi value is (1/pi) <alpha|rho|alpha>. *)
VerificationTest[
    With[{rho = QuantumState[{{2/3, -I/3, 0, 0}, {I/3, 1/3, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}}, 4]},
        {WignerFunction[rho, 0], HusimiQFunction[rho, 0], HusimiQFunction[rho, 2/5 + 3/10 I]}
    ],
    {2/(3 Pi), 2/(3 Pi), (19/(20 Pi)) Exp[-1/4]},
    TestID -> "SQ-mixed-state-origin-and-complex-coherence"
]

(* General symbolic Wigner beyond the vacuum: the one-photon Fock state has
   W_1(alpha) = (2/pi)(-1) L_1(4|alpha|^2) e^{-2|alpha|^2} with L_1(x) = 1 - x. *)
VerificationTest[
    Simplify[WignerFunction[FockState[1, 20], \[FormalAlpha]] -
        (2/Pi) (-1) (1 - 4 Abs[\[FormalAlpha]]^2) Exp[-2 Abs[\[FormalAlpha]]^2]],
    0,
    TestID -> "SQ-Wigner-symbolic-Fock1-form"
]

(* Composing two two-mode operators contracts through ArrayContract instead of
   forming TensorProduct[t1, t2], which for two rank-4 operator tensors is rank 8
   with d^8 entries. At Fock size 20 that intermediate is 20^8 = 2.56*10^10
   entries and the composition does not finish; the contraction itself is
   milliseconds. The bound is generous so it tracks the blow-up, not the machine. *)
VerificationTest[
    TimeConstrained[
        Block[{bs = Chop @ BeamSplitterOperator[{Pi / 4., Pi / 2.}, 20, {1, 2}]},
            (bs @ PhaseShiftOperator[0.3, 20, {2}] @ bs)["Dimensions"]
        ],
        60, $TimedOut
    ],
    {20, 20, 20, 20},
    TestID -> "SQ-composition-does-not-form-the-outer-product"
]

(* Direct composition and the circuit form must agree; only the contraction route
   differs between them. *)
VerificationTest[
    Block[{bs = Chop @ BeamSplitterOperator[{Pi / 4., Pi / 2.}, 6, {1, 2}],
           ps = PhaseShiftOperator[\[FormalTheta], 6, {2}]},
        Chop @ Max @ Abs @ Normal[
            (bs @ ps @ bs)["MatrixRepresentation"] -
            QuantumCircuitOperator[{bs, ps, bs}]["QuantumOperator"]["MatrixRepresentation"]
        ] /. \[FormalTheta] -> 0.37
    ],
    0,
    TestID -> "SQ-composition-matches-circuit-form"
]

EndTestSection[]
