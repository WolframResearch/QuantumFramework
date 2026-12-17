Package["Wolfram`QuantumFramework`"]

PackageExport[QuantumWignerMICTransform]

PackageScope[QuantumWignerMICPOVM]
PackageScope[QuantumWignerMICBasis]
PackageScope[WoottersBasis]
PackageScope[GellMannMICPOVM]
PackageScope[RandomHaarPOVM]
PackageScope[RandomBlochMICPOVM]
PackageScope[exactSICKraus]
PackageScope[QBismSICPOVM]
PackageScope[HesseSICPOVM]
PackageScope[HoggarSICPOVM]



a[d_] := If[OddQ[d / 2], 2, 4 (1 / 2 - 1 / d)]
b[d_] := If[EvenQ[d / 2], 2, 4 (1 / 2 - 1 / d)]
a2[d_] := If[OddQ[d / 2], 2, 2 - 1 / (d / 2) ^ 2]
b2[d_] := If[EvenQ[d / 2], 2, 2 - 1 / (d / 2) ^ 2]


Options[QuantumWignerMICPOVM] := Options[WignerBasis]


QuantumWignerMICPOVM[d : _Integer ? Positive : 2, opts : OptionsPattern[]] := Block[{
    W = QuditBasis["Wigner"[d, FilterRules[{opts}, Options[WignerBasis]], "Exact" -> True]]["Elements"],
    ev, pos, G, K
},
    ev = Eigenvalues /@ W;
    pos = Position[ev, ev_ /; OddQ[Count[ev, _ ? Negative]], {1}, Heads -> False];
    K = Simplify @ MapIndexed[
        If[ OddQ[d],
            1 / (d + 1) (#1 + IdentityMatrix[d]),
            1 / (2 d) (#1 + If[MemberQ[pos, #2], a[d], b[d]] IdentityMatrix[d])
        ] &,
        W
    ];

    If[ OddQ[d],
        1 / d K,

        (* dual *)
        K = Simplify @ GramDual[K];
        K = MapIndexed[1 / (2 d ^ 2) (#1 + If[MemberQ[pos, #2], a2[d], b2[d]] IdentityMatrix[d]) &, K],
        Permute[
            Permute[K, Catenate[d / 2 Range[0, 2 d - 1] + # & /@ Range[d / 2]]],
            FindPermutation @ Join[Catenate[d Range[0, d / 2 - 1] + # & /@ Range[d / 2]], Catenate[d Range[0, d / 2 - 1] + # + d / 2 & /@ Range[d / 2]]]
        ]
   ]
]


Options[QuantumWignerMICBasis] := Options[QuantumWignerMICPOVM]

QuantumWignerMICBasis[d : _Integer ? Positive : 2, opts : OptionsPattern[]] := Block[{povm = QuantumWignerMICPOVM[d, opts], dual},
    dual = GramDual[povm];
    Simplify @ QuditBasis @ AssociationThread[
        If[ OddQ[d],
            Table[Subscript["\[ScriptCapitalM]", i], {i, d ^ 2}],
            If[ d == 2,
                Table[Superscript["\[ScriptCapitalM]", i], {i, {"I", "X", "Z", "-Y"}}],
                Join[
                    Table[Subsuperscript["\[ScriptCapitalM]", i, 1], {i, d}],
                    Table[Subsuperscript["\[ScriptCapitalM]", i, 2], {i, d (d - 1)}]
                ]
            ]
        ],
        Simplify @ dual
    ]
]

QuantumWignerMICBasis[basisArgs_, opts : OptionsPattern[]] := QuantumTensorProduct[QuantumWignerMICBasis[#, opts] & /@ QuantumBasis[basisArgs]["Dimensions"]]


QuantumWignerMICTransform[qb_ ? QuditBasisQ, opts : OptionsPattern[]] := Simplify @ QuantumTensorProduct[QuantumWignerMICBasis[#, "Exact" -> ! qb["NumberQ"], opts] & /@ qb["Dimensions"]]

QuantumWignerMICTransform[qb_ ? QuantumBasisQ, opts : OptionsPattern[]] :=
    Enclose @ QuantumBasis[
        ConfirmBy[QuantumWignerMICTransform[qb["Output"], opts], QuditBasisQ],
        ConfirmBy[QuantumWignerMICTransform[qb["Input"], opts], QuditBasisQ],
        "Picture" -> "PhaseSpace", qb["Options"]
    ]


QuantumWignerMICTransform[qs_ ? QuantumStateQ, opts : OptionsPattern[]] := Enclose @ Chop @ Simplify @ QuantumState[
    qs["Double"],
    ConfirmBy[QuantumWignerMICTransform[qs["Basis"], opts, "Exact" -> ! qs["NumberQ"] && ! qs["Basis"]["NumberQ"]], QuantumBasisQ]
]

QuantumWignerMICTransform[qo_ ? QuantumOperatorQ, opts : OptionsPattern[]] := Enclose @ QuantumOperator[
    ConfirmBy[QuantumWignerMICTransform[qo["State"], opts], QuantumStateQ],
    qo["Order"]
]

QuantumWignerMICTransform[qc_ ? QuantumChannelQ, opts: OptionsPattern[]] := Enclose @ QuantumChannel[ConfirmBy[QuantumWignerMICTransform[qc["QuantumOperator"], opts], QuantumOperatorQ]]

QuantumWignerMICTransform[qmo_ ? QuantumMeasurementOperatorQ, opts: OptionsPattern[]] := QuantumMeasurementOperator[qmo["Double"], QuantumWignerMICTransform[qmo["POVM"]["Basis"], opts]]

QuantumWignerMICTransform[qco_ ? QuantumCircuitOperatorQ, opts: OptionsPattern[]] :=
    Enclose @ QuantumCircuitOperator[If[BarrierQ[#], #, Confirm @ QuantumWignerMICTransform[#, opts]] & /@ qco["Elements"], qco["Label"]]


(* POVMs *)

WoottersBasis[d_] := With[{w = Exp[2 Pi I / d]}, 
    Catenate @ Table[
        Sum[w ^ ((d - 1) k l / 2 + q  l - p  k) MatrixPower[pauliMatrix[1, d], k] . MatrixPower[pauliMatrix[3, d], l], {k, 0, d - 1}, {l, 0, d - 1}] / d,
        {p, 0, d - 1}, {q, 0, d - 1}
    ]
]

GellMannMICPOVM[d_, s_ : 0] := With[{
    sigma = GellMannMatrices[d],
    simplex = RegularSimplex[d ^ 2 - 1]
},
    identityMatrix[d] / d ^ 2 + 1 / d Sqrt[(d - 1) ^ (1 + s) / 2 / d] # . sigma & /@ simplex // Normal // Simplify
]

RandomGinibre[shape_List, realQ : True | False] := If[realQ, RandomReal[1 / Sqrt[2], shape], RandomComplex[{0, (1 + I) / Sqrt[2]}, shape]]

RandomHaarPOVM[d : _Integer ? Positive, k : _Integer ? Positive | Automatic : Automatic, n : _Integer ? Positive : 1, OptionsPattern[{"Real" -> False}]] := Block[{
    realQ = TrueQ[OptionValue["Real"]], povm, S
},
	povm = # . ConjugateTranspose[#] & /@ RandomGinibre[{Replace[k, Automatic :> If[realQ, d (d + 1) / 2, d ^ 2]], d, n}, realQ];
	S = MatrixPower[Total[povm], - 1 / 2];
	S . # . S & /@ povm
]

RandomBlochMICPOVM[d_] := With[{
    sigma = GellMannMatrices[d],
    simplex = AffineTransform[RandomReal[1, {d ^ 2 - 1, d ^ 2 - 1}]] @ RegularSimplex[d ^ 2 - 1]
},
    identityMatrix[d] / d ^ 2 + 1 / d Sqrt[(d - 1) / 2 / d] # . sigma & /@ simplex // Normal
]

DisplacementOperator[d_, a_, b_] := 
    (- Exp[I Pi/ d]) ^ (a b) *
        MatrixPower[pauliMatrix[1, d], b] . MatrixPower[pauliMatrix[3, d], a]



WeylHeisenbergGroup[fiducial_ ? VectorQ] := With[{d = Length[fiducial]},
    1 / d KroneckerProduct[#, Conjugate[#]] & /@ Catenate @ Table[
        DisplacementOperator[d, a, b] . fiducial,
        {b, 0, d - 1}, {a, 0, d - 1}
    ]
]

FactoredWeylHeisenbergGroup[fiducial_ ? VectorQ] := Block[{d = Length[fiducial], ds},
    ds = Catenate[Table @@@ FactorInteger[d]];
    1 / d KroneckerProduct[#, Conjugate[#]] & /@
        (KroneckerProduct[##] . fiducial & @@@ Tuples[Map[Catenate @ Table[DisplacementOperator[#, a, b], {b, 0, # - 1}, {a, 0, # - 1}] &, ds]])
]

QBismSICPOVM[d : _Integer : 2] := Enclose @ With[{
	fiducial = Normalize[ConfirmBy[
		DeleteCases[{}] @ Confirm @ Import[
			StringTemplate["https://raw.githubusercontent.com/heyredhat/qbism/master/qbism/sic_povms/d``.txt"][d],
			"Table"
		],
		MatrixQ[#, NumericQ] &
	] . {1, I}]
},
	WeylHeisenbergGroup[fiducial]
]

HesseSICPOVM[] := WeylHeisenbergGroup @ Normalize @ {0, 1, -1}

HoggarSICPOVM[] := FactoredWeylHeisenbergGroup @ Normalize @ {-1 + 2I, 1, 1, 1, 1, 1, 1, 1}


(* Exact SICs. For a rank-one projector P the effect is P/d and its positive
   square root is P/Sqrt[d]. Conjugation by X^b Z^a cancels the displacement
   phase. Form the clock translates once, then shift both matrix indices. *)
exactSICKraus[d_, method_, precision_] := With[
    {p = If[method === "Stark" || (d > 8 && d != 19), starkSICProjector[d, precision], sicProjector[d]]},
    If[FailureQ[p], p, sicOrbitKraus[p]]
]

sicOrbitKraus[p_] := With[
    {d = Length[p]},
    {k = p / Sqrt[d], indices = Range[0, d - 1]},
    {differences = Outer[Subtract, indices, indices]},
    {clocks = Table[k Exp[2 Pi I Mod[a differences, d] / d], {a, indices}]},
    Catenate[RotateRight[clocks, {0, #, #}] & /@ indices]
]

(* The Hoggar lines use the three-qubit displacement group. *)
exactSICKraus[8, Automatic, _] := Sqrt[8] HoggarSICPOVM[]

sicProjector[2] := (IdentityMatrix[2] + Total[PauliMatrix /@ Range[3]] / Sqrt[3]) / 2

sicProjector[3] := Outer[Times, {0, 1, -1}, {0, 1, -1}] / 2

(* Benoist, Equiangular lines, Lemma 9.19. *)
sicProjector[4] := With[
    {u = (1 + I) / Sqrt[2], x = Sqrt[2 + Sqrt[5]]},
    {v = {x + u, u - I, x - u, u + I}},
    Outer[Times, v, Conjugate[v]] / (2 (x^2 + 3))
]

(* Varadarajan, arXiv:2612.04533, section 4. At the SIC embedding
   Sqrt[3] -> -Sqrt[3], the reciprocal octic R splits over Q(Sqrt[3],Sqrt[5])
   into two quartics. Divide each by z^2 and solve for t = z + 6/z.
   The order and signs below follow the Galois cycle T/R' (section 4.4). *)
sicProjector[5] := Module[{pairs, cycle, labels, overlaps},
    pairs = Table[
        With[{s = (3 - 5 Sqrt[3] + sign Sqrt[5] (3 - Sqrt[3])) / 2,
              p = -6 + sign 6 Sqrt[5] (1 - Sqrt[3])},
            {t = (s + {-1, 1} Sqrt[s^2 - 4 p]) / 2},
            (t + I Sqrt[24 - t^2]) / 2
        ],
        {sign, {-1, 1}}
    ];
    cycle = {pairs[[1, 1]], pairs[[2, 2]], pairs[[1, 2]], Conjugate[pairs[[2, 1]]]};
    labels = NestList[Mod[{{2, 4}, {3, 2}} . #, 5] &, {0, 1}, 23];
    overlaps = ReplacePart[6 Outer[Times, UnitVector[5, 1], UnitVector[5, 1]],
        Thread[(labels + 1) -> Flatten[ConstantArray[Join[cycle, Conjugate[cycle]], 3]]]];
    (* Invert the Weyl expansion. For d = 5, tau = omega^3. *)
    Table[
        With[{k = Mod[row - col, 5]},
            overlaps[[k + 1]] . Exp[2 Pi I Mod[(3 k + col) Range[0, 4], 5] / 5] / 30
        ],
        {row, 0, 4}, {col, 0, 4}
    ]
]

(* Identify j with (j mod 2, j mod 3). The qubit Schmidt basis points
   along (1,1,1) and its opposite on the Bloch sphere. The qutrit weights
   satisfy p (1-p) = x y = 1/7. The remaining shift equations reduce to
   Sqrt[x] Exp[3 I alpha] + Sqrt[y] Exp[3 I beta] = Sqrt[2 p]. *)
sicProjector[6] := With[
    {p = (1 - Sqrt[3/7]) / 2, c = Sqrt[(1 + 1/Sqrt[3]) / 2], u = (1 + I) / Sqrt[2]},
    {x = (1 - p + Sqrt[(1 - p)^2 - 4/7]) / 2, s = Sqrt[1 - c^2]},
    {y = 1 - p - x},
    {a = (2 p + x - y) / (2 Sqrt[2 p x]), b = (2 p + y - x) / (2 Sqrt[2 p y])},
    {w = {0, Sqrt[x] (a + I Sqrt[1 - a^2])^(1/3), Sqrt[y] (b - I Sqrt[1 - b^2])^(1/3)}},
    {m = Outer[Times, {c, u s}, {Sqrt[p], 0, 0}] + Outer[Times, {s, -u c}, w]},
    {v = Table[m[[1 + Mod[j, 2], 1 + Mod[j, 3]]], {j, 0, 5}]},
    Outer[Times, v, Conjugate[v]]
]

(* The two quadratic-residue cases of the Stark-unit construction
   (Appleby et al., arXiv:2112.05552, section VIII). *)
sicProjector[d : 7 | 19] := With[
    {a = If[d == 7, -1 / (2 Sqrt[2]), (Sqrt[5] - 1) / 8], p = 1 / (2 + Sqrt[d + 1])},
    {v = Prepend[Table[a + I Sqrt[p - a^2] JacobiSymbol[j, d], {j, d - 1}], 1]},
    Outer[Times, v, Conjugate[v]] / (1 + (d - 1) p)
]

