Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["$QuditBasisNames"]
PackageScope["$QuditPhaseSpaceBasisNames"]



$QuditBasisNames = {
    "Computational",
    "PauliX", "PauliY", "PauliZ",
    "Identity", "I", "X", "Y", "Z",
    "JX", "JY", "JZ", "J", "JI",
    "Bell",
    "Fourier",
    "Schwinger", "Dirac",
    "Ivanovic",
    "Wigner", "WignerMIC",
    "Pauli", "GellMann", "GellMannMIC", "Bloch", "BlochSphere", "GellMannBloch", "GellMannBlochMIC",
    "Wootters", "Feynman",
    "Tetrahedron",
    "RandomMIC", "RandomHaarMIC", "RandomBlochMIC",
    "QBismSIC", "HesseSIC", "HoggarSIC"
}

$QuditPhaseSpaceBasisNames = Last @ SequenceSplit[$QuditBasisNames, x : {"Wigner", ___} :> x]

$QuditBasisCache = <||>
$QuditBasisCaching = True

QuditBasis[args___] /; $QuditBasisCaching && FreeQ[{args}, "RandomMIC" | "RandomHaarMIC" | "RandomBlochMIC"] := Lookup[
    $QuditBasisCache, Key[{args}],
    Enclose @ With[{basis = Block[{$QuditBasisCaching = False}, Confirm @ QuditBasis[args]]},
        If[! setPrecisionQ[{args}], $QuditBasisCache[{args}] = basis];
        basis
    ]
]


QuditBasis[1, args___] := QuditBasis[args]

QuditBasis[dimension_Integer, args___] := QuditBasis["Computational"[dimension], args]


QuditBasis[("Computational" | "Identity" | "I")[], args___] := QuditBasis["Computational"[2], args]

QuditBasis[("Computational" | "Identity" | "I")[0], ___] := QuditBasis[{$QuditZero}, {{}}]

QuditBasis[("Computational" | "Identity" | "I")[dimension_Integer ? Positive], args___] :=
    QuditBasis[QuditBasis[Range[dimension] - 1, identityMatrix[dimension]], args]


QuditBasis["Bell"[], args___] := QuditBasis[
    AssociationThread[{
            Superscript["\[CapitalPhi]", "-"],
            Superscript["\[CapitalPsi]", "-"],
            Superscript["\[CapitalPsi]", "+"],
            Superscript["\[CapitalPhi]", "+"]
        },
        (1 / Sqrt[2]) {{1, 0, 0, -1}, {0, 1, -1, 0}, {0, 1, 1, 0}, {1, 0, 0, 1}}
    ],
    args
]


QuditBasis[(name : "X" | "Y" | "Z")[args___], opts___] := QuditBasis[("Pauli" <> name)[args], opts]

QuditBasis[(name : "PauliX" | "PauliY" | "PauliZ")[dim_Integer : 2], args___] := With[{
    es = eigensystem[pauliMatrix[name /. {"PauliX" -> 1, "PauliY" -> 2, "PauliZ" -> 3}, dim], "Normalize" -> True, "Sort" -> True]
},
    QuditBasis[
        AssociationThread[
            MapIndexed[
                Subscript[
                    Replace[StringDelete[name, "Pauli"], {"X" -> "\[ScriptX]", "Y" -> "\[ScriptY]", "Z" -> "\[ScriptZ]"}],
                    Interpretation[If[dim == 2, Replace[#2[[1]], {1 -> "+", 2 -> "\[Minus]"}], #2[[1]] - 1], #]
                ] &,
                First[es]
            ],
            Last[es]
        ],
        args
    ]
]


QuditBasis[(name : "JX" | "JY" | "JZ" | "J" | "JI")[j_ : 1 / 2], args___] /; IntegerQ[2 j] := With[{
    es = eigensystem[spinMatrix[name /. {"JX" -> 1, "JY" -> 2, "JZ" -> 3, "J" | "JI" -> 0}, 2 j + 1], "Normalize" -> True, "Sort" -> Identity]
},
    QuditBasis[
        AssociationThread[
            MapIndexed[
                Subsuperscript[
                    "J",
                    Interpretation[Evaluate[InputForm[- j + #2[[1]] - 1]], #],
                    ToLowerCase @ Replace[StringDelete[name, "J"], "" -> "I"]
                ] &,
                First[es]
            ],
            Last[es]
        ],
        args
    ]
]


QuditBasis["Fourier"[]] := QuditBasis["Fourier"[2]]

QuditBasis["Fourier"[qb_ ? QuditBasisQ], args___] := With[{dimension = qb["Dimension"], elements = ArrayVector /@ qb["Elements"]},
    QuditBasis[
        AssociationThread[
            Subscript["F", #] & /@ Range[dimension],
            Map[i |->
                1 / Sqrt[dimension] *
                    Total @ MapIndexed[{p, idx} |-> With[{j = idx[[1]] - 1}, Exp[I 2 Pi i j / dimension] p], elements],
                Range[0, dimension - 1]
            ]
        ],
        args
    ]
]

QuditBasis["Fourier"[basisArgs___], args___] /; {basisArgs} =!= {} :=
    Enclose @ QuditBasis["Fourier"[ConfirmBy[QuditBasis[basisArgs], QuditBasisQ]], args]


QuditBasis["Schwinger"[]] := QuditBasis["Schwinger"[2]]

QuditBasis["Schwinger"[dimension_Integer ? Positive], args___] := QuditBasis[
    AssociationThread[
        Subscript["S", Row[#]] & /@ Tuples[Range[0, dimension - 1], 2],
        Flatten /@ (
            Dot[
                MatrixPower[RotateLeft[IdentityMatrix[dimension]], #[[1]]],
                MatrixPower[((Exp[I 2 Pi / dimension]) ^ #) & /@ Range[0, dimension - 1] IdentityMatrix[dimension], #[[2]]]
            ]
        ) & /@ Partition[Flatten[Table[{i, j}, {i, 0, dimension - 1}, {j, 0, dimension - 1}]], 2]],
    args
]


QuditBasis["Pauli"[], args___] := QuditBasis[
    AssociationThread[{Subscript["\[Sigma]", "0"],
        Subscript["\[Sigma]", "1"], Subscript["\[Sigma]", "2"],
        Subscript["\[Sigma]", "3"]},
        {{{1, 0}, {0, 1}}, {{0, 1}, {1, 0}}, {{0, -I}, {I, 0}}, {{1, 0}, {0, -1}}}
    ],
    args
]


QuditBasis["Dirac"[], args___] := Module[{
    pauliBasis1, pauliBasis2, pauliBasis3, pauliBasis4,
    gamma1, gamma2, gamma3, gamma4
},
    pauliBasis1 = {{1, 0}, {0, 1}};
    pauliBasis2 = {{0, 1}, {1, 0}};
    pauliBasis3 = {{0, -I}, {I, 0}};
    pauliBasis4 = {{1, 0}, {0, -1}};
    gamma1 = KroneckerProduct[pauliBasis4, pauliBasis1];
    gamma2 = KroneckerProduct[pauliBasis3, pauliBasis2];
    gamma3 = KroneckerProduct[pauliBasis3, pauliBasis3];
    gamma4 = KroneckerProduct[pauliBasis3, pauliBasis4];
    QuditBasis[AssociationThread[
        Subscript["\[Epsilon]", #] & /@ Range[0, 15],
        {
            IdentityMatrix[4],
            KroneckerProduct[pauliBasis4, pauliBasis1],
            KroneckerProduct[pauliBasis3, pauliBasis2],
            KroneckerProduct[pauliBasis3, pauliBasis3],
            KroneckerProduct[pauliBasis3, pauliBasis4],
            gamma1 . gamma2, gamma1 . gamma3, gamma1 . gamma4, gamma2 . gamma3, gamma2 . gamma4, gamma3 . gamma4,
            -I * (gamma2 . gamma3 . gamma4), I * (gamma1 . gamma3 . gamma4), -I * (gamma1 . gamma2 . gamma4), I * (gamma1 . gamma2 . gamma3),
            gamma1 . gamma2 . gamma3 . gamma4
       }],
       args
    ]
]


QuditBasis["Wigner"[]] := QuditBasis["Wigner"[2]]

QuditBasis["Wigner"[qb_QuditBasis /; QuditBasisQ[qb], opts : OptionsPattern[WignerBasis]], args___] :=
    QuditBasis[WignerBasis[qb, opts], args]

QuditBasis["Wigner"[basisArgs___, opts : OptionsPattern[]], args___] /; {basisArgs} =!= {} :=
    Enclose @ QuditBasis["Wigner"[ConfirmBy[QuditBasis[basisArgs], QuditBasisQ], opts], args]


QuditBasis["WignerMIC"[args___], opts___] := QuditBasis[QuantumWignerMICBasis[args], opts]


QuditBasis["GellMann"[d : _Integer ? Positive : 2]] := QuditBasis[
    Subscript["\[ScriptCapitalG]", #] & /@ Range[d ^ 2],
    Prepend[IdentityMatrix[d]] @ GellMannMatrices[d]
]

QuditBasis["GellMannMIC"[d : _Integer ? Positive : 2, s_ : 0]] := QuditBasis[
    Subscript["\[ScriptCapitalG]", #] & /@ Range[d ^ 2],
    With[{povm = Normal /@ GellMannMICPOVM[d, s]},
        Simplify @ GramDual[povm]
    ]
]

QuditBasis["Bloch"[d : _Integer ? Positive : 2]] := QuditBasis[
    Subscript["\[ScriptCapitalB]", #] & /@ Prepend["r"] @ Range[1, d ^ 2 - 1],
    Sqrt[(d - 1) / (2 d)] Prepend[Sqrt[2 d (d + 1)] IdentityMatrix[d]] @ GellMannMatrices[d]
]

QuditBasis["BlochSphere"[d : _Integer ? Positive : 2]] := QuditBasis[
    Subscript["\[ScriptCapitalB]", #] & /@ Prepend["\[ScriptCapitalI]"] @ Range[1, d ^ 2 - 1],
    Sqrt[(d - 1) / (2 d)] Prepend[2 IdentityMatrix[d]] @ GellMannMatrices[d]
]

QuditBasis["GellMannBloch"[d : _Integer ? Positive : 2]] := QuditBasis[
    Subscript["\[ScriptCapitalB]", #] & /@ Range[d ^ 2],
    Prepend[IdentityMatrix[d]][GellMannMatrices[d] Sqrt[d (d + 1) (d - 1) ^ 2 / 2]]
]

QuditBasis["GellMannBlochMIC"[d : _Integer ? Positive : 2]] := QuditBasis[
    Subscript["\[ScriptCapitalB]", #] & /@ Range[d ^ 2],
    RotationMatrix[{UnitVector[d ^ 2, 1], ConstantArray[1, d ^ 2]}] . QuditBasis["GellMannBloch"[d]]["Elements"]
]


QuditBasis["Wootters"[d : _Integer ? Positive : 2]] := With[{factors = primeFactors[d]},
    Simplify @ QuantumTensorProduct[QuditBasis[Subscript["\[ScriptCapitalW]", Row[{##}]] & @@@ Tuples[Range[0, # - 1], 2], WoottersBasis[#]] & /@ factors]
]

QuditBasis["Feynman"[d : _Integer ? Positive : 2]] :=
    QuditBasis[Subscript["\[ScriptCapitalF]", #] & /@ Range[d ^ 2], WoottersBasis[d]]


QuditBasis["RandomMIC"[d : _Integer ? Positive : 2, methodOpts : OptionsPattern[]]] := Enclose @ With[{
    povm = Normal /@ ConfirmBy[
        Replace[OptionValue[{methodOpts, Method -> "Haar"}, Method], {name_, args___} | name_ :>
            Switch[name, "Haar", RandomHaarPOVM, "Bloch", RandomBlochMICPOVM][d, args]],
        TensorQ
    ]
},
    QuditBasis[
        Subscript["\[ScriptCapitalR]", #] & /@ Range[Length[povm]],
        Chop @ GramDual[povm]
    ]
]

QuditBasis[(name : "RandomHaarMIC" | "RandomBlochMIC")[d : _Integer ? Positive : 2, args___]] :=
    QuditBasis["RandomMIC"[d, Method -> {StringReplace[name, "Random" ~~ method__ ~~ "MIC" :> method], args}]]


QuditBasis["Ivanovic"[d : _Integer ? PrimeQ : 2, n_Integer : 1]] /; 0 <= n <= d := QuditBasis[
    Subsuperscript["\[ScriptCapitalI]", #, d] & /@ Range[d],
    If[
        n == 0,
        IdentityMatrix[d],
        If[ d == 2,
            If[ n == d,
                1 / Sqrt[d] Table[Exp[2 Pi I / d i j], {i, 1, d}, {j, 1, d}],
                1 / Sqrt[d] Table[Exp[Pi I / d n (i + j) ^ 2], {i, 1, d}, {j, 1, d}]
            ],
            1 / Sqrt[d] Table[Exp[2 Pi I / d n (i + j) ^ 2], {i, 1, d}, {j, 1, d}]
        ]
    ]
]

QuditBasis["Ivanovic"[d : _Integer ? Positive : 2, n_Integer : 1]] := With[{factors = Catenate[Table @@@ FactorInteger[d]]},
    QuantumTensorProduct @ MapThread[QuditBasis["Ivanovic"[##]] &, {factors, IntegerDigits[n, MixedRadix[factors + 1], Length[factors]]}]
]


QuditBasis["Tetrahedron"[args___]] := QuditBasis[
    Subscript["\[ScriptCapitalT]", #] & /@ Range[4],
    With[{povm = Normal /@ QuantumMeasurementOperator["TetrahedronSICPOVM"[args]]["POVMElements"]},
        Simplify @ GramDual[povm]
    ]
]

QuditBasis["QBismSIC"[d : _Integer : 2]] := Enclose @ QuditBasis[
    Subscript["\[ScriptCapitalQ]", #] & /@ Range[d ^ 2],
    Chop @ GramDual[Confirm @ QBismSICPOVM[d]]
]

QuditBasis["HesseSIC"[]] := Enclose @ With[{basis = Simplify @ GramDual[Confirm @ HesseSICPOVM[]]},
    QuditBasis[
        Subscript["\[ScriptCapitalH]", #] & /@ Range[Length[basis]],
        basis
    ]
]

QuditBasis["HoggarSIC"[]] := Enclose @ With[{basis = Simplify @ GramDual[Confirm @ HoggarSICPOVM[]]},
    QuditBasis[
        Subscript["\[ScriptCapitalH]", #] & /@ Range[Length[basis]],
        basis
    ]
]


(* Which strings decode into one qudit per letter. One predicate, not a repeated
   condition, because three sites have to agree on it: the two decoding rules just
   below and the invalidName guard further down, which has to admit exactly what
   they accept. A guard admitting more leaves the call unevaluated and silent, the
   defect that guard exists to remove; admitting less rejects a valid name. *)
$pauliBasisLetters = {"I", "X", "Y", "Z"}

pauliBasisStringQ[s_String] := With[{chars = Characters[s]},
    Length[chars] > 1 && ContainsOnly[chars, $pauliBasisLetters]
]

pauliBasisStringQ[___] := False


QuditBasis[pauliString_String] := With[{chars = Characters[pauliString]},
    QuditBasis[chars] /; pauliBasisStringQ[pauliString]
]

QuditBasis[pauliString_String[dimension_Integer ? Positive]] := With[{chars = Characters[pauliString]},
    QuditBasis[Through[chars[dimension]]] /; pauliBasisStringQ[pauliString]
]

QuditBasis[nameArg_ ? nameQ, args___] /; ! FreeQ[nameArg, _String ? (StringContainsQ["Basis"])] :=
    QuditBasis[nameArg /. name_String :> StringDelete[name, "Basis"], args]


QuditBasis[name_String, opts___] /; MemberQ[$QuditBasisNames, name] := QuditBasis[name[], opts]


QuditBasis[name_String[args___], ___] /; ! MemberQ[$QuditBasisNames, name] := (
    Message[QuditBasis::invalidName, Defer[name[args]]];
    Failure["InvalidName", <|"MessageTemplate" :> QuditBasis::invalidName, "MessageParameters" :> {Defer[name[args]]}|>]
)

(* A decodable Pauli string is a basis without appearing in $QuditBasisNames. Its
   own rule above is a one-argument form, so it outranks this guard by itself, but
   the guard's open tail matches the multiplicity arity directly, ahead of the
   multiplicity rule, and would reject QuditBasis["XYZ", 2] before it got there.
   Names containing "Basis" need no exemption of their own, their rewrite rule
   sorting ahead of this guard at every arity, but that rule re-enters dispatch
   with the name stripped: QuditBasis["XYZBasis", 2] arrives back here as "XYZ"
   and relies on the exemption too. *)
QuditBasis[name_String, ___] /; ! MemberQ[$QuditBasisNames, name] && ! pauliBasisStringQ[name] := (
    Message[QuditBasis::invalidName, name];
    Failure["InvalidName", <|"MessageTemplate" :> QuditBasis::invalidName, "MessageParameters" :> {name}|>]
)

QuditBasis[name_String[args___], ___] /; MemberQ[$QuditBasisNames, name] := (
    Message[QuditBasis::invalidArgs, Defer[name[args]]];
    Failure["InvalidArguments", <|"MessageTemplate" :> QuditBasis::invalidArgs, "MessageParameters" :> {Defer[name[args]]}|>]
)
