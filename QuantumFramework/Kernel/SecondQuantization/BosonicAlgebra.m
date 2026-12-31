(* ::Package:: *)

Package["Wolfram`QuantumFramework`SecondQuantization`"]

PackageExport["BosonicNormalOrder"]

PackageExport["BosonicAntinormalOrder"]

PackageExport["BosonicBCHTerms"]

PackageExport["BosonicZassenhausTerms"]

PackageExport["BosonicVEV"]

PackageExport["BosonicMatrixElement"]

PackageExport["SOrderedSymbol"]

PackageScope["vevPolynomialQ"]

PackageScope["orderedSymbolTerm"]


BosonicNormalOrder::usage =
"\!\(\*RowBox[{\"BosonicNormalOrder\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", RowBox[{\"{\", RowBox[{SubscriptBox[StyleBox[\"a\", \"TI\"], \"1\"], \",\", \"\[Ellipsis]\"}], \"}\"}]}], \"]\"}]\) brings expr into normal order in the annihilators \!\(\*SubscriptBox[StyleBox[\"a\", \"TI\"], \"i\"]\) and creators \!\(\*SubsuperscriptBox[StyleBox[\"a\", \"TI\"], \"i\", \"\[Dagger]\"]\).\n\!\(\*RowBox[{\"BosonicNormalOrder\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", RowBox[{\"{\", RowBox[{RowBox[{\"{\", RowBox[{SubscriptBox[StyleBox[\"c\", \"TI\"], \"1\"], \",\", \"\[Ellipsis]\"}], \"}\"}], \",\", RowBox[{\"{\", RowBox[{SubscriptBox[StyleBox[\"a\", \"TI\"], \"1\"], \",\", \"\[Ellipsis]\"}], \"}\"}]}], \"}\"}]}], \"]\"}]\) takes the creators \!\(\*SubscriptBox[StyleBox[\"c\", \"TI\"], \"i\"]\).\n\!\(\*RowBox[{\"BosonicNormalOrder\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"alg\", \"TI\"]}], \"]\"}]\) uses the WeylAlgebra alg.";

BosonicNormalOrder::unknownMethod = "Unknown Method: `1`."

Options[BosonicNormalOrder] = {Method -> Automatic}

expandCoefficients[expr_, lv_] :=
    With[{mono = _NonCommutativeMultiply | GeneralizedPower[NonCommutativeMultiply, Alternatives @@ lv["Generators"], _] | Alternatives @@ lv["Generators"]},
        Total @ KeyValueMap[Expand[Total[#2]] #1 &,
            GroupBy[
                Replace[Replace[expr, {s_Plus :> List @@ s, s_ :> {s}}],
                    {m : mono :> {m, 1}, Times[c__, m : mono] :> {m, Times[c]}, c_ :> {1, c}}, {1}],
                First -> Last
            ]
        ]
    ]

(* NonCommutativeExpand refuses a power of a sum above "ExpandMaxExponent"; such a power is
   built one factor at a time, normal-ordering after each product.  Multiplying by the short
   base keeps every step cheap, where squaring would multiply two long polynomials. *)
stepPower[w_, k_, alg_] := Fold[NonCommutativeExpand[#1 ** w, alg] &, w, Range[k - 1]]

expandLargePowers[expr_, lv_] :=
    With[{cap = Lookup[Last @ First @ SystemOptions["NonCommutativeAlgebraOptions" -> "ExpandMaxExponent"], "ExpandMaxExponent"]},
        expr /. GeneralizedPower[NonCommutativeMultiply, w : Except[Alternatives @@ lv["Generators"]], k_Integer /; k > cap] :>
            stepPower[NonCommutativeExpand[expandLargePowers[w, lv], lv["Algebra"]], k, lv["Algebra"]]
    ]

ladderOrder[lv_, Automatic, _] :=
    expandCoefficients[
        NonCommutativeExpand[
            expandLargePowers[
                # //. GeneralizedPower[NonCommutativeMultiply, w_NonCommutativeMultiply, k_Integer ? Positive] :>
                    NonCommutativeMultiply @@ Catenate[ConstantArray[List @@ w, k]],
                lv
            ],
            lv["Algebra"]
        ],
        lv
    ] &

ladderOrder[lv_, "Blasiak", f_] := MultiModeBlasiakOrder[#, lv, f] &

BosonicNormalOrder[expr_, vars_, OptionsPattern[]] :=
    With[{lv = ResolveLadderVariables[BosonicNormalOrder, vars], method = OptionValue[Method]},
        Which[
            lv === $Failed, $Failed,
            ! MatchQ[method, Automatic | "Blasiak"], Message[BosonicNormalOrder::unknownMethod, method]; $Failed,
            True, ladderOrder[lv, method, BosonicNormalOrder][expr /. GeneralizedPower[NonCommutativeMultiply, _, 0] -> 1]
        ]
    ]


(* a -> a\[Dagger], a\[Dagger] -> -a is an automorphism ([a\[Dagger], -a] = 1) carrying a normal-ordered
   monomial to an anti-ordered one, so conjugating by it turns any normal-ordering
   method into an anti-normal one.  "Inverse" maps the result back. *)
ladderSwap[expr_, lv_Association, direction_String : "Forward"] :=
    LiftNCScalars[
        expr /. If[ direction === "Inverse",
            Join[Thread[lv["Creators"] -> lv["Annihilators"]], Thread[lv["Annihilators"] -> -lv["Creators"]]],
            Join[Thread[lv["Creators"] -> -lv["Annihilators"]], Thread[lv["Annihilators"] -> lv["Creators"]]]
        ],
        lv["Generators"]
    ]


BosonicAntinormalOrder::usage =
"\!\(\*RowBox[{\"BosonicAntinormalOrder\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) brings expr into anti-normal order in the ladder operators vars.";

BosonicAntinormalOrder::unknownMethod = "Unknown Method: `1`."

Options[BosonicAntinormalOrder] = Options[BosonicNormalOrder]

BosonicAntinormalOrder[expr_, vars_, OptionsPattern[]] :=
    With[{lv = ResolveLadderVariables[BosonicAntinormalOrder, vars], method = OptionValue[Method]},
        Which[
            lv === $Failed, $Failed,
            ! MatchQ[method, Automatic | "Blasiak"], Message[BosonicAntinormalOrder::unknownMethod, method]; $Failed,
            True, expandCoefficients[ladderSwap[ladderOrder[lv, method, BosonicAntinormalOrder][ladderSwap[expr /. GeneralizedPower[NonCommutativeMultiply, _, 0] -> 1, lv]], lv, "Inverse"], lv]
        ]
    ]


BosonicBCHTerms::usage =
"\!\(\*RowBox[{\"BosonicBCHTerms\", \"[\", RowBox[{StyleBox[\"ops\", \"TI\"], \",\", StyleBox[\"n\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) gives the nth-order term of log(\!\(\*SuperscriptBox[\(e\), \(op1\)]\) \!\(\*SuperscriptBox[\(e\), \(op2\)]\)\[Ellipsis]) in normal order.";

BosonicBCHTerms[ops_List, n_Integer, vars_] :=
    Replace[ResolveLadderVariables[BosonicBCHTerms, vars],
        lv_Association :> NonCommutativeExpand[ResourceFunction["BakerCampbellHausdorffTerms"][ops, n], lv["Algebra"]]
    ]


BosonicZassenhausTerms::usage =
"\!\(\*RowBox[{\"BosonicZassenhausTerms\", \"[\", RowBox[{StyleBox[\"ops\", \"TI\"], \",\", StyleBox[\"n\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) gives the nth term of the Zassenhaus formula in normal order.";

BosonicZassenhausTerms[ops_List, n_Integer, vars_] :=
    Replace[ResolveLadderVariables[BosonicZassenhausTerms, vars],
        lv_Association :> NonCommutativeExpand[ResourceFunction["ZassenhausTerms"][ops, n], lv["Algebra"]]
    ]


BosonicVEV::usage =
"\!\(\*RowBox[{\"BosonicVEV\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) gives the vacuum expectation value \[LeftAngleBracket]0\[VerticalSeparator]expr\[VerticalSeparator]0\[RightAngleBracket].";

Options[BosonicVEV] = {Assumptions :> $Assumptions};

vevPolynomialQ[expr_, vars_] :=
    With[{syms = Table[Unique["vev"], Length[vars]]},
        PolynomialQ[dequantize[expr, Thread[vars -> syms]], syms]
    ]

BosonicVEV[exprs_List, vars_, opts : OptionsPattern[]] := BosonicVEV[#, vars, opts] & /@ exprs

BosonicVEV[expr_, vars_, opts : OptionsPattern[]] :=
    With[{lv = ResolveLadderVariables[BosonicVEV, vars]},
        With[{r = If[AssociationQ[lv], BosonicMatrixElement[ConstantArray[0, {2, Length[lv["Annihilators"]]}], expr, vars, opts], $Failed]},
            r /; Head[r] =!= BosonicMatrixElement
        ]
    ]


BosonicMatrixElement::usage =
"\!\(\*RowBox[{\"BosonicMatrixElement\", \"[\", RowBox[{RowBox[{\"{\", RowBox[{StyleBox[\"m\", \"TI\"], \",\", StyleBox[\"n\", \"TI\"]}], \"}\"}], \",\", StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) gives \[LeftAngleBracket]m\[VerticalSeparator]expr\[VerticalSeparator]n\[RightAngleBracket] in the ladder operators vars.\n\!\(\*RowBox[{\"BosonicMatrixElement\", \"[\", RowBox[{RowBox[{\"{\", RowBox[{RowBox[{\"{\", RowBox[{SubscriptBox[StyleBox[\"m\", \"TI\"], \"1\"], \",\", \"\[Ellipsis]\"}], \"}\"}], \",\", RowBox[{\"{\", RowBox[{SubscriptBox[StyleBox[\"n\", \"TI\"], \"1\"], \",\", \"\[Ellipsis]\"}], \"}\"}]}], \"}\"}], \",\", StyleBox[\"poly\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) gives the element of poly between multimode Fock states.\n\!\(\*RowBox[{\"BosonicMatrixElement\", \"[\", RowBox[{RowBox[{\"{\", RowBox[{StyleBox[\"\[Alpha]\", \"TI\"], \",\", StyleBox[\"\[Beta]\", \"TI\"]}], \"}\"}], \",\", StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"], \",\", \"\\\"Basis\\\"->\\\"Coherent\\\"\"}], \"]\"}]\) gives \[LeftAngleBracket]\[Alpha]\[VerticalSeparator]expr\[VerticalSeparator]\[Beta]\[RightAngleBracket] between coherent states.\n\!\(\*RowBox[{\"BosonicMatrixElement\", \"[\", RowBox[{RowBox[{\"{\", RowBox[{StyleBox[\"x\", \"TI\"], \",\", StyleBox[\"y\", \"TI\"]}], \"}\"}], \",\", StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"], \",\", \"\\\"Basis\\\"->\\\"Position\\\"\"}], \"]\"}]\) gives the position kernel \[LeftAngleBracket]x\[VerticalSeparator]expr\[VerticalSeparator]y\[RightAngleBracket].";

Options[BosonicMatrixElement] = {"Basis" -> "Fock", Assumptions :> $Assumptions}

BosonicMatrixElement::matrix = "`1` holds a matrix operator; give it in the ladder operators, e.g. DisplacementOperator[\[Alpha], \[Infinity], vars].";

BosonicMatrixElement::pos = "The position kernel of `1` has no closed form here.";

SetAttributes[BosonicMatrixElement, HoldRest]


fockLadderElement[m_, n_, p_, q_] :=
    KroneckerDelta[m - p, n - q] Sqrt[FactorialPower[m, p]] Sqrt[FactorialPower[n, q]]

coherentOverlap[\[Alpha]_, \[Beta]_] :=
    Exp[Conjugate[\[Alpha]] \[Beta] - (Conjugate[\[Alpha]] \[Alpha] + Conjugate[\[Beta]] \[Beta])/2]

ladderSum[element_, {ms_, ns_}, expr_, lv_Association] :=
    Module[{x, y, k = Length[lv["Annihilators"]], vars, p, r, e},
        vars = Join[Array[x, k], Array[y, k]];
        p = Expand[dequantize[BosonicNormalOrder[expr, {lv["Creators"], lv["Annihilators"]}] /. $nonuls, Thread[lv["Generators"] -> vars]]];
        If[ p === 0, 0,
            r = CoefficientRules[p, vars];
            e = Transpose[Keys[r]];
            Values[r] . Times @@ Table[MapThread[element[ms[[i]], ns[[i]], ##] &, {e[[i]], e[[k + i]]}], {i, k}]
        ]
    ]

coherentBasisQ[opts___] :=
    OptionValue[BosonicMatrixElement, {opts}, "Basis"] === "Coherent"

BosonicMatrixElement[{{m_}, {n_}}, rest__] := BosonicMatrixElement[{m, n}, rest]

BosonicMatrixElement[{m_, n_}, c_ ? NumericQ, opts : OptionsPattern[]] /;
        Length[Flatten[{m}]] === Length[Flatten[{n}]] :=
    c Times @@ MapThread[
        If[coherentBasisQ[opts], coherentOverlap[##], KroneckerDelta[##]] &,
        {Flatten[{m}], Flatten[{n}]}
    ]

BosonicMatrixElement[{_, _}, Except[_ ? NumericQ], OptionsPattern[]] :=
    (Message[BosonicMatrixElement::argrx, BosonicMatrixElement, 2, 3]; $Failed)

(* a position eigenstate is the vacuum under a Gaussian creator wing (Hermite generating function),
   |y> = Pi^(-1/4) e^(-y^2/2) e^(Sqrt[2] y ad - ad^2/2) |0>, so <x|e|y> is one vacuum element in every mode *)
BosonicMatrixElement[{x_, y_}, e_, vars : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] /;
        OptionValue[BosonicMatrixElement, {opts}, "Basis"] === "Position" :=
    With[{lv = ResolveLadderVariables[BosonicMatrixElement, vars], xs = Flatten[{x}], ys = Flatten[{y}]},
        If[ ! AssociationQ[lv] || ! (Length[xs] === Length[ys] === Length[lv["Annihilators"]]),
            $Failed,
            With[{r = BosonicMatrixElement[ConstantArray[0, {2, Length[xs]}],
                    NonCommutativeMultiply @@ Join[
                        MapThread[Exp[Sqrt[2] #1 #2 - GeneralizedPower[NonCommutativeMultiply, #2, 2]/2] &, {xs, lv["Annihilators"]}],
                        {e},
                        MapThread[Exp[Sqrt[2] #1 #2 - GeneralizedPower[NonCommutativeMultiply, #2, 2]/2] &, {ys, lv["Creators"]}]],
                    vars, Assumptions -> OptionValue[BosonicMatrixElement, {opts}, Assumptions]]},
                If[ FreeQ[r, BosonicMatrixElement],
                    Pi^(-Length[xs]/2) Exp[-(xs . xs + ys . ys)/2] r,
                    Message[BosonicMatrixElement::pos, HoldForm[e]]; $Failed
                ]
            ]
        ]
    ]

BosonicMatrixElement[{m_, n_}, e_, vars : Except[_Rule | _RuleDelayed], opts : OptionsPattern[]] :=
    Module[{expr = e /. GeneralizedPower[NonCommutativeMultiply, _, 0] -> 1, lv = ResolveLadderVariables[BosonicMatrixElement, vars], ms = Flatten[{m}], ns = Flatten[{n}], pair, j, d, r},
        pair = If[AssociationQ[lv], {First[lv["Creators"]], First[lv["Annihilators"]]}];
        r = Which[
            lv === $Failed, $Failed,
            ! FreeQ[expr, _QuantumOperator | _QuantumState], Message[BosonicMatrixElement::matrix, HoldForm[e]]; $Failed,
            Length[ms] === Length[ns] === Length[lv["Annihilators"]] && vevPolynomialQ[expr, lv["Generators"]] && NonCommutativePolynomialQ[expr, lv["Algebra"]],
                If[ coherentBasisQ[opts],
                    Times @@ MapThread[coherentOverlap, {ms, ns}] ladderSum[ZeroLimitPower[Conjugate[#1], #3] ZeroLimitPower[#2, #4] &, {ms, ns}, expr, lv],
                    ladderSum[fockLadderElement, {ms, ns}, expr, lv]
                ],
            Length[ms] === Length[ns] === Length[lv["Annihilators"]] && Length[ms] > 1 && ! coherentBasisQ[opts] && FreeQ[expr, _NormalOrdered | _AntinormalOrdered] &&
                    FreeQ[d = dequantize[expr /. Exp[s_] :> Exp[Replace[numberExponent[s, lv], $Failed -> s]], Thread[MapThread[NonCommutativeMultiply, {lv["Creators"], lv["Annihilators"]}] -> Array[j, Length[ns]]]],
                        Alternatives @@ lv["Generators"] | _NormalOrdered | _AntinormalOrdered],
                (d /. Thread[Array[j, Length[ns]] -> ns]) Times @@ MapThread[KroneckerDelta, {ms, ns}],
            If[ Length[lv["Annihilators"]] === 1, ListQ[m] || ListQ[n],
                Length[ms] =!= Length[lv["Annihilators"]]], $Failed,
            True,
                With[{el = If[Length[lv["Annihilators"]] === 1,
                        Replace[normalProductElement[#, pair, m, n, j, coherentBasisQ[opts]], $Failed :> symbolElement[#, lv, ms, ns, coherentBasisQ[opts]]] &,
                        symbolElement[#, lv, ms, ns, coherentBasisQ[opts]] &]},
                    Replace[sumProductElement[el, expr, lv["Generators"]],
                        $Failed :>
                            sumProductElement[el, BosonicExpOrder[expr, {lv["Creators"], lv["Annihilators"]}, Assumptions -> OptionValue[Assumptions]], lv["Generators"]]]
                ]
        ];
        If[ r =!= $Failed && ! coherentBasisQ[opts] && ! VectorQ[Join[ms, ns], IntegerQ],
            r = With[{asm = OptionValue[Assumptions] && Element[Join[ms, ns], Integers] && And @@ Thread[Join[ms, ns] >= 0]},
                r /. pw_Piecewise :> Refine[pw, asm]]
        ];
        r /; lv === $Failed || r =!= $Failed
    ]


(* Normal ordering changes the function: :Exp[c n]: is (1 + c)^n on the diagonal.  A base
   that vanishes leaves only the vacuum, so 0^n with n >= 0 is KroneckerDelta[n, 0] rather
   than 0^0 once n is set to 0; the factor 1 + b keeps a machine zero inexact. *)
numberDiagonal[expr_, {cr_, an_}, k_] :=
    With[{nn = cr ** an},
        With[{f = Replace[expr, {
                    NormalOrdered[s_. Exp[e_], _] :> Module[{z}, With[{c = Coefficient[Expand[e], nn]},
                            {e0 = Expand[e - c nn], p = CoefficientList[s /. GeneralizedPower[NonCommutativeMultiply, nn, j_] :> z^j /. nn -> z, z]},
                        Exp[e0] p . Table[FactorialPower[k, j] (1 + c)^(k - j), {j, 0, Length[p] - 1}] /; FreeQ[{p, e0}, cr | an | z]]],
                    NormalOrdered[Exp[-nn] Inactive[Sum][t_, {j_, 0, Infinity}], _] :> (j! t /. GeneralizedPower[NonCommutativeMultiply, nn, j] -> 1 /. j -> k),
                    e_ :> (e /. nn -> k /. GeneralizedPower[NonCommutativeMultiply, x_, p_] /; FreeQ[x, cr | an] :> x^p)
                }] /. {
                    Power[b_ /; TrueQ[b == 0], p_ /; TrueQ[Simplify[p >= 0, k >= 0]]] :> (1 + b) KroneckerDelta[p, 0],
                    Power[b_ /; TrueQ[b == 0], p_ /; ! FreeQ[p, k]] :> Piecewise[{{1 + b, p == 0}}, b^p]
                }},
            If[FreeQ[f, cr | an | NormalOrdered], f, $Failed]
        ]
    ]

(* A wing is a function of one operator alone, x^p Exp[P], so its element is a Taylor
   coefficient: a displacement's linear wing and a squeeze's quadratic one share a formula,
   and the latter's parity rule is the vanishing of the odd coefficients. *)
wing[m_, k_, g_, x_] := SeriesCoefficient[g, {x, 0, m - k}] Sqrt[m!/k!]

wingPolynomial[s_, pair_, side_, x_] :=
    Module[{o},
        With[{p = dequantize[s, Thread[pair -> If[side === "Up", {x, o}, {o, x}]]]},
            If[FreeQ[p, o] && PolynomialQ[p, x] && ! FreeQ[p, x], p, $Failed]
        ]
    ]

normalFactor[cr_, {cr_, _}, _, _] := "Creators" -> 1

normalFactor[GeneralizedPower[NonCommutativeMultiply, cr_, p_Integer ? Positive], {cr_, _}, _, _] := "Creators" -> p

normalFactor[an_, {_, an_}, _, _] := "Annihilators" -> 1

normalFactor[GeneralizedPower[NonCommutativeMultiply, an_, q_Integer ? Positive], {_, an_}, _, _] := "Annihilators" -> q

normalFactor[fac_, pair_, k_, x_] :=
    With[{s = Replace[fac, {Exp[e_] :> e, _ :> None}]},
        With[{
            up = If[s === None, $Failed, wingPolynomial[s, pair, "Up", x]],
            dn = If[s === None, $Failed, wingPolynomial[s, pair, "Down", x]]
        },
            Which[
                up =!= $Failed, "Up" -> up,
                dn =!= $Failed, "Down" -> dn,
                True, Replace[numberDiagonal[fac, pair, k], f : Except[$Failed] :> "Diagonal" -> f]
            ]
        ]
    ]

(* Sum_l c1^(d + l) c2^l g(b - k l) / ((d + l)! l! (b - k l)!), the middle j = b - k l: a geometric middle g(0) q^j makes it
   Laguerre for k = 1 and the series kF1((i - b)/k; d + 1; (-k)^k c1 c2 / q^k), i = 0 .. k - 1, otherwise; a vacuum middle
   g(0) KroneckerDelta[j, 0] keeps the term l = b/k; any other middle is left to Sum *)
wingBranch[c1_, c2_, d_, b_, k_, g_, asm_] :=
    Module[{l, e, t},
        With[{q = Simplify[g[t + 1]/g[t]], g0 = g[0]}, {geo = FreeQ[q, t] && ! PossibleZeroQ[q]},
            Which[
                geo && k == 1, g0 q^b c1^d LaguerreL[b, d, -c1 c2/q]/(b + d)!,
                geo, g0 q^b c1^d/(d! b!) HypergeometricPFQ[Table[(i - b)/k, {i, 0, k - 1}], {d + 1}, (-k)^k c1 c2/q^k] /.
                    HypergeometricPFQ[{s1_, s2_}, {s3_}, z_] :> Hypergeometric2F1[s1, s2, s3, z],
                MatchQ[g[t], s_. (KroneckerDelta[t, 0] | KroneckerDelta[0, t]) /; FreeQ[s, t]],
                    Piecewise[{{g0 c1^(d + b/k) c2^(b/k)/((d + b/k)! (b/k)!), Mod[b, k] == 0}}, 0],
                True, Sum[c1^(e + l) c2^l g[b - k l]/((e + l)! l! (b - k l)!), {l, 0, Floor[b/k]},
                    Assumptions -> asm && Element[e, Integers] && e >= 0] /. e -> d
            ]
        ]
    ]

(* <m| x^p e^(cu x^k) f(N) e^(cd x^k) x^q |n> with a symbolic index: the middle steps by k down from the smaller of
   A = m - p and B = n - q, and only the orientations whose condition can hold are summed *)
monomialWingSum[{m_, n_}, {p_, u_}, {q_, w_}, f_, j_, x_] :=
    With[{a = CoefficientRules[u, {x}], b = CoefficientRules[w, {x}], asm = Element[{m, n}, Integers] && m >= 0 && n >= 0},
        If[ MatchQ[a, {{_} -> _}] && MatchQ[b, {{_} -> _}] && a[[1, 1]] === b[[1, 1]],
            With[{k = a[[1, 1, 1]], cu = a[[1, 2]], cd = b[[1, 2]], A = m - p, B = n - q, g = (f /. j -> #) &},
                {down = TrueQ[Simplify[B >= A, asm]]},
                Simplify[
                    Piecewise[Cases[
                        Transpose[{{{cu, cd, A, B}, {cd, cu, B, A}}, Simplify[{
                            ! down && A >= B >= 0 && Mod[A - B, k] == 0,
                            If[down, B >= A >= 0, B > A >= 0] && Mod[B - A, k] == 0}, asm]}],
                        {{c1_, c2_, x1_, x2_}, c : Except[False]} :> {Sqrt[m!] Sqrt[n!] wingBranch[c1, c2, (x1 - x2)/k, x2, k, g, asm], c}], 0],
                    asm, ExcludedForms -> {_LaguerreL, _Hypergeometric2F1, _HypergeometricPFQ}]
            ],
            $Failed
        ]
    ]

(* scalar Exp[P[ad]] ad^p f[n] a^q Exp[Q[a]], any factor absent: the up side is x^p Exp[P], the down side x^q Exp[Q],
   and the middle sum runs to Min[m, n].  The closed form vanishes for n < q before f[n - q] is evaluated, so
   a^dagger f[N] a keeps the vacuum when f[n - 1] is singular at n = 0; coherent elements sum the middle before the
   amplitudes go in, so a zero amplitude meets no 0^j.  Bare powers beside f[N] shift, a^q f[N] = f[N + q] a^q; otherwise
   factors must arrive in normal order: an antinormal product would be silently reordered, wrong by the commutator. *)
normalProductElement[expr_, pair_, m_, n_, j_, coherent_] :=
    Module[{x, t, scalar, tagged, kinds, u, w, p, q, fu, fd, f, mono, r},
        {scalar, tagged} = Times @@@ Lookup[GroupBy[Replace[expr, {e_Times :> List @@ e, e_ :> {e}}], FreeQ[Alternatives @@ pair]], {True, False}, {}];
        tagged = normalFactor[#, pair, j, x] & /@ Replace[tagged, {e_NonCommutativeMultiply :> List @@ e, e_ :> {e}}] //. {
            {a___, c : ("Annihilators" -> s_), "Diagonal" -> g_, b___} :> {a, "Diagonal" -> (g /. j -> j + s), c, b},
            {a___, "Diagonal" -> g_, c : ("Creators" -> s_), b___} :> {a, c, "Diagonal" -> (g /. j -> j + s), b}};
        If[ MemberQ[tagged, $Failed] || ! OrderedQ[Keys[tagged] /. {"Up" | "Creators" -> 1, "Diagonal" -> 2, "Down" | "Annihilators" -> 3}],
            Return[$Failed, Module]
        ];
        kinds = Merge[tagged, Identity];
        {u, w, p, q} = Total /@ Lookup[kinds, {"Up", "Down", "Creators", "Annihilators"}, {}];
        fu = x^p Exp[u];
        fd = x^q Exp[w];
        f = Times @@ Lookup[kinds, "Diagonal", {}];
        mono = scalar KroneckerDelta[m - p, n - q] Sqrt[FactorialPower[m, p]] Sqrt[FactorialPower[n, q]] (f /. j -> n - q) &;
        r = Which[
            coherent,
                scalar (fu /. x -> Conjugate[m]) (fd /. x -> n) Exp[-(Conjugate[m] m + Conjugate[n] n)/2] *
                    (Sum[f t^j/j!, {j, 0, Infinity}] /. t -> Conjugate[m] n),
            fu === 1 && fd === 1, scalar (f /. j -> n) KroneckerDelta[m, n],
            u === 0 && w === 0,
                If[ IntegerQ[m] && IntegerQ[n],
                    If[m >= p && n >= q, mono[], 0],
                    Piecewise[{{mono[], m >= p && n >= q}}, 0]
                ],
            fd === 1, scalar wing[m, n, fu, x] (f /. j -> n),
            fu === 1, scalar (f /. j -> m) wing[n, m, fd, x],
            IntegerQ[m] && IntegerQ[n],
                scalar Sum[wing[m, j, fu, x] f wing[n, j, fd, x], {j, 0, Min[m, n]}],
            True, Replace[monomialWingSum[{m, n}, {p, u}, {q, w}, f, j, x], s : Except[$Failed] :> scalar s]
        ];
        If[FreeQ[r, SeriesCoefficient], r, $Failed]
    ]

sumProductElement[f_, expr_, gens_] :=
    With[{t = FixedPoint[Expand[# /. p_NonCommutativeMultiply :> Distribute[Expand /@ p]] &, expr] //.
            NonCommutativeMultiply[l___, s_ x_, r___] /; FreeQ[s, Alternatives @@ gens] :> s NonCommutativeMultiply[l, x, r]},
        If[ Head[t] === Plus,
            With[{e = f /@ List @@ t}, If[MemberQ[e, $Failed], $Failed, Total[e]]],
            f[t]
        ]
    ]


(* coefficient of v^o for a symbolic order o: a Piecewise is read case by case, v^q h(v) gives the coefficient of v^(o - q) in h *)
symbolicCoefficient[f_, {v_, o_}] :=
    With[{p = If[FreeQ[f, Piecewise], f, PiecewiseExpand[f]] /. Power[E, e_] :> Power[E, Collect[e, v]]},
        Which[
            ! FreeQ[p, SeriesCoefficient | DifferenceRoot], p,
            Head[p] === Piecewise, Piecewise[MapAt[symbolicCoefficient[#, {v, o}] &, First[p], {All, 1}], symbolicCoefficient[Last[p], {v, o}]],
            IntegerQ[o], SeriesCoefficient[p, {v, 0, o}],
            True, With[{h = Together[PowerExpand[p / v^o, v]]},
                If[FreeQ[h, v^_?(! IntegerQ[#] &)] && ! PossibleZeroQ[Denominator[h] /. v -> 0], h /. v -> 0,
                    With[{e = Total[Cases[Replace[h, {t_Times :> List @@ t, t_ :> {t}}], v^q_. :> q]]}, SeriesCoefficient[h / v^e, {v, 0, -e}]]]]
        ]
    ]

symbolElement[expr_, lv_, ms_, ns_, coherent_] :=
    Module[{x, y, k, val, xs, ys, ks, toXY, factors, num, middles},
        {xs, ys, ks} = Array[#, Length[ms]] & /@ {x, y, k};
        toXY = dequantize[#, Join[Thread[MapThread[NonCommutativeMultiply, {lv["Creators"], lv["Annihilators"]}] -> ks],
            Thread[lv["Creators"] -> xs], Thread[lv["Annihilators"] -> ys]]] &;
        factors = Replace[FixedPoint[Flatten[Replace[#, p : _Times | _NonCommutativeMultiply :> List @@ p, {1}]] &, {expr}], {
            NormalOrdered[f_, ___] :> {2, toXY[f] /. Thread[ks -> xs ys]},
            f_ :> With[{c = toXY[f]}, {Replace[Union[Cases[c, (h : x | k | y)[_] :> h, {0, Infinity}]], {{} -> 0, {x} -> 1, {k} -> 2, {y} -> 3,
                {x, y} /; FreeQ[f, _NormalOrdered | _AntinormalOrdered] && DisjointQ @@ (Cases[c, #[i_] :> i, {0, Infinity}] & /@ {x, y}) -> 2, _ -> 4}], c}]
        }, {1}] //. {
            {a___, c : {3, y[i_]^p_.}, {2, g_}, b___} /; ! FreeQ[g, k] :> {a, {2, g /. k[i] -> k[i] + p}, c, b},
            {a___, {2, g_}, c : {1, x[i_]^p_.}, b___} /; ! FreeQ[g, k] :> {a, c, {2, g /. k[i] -> k[i] + p}, b}};
        num = Times @@ Select[factors[[All, 2]], ! FreeQ[#, k] &];
        middles = Append[Cases[factors, {2, f_} /; FreeQ[f, k] :> f], num];
        If[ MemberQ[factors[[All, 1]], 4] || ! OrderedQ[DeleteCases[factors[[All, 1]], 0]] ||
                ! DuplicateFreeQ[Catenate[Union[Cases[#, (x | y | k)[i_] :> i, {0, Infinity}]] & /@ middles]] ||
                ! coherent && ! MatrixQ[{ms, ns}, IntegerQ] && TrueQ[(Denominator[Together[num]] /. Thread[ks -> 0]) == 0],
            $Failed,
            With[{finite = ! coherent && MatrixQ[{ms, ns}, IntegerQ]},
                {f = If[finite, val @@ ks, num], top = If[finite, MapThread[Min, {ms, ns}], Infinity]},
                {s = Times @@ Select[factors[[All, 2]], FreeQ[#, k] &] Exp[-xs . ys] *
                    If[num === 1, Exp[xs . ys], Sum[f Times @@ ((xs ys)^ks / ks!), Evaluate[Sequence @@ Thread[{ks, 0, top}]]]]},
                Which[
                    coherent, Times @@ MapThread[coherentOverlap, {ms, ns}] (s /. Join[Thread[xs -> Conjugate[ms]], Thread[ys -> ns]]),
                    finite, (D[Exp[xs . ys] s, Sequence @@ Thread[{Join[xs, ys], Join[ms, ns]}]] /. Thread[Join[xs, ys] -> 0] /.
                        val[kk__] :> (num /. Thread[ks -> {kk}])) / Sqrt[Times @@ (ms! ns!)],
                    ! FreeQ[s, Sum], $Failed,
                    True, With[{p = Reverse[Transpose[{Join[xs, ys], Join[ms, ns]}]]},
                        {c = Fold[symbolicCoefficient, Exp[xs . ys] s, Join[Select[p, IntegerQ[Last[#]] &], Select[p, ! IntegerQ[Last[#]] &]]]},
                        If[FreeQ[c, SeriesCoefficient | DifferenceRoot | Indeterminate | _DirectedInfinity], Times @@ Sqrt[Join[ms, ns]!] c, $Failed]
                    ]
                ]
            ]
        ]
    ]


SOrderedSymbol::usage =
"\!\(\*RowBox[{\"SOrderedSymbol\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"], \",\", StyleBox[\"\[Alpha]\", \"TI\"], \",\", StyleBox[\"s\", \"TI\"]}], \"]\"}]\) gives the s-ordered symbol of expr in the ladder operators vars as a function of \[Alpha], normal for s = 1, Weyl for s = 0 and anti-normal for s = -1.\n\!\(\*RowBox[{\"SOrderedSymbol\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"], \",\", RowBox[{\"{\", RowBox[{SubscriptBox[StyleBox[\"\[Alpha]\", \"TI\"], \"1\"], \",\", \"\[Ellipsis]\"}], \"}\"}], \",\", StyleBox[\"s\", \"TI\"]}], \"]\"}]\) gives the multimode symbol, one phase-space variable per mode.";

SOrderedSymbol::modes = "`1` gives `2` phase-space variables for `3` modes.";

SOrderedSymbol::sing = "The `1`-ordered symbol of `2` is not a function.";

SOrderedSymbol::nosym = "The normal symbol of `1` is not a polynomial times the exponential of a quadratic form; its s-ordered symbol is not computed.";

Options[SOrderedSymbol] = {Assumptions :> $Assumptions, GenerateConditions -> Automatic};

orderedSymbolTerm[t_, z_, lam_, assum_, gc_] :=
    Module[{p, q, m, g, l, ev, ok, zero = Thread[z -> 0]},
        {p, q} = Replace[t, {c_. Power[E, e_] :> {c, Expand[e]}, c_ :> {c, 0}}];
        m = D[q, {z, 2}];
        g = IdentityMatrix[Length[z]] - lam . m;
        Which[
            ! PolynomialQ[p, z] || ! PolynomialQ[q, z] || ! FreeQ[m, Alternatives @@ z], $Failed,
            ok = Simplify[NotElement[#, Reals] || # > 0, assum] & /@ (ev = Eigenvalues[g]);
                AnyTrue[ev, PossibleZeroQ] || AnyTrue[ok, ! TrueQ[#] && (# === False || TimeConstrained[Reduce[assum && #], 5] === False) &], Missing["Singular"],
            True,
                With[{ls = Array[l, Length[z]], r = Inverse[g]},
                    ConditionalExpression[
                        Total[#2 D[Exp[(z . m / 2 + ls) . r . z + ls . r . lam . ls / 2], Sequence @@ Transpose[{ls, #1}]] & @@@ CoefficientRules[p, z]] *
                            Exp[q /. zero] / Times @@ Sqrt[ev] /. Thread[ls -> (D[q, {z}] /. zero)],
                        ! gc || TimeConstrained[Reduce[assum && ! And @@ ok], 5] === False || And @@ ok
                    ]
                ]
        ]
    ]

SOrderedSymbol[expr_, vars_, al_, s_, opts : OptionsPattern[]] :=
    Module[{lv = ResolveLadderVariables[SOrderedSymbol, vars], als = Flatten[{al}], x, y, xs, ys, f, r},
        {xs, ys} = Array[#, Length[als]] & /@ {x, y};
        r = Which[
            lv === $Failed, $Failed,
            Length[als] =!= Length[lv["Annihilators"]],
                Message[SOrderedSymbol::modes, al, Length[als], Length[lv["Annihilators"]]]; $Failed,
            MatchQ[f = BosonicMatrixElement[{Conjugate[xs], ys}, expr, vars, "Basis" -> "Coherent", Assumptions -> OptionValue[Assumptions]], _BosonicMatrixElement] ||
                MemberQ[f = orderedSymbolTerm[#, Join[xs, ys], (s - 1)/2 KroneckerProduct[{{0, 1}, {1, 0}}, IdentityMatrix[Length[als]]], OptionValue[Assumptions], OptionValue[GenerateConditions] =!= False] & /@
                    Replace[Expand[f / Times @@ MapThread[coherentOverlap, {Conjugate[xs], ys}] /. Power[E, e_] :> Power[E, Expand[e]]], {p_Plus :> List @@ p, p_ :> {p}}], $Failed],
                Message[SOrderedSymbol::nosym, expr]; $Failed,
            MemberQ[f, _Missing], Message[SOrderedSymbol::sing, s, expr]; $Failed,
            True, With[{g = Total[f], sub = Join[Thread[xs -> Conjugate[als]], Thread[ys -> als]]},
                If[PolynomialQ[g, Join[xs, ys]], Collect[g, Join[xs, ys], Together] /. sub, Simplify[g /. sub, Assumptions -> OptionValue[Assumptions]]]]
        ];
        r /; lv === $Failed || r =!= $Failed
    ]
