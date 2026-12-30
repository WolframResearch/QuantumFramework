Package["Wolfram`QuantumFramework`"]

PackageImport["Wolfram`Arrays`"]

PackageScope["skewElementsQ"]
PackageScope["provenZeroQ"]
PackageScope["zeroInDigitsQ"]
PackageScope["knownAboutSymbols"]
PackageScope["sampleMatrix"]
PackageScope["zeroAtSampleQ"]



(* Elements count as orthonormal only when they are found to be. Any others are used with their inner products, which is
   right for every basis, so that a doubt costs a longer expression and never a wrong one. A machine-precision matrix is
   orthonormal to 10 decimals, one of a set precision to all but two of its digits. An exact one is read with 60 digits.
   given holds what is known about the symbols. *)
skewElementsQ[m_ ? (MatrixQ[#, NumericQ] &), given_ : True] := SquareMatrixQ[m] && Switch[Precision[m],
    Infinity, exactSkewElementsQ[m],
    MachinePrecision, approximatelySkewQ[N[m]],
    _, ! zeroInDigitsQ[overlapDefect[m]]
]

skewElementsQ[m_, given_ : True] := SquareMatrixQ[m] && ! provenZeroQ[m, overlapDefect, given]

(* whether the entries of a matrix are 0 but for the last two of the digits that they have *)
zeroInDigitsQ[m_] := AllTrue[Flatten[m], Abs[#] <= 10 ^ (2 - Accuracy[#]) &]

exactSkewElementsQ[m_] := exactSkewElementsQ[m] = machineRangeQ[ReIm[m]] && approximatelySkewQ[N[m]] || ! TrueQ[orthonormalDigitsQ[SetPrecision[m, 60]]]

approximatelySkewQ[m_] := Max[Abs[overlapDefect[m]]] >= 10 ^ -10

overlapDefect[m_] := ConjugateTranspose[m] . m - IdentityMatrix[Length[m]]

(* Whether the overlaps are 0 and 1 in every digit they have, at least 30. A small overlap has digits of its own and is not 0. *)
orthonormalDigitsQ[m_] := With[{defect = overlapDefect[m]}, MatrixQ[defect, NumericQ] && Accuracy[defect] > 30 && AllTrue[Flatten[defect], # == 0 &]]

(* Whether f[m] is proven to be 0 for all values that the variables of m can have under the assumptions given. A variable is
   complex unless they make it real. An identity that holds for a part of the values only is not one: Sqrt[p] and
   Sqrt[1 - p] are the entries of a unit vector for 0 < p < 1 alone. A sample refutes most of the others at once. *)
provenZeroQ[m_, f_, given_] := onceInPrecision[m, With[{variables = elementVariables[m]}, {
    symbols = Unique[ConstantArray[\[FormalV], Length[variables]], {Temporary}],
    realQ = TrueQ[Simplify[Element[#, Reals], given]] & /@ variables
},
    With[{rules = Thread[variables -> symbols]},
        zeroAtSampleQ[f[sampleMatrix[m /. rules, symbols, realQ]]] &&
            TimeConstrained[simplifiesToZeroQ[m /. rules, f, {given /. rules, Element[Pick[symbols, realQ], Reals]}], 3, False]
    ]
]]

(* What is known about the symbols of a basis: $Assumptions, and that a parameter with real bounds is real. *)
knownAboutSymbols[qb_] := $Assumptions && And @@ Cases[qb["ParameterSpec"],
    {x_, bounds__} /; AllTrue[{bounds}, Im[N[#]] == 0 &] :> Element[x, Reals]
]

simplifiesToZeroQ[x_ /; Precision[x] === Infinity, f_, assumptions_] := AllTrue[Flatten[Simplify[expandConjugates[f[x]], And @@ assumptions]], # === 0 &]

(* Approximate coefficients are read as positive variables, whose values are put into the simplified result, and as short
   fractions, which keep a relation between them. The result is 0 when it is a number that is 0 to 10 decimals, or to all but two
   of the digits that the coefficients have if these are not machine numbers. A small coefficient of a variable counts, as
   the variable can be large. *)
simplifiesToZeroQ[x_, f_, assumptions_] := With[{values = DeleteDuplicates[Cases[Abs[ReIm[Cases[x, _ ? InexactNumberQ, {0, Infinity}]]], _ ? Positive, {2}]]},
    With[{coefficients = Table[Unique["\[FormalC]"], Length[values]], error = If[Precision[x] === MachinePrecision, 10 ^ -10, 10 ^ (2 - Precision[x])]},
        AnyTrue[
            {
                Simplify[expandConjugates @ f[replaceCoefficients[x, Sign[#] FirstCase[Thread[{values, coefficients}], {Abs[#], c_} :> c, 0] &]], And @@ Join[assumptions, Thread[coefficients > 0]]] /. Thread[coefficients -> values],
                Simplify[expandConjugates @ f[replaceCoefficients[x, Rationalize[SetPrecision[#, Max[16, Precision[#]]], 0] &]], And @@ assumptions]
            },
            AllTrue[Flatten[#], NumericQ[#] && Abs[#] <= error &] &
        ]
    ]
]

(* the conjugate of a sum or a product, term by term, where Simplify can leave it *)
expandConjugates[x_] := x //. Conjugate[y : _Plus | _Times] :> Conjugate /@ y

(* x with g applied to the real and to the imaginary part of each approximate coefficient *)
replaceCoefficients[x_, g_] := x /. y_ ? InexactNumberQ :> {1, I} . (If[# == 0, 0, g[#]] & /@ ReIm[y])

(* m at a sample of its variables, complex for those that are not real *)
sampleMatrix[m_] := With[{variables = elementVariables[m]}, sampleMatrix[m, variables, True & /@ variables]]
sampleMatrix[m_, variables_, realQ_] := With[{values = N[Mod[GoldenRatio Range[Length[variables]], 1] + 1 / 5, 60]},
    N[m /. y_ ? InexactNumberQ :> SetPrecision[y, 30] /. Thread[variables -> MapThread[If[#2, #1, #1 (1 + I / 3)] &, {values, realQ}]], 30]
]

zeroAtSampleQ[x_] := ! MatrixQ[x, NumericQ] || Max[Abs[x]] < 10 ^ -6

(* The parts without a numeric value that a built-in numeric function or an array is applied to: x, z[1], g[t],
   Subscript[z, 1]. The variables of a Root object are the symbols in its polynomial. *)
elementVariables[x_ ? NumericQ] := {}
elementVariables[x_List] := Union @@ elementVariables /@ x
elementVariables[(f_Symbol ? numericFunctionQ)[args___]] /; Context[f] === "System`" := Union @@ elementVariables /@ {args}
elementVariables[Root[f_Function, __]] := DeleteDuplicates @ Cases[f, s_Symbol /; ! NumericQ[s] && Context[s] =!= "System`", {-1}]
elementVariables[x_] := {x}
