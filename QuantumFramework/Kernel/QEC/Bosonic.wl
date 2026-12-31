(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageImport["Wolfram`QuantumFramework`"]
PackageImport["Wolfram`QuantumFramework`SecondQuantization`"]

PackageExport[QECBosonicCode]

PackageScope[bosonicElement]
PackageScope[bosonicNorm]
PackageScope[bosonicErrorSet]
PackageScope[bosonicBlocks]
PackageScope[ncDagger]


QECBosonicCode::usage = "QECBosonicCode[{w0, w1}] represents a single-mode bosonic code with the given logical codewords, each an association <|n -> amplitude|> in the Fock basis, a list of {coefficient, amplitude} pairs in the coherent basis, or a pure single-mode QuantumState.\nQECBosonicCode[\"Binomial\"[N, S]] builds the binomial code of Michael et al. with parameters N and S.\nQECBosonicCode[\"Cat\"[legs, alpha]] builds the rotation-symmetric cat code of amplitude alpha on an even number of coherent-state legs; 2d legs correct up to d-1 photon losses in the limit of large alpha.\nQECBosonicCode[spec, b] writes the code in the ladder operators b and b\[Dagger].\ncode[prop] gives a property; code[\"Properties\"] lists them.";


annihilator[a_Association] := a["LadderVariables"][[2, 1]]
creator[a_Association] := a["LadderVariables"][[1, 1]]


ncDagger[a_, e : _Plus | _Times] := ncDagger[a, #] & /@ e
ncDagger[a_, w_NonCommutativeMultiply] := Reverse[ncDagger[a, #] & /@ w]
ncDagger[a_, GeneralizedPower[f_, x_, n_]] := GeneralizedPower[f, ncDagger[a, x], n]
ncDagger[a_, x_] := Replace[x, {annihilator[a] -> creator[a], creator[a] -> annihilator[a], _ :> Conjugate[x]}]

ncTimes[1, y_] := y
ncTimes[x_, 1] := x
ncTimes[x_, y_] := x ** y


QECBosonicCode::words = "Codewords must be two associations <|n -> amplitude|> in the Fock basis, or two lists of {coefficient, amplitude} pairs in the coherent basis.";
QECBosonicCode::name = "`1` is not a code that is built by its name. The names are \"Binomial\"[N, S], with two integers that are not negative, and \"Cat\"[legs, alpha]. Any other code of one mode is given by its two codewords.";
QECBosonicCode::legs = "A cat code needs an even number of at least 2 legs; `1` was given.";
QECBosonicCode::vars = "`1` does not name the ladder operators of a single mode.";
QECBosonicCode::states = "QuantumState codewords must be pure states of a single mode.";
QECBosonicCode::channel = "`1` is not an error channel: use \"Loss\"[L], \"Gain\"[G], \"Dephasing\"[D], \"Displacement\"[L], a list of these, a list of channel names at a common order such as {\"Loss\", \"Dephasing\"}[K], or a list of ladder-operator errors.";

Options[QECBosonicCode] = {Assumptions -> True};

(* every property of an oscillator code is calculated with ladder operators *)
QECBosonicCode[_Association] /; ! Wolfram`QuantumFramework`SecondQuantization`PackageScope`ladderAlgebraQ[] := qecMessageFailure[QECBosonicCode::version, $VersionNumber]
QECBosonicCode::version = "Codes for an oscillator need the function WeylAlgebra, which comes with Wolfram Language 15; this is version `1`.";

fockWordQ[w_] := AssociationQ[w] && AllTrue[Keys[w], IntegerQ[#] && NonNegative[#] &]
coherentWordQ[w_] := MatchQ[w, {{_, _} ..}]

normalizeFock[w_Association] := w/Sqrt[Total[Abs[Values[w]]^2]]

fockWord[qs_QuantumState] := With[{amplitudes = Normal[qs["Computational"]["StateVector"]]},
    DeleteCases[AssociationThread[Range[0, Length[amplitudes] - 1], amplitudes], _ ? PossibleZeroQ]]

QECBosonicCode::dependent = "The two codewords are one state up to a factor, or one of them is zero; a code needs two linearly independent codewords.";

(* Number states are independent, and so are coherent states of different amplitudes: the
   codewords are dependent exactly when their lists of coefficients are.  The assumptions can
   make two amplitudes equal, as a and its conjugate for a real a. *)
independentWordsQ[ws_, basis_, assum_] := With[{words = If[basis === "Fock", Identity, GroupBy[#, Last -> First, Total] &] /@ Map[Simplify[#, assum] &, ws, {2}]},
    MatrixRank[Lookup[words, Key[#], 0] & /@ Union @@ Keys /@ words] === 2]

codeObject[ws_, basis_, _, _, assum_] /; ! independentWordsQ[ws, basis, assum] := (Message[QECBosonicCode::dependent]; $Failed)

codeObject[ws_, basis_, params_, vars_, assum_] :=
    With[{lv = Replace[vars, {Automatic :> FieldVariables[], v : _Symbol | {_Symbol} :> FieldVariables[v]}]},
        If[ MatchQ[lv, {{_}, {_}}],
            QECBosonicCode[<|
                "Codewords" -> ws, "Basis" -> basis, "Modes" -> 1, "Parameters" -> params,
                "LadderVariables" -> lv, "Assumptions" -> assum|>],
            Message[QECBosonicCode::vars, vars]; $Failed
        ]
    ]

QECBosonicCode[qs : {_QuantumState, _QuantumState}, rest___] :=
    If[ AllTrue[qs, #["PureStateQ"] && #["Qudits"] == 1 &],
        QECBosonicCode[fockWord /@ qs, rest],
        Message[QECBosonicCode::states]; $Failed
    ]

QECBosonicCode[ws : {_, _}, vars : Except[_Rule | _RuleDelayed] : Automatic, OptionsPattern[]] :=
    Which[
        AllTrue[ws, fockWordQ], codeObject[ws, "Fock", <||>, vars, OptionValue[Assumptions]],
        AllTrue[ws, coherentWordQ], codeObject[ws, "Coherent", <||>, vars, OptionValue[Assumptions]],
        True, Message[QECBosonicCode::words]; $Failed
    ]

QECBosonicCode["Binomial"[nn_Integer ? NonNegative, ss_Integer ? NonNegative],
        vars : Except[_Rule | _RuleDelayed] : Automatic, OptionsPattern[]] :=
    With[{word = normalizeFock[Association[Table[p (ss + 1) -> Sqrt[Binomial[nn + 1, p]], {p, #, nn + 1, 2}]]] &},
        codeObject[{word[0], word[1]}, "Fock", <|"N" -> nn, "S" -> ss|>, vars,
            OptionValue[Assumptions]]
    ]

QECBosonicCode["Cat"[legs_Integer, al_], vars : Except[_Rule | _RuleDelayed] : Automatic, OptionsPattern[]] :=
    If[ ! (EvenQ[legs] && legs >= 2),
        Message[QECBosonicCode::legs, legs]; $Failed,
        codeObject[
            Table[Table[{Exp[-2 Pi I r k/legs], al Exp[2 Pi I k/legs]}, {k, 0, legs - 1}],
                {r, {0, legs/2}}],
            "Coherent", <|"Legs" -> legs, "Alpha" -> al|>, vars, OptionValue[Assumptions]]
    ]

QECBosonicCode[spec : _String | _String[___], ___] := qecMessageFailure[QECBosonicCode::name, spec]


componentElement[a_Association, x_, y_, expr_] :=
    If[ a["Basis"] === "Fock",
        Conjugate[x[[2]]] y[[2]] BosonicMatrixElement[{x[[1]], y[[1]]}, expr, a["LadderVariables"]],
        Conjugate[x[[1]]] y[[1]] BosonicMatrixElement[{x[[2]], y[[2]]}, expr, a["LadderVariables"], "Basis" -> "Coherent"]
    ]

wordComponents[a_Association, w_] := If[a["Basis"] === "Fock", List @@@ Normal[w], w]

rawElement[a_Association, wi_, wj_, expr_] :=
    Total[Outer[componentElement[a, #1, #2, expr] &, wordComponents[a, wi], wordComponents[a, wj], 1], 2]

bosonicNorm[a_Association, i_Integer] := qecMemoKey[bosonicNorm[a, i]] =
    Sqrt[FullSimplify[rawElement[a, a["Codewords"][[i]], a["Codewords"][[i]], 1], a["Assumptions"]]]

(* The normalized element is cached as computed, with no Chop: a small nonzero entry
   is a violation of the exact condition, and only the decision below may judge it. *)
bosonicElement[a_Association, i_Integer, j_Integer, expr_] := qecMemoKey[bosonicElement[a, i, j, expr]] =
    With[{ws = a["Codewords"]},
        FullSimplify[
            rawElement[a, ws[[i]], ws[[j]], expr]/(bosonicNorm[a, i] bosonicNorm[a, j]),
            a["Assumptions"]]
    ]


(* The rounding error a normalized element can carry at decimal amplitudes.  The element and the
   two squared norms are sums whose terms can cancel, so each is known only to a few units
   in the last place of the sum of the sizes of its terms; for a small cat amplitude that
   sum is of order one while the norm itself is tiny. *)
sumRounding[a_Association, wi_, wj_, expr_] := 10.^(2 - Precision[a["Codewords"]] /. MachinePrecision -> $MachinePrecision) Total[
    Outer[Abs[N[componentElement[a, #1, #2, expr]]] &, wordComponents[a, wi], wordComponents[a, wj], 1], 2]

elementRounding[a_Association, i_Integer, j_Integer, expr_] := With[
    {ws = a["Codewords"], value = Abs[N[bosonicElement[a, i, j, expr]]], norms = Abs[N[bosonicNorm[a, #]^2]] & /@ {i, j}},
    sumRounding[a, ws[[i]], ws[[j]], expr] / Sqrt[Times @@ norms] +
        value Total[(sumRounding[a, ws[[#]], ws[[#]], 1] & /@ {i, j}) / norms]
]

(* Whether decimal amplitudes leave the squared norm of codeword i larger than its rounding. *)
normResolvedQ[a_Association, i_Integer] := With[{w = a["Codewords"][[i]]},
    Abs[N[rawElement[a, w, w, 1]]] > 2 sumRounding[a, w, w, 1]]

machineWordsQ[a_Association] := Precision[a["Codewords"]] === MachinePrecision && decimalWordsQ[a]
decimalWordsQ[a_Association] := Precision[a["Codewords"]] =!= Infinity && VectorQ[N[Flatten[wordComponents[a, #] & /@ a["Codewords"]]], NumericQ]

bosonicErrorSet[a_, "Loss"[l_Integer ? NonNegative]] := NestList[ncTimes[#, annihilator[a]] &, 1, l]

bosonicErrorSet[a_, "Gain"[g_Integer ? NonNegative]] := NestList[ncTimes[#, creator[a]] &, 1, g]

bosonicErrorSet[a_, "Dephasing"[dd_Integer ? NonNegative]] :=
    NestList[ncTimes[#, creator[a] ** annihilator[a]] &, 1, dd]

bosonicErrorSet[a_, "Displacement"[l_Integer ? NonNegative]] :=
    Flatten @ Table[
        ncTimes[Nest[ncTimes[#, creator[a]] &, 1, p], Nest[ncTimes[#, annihilator[a]] &, 1, t - p]],
        {t, 0, l}, {p, 0, t}
    ]

bosonicErrorSet[a_, chs : {(_String[_]) ..}] :=
    With[{sets = bosonicErrorSet[a, #] & /@ chs},
        If[MemberQ[sets, $Failed], $Failed, DeleteDuplicates @ Catenate[sets]]]

(* Up to k jumps drawn from all the families, in any order: the errors of order dt^k when the
   channels act together.  Each family's jumps are its order-one errors. *)
bosonicErrorSet[a_, {fs__String}[k_Integer ? NonNegative]] :=
    Replace[bosonicErrorSet[a, #[1] & /@ {fs}], single_List :>
        With[{jumps = DeleteCases[single, 1]},
            independentErrors[a, Catenate @ NestList[Catenate @ Outer[ncTimes, #, jumps, 1] &, {1}, k]]
        ]
    ]

bosonicErrorSet[_, es_List] /; FreeQ[es, _String] := es

bosonicErrorSet[_, ch_] := (Message[QECBosonicCode::channel, ch]; $Failed)


normalPolynomial[a_Association, expr_] :=
    BosonicNormalOrder[expr, a["LadderVariables"]] /. GeneralizedPower[_, x_, n_] :> x^n /. NonCommutativeMultiply -> Times

independentErrors[a_Association, es_List] :=
    With[{rules = Association[CoefficientRules[normalPolynomial[a, #], {creator[a], annihilator[a]}]] & /@ es},
        es[[pivotColumns[Transpose[Lookup[#, Key /@ Union @@ Keys /@ rules, 0] & /@ rules]]]]
    ]

pivotColumns[m_] := First @ FirstPosition[#, Except[0], Nothing, {1}, Heads -> False] & /@ DeleteCases[RowReduce[m], {0 ..}]


(* THE CONDITION FOR CORRECTING A SET OF ERRORS (Knill and Laflamme).  For orthonormal codewords
   every block M = <w_i| E_p^dagger E_q |w_j> has to be a multiple of the identity.  The words here
   have norm one but need not be orthogonal, as two coherent states are not.  In that basis the
   identity on the code space has the elements G = <w_i|w_j>, so the condition is M = c G, and the
   factor c = Tr[G^-1 M]/2 is the one an orthonormal basis of the same space gives. *)
commonFactor[block_, overlaps_] := Tr[Inverse[overlaps] . block] / 2
klDeviation[block_, overlaps_] := block - commonFactor[block, overlaps] overlaps

wordOverlaps[a_Association] := With[{g = Replace[bosonicElement[a, 1, 2, 1], _ ? PossibleZeroQ -> 0]}, {{1, g}, {Conjugate[g], 1}}]

klBlocks[a_Association, es_List] :=
    Table[
        Table[bosonicElement[a, i, j, ncTimes[ncDagger[a, es[[p]]], es[[q]]]], {i, 2}, {j, 2}],
        {p, Length[es]}, {q, Length[es]}]

bosonicBlocks[a_Association, channel_] := Replace[bosonicErrorSet[a, channel], es_List :> klBlocks[a, es]]

bosonicKLMatrix[a_Association, channel_] :=
    With[{g = wordOverlaps[a]}, Map[FullSimplify[commonFactor[#, g], a["Assumptions"]] &, bosonicBlocks[a, channel], {2}]]

bosonicResidual[a_Association, channel_] :=
    Replace[bosonicErrorSet[a, channel], es_List :>
        With[{g = wordOverlaps[a]}, AssociationThread[Tuples[{es, es}],
            Flatten[Map[# - g FullSimplify[commonFactor[#, g], a["Assumptions"]] &, klBlocks[a, es], {2}], 1]]]
    ]

QECBosonicCode::norm = "At this amplitude the norm of a codeword is smaller than the rounding of the decimal numbers it is computed from, so nothing can be decided. Give exact amplitudes.";

bosonicCorrectableQ[a_Association ? decimalWordsQ, _] /; ! AllTrue[{1, 2}, normResolvedQ[a, #] &] := (
    Message[QECBosonicCode::norm];
    Missing["Undecided", <|"Reason" -> "UnresolvedNorm", "Precision" -> Precision[a["Codewords"]]|>]
)

bosonicCorrectableQ[a_Association, channel_] :=
    Replace[bosonicErrorSet[a, channel], es_List :> With[{blocks = klBlocks[a, es], g = wordOverlaps[a]},
        klDecision[a, Flatten @ Map[klDeviation[#, g] &, blocks, {2}],
            If[ machineWordsQ[a] && VectorQ[Flatten[N[blocks]], NumericQ],
                Flatten @ MapThread[deviationRounding[#1, #2, g, elementRounding[a, 1, 2, 1]] &,
                    {blocks, Table[elementRounding[a, i, j, ncTimes[ncDagger[a, p], q]], {p, es}, {q, es}, {i, 2}, {j, 2}]}, 2],
                0]
        ]
    ]]

QECBosonicCode::inexact = "The Knill-Laflamme residual has largest entry `1`, within the rounding `2` that amplitudes of `3` digits leave, so exact correctability cannot be decided from inexact input. Give exact amplitudes.";

(* Exact (or symbolic) residuals are decided exactly: any entry that is not zero
   violates the condition, however small.  Inexact numeric residuals are decided only
   when some entry is clearly nonzero, larger than its own rounding error: for an
   arbitrary-precision entry the error its accuracy carries, for machine numbers the
   rounding of the sums it was computed from (elementRounding).  A residual within that
   rounding error could be zero or not, and is reported as undecided with its size
   and the tolerance, never as True. *)
(* What rounding leaves in the deviation of a block: that of the block itself, and with it and the
   rounding r of the overlap that of the factor and of the overlap beside it. *)
deviationRounding[block_, rounding_, overlaps_, r_] := With[{inverse = Abs[Inverse[overlaps]], side = {{0, r}, {r, 0}}},
    rounding + Tr[inverse . (rounding + side . inverse . Abs[block])] / 2 Abs[overlaps] + Abs[commonFactor[block, overlaps]] side]

klDecision[a_Association, residual_List, _] /;
        Precision[residual] === Infinity || ! VectorQ[N[residual], NumericQ] :=
    AllTrue[residual, PossibleZeroQ[Simplify[#, a["Assumptions"]]] &]

klDecision[a_Association, residual_List, roundings_] := With[
    {tols = MapThread[entryTolerance, {residual, If[ListQ[roundings], roundings, 0 residual]}]},
    {size = Max[Abs[N[residual]]], prec = Precision[a["Codewords"]]},
    If[ Or @@ MapThread[Abs[N[#1]] > #2 &, {residual, tols}],
        False,
        Message[QECBosonicCode::inexact, size, Max[tols], Round[N[prec]]];
        Missing["Undecided", <|"ResidualNorm" -> size, "Tolerance" -> Max[tols], "Precision" -> prec|>]
    ]
]

(* the rounding error an entry can carry: none for an exact one *)
entryTolerance[x_ ? ExactNumberQ, _] := 0
entryTolerance[_ ? (Precision[#] === MachinePrecision &), rounding_] := rounding
entryTolerance[x_, _] := 10.^-Accuracy[x]

QECBosonicCode::ordcap = "The conditions hold through order `1`, the largest order checked.";


scanOrder[a_Association, family_, test_] /; bosonicErrorSet[a, family[0]] === $Failed := $Failed

scanOrder[a_Association, family_, test_] :=
    With[{max = If[a["Basis"] === "Fock",
            bosonicFockSpaceSize[a],
            Ceiling[Length[DeleteDuplicates[Catenate[a["Codewords"]][[All, 2]]]]/2]]},
        Module[{last, k},
            k = LengthWhile[Range[0, max], (last = test[family[#]]) === True &] - 1;
            Which[
                k === max, Message[QECBosonicCode::ordcap, max]; k,
                (* the scan stopped on an order it could not decide, not one that failed *)
                MatchQ[last, Missing["Undecided", _]],
                    Missing["Undecided", Join[<|"CertifiedOrder" -> k, "UndecidedOrder" -> k + 1|>, last[[2]]]],
                True, k
            ]
        ]
    ]

bosonicCorrectionOrder[a_Association, family_] := scanOrder[a, family, bosonicCorrectableQ[a, #] &]

QECBosonicCode::novar = "This code has no amplitude parameter; supply the limit variable as the third argument.";
QECBosonicCode::numvar = "`1` is not a variable; the large-amplitude limit needs a symbolic amplitude such as \[Alpha] or Subscript[\[Alpha], 0].";

QECBosonicCode::samelimit = "At large amplitude the two codewords become the same state, so there is no code in this limit.";

bosonicApproxOrder[a_Association, family_, var_] :=
    With[{ws = If[a["Basis"] === "Coherent", limitWords[a["Codewords"], var], {}]},
        {separateQ = ws =!= {} && FreeQ[Normal /@ ws, var]},
        {overlaps = If[separateQ, limitBlock[a, ws, 1, var], wordOverlaps[a]]},
        If[ PossibleZeroQ[Limit[Det[overlaps], var -> Infinity]],
            Message[QECBosonicCode::samelimit]; $Failed,
            scanOrder[a, family,
                If[ separateQ,
                    limitCorrectableQ[a, ws, overlaps, #, var] &,
                    AllTrue[Simplify[Flatten @ Values @ bosonicResidual[a, #], a["Assumptions"]],
                        PossibleZeroQ @ Limit[#, var -> Infinity] &] &
                ]
            ]
        ]
    ]

limitWords[ws_, var_] :=
    With[{dir = Cancel[Last[#]/var] &},
        With[{rep = Association @ Catenate[Thread[# -> First[#]] & /@
                Gather[DeleteDuplicates[dir /@ Catenate[ws]], PossibleZeroQ[#1 - #2, Method -> "ExactAlgebraics"] &]]},
            GroupBy[#, rep @* dir -> First, Total] & /@ ws
        ]
    ]

(* The power of an operator that is not there is one, at the vacuum too, where b is 0. *)
monomialValue[rules_, b_, bc_] := Total[#2 amplitudePower[bc, #1[[1]]] amplitudePower[b, #1[[2]]] & @@@ rules]
amplitudePower[_, 0] := 1
amplitudePower[b_, k_] := b^k

limitElement[a_Association, wi_Association, wj_Association, expr_, var_] :=
    With[{rules = CoefficientRules[normalPolynomial[a, expr], {creator[a], annihilator[a]}]},
        Total[Conjugate[wi[#]] wj[#] monomialValue[rules, var #, var Conjugate[#]] & /@ Intersection[Keys[wi], Keys[wj]]]/
            Sqrt[Total[Abs[Values[wi]]^2] Total[Abs[Values[wj]]^2]]
    ]

limitBlock[a_Association, ws_, expr_, var_] := Outer[limitElement[a, #1, #2, expr, var] &, ws, ws, 1]

limitCorrectableQ[a_Association, ws_, overlaps_, channel_, var_] :=
    Replace[bosonicErrorSet[a, channel], es_List :>
        AllTrue[
            Flatten @ Outer[klDeviation[limitBlock[a, ws, ncTimes[ncDagger[a, #1], #2], var], overlaps] &, es, es, 1],
            exactZeroPolynomialQ[#, var] &]
    ]

exactZeroPolynomialQ[x_, var_] := AllTrue[Flatten @ CoefficientList[Expand[x], var], PossibleZeroQ[#, Method -> "ExactAlgebraics"] &]


QECBosonicCode::numeric = "Codeword amplitudes must be numeric to choose a Fock space size; give one explicitly as the second argument.";

bosonicFockSpaceSize[a_Association] :=
    If[ a["Basis"] === "Fock",
        Max[Keys /@ a["Codewords"]] + 1,
        With[{nbar = Max[Abs[#[[2]]]^2 & /@ Catenate[a["Codewords"]]]},
            If[ ! NumericQ[nbar],
                $Failed,
                Ceiling[Quantile[PoissonDistribution[Max[N[nbar], 1]], 1 - 10^-12]] + 5]
        ]
    ]

bosonicCodewordStates[a_Association, dd_Integer] :=
    Total[
        If[ a["Basis"] === "Fock",
            #[[2]] FockState[#[[1]], dd],
            #[[1]] CoherentState[dd][#[[2]]]
        ] & /@ wordComponents[a, #]
    ]["Normalize"] & /@ a["Codewords"]


$bosonicDirectProperties = {
    "Codewords", "Basis", "Modes", "Parameters", "MeanPhotonNumber"
};

$bosonicChannelProperties = {
    "ErrorSet", "KnillLaflammeBlocks", "KnillLaflammeMatrix", "KnillLaflammeResidual", "KnillLaflammeRank", "Signature",
    "CorrectableQ"
};

$bosonicParametrizedProperties = Join[$bosonicChannelProperties, {
    "CorrectionOrder", "ApproximateCorrectionOrder", "CodewordStates", "FockSpaceSize"
}];

QECBosonicCode::noprop = "`1` is not a property of QECBosonicCode. Use code[\"Properties\"] for the list.";
QECBosonicCode::nochannel = "`1` needs an error channel, as in code[\"`1`\", \"Loss\"[1]].";

QECBosonicCode[_Association][prop_String] /; MemberQ[$bosonicChannelProperties, prop] :=
    (Message[QECBosonicCode::nochannel, prop]; $Failed)

QECBosonicCode[_Association]["Properties"] :=
    Join[$bosonicDirectProperties, $bosonicParametrizedProperties]

QECBosonicCode[a_Association]["Codewords"] := a["Codewords"]
QECBosonicCode[a_Association]["Basis"] := a["Basis"]
QECBosonicCode[a_Association]["Modes"] := a["Modes"]
QECBosonicCode[a_Association]["Parameters"] := a["Parameters"]

QECBosonicCode[a_Association]["MeanPhotonNumber"] :=
    Table[bosonicElement[a, i, i, creator[a] ** annihilator[a]], {i, 2}]

QECBosonicCode[a_Association]["ErrorSet", channel_] := bosonicErrorSet[a, channel]
QECBosonicCode[a_Association]["KnillLaflammeBlocks", channel_] := bosonicBlocks[a, channel]
QECBosonicCode[a_Association]["KnillLaflammeMatrix", channel_] := bosonicKLMatrix[a, channel]
QECBosonicCode[a_Association]["KnillLaflammeResidual", channel_] := bosonicResidual[a, channel]
QECBosonicCode[a_Association]["KnillLaflammeRank", channel_] := Replace[bosonicKLMatrix[a, channel], h_List :> MatrixRank[h]]

QECBosonicCode[a_Association]["Signature", channel_] :=
    Replace[bosonicErrorSet[a, channel], es_List :>
        With[{h = bosonicKLMatrix[a, es]},
            Association[
                es[[{##}]] -> FullSimplify[h[[##]]/Sqrt[h[[#1, #1]] h[[#2, #2]]], a["Assumptions"]] & @@@
                    Subsets[Select[Range[Length[es]], ! PossibleZeroQ[h[[#, #]]] &], {2}]]
        ]
    ]
QECBosonicCode[a_Association]["CorrectableQ", channel_] := bosonicCorrectableQ[a, channel]
QECBosonicCode[a_Association]["CorrectionOrder", family_ : "Loss"] :=
    bosonicCorrectionOrder[a, family]

QECBosonicCode[a_Association]["ApproximateCorrectionOrder", family_ : "Loss", var_ : Automatic] :=
    With[{v = Replace[var, Automatic :> Lookup[a["Parameters"], "Alpha", $Failed]]},
        Which[
            v === $Failed, Message[QECBosonicCode::novar]; $Failed,
            NumericQ[v] || ! MatchQ[v, _Symbol | Subscript[_Symbol, __]], Message[QECBosonicCode::numvar, v]; $Failed,
            True, bosonicApproxOrder[a, family, v]
        ]
    ]
QECBosonicCode[a_Association]["CodewordStates", dd_Integer] := bosonicCodewordStates[a, dd]

QECBosonicCode[a_Association]["CodewordStates"] :=
    With[{dd = bosonicFockSpaceSize[a]},
        If[dd === $Failed, Message[QECBosonicCode::numeric]; $Failed, bosonicCodewordStates[a, dd]]]

QECBosonicCode[a_Association]["FockSpaceSize"] := bosonicFockSpaceSize[a]

QECBosonicCode[_Association][prop_, ___] /;
        ! MemberQ[Join[$bosonicDirectProperties, $bosonicParametrizedProperties, {"Properties"}], prop] :=
    (Message[QECBosonicCode::noprop, prop]; $Failed)


signedTerm[c_, k_] :=
    Which[
        c === 1, {" + ", k},
        c === -1, {" - ", k},
        TrueQ[Negative[c]], {" - ", Row[{-c, k}]},
        True, {" + ", Row[{c, k}]}]

codewordForm[a_Association, w_] :=
    Module[{parts},
        parts = Flatten @ If[
            a["Basis"] === "Fock",
            KeyValueMap[signedTerm[Chop[#2], Ket[{#1}]] &, w],
            signedTerm[Chop[#[[1]]], Ket[{Chop[#[[2]]]}]] & /@ w];
        parts[[1]] = If[parts[[1]] === " - ", "-", ""];
        Row[parts]
    ]

$bosonicIcon = With[{hs = {0.18, 0.45, 0.72, 0.99}},
    Graphics[
        {
            {GrayLevel[0.7], AbsoluteThickness[1.2],
             Line[Table[{x, x^2}, {x, -1.02, 1.02, 0.04}]]},
            {RGBColor[0.15, 0.5, 0.65], AbsoluteThickness[2.2],
             Line[{{-Sqrt[#], #}, {Sqrt[#], #}}] & /@ hs}
        },
        ImageSize -> {Automatic, 34},
        PlotRange -> {{-1.1, 1.1}, {-0.05, 1.12}},
        ImagePadding -> 1]
    ];

QECBosonicCode /: MakeBoxes[
        obj : QECBosonicCode[a_Association] /; KeyExistsQ[a, "Codewords"],
        form : (StandardForm | TraditionalForm)] :=
    BoxForm`ArrangeSummaryBox[
        QECBosonicCode,
        obj,
        $bosonicIcon,
        {
            BoxForm`SummaryItem[{"Basis: ", a["Basis"]}],
            BoxForm`SummaryItem[{"Modes: ", a["Modes"]}],
            BoxForm`SummaryItem[{"Codewords: ", Column[codewordForm[a, #] & /@ a["Codewords"]]}]
        },
        {
            BoxForm`SummaryItem[{"Parameters: ", a["Parameters"]}],
            BoxForm`SummaryItem[{"Mean photon number: ", Dynamic[obj["MeanPhotonNumber"]]}]
        },
        form,
        "Interpretable" -> False
    ]
