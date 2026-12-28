(* ::Package:: *)

Package["Wolfram`QuantumFramework`SecondQuantization`"]

PackageExport["BosonicExpOrder"]

PackageExport["NormalOrdered"]

PackageExport["AntinormalOrdered"]

PackageExport["BosonicExpSimplify"]

PackageScope["numberExponent"]



ladderVars[lv_] := {lv["Creators"], lv["Annihilators"]}

ladderPairs[lv_] := Transpose[ladderVars[lv]]

shiftPolynomialQ[expr_, lv_] :=
    NonCommutativePolynomialQ[expr, lv["Algebra"]] && FreeQ[expr, Power[E, _?(! FreeQ[#, Alternatives @@ lv["Generators"]] &)]];

ladderRank[lv_][(NormalOrdered | AntinormalOrdered)[f_, _]] := ladderRank[lv][f]

ladderRank[lv_][f_] := Which[
    FreeQ[f, Alternatives @@ lv["Creators"]], 3,
    FreeQ[f /. Thread[lv["Creators"] -> 1], Alternatives @@ lv["Annihilators"]], 1,
    True, 2
];

ladderModes[lv_, (NormalOrdered | AntinormalOrdered)[f_, _]] := ladderModes[lv, f]

ladderModes[lv_, f_] := Union @ Lookup[lv["Modes"], Cases[f, Alternatives @@ lv["Generators"], {0, Infinity}]]

modeSwap[lv_, rank_] := modeSwap[lv, rank, With[{g = Alternatives @@ lv["Generators"]},
    _Power | _NormalOrdered | _AntinormalOrdered | g | GeneralizedPower[NonCommutativeMultiply, g, _]]]

modeSwap[lv_, rank_, f_] := NonCommutativeMultiply[l___, x : f, y : f, r___] /;
    ! FreeQ[x, Alternatives @@ lv["Generators"]] && ! FreeQ[y, Alternatives @@ lv["Generators"]] && rank[x] > rank[y] &&
        DisjointQ[ladderModes[lv, x], ladderModes[lv, y]] :>
    NonCommutativeMultiply[l, y, x, r];

modeMerge[lv_] := NonCommutativeMultiply[l___, Power[E, x_], Power[E, y_], r___] /;
    ! FreeQ[x, Alternatives @@ lv["Generators"]] && ladderRank[lv][x] === ladderRank[lv][y] && ladderRank[lv][x] =!= 2 &&
        ladderModes[lv, x] === ladderModes[lv, y] :>
    NonCommutativeMultiply[l, Exp[x + y], r];


getNCPower[var_, var_] := 1;

getNCPower[GeneralizedPower[NonCommutativeMultiply, var_, n_], var_] := n;

getNCPower[_, _] := 0;


thm44RHS[L_, R_, lambda_, {cr_, an_}] :=
    With[{e = L + R - 1},
        With[{adagE = If[e == 1, cr, GeneralizedPower[NonCommutativeMultiply, cr, e]]},
            (1 - e lambda adagE)^(-(R/e)) **
                Exp[((1 - e lambda adagE)^(-1/e) - 1) ** cr ** an]
        ]
    ]


thm44ANRHS[L_, R_, lambda_, {cr_, an_}] :=
    With[{e = L + R - 1},
        With[{aE = If[e == 1, an, GeneralizedPower[NonCommutativeMultiply, an, e]]},
            (1 + e lambda aE)^(-(R/e)) **
                Exp[(1 - (1 + e lambda aE)^(-1/e)) ** an ** cr]
        ]
    ]


(* e^(w N + p ad^2 + q a^2 + mu ad + nu a) from the corner D = Cos[l] - w Sinc[l], l = Sqrt[4 p q - w^2], of
   exp[{{w, 2 p}, {-2 q, -w}}]; every coefficient but the root is regular in l, so l = 0 is its Series limit.
   The root D^(-1/2) winds in oscillating evolutions, so it is e^(-f/2) (e^(-f) D)^(-1/2) with f = I (Arg[D] + 2 Pi k):
   for a numeric generator k counts the half-turns of the root continued along exp[s x], 0 <= s <= 1 (halfTurns);
   for numeric coefficients times a symbol f is the phase of rootPhase, and for symbolic coefficients the stable-regime
   Piecewise.  Antinormal order is the normal one under a -> ad, ad -> -a: (w, p, q, mu, nu) -> (-w, q, p, -nu, mu). *)
quadraticExp[g_, {cr_, an_}, lv_, s_] :=
    Module[{x, y, l, f, coeffs, c, w, p, q, mu, nu, t, m, u, v, e, r},
        coeffs = Association @ CoefficientRules[Expand @ dequantize[#, Thread[{cr, an} -> {x, y}]], {x, y}] &;
        c = coeffs[g];
        If[ ! SubsetQ[{{0, 0}, {1, 1}, {2, 0}, {0, 2}, {1, 0}, {0, 1}}, Keys[c]] || ! FreeQ[Values[c], Alternatives @@ lv["Generators"]], Return[$Failed, Module]];
        c = coeffs[BosonicNormalOrder[g, {{cr}, {an}}] /. $nonuls];
        If[ AnyTrue[{{{1, 1}}, {{2, 0}, {1, 0}}, {{0, 2}, {0, 1}}, {{1, 0}, {0, 1}}}, SubsetQ[Append[#, {0, 0}], Keys[c]] &], Return[$Failed, Module]];
        {w, p, q, mu, nu} = {s, 1, 1, s, 1} Lookup[c, Key /@ If[s == 1, Identity, Map[Reverse]] @ {{1, 1}, {2, 0}, {0, 2}, {1, 0}, {0, 1}}, 0];
        {t, m, u, v, e, r} = Which[
            p === q === 0, {0, w, mu (E^w - 1)/w, nu (E^w - 1)/w, mu nu (E^w - 1 - w)/w^2, w/2},
            PossibleZeroQ[4 p q - w^2], Coefficient[Normal @ Series[# /. f -> 0, {l, 0, 0}], l, 0],
            True, # /. {l -> Sqrt[4 p q - w^2], f -> With[{x = {{w, 2 p}, {-2 q, -w}}},
                Which[
                    MatrixQ[x, NumericQ], With[{d = Cos[Sqrt[4 p q - w^2]] - w Sinc[Sqrt[4 p q - w^2]]}, {k = halfTurns[{x}, d]},
                        If[IntegerQ[k], I (Arg[d] + 2 Pi k), Return[$Failed, Module]]],
                    MatrixQ[x / SelectFirst[Flatten[x], ! PossibleZeroQ[#] &], NumericQ], Replace[rootPhase[x], $Failed -> 0],
                    True, With[{d = Expand[4 p q - w^2]}, Piecewise[{{I Sign[Re[I w]] Sqrt[d], Im[d] == 0 && Re[d] > 0}}, 0]]]]} /. $nonuls
        ] & @ Join[
            {Tan[l]/(l - w Tan[l]), Log[Sec[l] l/(l - w Tan[l])]},
            {mu Sinc[l] - (w mu - 2 p nu) (1 - Cos[l])/l^2,
             nu Sinc[l] - (w nu - 2 q mu) (1 - Cos[l])/l^2,
             ((q mu^2 + p nu^2) (-2 w - (l^2 - 2 w) Cos[l] + l (1 + w) Sin[l]) + mu nu (l^2 + 2 w^2 + (l^2 (w - 1) - 2 w^2) Cos[l] - l w (1 + w) Sin[l]))/l^4
            } / (Cos[l] - w Sinc[l]),
            {(-f - Log[E^-f (Cos[l] - w Sinc[l])])/2}];
        Exp[Lookup[c, Key[{0, 0}], 0] - s w/2 + e] (ncJoin[
            Exp[p t GeneralizedPower[NonCommutativeMultiply, #1, 2] + s u #1],
            Exp[If[w === 0, m (1/2 + s #1 ** #2), r + m s #1 ** #2]],
            Exp[q t GeneralizedPower[NonCommutativeMultiply, #2, 2] + v #2]
        ] & @@ If[s == 1, {cr, an}, {an, cr}])
    ]

ncPolynomial[poly_, vars_, ops_] := Total[#2 ncJoin @@ MapThread[ladderPower, {ops, #1}] & @@@ CoefficientRules[poly, vars]]

(* us.k.us/2 + l.us for ladder operators us of one kind, written from the entries so no coefficient is multiplied out *)
quadraticOperator[k_, l_, us_] :=
    Sum[If[i == j, k[[i, i]] / 2 ladderPower[us[[i]], 2], (k[[i, j]] / 2 + k[[j, i]] / 2) us[[i]] ** us[[j]]], {i, Length[us]}, {j, i, Length[us]}] + l . us

(* coefficients with more leaves are not simplified, and stand in as symbols while the rules run: exact matrix-function
   entries swell under Simplify and Expand without getting smaller *)
$coefficientLeafLimit = 2000;

splitModes[g_, lv_] :=
    With[{parts = KeySort @ GroupBy[List @@ g, ladderModes[lv, #] &, Total]},
        If[ AllTrue[Keys[parts], Length[#] < 2 &] && Count[Keys[parts], {_}] > 1,
            Exp[Lookup[parts, Key[{}], 0]] ncJoin @@ Exp /@ Values @ KeySelect[parts, # =!= {} &],
            $Failed
        ]
    ]

(* Det[D] = Sum c_S e^(tau lambda_S) over n-subsets S of the eigenvalues of x = tau x0 (Cauchy-Binet).  If the largest |c_S|
   is at least the rest and the others only rotate, or if all terms share one rotation, pulling it out of the root keeps the
   principal branch continuous for real tau / x0 entries; otherwise $Failed.  Det::luc only flags exactly singular minors. *)
rootPhase[x_] := rootPhase[x, SelectFirst[Flatten[x], ! PossibleZeroQ[#] &]]

rootPhase[x_, tau_] /; MatrixQ[x / tau, NumericQ] :=
    Module[{n = Length[x] / 2, lam, v, terms, best},
        {lam, v} = MapAt[N @* Transpose, Eigensystem[x / tau], 2];
        (
            terms = {#[[1, 1]], Abs @ Total[#[[All, 2]]]} & /@ GatherBy[
                With[{vi = Inverse[v]}, {Total[lam[[#]]], Quiet[Det[v[[n + 1 ;;, #]]] Det[vi[[#, n + 1 ;;]]], Det::luc]} & /@ Subsets[Range[2 n], {n}]],
                Round[N @ First[#], 10^-8] &
            ];
            best = First @ MaximalBy[terms, Last];
            Which[
                2 Last[best] >= (1 - 10^-10) Total[terms[[All, 2]]] && AllTrue[terms[[All, 1]] - First[best], PossibleZeroQ @ Chop @ ComplexExpand @ Re[tau #] &],
                    tau First[best],
                AllTrue[Select[terms, Last[#] > 10^-10 Total[terms[[All, 2]]] &][[All, 1]] - First[best], PossibleZeroQ @ Chop @ ComplexExpand @ Im[tau #] &],
                    I ComplexExpand[Im[tau First[best]]],
                True,
                    $Failed
            ]
        ) /; MatrixRank[v] == 2 n
    ]

rootPhase[__] := 0

(* the half-turns k that the root of d = Det[D], D the lower-right block of MatrixExp[x1] . MatrixExp[x2] ..., adds to its
   principal root when continued along each MatrixExp[s xi] in turn: (E F)_22 = E_22 (1 + X) F_22, X = E_22^-1 E_21 F_12 F_22^-1,
   so a step adds Tr Log(1 + X), branch-free while |X| <= 1/2; a step is halved until it is, and one that cannot be made
   small enough means D is singular on the path. *)
halfTurns[xs_, d_] :=
    Module[{n = Length[First[xs]] / 2, ex, step, factor, l},
        ex[y_, h_] := ex[y, h] = With[{f = MatrixExp[h y]}, {f, Total[Log[Eigenvalues[f[[n + 1 ;;, n + 1 ;;]]]]]}];
        step[y_, {e_, s_}, h_, depth_] := With[{f = First[ex[y, h]]},
            With[{z = Transpose @ LinearSolve[Transpose[f[[n + 1 ;;, n + 1 ;;]]], Transpose @ LinearSolve[e[[n + 1 ;;, n + 1 ;;]], e[[n + 1 ;;, ;; n]] . f[[;; n, n + 1 ;;]]]]},
                Which[
                    Norm[z] <= 1/2, {e . f, s + Last[ex[y, h]] + Total[Log[Eigenvalues[IdentityMatrix[n] + z]]]},
                    depth >= 40, Throw[$Failed, halfTurns],
                    True, step[y, step[y, {e, s}, h / 2, depth + 1], h / 2, depth + 1]
                ]]];
        factor[acc_, x_] := With[{y = If[Precision[x] === Infinity, N[x, 30], x]},
            With[{k = Max[0, Ceiling[Log2[4 Norm[y]]]]}, Fold[step[y, #1, 2^-k, 0] &, acc, Range[2^k]]]];
        l = Catch[Last @ Fold[factor, {IdentityMatrix[2 n], 0}, xs], halfTurns];
        If[l === $Failed, Message[BosonicExpOrder::sing]; $Failed, Round[(Im[l] - Arg[N[d, 30]]) / (2 Pi)]]
    ]

adjointMatrix[w_, p_, q_] := ArrayFlatten[{{w, -p}, {q, -Transpose[w]}}]

affineShift[m_, ell_, n_] /; AllTrue[ell, PossibleZeroQ] := {ConstantArray[0, n], ConstantArray[0, n], 0}

affineShift[m_, ell_, n_] /; ! PossibleZeroQ[Det[m]] :=
    With[{e = mexp[-m], mi = Inverse[m]},
        Simplify @ Append[TakeDrop[mi . (ell - e . ell), n],
            (e . ell) . (ArrayFlatten[{{0, -IdentityMatrix[n]}, {IdentityMatrix[n], 0}}] . mi . mi . (ell - e . (ell + m . ell))) / 2]
    ]

(* An exact numeric matrix is exponentiated as z m/tau, z -> tau: MatrixExp of the number form expands nested radicals
   by orders of magnitude, the symbolic one keeps them in RootSum. *)
mexp[m_] /; MatrixQ[m, NumericQ] && Precision[m] === Infinity :=
    Module[{z}, With[{tau = SelectFirst[Flatten[m], ! PossibleZeroQ[#] &, 1]}, MatrixExp[z m / tau] /. z -> tau]]

mexp[m_] := MatrixExp[m]

affineShift[m_, ell_, n_] :=
    With[{aug = mexp[ArrayFlatten[{
            {Transpose[m], ArrayFlatten[{{0, -IdentityMatrix[n]}, {IdentityMatrix[n], 0}}], ConstantArray[0, {2 n, 1}]},
            {ConstantArray[0, {2 n, 2 n}], -m, Transpose[{ell}]},
            {ConstantArray[0, {1, 2 n}], ConstantArray[0, {1, 2 n}], {{0}}}}]]},
        Simplify @ Append[TakeDrop[aug[[2 n + 1 ;; 4 n, -1]], n], (aug[[2 n + 1 ;; 4 n, 2 n + 1 ;; 4 n]] . ell) . aug[[;; 2 n, -1]] / 2]
    ]

(* e^(g) for g = ad P ad/2 + ad W a + a Q a/2 + linear, kept as data: e^(c) Q e^(u.xi), xi = (ad, a), u from affineShift *)
gaussianFactor[g_, modes_, lv_, s_] :=
    Module[{n = Length[modes], x, y, xs, ys, cr, an, poly, w, p, q, lam, rho, kap},
        {xs, ys} = {Array[x, n], Array[y, n]};
        {cr, an} = If[s == 1, Identity, Reverse] @ ladderVars[lv][[All, modes]];
        poly = Expand @ dequantize[If[s == 1, BosonicNormalOrder, BosonicAntinormalOrder][g, ladderVars[lv]] /. $nonuls, Thread[Join[cr, an] -> Join[xs, s ys]]];
        If[ ! PolynomialQ[poly, Join[xs, ys]] || ! FreeQ[poly, Alternatives @@ lv["Generators"]] ||
            ! SubsetQ[{0, 1, 2}, Total /@ Keys @ CoefficientRules[poly, Join[xs, ys]]], Return[$Failed, Module]];
        {w, p, q} = {D[poly, {xs}, {ys}], D[poly, {xs, 2}], D[poly, {ys, 2}]};
        {lam, rho, kap} = affineShift[adjointMatrix[w, p, q], Flatten[{D[poly, {xs}], D[poly, {ys}]} /. Thread[Join[xs, ys] -> 0]], n];
        <|"Scalar" -> (poly /. Thread[Join[xs, ys] -> 0]) + kap, "W" -> w, "P" -> p, "Q" -> q, "Shift" -> Join[lam, rho]|>
    ]

(* e^(g1) e^(g2) ... in one step: a shift moves right through a factor by exp[-adjointMatrix[W, P, Q]] and two merge with
   e^(u.om.v/2); the blocks {{A, B}, {C, D}} of exp[m1] exp[m2] ... give e^(-Sum Tr W/2) Det[D]^(-1/2) e^(ad B D^-1 ad/2)
   :e^(ad (D^-T - 1) a): e^(-a D^-1 C a/2), the root by halfTurns, rootPhase for one factor times a symbol, or for a wing
   pair the principal roots of the eigenvalues of D (each runs from 1 on a line). Antinormal is the same under a -> ad, ad -> -a;
   blocks are simplified only below $coefficientLeafLimit. *)
gaussianProduct[gs_List, lv_, s_] :=
    Module[{modes = Union @@ (ladderModes[lv, #] & /@ gs), n, fs, cr, an, middle, om, sc, u, ms, lam, rho, e, d, yy, k, r, simp},
        n = Length[modes];
        fs = gaussianFactor[#, modes, lv, s] & /@ gs;
        If[n == 0 || MemberQ[fs, $Failed], Return[$Failed, Module]];
        {cr, an} = If[s == 1, Identity, Reverse] @ ladderVars[lv][[All, modes]];
        simp = If[LeafCount[#] <= $coefficientLeafLimit, Simplify[#], #] &;
        middle = If[ DiagonalMatrixQ[#],
            Exp[(-s Log[1 / Diagonal[#]]) . MapThread[NonCommutativeMultiply, {cr, an}]],
            If[s == 1, NormalOrdered, AntinormalOrdered][Exp[Total[Flatten[s (# - IdentityMatrix[n]) Outer[NonCommutativeMultiply, cr, an]]]], ladderVars[lv]]
        ] &;
        om = ArrayFlatten[{{0, -IdentityMatrix[n]}, {IdentityMatrix[n], 0}}];
        {sc, u} = Fold[
            With[{v = mexp[-adjointMatrix[#2["W"], #2["P"], #2["Q"]]] . #1[[2]]}, {#1[[1]] + #2["Scalar"] + v . om . #2["Shift"] / 2, v + #2["Shift"]}] &,
            {0, ConstantArray[0, 2 n]}, fs];
        {lam, rho} = TakeDrop[simp[u], n];
        ms = ArrayFlatten[{{#["W"], #["P"]}, {-#["Q"], -Transpose[#["W"]]}}] & /@ fs;
        Exp[simp[sc] + lam . rho / 2] If[ AllTrue[Flatten[Lookup[fs, {"P", "Q"}]], PossibleZeroQ],
            k = simp[Dot @@ (mexp /@ Lookup[fs, "W"])];
            ncJoin[Exp[simp[k . lam] . cr], middle[k], Exp[(s rho) . an]],
            e = If[Length[ms] == 1, mexp[First[ms]], simp[Dot @@ (mexp /@ ms)]];
            r = simp[Det[e[[n + 1 ;;, n + 1 ;;]]]];
            r = Which[
                AllTrue[ms, MatrixQ[#, NumericQ] &], (-1)^Replace[halfTurns[ms, r], $Failed :> Return[$Failed, Module]] r^(-1/2),
                Length[fs] == 2 && AllTrue[Flatten[{Lookup[fs, "W"], fs[[1, "P"]], fs[[2, "Q"]]}], PossibleZeroQ],
                    With[{ev = Eigenvalues[e[[n + 1 ;;, n + 1 ;;]]]},
                        If[ ! FreeQ[ev, Root] || AnyTrue[ev, PossibleZeroQ[#] || NumericQ[#] && Im[#] == 0 && Re[#] <= 0 &],
                            Message[BosonicExpOrder::sing]; Return[$Failed, Module]];
                        Times @@ ((simp /@ ev)^(-1/2))],
                Length[ms] == 1 && MatrixQ[First[ms] / SelectFirst[Flatten[First[ms]], ! PossibleZeroQ[#] &], NumericQ],
                    With[{f = Replace[rootPhase[First[ms]], $Failed :> (Message[BosonicExpOrder::branch, Replace[Variables[ms], {z_} :> z]]; 0)]}, E^(-f/2) (E^-f r)^(-1/2)],
                True, If[Length[ms] > 1, Message[BosonicExpOrder::branch, Replace[Variables[ms], {z_} :> z]]]; r^(-1/2)
            ];
            d = simp[Inverse[e[[n + 1 ;;, n + 1 ;;]]]];
            yy = simp[-d . e[[n + 1 ;;, ;; n]]];
            E^(simp[lam . yy . lam] / 2 - Total[Tr /@ Lookup[fs, "W"]] / 2) r ncJoin[
                Exp[quadraticOperator[simp[e[[;; n, n + 1 ;;]] . d], simp[Transpose[d] . lam], cr]],
                middle[Transpose[d]],
                Exp[quadraticOperator[yy, s simp[yy . lam + rho], an]]
            ]
        ]
    ]

(* an exponent with both creators and annihilators and a term that joins two modes, as in e^(-i t H) of coupled modes;
   the wings and the number middle of an ordered form never are one *)
couplingExponentQ[g_, lv_] :=
    ladderRank[lv][g] === 2 && AnyTrue[Replace[Expand[g], {p_Plus :> List @@ p, p_ :> {p}}], Length[ladderModes[lv, #]] > 1 &]

(* a run of two or more Gaussian factors, one of which couples modes in this way; other runs keep the closed one-mode
   and two-factor rules, which give the shorter forms.  It is applied once, before the rule loop, so its output is
   never taken apart again. *)
gaussianRunRule[lv_, s_] :=
    With[{gq = ! FreeQ[#, Alternatives @@ lv["Generators"]] && NonCommutativePolynomialQ[#, lv["Algebra"]] &&
            Module[{z}, With[{zs = Array[z, Length[lv["Generators"]]]},
                {p = Expand @ dequantize[BosonicNormalOrder[#, ladderVars[lv]] /. $nonuls, Thread[lv["Generators"] -> zs]]},
                PolynomialQ[p, zs] && FreeQ[p, Alternatives @@ lv["Generators"]] && Max[Total /@ Keys @ CoefficientRules[p, zs]] <= 2]] &},
        NonCommutativeMultiply[l___, run : Repeated[Power[E, _ ? gq], {2, Infinity}], r___] /;
                ! MatchQ[{l}, {___, Power[E, _ ? gq]}] && ! MatchQ[{r}, {Power[E, _ ? gq], ___}] &&
                    AnyTrue[Last /@ {run}, couplingExponentQ[#, lv] &] :>
            With[{d = gaussianProduct[Last /@ {run}, lv, s]}, ncJoin[l, d, r] /; d =!= $Failed]
    ]

(* the gradient of a wing p over the generators xs of one kind, $Failed if p holds any other generator *)
wingSlope[p_, xs_, lv_] :=
    Module[{z, o}, With[{zs = Array[z, Length[xs]]},
        With[{d = dequantize[p, Join[Thread[xs -> zs], Thread[Complement[lv["Generators"], xs] -> o]]]},
            If[FreeQ[d, o] && ! FreeQ[d, Alternatives @@ zs] && PolynomialQ[d, zs], ncPolynomial[D[d, #], zs, xs] & /@ zs, $Failed]]]]

(* P ** e^p = e^p ** (e^-p P e^p) for a wing of one kind in any modes: e^-F a e^F = a + dF/dad, e^G ad e^-G = ad + dG/da;
   antinormal order mirrors it with sign -1 *)
wingRules[lv_, head_] :=
    With[{g = Alternatives @@ lv["Generators"], vv = ladderVars[lv], sg = If[head === NormalOrdered, 1, -1],
            ord = If[head === NormalOrdered, BosonicNormalOrder, BosonicAntinormalOrder], cr = lv["Creators"], an = lv["Annihilators"]},
        With[{left = If[sg > 0, {3, an, cr}, {1, cr, an}], right = If[sg > 0, {1, cr, an}, {3, an, cr}],
                shift = Thread[Join[#1, #2] -> Join[#1, #2 + sg #3]] &}, {
            Exp[p_] ** expr_ /; ! FreeQ[p, g] && shiftPolynomialQ[expr, lv] && ladderRank[lv][p] === left[[1]] && ladderRank[lv][expr] =!= left[[1]] :>
                With[{s = wingSlope[p, left[[2]], lv]}, ord[expr /. shift[left[[2]], left[[3]], s], vv] ** Exp[p] /; s =!= $Failed],
            expr_ ** Exp[p_] /; ! FreeQ[p, g] && shiftPolynomialQ[expr, lv] && ladderRank[lv][p] === right[[1]] && ladderRank[lv][expr] =!= right[[1]] :>
                With[{s = wingSlope[p, right[[2]], lv]}, Exp[p] ** ord[expr /. shift[right[[2]], right[[3]], s], vv] /; s =!= $Failed]
        }]
    ]

(* {K, c} of a middle exponent ad K a + c, $Failed for any other *)
middleMatrix[e_, lv_] :=
    Module[{x, y, n = Length[lv["Creators"]], xs, ys, d, k},
        {xs, ys} = Array[#, n] & /@ {x, y};
        d = Expand[dequantize[e, Thread[lv["Generators"] -> Join[xs, ys]]]];
        k = Outer[Coefficient[d, #1 #2] &, xs, ys];
        If[FreeQ[Expand[d - xs . k . ys], Alternatives @@ Join[xs, ys]], {k, Expand[d - xs . k . ys]}, $Failed]
    ]

(* M = :e^(ad K a): maps M^-1 a M = (1 + K) a, M ad M^-1 = (1 + K)^T ad, so over the normal words c(ad) d(a) of P,
   P ** M = c ** M ** d((1 + K) a) and M ** P = c((1 + K)^T ad) ** M ** d *)
crossMiddle[{l___}, p_, m : NormalOrdered[_. Exp[e_], _], {r___}, side_, lv_] :=
    Module[{n = Length[lv["Creators"]], x, y, mu, xs, ys, kk = middleMatrix[e, lv]},
        {xs, ys} = Array[#, n] & /@ {x, y};
        If[ kk === $Failed,
            $Failed,
            kk = IdentityMatrix[n] + First[kk];
            LiftNCScalars[Distribute[ncJoin[l,
                ncPolynomial[mu Expand[dequantize[BosonicNormalOrder[p, ladderVars[lv]], Thread[lv["Generators"] -> Join[xs, ys]]] /.
                        If[side === Left, Thread[ys -> kk . ys], Thread[xs -> Transpose[kk] . xs]]],
                    Join[xs, {mu}, ys], Join[lv["Creators"], {m}, lv["Annihilators"]]],
                r]], lv["Generators"]]
        ]
    ]

(* {c0, c1, c2} of a wing c0 + c1 x + c2 x^2 in the one ladder operator x, $Failed for anything else *)
wingCoefficients[p_, x_, gens_] :=
    Module[{z}, With[{d = Expand[p /. {GeneralizedPower[NonCommutativeMultiply, x, k_] :> z^k, x -> z}]},
        If[PolynomialQ[d, z] && Exponent[d, z] <= 2 && FreeQ[d, Alternatives @@ gens], CoefficientList[d, z, 3], $Failed]]]


wingSwapRule[{cr_, an_}, lv_, s_] :=
    With[{l = If[s == 1, an, cr], r = If[s == 1, cr, an]},
        Exp[p_] ** Exp[q_] :> With[{u = wingCoefficients[p, l, lv["Generators"]], w = wingCoefficients[q, r, lv["Generators"]]},
            With[{al = u[[2]], be = u[[3]], ga = s w[[2]], de = w[[3]], m = 1 - 4 u[[3]] w[[3]]},
                E^(u[[1]] + w[[1]] + (al ga + al^2 de + be ga^2) / m) / Sqrt[m] ncJoin[
                    Exp[(de ladderPower[r, 2] + s (ga + 2 al de) r) / m],
                    Exp[-s Log[m] r ** l],
                    Exp[(be ladderPower[l, 2] + (al + 2 be ga) l) / m]]
            ] /; ListQ[u] && ListQ[w] && (! (PossibleZeroQ[1 - 4 u[[3]] w[[3]]] || NumericQ[u[[3]] w[[3]]] && TrueQ[Im[4 u[[3]] w[[3]]] == 0 && Re[4 u[[3]] w[[3]]] >= 1]) || Message[BosonicExpOrder::sing])
        ]
    ]

modeRulesNO[{cr_, an_}, vv_, lv_] := {
    Exp[alpha_. cr + beta_. an] :>
        Exp[(alpha beta)/2] Exp[alpha cr] ** Exp[beta an],

    wingSwapRule[{cr, an}, lv, 1],

    Exp[lambda_. cr ** an] :>
        NormalOrdered[Exp[(E^lambda - 1) cr ** an], vv],

    Exp[lambda_. an ** cr] :>
        E^lambda NormalOrdered[Exp[(E^lambda - 1) cr ** an], vv],

    Exp[g_Plus] :> With[{d = quadraticExp[g, {cr, an}, lv, 1]}, d /; d =!= $Failed],

    Exp[lambda_. (adagL : (cr | GeneralizedPower[NonCommutativeMultiply, cr, _])) **
            an ** (adagR : (cr | GeneralizedPower[NonCommutativeMultiply, cr, _]))] :>
        NormalOrdered[thm44RHS[getNCPower[adagL, cr], getNCPower[adagR, cr], lambda, {cr, an}], vv],

    Exp[lambda_. an ** (adagR : GeneralizedPower[NonCommutativeMultiply, cr, _])] :>
        NormalOrdered[thm44RHS[0, getNCPower[adagR, cr], lambda, {cr, an}], vv],

    Exp[lambda_. (adagL : GeneralizedPower[NonCommutativeMultiply, cr, _]) ** an] :>
        NormalOrdered[thm44RHS[getNCPower[adagL, cr], 0, lambda, {cr, an}], vv]
}

pairRulesNO[{cr1_, an1_}, {cr2_, an2_}, vv_] := {
    Exp[alpha_. cr1 ** an2 + beta_. an1 ** cr2] :>
        With[{mu = Sqrt[-alpha beta]},
            NormalOrdered[Exp[(Cos[mu] - 1) (cr1 ** an1 + cr2 ** an2) + Sinc[mu] (alpha cr1 ** an2 + beta cr2 ** an1)], vv]
        ],

    Exp[alpha_. an1 ** an2 + beta_. cr1 ** cr2] :>
        With[{Omega = Sqrt[alpha beta]},
            Sec[Omega] (Exp[(beta Tan[Omega]/Omega) cr1 ** cr2] **
                Exp[Log[Sec[Omega]] (cr1 ** an1 + cr2 ** an2)] **
                Exp[(alpha Tan[Omega]/Omega) an1 ** an2])
        ],

    Exp[alpha_. an1 ** an2] ** Exp[beta_. cr1 ** cr2] :>
        Exp[(beta/(1 - alpha beta)) cr1 ** cr2] ** Exp[-Log[1 - alpha beta] (cr1 ** an1 + cr2 ** an2)] **
            Exp[(alpha/(1 - alpha beta)) an1 ** an2] / (1 - alpha beta),

    Exp[w1_. cr1 ** an1 + w2_. cr2 ** an2 + alpha_. cr1 ** cr2 + beta_. an1 ** an2 + c_.] /;
            FreeQ[{w1, w2, alpha, beta, c}, cr1 | an1 | cr2 | an2] && ! (PossibleZeroQ[alpha] && PossibleZeroQ[beta]) :>
        With[{s = (w1 + w2)/2, d = (w1 - w2)/2, mu = Sqrt[alpha beta - (w1 + w2)^2/4]},
            With[{e = Cos[mu] - s Sinc[mu]},
                E^(c - s)/e (Exp[(alpha Sinc[mu]/e) cr1 ** cr2] **
                    Exp[(d - Log[e]) cr1 ** an1 - (d + Log[e]) cr2 ** an2] **
                    Exp[(beta Sinc[mu]/e) an1 ** an2])
            ]
        ]
}


modeRulesAN[{cr_, an_}, vv_, lv_] := {
    Exp[alpha_. cr + beta_. an] :>
        Exp[-(alpha beta)/2] Exp[beta an] ** Exp[alpha cr],

    wingSwapRule[{cr, an}, lv, -1],

    Exp[lambda_. an ** cr] :>
        AntinormalOrdered[Exp[(1 - E^(-lambda)) an ** cr], vv],

    Exp[lambda_. cr ** an] :>
        E^(-lambda) AntinormalOrdered[Exp[(1 - E^(-lambda)) an ** cr], vv],

    Exp[g_Plus] :> With[{d = quadraticExp[g, {cr, an}, lv, -1]}, d /; d =!= $Failed],

    Exp[lambda_. (aL : (an | GeneralizedPower[NonCommutativeMultiply, an, _])) **
            cr ** (aR : (an | GeneralizedPower[NonCommutativeMultiply, an, _]))] :>
        AntinormalOrdered[thm44ANRHS[getNCPower[aL, an], getNCPower[aR, an], lambda, {cr, an}], vv],

    Exp[lambda_. cr ** (aR : GeneralizedPower[NonCommutativeMultiply, an, _])] :>
        AntinormalOrdered[thm44ANRHS[0, getNCPower[aR, an], lambda, {cr, an}], vv],

    Exp[lambda_. (aL : GeneralizedPower[NonCommutativeMultiply, an, _]) ** cr] :>
        AntinormalOrdered[thm44ANRHS[getNCPower[aL, an], 0, lambda, {cr, an}], vv]
}

pairRulesAN[{cr1_, an1_}, {cr2_, an2_}, vv_] := {
    Exp[alpha_. cr1 ** an2 + beta_. an1 ** cr2] :>
        With[{mu = Sqrt[-alpha beta]},
            AntinormalOrdered[Exp[(1 - Cos[mu]) (an1 ** cr1 + an2 ** cr2) + Sinc[mu] (alpha an2 ** cr1 + beta an1 ** cr2)], vv]
        ],

    Exp[alpha_. an1 ** an2 + beta_. cr1 ** cr2] :>
        With[{Omega = Sqrt[alpha beta]},
            Sec[Omega] (Exp[(alpha Tan[Omega]/Omega) an1 ** an2] **
                Exp[-Log[Sec[Omega]] (an1 ** cr1 + an2 ** cr2)] **
                Exp[(beta Tan[Omega]/Omega) cr1 ** cr2])
        ],

    Exp[beta_. cr1 ** cr2] ** Exp[alpha_. an1 ** an2] :>
        Exp[(alpha/(1 - alpha beta)) an1 ** an2] ** Exp[Log[1 - alpha beta] (an1 ** cr1 + an2 ** cr2)] **
            Exp[(beta/(1 - alpha beta)) cr1 ** cr2] / (1 - alpha beta),

    Exp[w1_. cr1 ** an1 + w2_. cr2 ** an2 + alpha_. cr1 ** cr2 + beta_. an1 ** an2 + c_.] /;
            FreeQ[{w1, w2, alpha, beta, c}, cr1 | an1 | cr2 | an2] && ! (PossibleZeroQ[alpha] && PossibleZeroQ[beta]) :>
        With[{s = (w1 + w2)/2, d = (w1 - w2)/2, mu = Sqrt[alpha beta - (w1 + w2)^2/4]},
            With[{e = Cos[mu] + s Sinc[mu]},
                E^(c - s)/e (Exp[(beta Sinc[mu]/e) an1 ** an2] **
                    Exp[(d + Log[e]) an1 ** cr1 + (Log[e] - d) an2 ** cr2] **
                    Exp[(alpha Sinc[mu]/e) cr1 ** cr2])
            ]
        ]
}


(* coefficients c of e = k + c.ns in the head's number operators ns, the other order rewritten as ns + sg *)
numberCoefficients[e_, ops_, sg_] :=
    With[{ns = MapThread[NonCommutativeMultiply, ops]}, {m = Expand[e /. Thread[MapThread[NonCommutativeMultiply, Reverse[ops]] -> ns + sg]]},
        {c = Coefficient[m, #] & /@ ns}, If[FreeQ[Expand[m - c . ns], Alternatives @@ Flatten[ops]], c, $Failed]]

(* a wing of ops[[j]] alone passes a middle that maps the ladder operators xs of that kind to s . xs *)
wingThrough[p_, s_, ops_, j_] :=
    Module[{x, y, xs, d},
        xs = Array[x, Length[First[ops]]];
        d = dequantize[p, Join[Thread[ops[[j]] -> xs], Thread[ops[[3 - j]] -> Array[y, Length[xs]]]]];
        If[MatrixQ[s] && FreeQ[d, y] && ! FreeQ[d, x] && PolynomialQ[d, xs], ncPolynomial[Expand[d /. Thread[xs -> s . xs]], xs, ops[[j]]], $Failed]
    ]

(* M = head[e^(ops1 K ops2)]: M^-1 ops2 M = (1 + sg K) ops2 and M ops1 M^-1 = (1 + sg K)^T ops1, K read in the head's own order *)
middleScale[e_, lv_, sg_] := Replace[middleMatrix[e, lv], {kk_, _} :> IdentityMatrix[Length[kk]] + sg If[sg > 0, kk, Transpose[kk]]]

numberWingRules[lv_, head_] :=
    With[{sg = If[head === NormalOrdered, 1, -1]}, {ops = If[sg > 0, Identity, Reverse] @ ladderVars[lv]}, {g = Alternatives @@ Flatten[ops], ns = Alternatives @@ MapThread[NonCommutativeMultiply, ops]}, {
        Exp[p_] ** Exp[c_ + k_. (n : ns)] /; FreeQ[{c, k}, g] && ladderRank[lv][p] === 2 + sg :>
            Exp[p] ** head[Exp[c + sg (E^(sg k) - 1) n], ladderVars[lv]],
        Exp[c_ + k_. (n : ns)] ** Exp[p_] /; FreeQ[{c, k}, g] && ladderRank[lv][p] === 2 - sg :>
            head[Exp[c + sg (E^(sg k) - 1) n], ladderVars[lv]] ** Exp[p],
        Exp[p_] ** head[k_. Exp[e_], vv_] :> With[{w = wingThrough[p, middleScale[e, lv, sg], ops, 2]},
            ncJoin[head[k Exp[e], vv], Exp[w]] /; w =!= $Failed],
        head[k_. Exp[e_], vv_] ** Exp[p_] :> With[{w = wingThrough[p, Replace[middleScale[e, lv, sg], m_?MatrixQ :> Transpose[m]], ops, 1]},
            ncJoin[Exp[w], head[k Exp[e], vv]] /; w =!= $Failed],
        Exp[p_] ** Power[x_ /; x =!= E && FreeQ[x, g], n_ /; ! FreeQ[n, g]] :> With[{w = wingThrough[p, Replace[numberCoefficients[n, ops, sg], c_List :> DiagonalMatrix[x^(sg c)]], ops, 2]},
            ncJoin[Power[x, n], Exp[w]] /; w =!= $Failed],
        Power[x_ /; x =!= E && FreeQ[x, g], n_ /; ! FreeQ[n, g]] ** Exp[p_] :> With[{w = wingThrough[p, Replace[numberCoefficients[n, ops, sg], c_List :> DiagonalMatrix[x^(sg c)]], ops, 1]},
            ncJoin[Exp[w], Power[x, n]] /; w =!= $Failed]
    }]

(* head[e^(ops1 K1 ops2)] ** head[e^(ops1 K2 ops2)] = head[e^(ops1 K ops2)] with 1 + sg K = (1 + sg K1) . (1 + sg K2), K read in the head's own order *)
middleMergeRule[lv_, head_] :=
    With[{g = Alternatives @@ lv["Generators"], sg = If[head === NormalOrdered, 1, -1], id = IdentityMatrix[Length[lv["Creators"]]]},
        {t = If[sg > 0, Identity, Transpose], w = Outer[NonCommutativeMultiply, ##] & @@ If[sg > 0, Identity, Reverse] @ ladderVars[lv]},
        NonCommutativeMultiply[l___, head[k1_. Exp[e1_], vv_], head[k2_. Exp[e2_], vv_], r___] /; FreeQ[{k1, k2}, g] :>
            With[{m1 = middleMatrix[e1, lv], m2 = middleMatrix[e2, lv]},
                ncJoin[l, k1 k2 E^(m1[[2]] + m2[[2]]) head[Exp[Total[Flatten[sg Expand[(id + sg t[First[m1]]) . (id + sg t[First[m2]]) - id] w]]], vv], r] /; m1 =!= $Failed && m2 =!= $Failed
            ]
    ]

numberPowerRules[lv_, head_] := With[{g = Alternatives @@ lv["Generators"], sg = If[head === NormalOrdered, 1, -1]},
    NonCommutativeMultiply[l___, Power[x_, n_], head[k_. Exp[e_], vv_], r___] |
            NonCommutativeMultiply[l___, head[k_. Exp[e_], vv_], Power[x_, n_], r___] /; ! FreeQ[n, g] :>
        With[{ns = MapThread[NonCommutativeMultiply, If[sg > 0, vv, Reverse[vv]]], ms = MapThread[NonCommutativeMultiply, If[sg > 0, Reverse[vv], vv]]},
            {m = Expand[n /. Thread[ms -> ns + sg]]}, {c = Coefficient[m, #] & /@ ns, d = Coefficient[Expand[e], #] & /@ ns},
            {n0 = Expand[m - c . ns], e0 = Expand[e - d . ns]},
            ncJoin[l, head[k x^n0 Exp[e0 + sg (x^(sg c) (1 + sg d) - 1) . ns], vv], r] /; FreeQ[{x, k, n0, e0}, g]
        ]
]

(* a Gaussian middle in closed form: with K its ad_i a_j coefficients, AN[k e^(a K^T ad + c)] = k e^c / det(1 - K) :e^(ad ((1 - K)^-1 - 1) a): *)
antinormalToNormal[k_. Exp[e_], vv_, lv_] /; FreeQ[k, Alternatives @@ lv["Generators"]] :=
    With[{m = middleMatrix[e, lv], id = IdentityMatrix[Length[lv["Creators"]]]},
        k E^Last[m] / Det[id - First[m]] NormalOrdered[Exp[Total[Flatten[(Inverse[id - First[m]] - id) Outer[NonCommutativeMultiply, lv["Creators"], lv["Annihilators"]]]]], vv] /;
            m =!= $Failed && ! PossibleZeroQ[Det[id - First[m]]]
    ]

(* AN[f] = Integral f(b) |b><b| d^2b/Pi, so its normal symbol is the Gaussian smoothing of f,
   the s = -1 -> 1 heat step; requantized with every creator left of every annihilator. *)
antinormalToNormal[f_, vv_, _] :=
    Module[{x, y, xs, ys, z, ts},
        {xs, ys} = Array[#, Length[First[vv]]] & /@ {x, y};
        z = Join[xs, ys];
        ts = orderedSymbolTerm[#, z, KroneckerProduct[{{0, 1}, {1, 0}}, IdentityMatrix[Length[xs]]], $Assumptions, False] & /@
            Replace[Expand[dequantize[f, Thread[Flatten[vv] -> z]] /. Power[E, e_] :> Power[E, Expand[e]]], {p_Plus :> List @@ p, p_ :> {p}}];
        If[ MemberQ[ts, $Failed | _Missing],
            $Failed,
            NormalOrdered[Total[With[{q = Expand[FirstCase[#, Power[E, e_] /; ! FreeQ[e, Alternatives @@ z] :> e, 0, {0, Infinity}]]},
                ncPolynomial[Expand[# Exp[-q]], z, Flatten[vv]] Exp[ncPolynomial[q, z, Flatten[vv]]]] & /@ ts], vv]
        ]
    ]

expRules[lv_, "Normal"] := expRules[lv, "Normal"] = Join[
    {AntinormalOrdered[f_, vv_] :> With[{w = antinormalToNormal[f, vv, lv]}, w /; w =!= $Failed],
     n : (_NormalOrdered | _AntinormalOrdered) :> n,
     f : _Times | _Plus /; ! MatchQ[f, c_. Exp[_] /; FreeQ[c, Alternatives @@ lv["Generators"]]] && AnyTrue[ladderPairs[lv], Function[pair, numberFunctionQ[f, pair]]] &&
        FreeQ[Hold[f] //. Thread[NonCommutativeMultiply @@@ ladderPairs[lv] -> 1], Alternatives @@ lv["Generators"]] :> f},
    Flatten @ Transpose[modeRulesNO[#, ladderVars[lv], lv] & /@ ladderPairs[lv]],
    wingRules[lv, NormalOrdered],
    Flatten[pairRulesNO[##, ladderVars[lv]] & @@@ Permutations[ladderPairs[lv], {2}]],
    {Exp[g_Plus] :> With[{d = splitModes[g, lv]}, d /; d =!= $Failed],
     Exp[g_Plus] /; Length[ladderModes[lv, g]] > 1 && ladderRank[lv][g] === 2 :> With[{d = gaussianProduct[{g}, lv, 1]}, d /; d =!= $Failed],
     Exp[p_] ** Exp[q_] /; ladderRank[lv][p] === 3 && ladderRank[lv][q] === 1 && Length[ladderModes[lv, p + q]] > 1 &&
            IntersectingQ[ladderModes[lv, p], ladderModes[lv, q]] :> With[{d = gaussianProduct[{p, q}, lv, 1]}, d /; d =!= $Failed]},
    {modeSwap[lv, ladderRank[lv]], modeMerge[lv]},
    numberWingRules[lv, NormalOrdered],
    With[{g = Alternatives @@ lv["Generators"]}, {
        NonCommutativeMultiply[l___, p_, m : NormalOrdered[k_. Exp[_], _], r___] /; FreeQ[k, g] && shiftPolynomialQ[p, lv] && ladderRank[lv][p] =!= 1 :>
            With[{c = crossMiddle[{l}, p, m, {r}, Left, lv]}, c /; c =!= $Failed],
        NonCommutativeMultiply[l___, m : NormalOrdered[k_. Exp[_], _], p_, r___] /; FreeQ[k, g] && shiftPolynomialQ[p, lv] && ladderRank[lv][p] =!= 3 :>
            With[{c = crossMiddle[{l}, p, m, {r}, Right, lv]}, c /; c =!= $Failed],
        middleMergeRule[lv, NormalOrdered]}],
    {numberPowerRules[lv, NormalOrdered],
     m : NonCommutativeMultiply[___, _Plus, ___] /; MemberQ[m, f_ /; AnyTrue[ladderPairs[lv], Function[pair, numberFunctionQ[f, pair]]]] :> LiftNCScalars[Distribute[m], lv["Generators"]]},
    Catenate[shiftRules /@ ladderPairs[lv]]
]

expRules[lv_, "Antinormal"] := expRules[lv, "Antinormal"] = Join[
    {n : (_NormalOrdered | _AntinormalOrdered) :> n},
    Flatten @ Transpose[modeRulesAN[#, ladderVars[lv], lv] & /@ ladderPairs[lv]],
    wingRules[lv, AntinormalOrdered],
    Flatten[pairRulesAN[##, ladderVars[lv]] & @@@ Permutations[ladderPairs[lv], {2}]],
    {Exp[g_Plus] :> With[{d = splitModes[g, lv]}, d /; d =!= $Failed],
     Exp[g_Plus] /; Length[ladderModes[lv, g]] > 1 && ladderRank[lv][g] === 2 :> With[{d = gaussianProduct[{g}, lv, -1]}, d /; d =!= $Failed],
     Exp[p_] ** Exp[q_] /; ladderRank[lv][p] === 1 && ladderRank[lv][q] === 3 && Length[ladderModes[lv, p + q]] > 1 &&
            IntersectingQ[ladderModes[lv, p], ladderModes[lv, q]] :> With[{d = gaussianProduct[{p, q}, lv, -1]}, d /; d =!= $Failed]},
    {modeSwap[lv, 4 - ladderRank[lv][#] &], modeMerge[lv]},
    numberWingRules[lv, AntinormalOrdered],
    {middleMergeRule[lv, AntinormalOrdered], numberPowerRules[lv, AntinormalOrdered]}
]


exponentTerm[t_, g_] :=
    With[{f = Replace[t, {u_Times :> List @@ u, u_ :> {u}}]},
        Times @@ Select[f, ! FreeQ[#, g] &] -> Times @@ Select[f, FreeQ[#, g] &]
    ]

(* a word with as many creators as annihilators in every mode is a product of falling factorials of the N_k,
   ad^k a^k = N (N - 1) ... (N - k + 1): with ad -> x, a -> z/x such a word is z^k and any other keeps an x *)
(* a ladder word is balanced when every mode it touches has as many creators as annihilators *)
modeBalancedQ[fs_List, pair_] := With[{f = Select[fs, ! FreeQ[#, Alternatives @@ pair] &]}, f === {} || balancedWordQ[f, pair]]

wordBalancedQ[fs_List, lv_] := AllTrue[ladderPairs[lv], modeBalancedQ[fs, #] &]

numberExponent[e_, lv_] /; FreeQ[e, Alternatives @@ lv["Generators"]] ||
    AnyTrue[Join[ladderPairs[lv], Reverse /@ ladderPairs[lv]], numberFunctionQ[e, #] &] ||
    ! AllTrue[Flatten[Last[Reap[e /. w : (_NonCommutativeMultiply | GeneralizedPower[NonCommutativeMultiply, Alternatives @@ lv["Generators"], _] | Alternatives @@ lv["Generators"]) :>
        (Sow[Replace[w, {m_NonCommutativeMultiply :> List @@ m, o_ :> {o}}]]; 1)]], 1], wordBalancedQ[#, lv] &] := $Failed

numberExponent[e_, lv_] :=
    Module[{x, z, n = Length[lv["Creators"]]},
        With[{q = Expand[dequantize[#, Thread[Join @@ ladderVars[lv] -> Join[Array[x, n], Array[z, n] / Array[x, n]]]]] &},
            If[ FreeQ[q[e], x],
                ncPolynomial[Expand[FunctionExpand[q[BosonicNormalOrder[e, ladderVars[lv]]] /. z[k_]^c_. :> FactorialPower[z[k], c]]], Array[z, n], MapThread[NonCommutativeMultiply, ladderVars[lv]]],
                $Failed
            ]
        ]
    ]

canonicalizeGenerators[expr_, lv_] :=
    With[{g = Alternatives @@ lv["Generators"]},
        (LiftNCScalars[expr, lv["Generators"]] /. {
            Exp[e_] :> With[{n = numberExponent[e, lv]}, Exp[n] /; n =!= $Failed],
            Exp[e_] /; ! FreeQ[e, g] :> Exp[Total @ KeyValueMap[#1 #2 &,
                GroupBy[exponentTerm[#, g] & /@ Replace[Expand[e, g], {s_Plus :> List @@ s, s_ :> {s}}], First -> Last, Total]]]}) //. {
            NonCommutativeMultiply[l___, Exp[e_Plus], r___] :> With[{c = Select[e, FreeQ[#, g] &]}, E^c ncJoin[l, Exp[e - c], r] /; c =!= 0 && ! FreeQ[e, g]],
            NonCommutativeMultiply[l___, x : g, y : g, r___] /; lv["Modes"][x] > lv["Modes"][y] :>
                NonCommutativeMultiply[l, y, x, r],
            NonCommutativeMultiply[l___, x : (b_ | GeneralizedPower[NonCommutativeMultiply, b_, _]), y : (b_ | GeneralizedPower[NonCommutativeMultiply, b_, _]), r___] /; MatchQ[b, g] :>
                ncJoin[l, GeneralizedPower[NonCommutativeMultiply, b, getNCPower[x, b] + getNCPower[y, b]], r]
        }
    ]


ladderPower[op_, 0] := 1
ladderPower[op_, p_] := GeneralizedPower[NonCommutativeMultiply, op, p]

(* creators -> x_i, annihilators -> y_i, and the symbol variables listed in the order the head writes its words *)
orderFrame[ord_, lv_, x_, y_] :=
    With[{xs = Array[x, Length[lv["Creators"]]], ys = Array[y, Length[lv["Creators"]]]},
        {Thread[Join @@ ladderVars[lv] -> Join[xs, ys]],
         If[ord === NormalOrdered, {Join[xs, ys], Join @@ ladderVars[lv]}, {Join[ys, xs], Join @@ Reverse[ladderVars[lv]]}]}
    ]

orderedPolynomial[ord_, expr_, lv_] :=
    Module[{x, y},
        With[{fr = orderFrame[ord, lv, x, y]}, {d = dequantize[expr, First[fr]], z = fr[[2, 1]]},
            If[! FreeQ[d, x | y] && PolynomialQ[d, z] && AllTrue[Variables[d], MemberQ[z, #] || FreeQ[#, x | y] &], ncPolynomial[Expand[d], z, fr[[2, 2]]], $Failed]
        ]
    ]

MakeBoxes[SeriesIndex[s_String], StandardForm | TraditionalForm] ^:= InterpretationBox[s, SeriesIndex[s]]

(* An ordered operator is the Taylor series of its symbol, requantized in its order. e^(c0 + Sum c_r z^alpha_r) gets
   one index k_r per monomial; spec {} is that exact series, {K} truncates at ladder degree K, {lambda} gives the
   general term in a parameter and {lambda, n} truncates in it. *)
seriesTerm[t_, z_, ops_] :=
    With[{q = Expand[FirstCase[t, Power[E, e_] /; ! FreeQ[e, Alternatives @@ z] :> e, 0, {0, Infinity}]]},
        {p = Expand[t Exp[-q]], rs = Select[CoefficientRules[q, z], Total[First[#]] > 0 &]},
        {ks = If[Length[rs] == 1, {SeriesIndex["k"]}, Array[SeriesIndex["k" <> ToString[#]] &, Length[rs]]]},
        If[ PolynomialQ[q, z] && PolynomialQ[p, z],
            Exp[q /. Thread[z -> 0]] If[rs === {}, ncPolynomial[p, z, ops], Total[(#2 Inactive[Sum][(Times @@ ((Last /@ rs)^ks / ks!)) *
                ncJoin @@ MapThread[ladderPower, {ops, ks . (First /@ rs) + #1}], Sequence @@ ({#, 0, Infinity} & /@ ks)]) & @@@ CoefficientRules[p, z]]],
            $Failed
        ]
    ]

(* c z^e with symbolic exponents e written as the word in the head's order *)
symbolWord[t_, z_, ops_] :=
    With[{e = Exponent[t, #] & /@ z}, {c = t / Times @@ (z^e)}, If[FreeQ[c, Alternatives @@ z], c ncJoin @@ MapThread[ladderPower, {ops, e}], $Failed]]

orderedSeries[ord_, expr_, lv_, spec___] :=
    Module[{x, y, t, n = SeriesIndex["n"]},
        With[{fr = orderFrame[ord, lv, x, y]}, {sub = First[fr], z = fr[[2, 1]], ops = fr[[2, 2]]}, {f = dequantize[expr, sub]},
            Replace[{spec}, {
                {} :> With[{ts = seriesTerm[#, z, ops] & /@ Replace[Expand[f /. Power[E, e_] :> Power[E, Expand[e]]], {s_Plus :> List @@ s, s_ :> {s}}]},
                    If[MemberQ[ts, $Failed], $Failed, Total[ts]]],
                {k_Integer} :> ncPolynomial[Expand[Normal[Series[f /. Inactive[Sum][u_, {j_, j0_, Infinity}] :> Sum[u, {j, j0, k}] /. Thread[z -> t z], {t, 0, k}]] /. t -> 1], z, ops],
                {lambda_Symbol} :> With[{g = PowerExpand[Refine[SeriesCoefficient[f, {lambda, 0, n}], Element[n, Integers] && n >= 0], z]},
                    {ws = symbolWord[#, z, ops] & /@ Replace[Expand[g], {s_Plus :> List @@ s, s_ :> {s}}]},
                    If[ MemberQ[ws, $Failed],
                        ord[Inactive[Sum][lambda^n g /. (Reverse /@ sub), {n, 0, Infinity}], ladderVars[lv]],
                        Inactive[Sum][lambda^n Total[ws], {n, 0, Infinity}]
                    ]
                ],
                {lambda_Symbol, k_Integer} :> With[{g = Expand[Normal[Series[f, {lambda, 0, k}]]]},
                    If[PolynomialQ[g, z], ncPolynomial[g, z, ops], ord[g /. (Reverse /@ sub), ladderVars[lv]]]],
                _ -> $Failed
            }]
        ]
    ]



NormalOrdered::usage =
"\!\(\*RowBox[{\"NormalOrdered\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) represents the normal-ordered product :expr: in the ladder operators vars.";

AntinormalOrdered::usage =
"\!\(\*RowBox[{\"AntinormalOrdered\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) represents the anti-normal-ordered product of expr in the ladder operators vars.";

NormalOrdered /: Times[s_, NormalOrdered[expr_, vars_]] :=
    With[{lv = ResolveLadderVariables[NormalOrdered, vars]},
        NormalOrdered[s expr, vars] /; AssociationQ[lv] && FreeQ[s, Alternatives @@ lv["Generators"]]
    ]

AntinormalOrdered /: Times[s_, AntinormalOrdered[expr_, vars_]] :=
    With[{lv = ResolveLadderVariables[AntinormalOrdered, vars]},
        AntinormalOrdered[s expr, vars] /; AssociationQ[lv] && FreeQ[s, Alternatives @@ lv["Generators"]]
    ]


NormalOrdered[expr_, vars_]["Series", spec___] :=
    With[{lv = ResolveLadderVariables[NormalOrdered, vars]}, {r = If[AssociationQ[lv], orderedSeries[NormalOrdered, expr, lv, spec], $Failed]}, r /; r =!= $Failed]

AntinormalOrdered[expr_, vars_]["Series", spec___] :=
    With[{lv = ResolveLadderVariables[AntinormalOrdered, vars]}, {r = If[AssociationQ[lv], orderedSeries[AntinormalOrdered, expr, lv, spec], $Failed]}, r /; r =!= $Failed]


NormalOrdered[c_ ? NumericQ, _] := c

NormalOrdered[expr_, vars_] /; FreeQ[vars, _Blank | _BlankSequence | _BlankNullSequence | _Pattern] :=
    With[{lv = ResolveLadderVariables[NormalOrdered, vars]}, {r = If[AssociationQ[lv], orderedPolynomial[NormalOrdered, expr, lv], $Failed]}, r /; r =!= $Failed]

AntinormalOrdered[c_ ? NumericQ, _] := c

AntinormalOrdered[expr_, vars_] /; FreeQ[vars, _Blank | _BlankSequence | _BlankNullSequence | _Pattern] :=
    With[{lv = ResolveLadderVariables[AntinormalOrdered, vars]}, {r = If[AssociationQ[lv], orderedPolynomial[AntinormalOrdered, expr, lv], $Failed]}, r /; r =!= $Failed]



gaussFactors[{{m_}}] := {{{1}}, {m}, {{1}}}

gaussFactors[m_] :=
    With[{p = m[[-1, -1]], b = m[[;; -2, -1]], c = m[[-1, ;; -2]]},
        If[ PossibleZeroQ[p], $Failed,
            Replace[gaussFactors[m[[;; -2, ;; -2]] - Outer[Times, b, c] / p], {u_, l_List, w_} :>
                {ArrayFlatten[{{u, Transpose[{b / p}]}, {0, 1}}], Append[l, p], ArrayFlatten[{{w, 0}, {{c / p}, 1}}]}]
        ]
    ]


gaussMiddle[NormalOrdered[c_. Exp[q_], _], lv_] /; FreeQ[c, Alternatives @@ lv["Generators"]] :=
    Module[{x, y, n = Length[lv["Annihilators"]], xs, ys, ks = middleMatrix[q, lv], g, log},
        {xs, ys} = Array[#, n] & /@ {x, y};
        g = If[ ks =!= $Failed,
            Simplify[gaussFactors[IdentityMatrix[n] + First[ks]] /. Sinc[z_] /; ! PossibleZeroQ[z] :> Sin[z] / z],
            $Failed];
        log = ConstantArray[0, {n, n}] + Sum[(-1)^(j + 1) MatrixPower[# - IdentityMatrix[n], j] / j, {j, n - 1}] &;
        c Exp[Last[ks]] ncJoin[
            Exp[ncPolynomial[Expand[xs . log[g[[1]]] . ys], Join[xs, ys], lv["Generators"]]],
            Times @@ MapThread[Replace[#1, {Power[b_, e_] :> b^(e #2), b_ :> b^#2}] &, {g[[2]], MapThread[NonCommutativeMultiply, ladderVars[lv]]}],
            Exp[ncPolynomial[Expand[xs . log[g[[3]]] . ys], Join[xs, ys], lv["Generators"]]]
        ] /; g =!= $Failed
    ]

gaussMiddle[m_, _] := m


(* coefficients over $coefficientLeafLimit stand in as symbols z[i] while the rules and the final Simplify run, then go back *)
expApplyRules[expr_, assum_, rules_, lv_, tc_] :=
    Module[{z, i = 0, g = Alternatives @@ lv["Generators"], t},
        t = Reap[expr /. c_ /; FreeQ[c, g] && LeafCount[c] > $coefficientLeafLimit :> (Sow[z[++i] -> c]; z[i])];
        Assuming[assum,
            Replace[
                TimeConstrained[
                    FixedPoint[
                        (# /. rules) //.
                            (NonCommutativeMultiply[l___, Times[s_, m_NonCommutativeMultiply], r___] /; FreeQ[s, g] :> s NonCommutativeMultiply[l, m, r]) &,
                        canonicalizeGenerators[First[t], lv]
                    ] /. pw_Piecewise :> Refine[pw],
                    tc
                ],
                r : Except[$Aborted] :> TimeConstrained[Simplify[r, ExcludedForms -> _GeneralizedPower | _Piecewise, Trig -> False], tc / 10,
                    TimeConstrained[
                        r /. {
                            Power[E, e_] /; ! FreeQ[e, g] :> Power[E, Simplify[e, ExcludedForms -> _GeneralizedPower | _Piecewise, Trig -> False]],
                            s_ /; FreeQ[s, g] :> Simplify[s, ExcludedForms -> _Piecewise, Trig -> False]
                        }, tc, r]]
            ]
        ] /. Flatten[Last[t]]
    ]


BosonicExpOrder::usage =
"\!\(\*RowBox[{\"BosonicExpOrder\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) brings a product of exponentials of the ladder operators vars into normal order.\n\!\(\*RowBox[{\"BosonicExpOrder\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"], \",\", \"\\\"Ordering\\\"->\", \"\\\"Antinormal\\\"\"}], \"]\"}]\) brings it into anti-normal order.\n\!\(\*RowBox[{\"BosonicExpOrder\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"], \",\", \"\\\"Ordering\\\"->\", \"\\\"Disentangled\\\"\"}], \"]\"}]\) brings it into normal order with each mode-mixing middle disentangled into raising, diagonal and lowering exponentials.";

BosonicExpOrder::ordering = "`1` is not a valid setting for \"Ordering\"; use \"Normal\", \"Antinormal\" or \"Disentangled\"."

BosonicExpOrder::time = "Ordering stopped after the TimeConstraint of `1` seconds; the input is returned unordered."

BosonicExpOrder::branch = "The ordered form takes the principal branch of a square root that may wind as `1` varies, so its sign can be wrong for some values of `1`; give `1` a numeric value before ordering to follow the root."

BosonicExpOrder::sing = "The ordered form does not exist: a block of the matrix exponential vanishes on the way from the identity, so the normal-ordering series diverges; the input is returned unordered."


Options[BosonicExpOrder] = {
    "Ordering" -> "Normal",
    TimeConstraint -> 30,
    Assumptions -> $Assumptions
};

BosonicExpOrder[expr_, opts : OptionsPattern[]] := (Message[BosonicExpOrder::argr, BosonicExpOrder, 2]; $Failed)


BosonicExpOrder[expr_, vars_, opts : OptionsPattern[]] :=
    With[{lv = ResolveLadderVariables[BosonicExpOrder, vars]},
        If[ lv === $Failed,
            $Failed,
            Replace[OptionValue["Ordering"], {
                ord : "Normal" | "Antinormal" | "Disentangled" :>
                    Replace[expApplyRules[TimeConstrained[Assuming[OptionValue[Assumptions], expr /. gaussianRunRule[lv, If[ord === "Antinormal", -1, 1]]], OptionValue[TimeConstraint], expr], OptionValue[Assumptions], expRules[lv, Replace[ord, "Disentangled" -> "Normal"]], lv, OptionValue[TimeConstraint]], {
                        $Aborted :> (Message[BosonicExpOrder::time, OptionValue[TimeConstraint]]; expr),
                        r_ /; ord === "Normal" :> numberNormal[r, lv],
                        r_ /; ord === "Disentangled" :> (numberNormal[r, lv] /. m_NormalOrdered :> gaussMiddle[m, lv])
                    }],
                other_ :> (Message[BosonicExpOrder::ordering, other]; $Failed)
            }]
        ]
    ]


BosonicExpSimplify::usage =
"\!\(\*RowBox[{\"BosonicExpSimplify\", \"[\", RowBox[{StyleBox[\"expr\", \"TI\"], \",\", StyleBox[\"vars\", \"TI\"]}], \"]\"}]\) simplifies products of exponentials and functions of number operators in the ladder operators vars.";

Options[BosonicExpSimplify] = {Assumptions :> $Assumptions};

ncPolyQ[exprs_List, lv_] :=
    AllTrue[exprs, NonCommutativePolynomialQ[#, lv["Algebra"]] && vevPolynomialQ[#, lv["Generators"]] &]

ncJoin[xs___] := ncJoinList @ DeleteCases[{xs}, 1]

ncJoinList[ys_] /; MemberQ[ys, 0] := 0
ncJoinList[{}] := 1
ncJoinList[{x_}] := x
ncJoinList[ys_] := NonCommutativeMultiply @@ ys

zeroQ[expr_] := (expr /. $nonuls) === 0

inverseExponentsQ[b_, c_] := TrueQ[Simplify[b + c] == 0]

ncCommutator[a_, b_, lv_] :=
    ncCommutator[a, b, lv, $Assumptions]

ncCommutator[a_, b_, lv_, assum_] :=
    ncCommutator[a, b, lv, assum] =
        Simplify[BosonicNormalOrder[Commutator[a, b], ladderVars[lv]], assum]

expTrigSimplify[e_] := Simplify[e, TransformationFunctions -> {Automatic, TrigToExp}] /. $nonuls

(* cosh w and sin w / w are even in w, so any branch of the root gives the same image. *)
adRotate[op_, cmt_, lam_, lv_] /; cNumberQ[lam, lv["Generators"]] :=
    With[{w = I PowerExpand[Sqrt[lam]]}, expTrigSimplify[Cos[w] op + Sin[w] / w cmt]]

adRotate[___] := $Failed

adAction[b_, op_, lv_] :=
    With[{cmt = ncCommutator[b, op, lv]},
        With[{cmt2 = ncCommutator[b, cmt, lv]},
            Which[
                cmt === 0,                                      op,
                cNumberQ[cmt, lv["Generators"]] || zeroQ[cmt2], op + cmt,
                True,                                           Replace[adRotate[op, cmt, Simplify[cmt2 / op], lv], $Failed :>
                    Replace[adRules[b, lv], {r_List :> expTrigSimplify[adApply[r, op, lv]], _ :> linearConjugate[b, op, lv]}]]
            ]
        ]
    ]

linearConjugate[b_, op_, lv_] :=
    Module[{modes = ladderModes[lv, {b, op}], n, x, y, xs, ys, cr, an, zero, pb, po, w, p, q, e},
        n = Length[modes];
        {xs, ys} = {Array[x, n], Array[y, n]};
        {cr, an} = ladderVars[lv][[All, modes]];
        zero = Thread[Join[xs, ys] -> 0];
        {pb, po} = Expand @ dequantize[BosonicNormalOrder[#, ladderVars[lv]] /. $nonuls, Thread[Join[cr, an] -> Join[xs, ys]]] & /@ {b, op};
        If[ ! AllTrue[{pb, po}, PolynomialQ[#, Join[xs, ys]] &] || Max[Total /@ Keys @ CoefficientRules[pb, Join[xs, ys]]] > 2 ||
            Max[Total /@ Keys @ CoefficientRules[po, Join[xs, ys]]] > 1, Return[$Failed, Module]];
        {w, p, q} = {D[pb, {xs}, {ys}], D[pb, {xs, 2}], D[pb, {ys, 2}]};
        e = If[ AllTrue[Flatten[{w, {D[pb, {xs}], D[pb, {ys}]} /. zero}], PossibleZeroQ],
            bogoliubovExp[p, q],
            $Failed
        ];
        If[ FreeQ[e, $Failed | Indeterminate | ComplexInfinity | MatrixFunction],
            Join[cr, an] . (e . (Join[D[po, {xs}], D[po, {ys}]] /. zero)) + (po /. zero),
            e = MatrixExp[ArrayFlatten[{
                    {adjointMatrix[w, p, q], ConstantArray[0, {2 n, 1}]},
                    {{Join[D[pb, {ys}], -D[pb, {xs}]] /. zero}, {{0}}}}]] .
                Append[Join[D[po, {xs}], D[po, {ys}]] /. zero, po /. zero];
            Simplify[Join[cr, an] . Most[e] + Last[e]]
        ]
    ]

bogoliubovExp[p_, q_] :=
    With[{c = MatrixFunction[Cosh[Sqrt[#]] &, #] &, s = MatrixFunction[If[PossibleZeroQ[#], 1, Sinh[Sqrt[#]] / Sqrt[#]] &, #] &},
        ArrayFlatten[{{c[-p . q], -p . s[-q . p]}, {q . s[-p . q], c[-q . p]}}]
    ]

expConjugate[b_, Exp[g_], lv_] /; ncPolyQ[{b, g}, lv] :=
    Replace[expConjugate[b, g, lv], h : Except[$Failed] :> Exp[h]]

expConjugate[b_, op_, lv_] /; ncPolyQ[{b, op}, lv] :=
    Replace[adAction[b, op, lv], $Failed :> conjugateParts[b, op, lv]]

expConjugate[b_, op_, lv_] /; ncPolyQ[{b}, lv] :=
    With[{r = adRules[b, lv]}, expTrigSimplify[adApply[r, op, lv]] /; ListQ[r]]

expConjugate[___] := $Failed

conjugateParts[b_, op_Plus, lv_] :=
    With[{gs = expConjugate[b, #, lv] & /@ List @@ op}, If[MemberQ[gs, $Failed], $Failed, Total[gs]]]

conjugateParts[b_, op_Times, lv_] :=
    With[{s = Select[op, FreeQ[#, Alternatives @@ lv["Generators"]] &]},
        If[s === 1, $Failed, Replace[expConjugate[b, op / s, lv], g : Except[$Failed] :> s g]]
    ]

conjugateParts[b_, op_NonCommutativeMultiply, lv_] :=
    With[{gs = expConjugate[b, #, lv] & /@ List @@ op}, If[MemberQ[gs, $Failed], $Failed, NonCommutativeMultiply @@ gs]]

conjugateParts[b_, GeneralizedPower[NonCommutativeMultiply, x_, n_Integer ? Positive], lv_] :=
    Replace[expConjugate[b, x, lv], g : Except[$Failed] :> GeneralizedPower[NonCommutativeMultiply, g, n]]

conjugateParts[___] := $Failed

numberFunctionQ[f_, {cr_, an_}] := Module[{k}, ! FreeQ[f, cr ** an] && FreeQ[Hold[f] /. cr ** an -> k, cr | an]]

balancedWordQ[w_List, {cr_, an_}] :=
    MatchQ[w, {(cr | an | GeneralizedPower[NonCommutativeMultiply, cr | an, _Integer ? Positive]) ..}] &&
        Total[getNCPower[#, cr] - getNCPower[#, an] & /@ w] == 0

numberPolynomial[w_List, {cr_, an_}] :=
    BosonicNormalOrder[NonCommutativeMultiply @@ w, {{cr}, {an}}] /.
        GeneralizedPower[NonCommutativeMultiply, cr, k_] ** GeneralizedPower[NonCommutativeMultiply, an, k_] :>
            Product[cr ** an - j, {j, 0, k - 1}]

(* a^q f(N) = f(N + q) a^q and f(N) ad^p = ad^p f(N + p), and functions of one N commute.
   A word with as many ad as a beside a function of N is itself a polynomial in N, ad^k a^k
   = N (N - 1) ... (N - k + 1). Ladder powers only move outward, never into ad f(N) a = N f(N - 1),
   whose cancellation would lose the vacuum. *)
shiftRules[{cr_, an_}] := With[{u = Except[_NonCommutativeMultiply]}, {
    NonCommutativeMultiply[l___, f : u, w__, r___] /; numberFunctionQ[f, {cr, an}] && balancedWordQ[{w}, {cr, an}] :>
        ncJoin[l, Together[f numberPolynomial[{w}, {cr, an}]], r],
    NonCommutativeMultiply[l___, w__, f : u, r___] /; numberFunctionQ[f, {cr, an}] && balancedWordQ[{w}, {cr, an}] :>
        ncJoin[l, Together[numberPolynomial[{w}, {cr, an}] f], r],
    NonCommutativeMultiply[l___, f : u, g : u, r___] /; numberFunctionQ[f, {cr, an}] && numberFunctionQ[g, {cr, an}] :>
        ncJoin[l, Together[f g], r],
    NonCommutativeMultiply[l___, x : (an | GeneralizedPower[NonCommutativeMultiply, an, _Integer ? Positive]), f : u, r___] /;
            numberFunctionQ[f, {cr, an}] :>
        ncJoin[l, shiftNumber[f, {cr, an}, getNCPower[x, an]], x, r],
    NonCommutativeMultiply[l___, f : u, x : (cr | GeneralizedPower[NonCommutativeMultiply, cr, _Integer ? Positive]), r___] /;
            numberFunctionQ[f, {cr, an}] :>
        ncJoin[l, x, shiftNumber[f, {cr, an}, getNCPower[x, cr]], r]
}]

numberNormalForm[f_, {cr_, an_}, vv_] :=
    Module[{z, x, y, h, fs, e, g},
        h = f /. cr ** an -> \[FormalK] /. GeneralizedPower[NonCommutativeMultiply, s_, p_] /; FreeQ[s, cr | an] :> s^p;
        fs = Replace[h, {t_Times :> List @@ t, t_ :> {t}}];
        e = Times @@ Select[fs, ! PolynomialQ[#, \[FormalK]] &];
        g = If[ AllTrue[fs, PolynomialQ[#, \[FormalK]] || MatchQ[#, Power[s_, d_] /; FreeQ[s, \[FormalK]] && PolynomialQ[d, \[FormalK]] && Exponent[d, \[FormalK]] < 2] &],
            With[{w = (e /. \[FormalK] -> 1) / (e /. \[FormalK] -> 0)},
                (e /. \[FormalK] -> 0) Exp[(w - 1) z] CoefficientList[h / e, \[FormalK]] . Table[BellB[j, w z], {j, 0, Exponent[h / e, \[FormalK]]}]],
            Exp[-z] Inactive[Sum][h z^\[FormalK] / \[FormalK]!, {\[FormalK], 0, Infinity}]
        ];
        If[ PolynomialQ[g, z],
            ncPolynomial[Expand[g /. z -> x y], {x, y}, {cr, an}],
            NormalOrdered[g /. z^p_ :> GeneralizedPower[NonCommutativeMultiply, cr ** an, p] /. z -> cr ** an, vv]
        ]
    ]

numberNormalForm[f_Plus, {cr_, an_}, vv_] := numberNormalForm[#, {cr, an}, vv] & /@ f

numberNormal[r_, lv_] :=
    Replace[
        Fold[#1 /. {o : _NormalOrdered | _AntinormalOrdered :> o,
                f_ /; numberFunctionQ[f, #2] && FreeQ[f /. NonCommutativeMultiply @@ #2 -> 0, Alternatives @@ lv["Generators"]] :>
                    numberNormalForm[f, #2, ladderVars[lv]]} &,
            r, ladderPairs[lv]],
        {s_ /; ncPolyQ[{s}, lv] :> BosonicNormalOrder[s, ladderVars[lv]],
         s_ :> (s /. {o : _NormalOrdered | _AntinormalOrdered :> o, m_NonCommutativeMultiply /; ncPolyQ[{m}, lv] :> BosonicNormalOrder[m, ladderVars[lv]]})}
    ]

shiftNumber[f_, {cr_, an_}, q_] :=
    Module[{k}, f /. cr ** an -> k + q /. GeneralizedPower[NonCommutativeMultiply, s_, p_Integer ? Positive] /; FreeQ[s, cr | an] :>
        ncPolynomial[Expand[s^p], {k}, {cr ** an}] /. k -> cr ** an]

expReduceRules[lv_] := Join[{
    NonCommutativeMultiply[l___, 1, r___] :> ncJoin[l, r],

    NonCommutativeMultiply[___, 0, ___] :> 0,

    (h : NormalOrdered | AntinormalOrdered)[a_, v_] + h_[b_, v_] :> With[{s = a + b}, h[s, v] /; Head[s] =!= Plus],

    NonCommutativeMultiply[l___, Exp[b_], mid_, Exp[c_], r___] /; inverseExponentsQ[b, c] :>
        With[{g = expConjugate[b, mid, lv]},
            ncJoin[l, g, r] /; g =!= $Failed
        ],

    NonCommutativeMultiply[l___, Exp[b_], mid__, Exp[c_], r___] /;
            Length[{mid}] > 1 && inverseExponentsQ[b, c] :>
        With[{gs = expConjugate[b, #, lv] & /@ {mid}},
            ncJoin[l, ##, r] & @@ gs /; FreeQ[gs, $Failed]
        ],

    NonCommutativeMultiply[l___, Exp[b1_], Exp[b2_], r___] /; ncPolyQ[{b1, b2}, lv] :>
        With[{c = ncCommutator[b1, b2, lv]},
            ncJoin[l, Exp[c / 2] Exp[Expand[b1 + b2]], r] /; cNumberQ[c, lv["Generators"]]
        ],

    NonCommutativeMultiply[l___, op_, Exp[b_], r___] /; ncPolyQ[{op, b}, lv] :>
        With[{cmt = ncCommutator[b, op, lv]},
            With[{cmt2 = ncCommutator[b, cmt, lv]},
                ncJoin[l, Exp[b], op - cmt, r] /; zeroQ[cmt2]
            ]
        ]
}, Catenate[shiftRules /@ ladderPairs[lv]], {modeSwap[lv, Min[ladderModes[lv, #]] &, _]}]

BosonicExpSimplify[expr_, opts : OptionsPattern[]] := (Message[BosonicExpSimplify::argr, BosonicExpSimplify, 2]; $Failed)

BosonicExpSimplify[expr_, vars_, opts : OptionsPattern[]] :=
    With[{lv = ResolveLadderVariables[BosonicExpSimplify, vars]},
        If[lv === $Failed, $Failed, Assuming[OptionValue[Assumptions], expr //. expReduceRules[lv]]]
    ]


adFamilyRules[cr_, _, gens_] /; ! FreeQ[Values[cr], Alternatives @@ gens] := $Failed

adFamilyRules[cr_, {cre_, ann_}, _] /; Keys[cr] === {{1, 1}} :=
    With[{lam = Lookup[cr, Key[{1, 1}]]},
        {cre -> Exp[lam] cre, ann -> Exp[-lam] ann}
    ]

adFamilyRules[cr_, {cre_, ann_}, _] /; SubsetQ[{{2, 0}, {0, 2}, {1, 1}, {1, 0}, {0, 1}}, Keys[cr]] :=
    With[{w = Lookup[cr, Key[{1, 1}], 0], p = Lookup[cr, Key[{2, 0}], 0], q = Lookup[cr, Key[{0, 2}], 0],
            mu = Lookup[cr, Key[{1, 0}], 0], nu = Lookup[cr, Key[{0, 1}], 0]},
        With[{lam = PowerExpand[Sqrt[4 p q - w^2]]},
            {cre -> Cos[lam] cre + Sinc[lam] (w cre + 2 q ann + nu) + (w nu - 2 q mu) Sinc[lam/2]^2/2,
             ann -> Cos[lam] ann - Sinc[lam] (2 p cre + w ann + mu) + (w mu - 2 p nu) Sinc[lam/2]^2/2}
        ]
    ]

adFamilyRules[___] := $Failed

modeAdRules[gen_, pair_, gens_] :=
    Module[{x, y},
        adFamilyRules[
            KeyDrop[
                Association @ CoefficientRules[
                    Expand @ dequantize[gen, Thread[pair -> {x, y}]], {x, y}],
                Key[{0, 0}]
            ],
            pair, gens
        ]
    ]

adRules[gen_, lv_] :=
    With[{perMode = modeAdRules[gen, #, lv["Generators"]] & /@ ladderPairs[lv]},
        Catenate[perMode] /; FreeQ[perMode, $Failed]
    ]

adRules[___] := $Failed

adApply[rules_, expr_, lv_] := LiftNCScalars[expr /. rules, lv["Generators"]]
