Package["Wolfram`QuantumFramework`"]

PackageScope["starkSICProjector"]
PackageScope["starkSICCertificate"]
PackageScope["quadraticSICCertificate"]
PackageScope["quadraticSICSeeds"]
PackageScope["verifyStarkSICCertificate"]
PackageScope["starkSICGhostResidual"]

(* Weyl-Heisenberg SICs from the principal quadratic form
   Q(a,b) = a^2 - (d-1) a b + b^2. See Appleby, Flammia and Kopp
   (arXiv:2501.03970, sections 1.4 and 8) and Varadarajan
   (arXiv:2612.04533, sections 3-6). The numerical ghost and integer
   relations only propose a certificate. No guessed digits enter the
   result, which is constructed from isolated roots after exact checks. *)

period[d_] := If[OddQ[d], d, 2 d]
points[d_] := Tuples[Range[0, d - 1], 2]
lift[d_, p_] := NestList[{{d - 1, -1}, {1, 0}} . # &, p, 2]
least[d_, p_] := First[Sort[Mod[lift[d, p], d]]]
reps[d_] := Select[Rest[points[d]], # === least[d, #] &]
pairs[d_] := Select[reps[d], OrderedQ[{#, least[d, -#]}] &]

(* D_(a+du,b+dv) = (-1)^((d+1)(bu+av)) D_(a,b). *)
phase[d_, q_] := If[OddQ[d], 1, (-1)^(Reverse[q] . Quotient[q, d])]
extend[d_, z_, q_] := phase[d, q] z[Mod[q, d]]
orbitRules[d_, p_, value_] := (Mod[#, d] -> phase[d, #] value) & /@ lift[d, p]

(* AFK (8.7). Integrate on dyadic panels with one Gauss-Legendre
   rule. The tail of c/t^2 is integrated analytically. Exponential
   cutoffs and quadrature order only affect the numerical search. *)
sineQuadrature[d_, digits_] := Module[
    {n = Ceiling[20 (digits + 15)/29], wp = digits + 35, x, poly, nodes, w, panels, t, weights},
    poly = LegendreP[n, x];
    nodes = x /. NSolve[poly == 0, x, Reals, WorkingPrecision -> wp + n];
    w = N[2/((1 - nodes^2) (D[poly, x] /. x -> nodes)^2), wp];
    panels = Prepend[2^Range[0, Ceiling[Log2[3 (digits + 15) d^2]]]/d, 0];
    t = Flatten[MapThread[#1 + (nodes + 1) #2/2 &, {Most[panels], Differences[panels]}]];
    weights = Flatten[Outer[Times, Differences[panels]/2, w]]/t;
    {t, weights, Total[weights/t] + 1/Last[panels]}
]

(* For rank one, the adjacent entry divided by the diagonal is
   x[k+1]/x[k]. Fix x[0] real and retain the parity sign. *)
seedFromRows[d_, wp_, row0_, row1_] := Module[{k = Range[0, d - 1], tau, omega, diag, adj},
    tau = N[Exp[Pi I (d + 1) Range[0, period[d] - 1]/d], wp];
    omega = tau[[1 + Mod[2 #, period[d]]]] & /@ Outer[Times, k, k];
    diag = omega . row0/d;
    adj = omega . (Take[tau, d] row1)/d;
    checkSIC[VectorQ[diag, NumberQ] && Min[Abs[diag]] > 0, "SeedDiagonal"];
    {Sign[Re[First[diag]]], Sqrt[Abs[First[diag]]] FoldList[Times, 1, Most[adj/diag]]}
]

(* For L = T^(d-1) S, along either of the first two rows the three
   double-sine arguments are affine sequences. At each quadrature
   node advance exponentials by multiplication along the row. *)
vectorSeed[d_, digits_] := Module[
    {wp = digits + 35, r, k, t, weights, tail, decay, factors, series, sine, overlaps},
    k = Range[0, d - 1];
    r = N[(d - 1 + Sqrt[(d + 1) (d - 3)])/2, wp];
    {t, weights, tail} = sineQuadrature[d, digits];
    decay[c_] := Exp[-Clip[c t, {0, 3 wp}]];
    factors = weights/((1 - decay[1]) (1 - decay[r]));
    series[args_] := If[First[args] > Last[args], Reverse[series[Reverse[args]]],
        Module[{y = decay[First[args]], ratio = decay[args[[2]] - First[args]]},
            Table[With[{value = factors . y}, y *= ratio; value], {Length[args]}]
        ]
    ];
    sine[u_, v_] := With[{arg = (v r - u)/d},
        (r - 1 - 2 arg)/r tail - series[1 + arg] + series[r - arg]
    ];
    overlaps[a_, b_] := With[{c = Mod[-a - b, d]}, {m = (a + b + c)/d},
        (-1)^(d + (1 + d) (1 + a) (1 + b) - a^2 - b^2 + d a b -
            m (a + b) + ((3 - d) m + (d - 1) m^2)/2) *
            Exp[sine[a, b] + sine[c, a] + sine[b, c]]/Sqrt[N[d + 1, wp]]
    ];
    seedFromRows[d, wp, Prepend[overlaps[0, Rest[k]], 1], overlaps[1, k]]
]

(* Hirzebruch-Jung periods for primitive forms of discriminant
   (d-1)^2-4. Read the digits in order of application, so each new
   matrix multiplies on the left. After the first digit > 2 the trace
   grows strictly. Keep one rotation beginning at a largest digit. *)
hjStep[k_] := {{k, -1}, {1, 0}}

(* Write M(k) = T^(k-2) M(2). A determinant -1 conjugation exchanges
   T and M(2), which identifies complementary binary cycles in the
   wide class. Prefer the shorter word for the double-sine evaluation. *)
wideKey[word_] := With[{bits = Flatten[Append[ConstantArray[0, # - 2], 1] & /@ word]},
    First[Sort[Catenate[Table[With[{b = RotateLeft[bits, i]}, {b, 1 - b}], {i, Length[bits]}]]]]
]

classPeriods[d_] := Module[{walk, periods},
    walk[word_, l_] := If[Tr[l] == d - 1,
        If[GCD[l[[1, 1]] - l[[2, 2]], l[[1, 2]], l[[2, 1]]] == 1 &&
            word === Last[Sort[Table[RotateLeft[word, i], {i, Length[word]}]]],
            Sow[{word, l}]
        ],
        Do[With[{next = hjStep[k] . l},
            If[Tr[next] > d - 1, Break[]];
            walk[Append[word, k], next]
        ], {k, 2, First[word]}]
    ];
    periods = Last[Reap[Do[walk[{i}, hjStep[i]], {i, 3, d - 1}]]];
    checkSIC[periods =!= {}, "ClassPeriods"];
    DeleteDuplicatesBy[SortBy[First[periods], Length[First[#]] &], wideKey[First[#]] &]
]

(* B = [u, (L - (d-1) I) u] intertwines the principal matrix and L.
   Det[B] = Q(u) must be a unit modulo the Weyl period. *)
classFrame[d_, l_] := Module[{u},
    u = SelectFirst[points[d], CoprimeQ[Det[{#, l . #}], period[d]] &];
    checkSIC[ListQ[u], "ClassFrame"];
    Transpose[{u, l . u - (d - 1) u}]
]

(* AFK (1.44), (8.5)-(8.7). L^3 acts trivially on labels modulo d.
   Each digit advances both the positive fixed point and the label.
   Reduce after each step to keep -1 < z < rho. The Jacobi factors
   telescope because each intermediate shift is an integer. *)
classSeed[d_, digits_, {word_, l_}] := Module[
    {wp = digits + 35, r, cycle, rs, t, weights, tail, decay, factors, sine, overlap},
    If[Length[word] == 1, Return[vectorSeed[d, digits]]];
    r = N[(l[[1, 1]] - l[[2, 2]] + Sqrt[(d + 1) (d - 3)])/(2 l[[2, 1]]), wp];
    cycle = Flatten[ConstantArray[word, 3]];
    rs = Most[FoldList[#2 - 1/#1 &, r, word]];
    {t, weights, tail} = sineQuadrature[d, digits];
    decay[c_] := Exp[-Clip[c t, {0, 3 wp}]];
    factors[i_] := factors[i] = weights/((1 - decay[1]) (1 - decay[rs[[i]]]));
    sine[i_, {a_, b_}] := sine[i, {a, b}] = With[{u = rs[[i]]}, {z = (b u - a)/d},
        {(u - 1 - 2 z)/u tail - factors[i] . (decay[1 + z] - decay[u - z]),
         (6 z^2 + 6 (1 - u) z + u^2 - 3 u + 1)/(12 u)}
    ];
    overlap[0, 0] = 1;
    overlap[a_, b_] := Module[{p = {a, b}, labels, q, mag, phi},
        q = Det[{p, l . p}];
        labels = Most[FoldList[Mod[hjStep[#2] . #1, d] &, p, cycle]];
        {mag, phi} = Total[MapThread[sine, {Mod[Range[Length[cycle]] - 1, Length[word]] + 1, labels}]];
        phi += d + (1 + d) (1 + a) (1 + b) - (d + 1) q/d - Total[cycle - 3]/12;
        checkSIC[Abs[phi - Round[phi]] < 10^-15, "ClassPhase"];
        (-1)^Round[phi] Exp[mag]/Sqrt[N[d + 1, wp]]
    ];
    seedFromRows[d, wp, Table[overlap[0, b], {b, 0, d - 1}], Table[overlap[1, b], {b, 0, d - 1}]]
]

(* P = sign x (Parity x)^*. The overlap g(a,b) is real and equals
   sign Sum[x[j] Conjugate[x[a-j]] tau^((a-2j)b), j].
   Its derivative is twice the real and negative imaginary parts of
   the coefficient of dx. Keep the labels -p unreduced in even d. *)
refineVector[d_, digits_, form_] := Module[
    {sign, x, k = Range[0, d - 1], labels, row, jac, residual, step, wp, coef, g, gp, gm,
     z, pos, neg, phaseTable, start = Max[24, Ceiling[d/2]]},
    {sign, x} = If[form === Automatic, vectorSeed[d, start], classSeed[d, start, form]];
    labels = Join[Table[{0, b}, {b, 0, Floor[d/2]}], Tuples[{Range[1, Min[3, Floor[d/2]]], k}]];
    labels = Select[labels, First[#] != d/2 || Last[#] <= d/2 &];
    row[lab_] := {
        1 + Mod[Outer[Subtract, lab[[All, 1]], k], d],
        1 + Mod[lab[[All, 2]] Outer[Subtract, lab[[All, 1]], 2 k], period[d]]
    };
    {gp, gm} = row /@ {labels, -labels};
    phaseTable = N[Exp[Pi I (d + 1) Range[0, period[d] - 1]/d], digits + 45];
    coef[{idx_, ex_}] := sign MapThread[Times, {Conjugate[x[[#]]] & /@ idx, phaseTable[[#]] & /@ ex}];
    jac[c_] := 2 Join[Re[c], -Im[c[[All, 2 ;;]]], 2];
    Do[
        wp = Min[digits + 30, start 2^it + 24];
        x = SetPrecision[x, wp];
        {pos, neg} = N[coef[#], wp] & /@ {gp, gm};
        {g, z} = Re[{pos . x, neg . x}];
        residual = g z - 1/(d + 1);
        residual[[1]] = First[g] - 1;
        step = z jac[pos] + g jac[neg];
        step[[1]] = First[jac[pos]];
        step = LeastSquares[step, residual];
        checkSIC[VectorQ[step, NumberQ], "VectorNewton"];
        x -= Take[step, d] + I Prepend[Drop[step, d], 0],
        {it, Max[1, Ceiling[Log2[digits/start]]] + 2}
    ];
    {sign, SetPrecision[x, digits + 20]}
]

ghostOverlaps[d_, {sign_, x_}, digits_] := Module[
    {k = Range[0, d - 1], tau, roots, values},
    tau = N[Exp[Pi I (d + 1) Range[0, period[d] - 1]/d], digits + 30];
    roots = Table[tau[[1 + Mod[-2 b k, period[d]]]], {b, k}];
    values = Table[
        sign (d + 1) Re[tau[[1 + Mod[a k, period[d]]]] (roots . (x Conjugate[x[[1 + Mod[a - k, d]]]]))],
        {a, k}
    ];
    AssociationThread[points[d], Flatten[values]]
]

ghostResidual[d_, z_] := Max[Abs[z[{0, 0}] - (d + 1)],
    Abs[Table[z[p] extend[d, z, -p] - (d + 1), {p, Rest[points[d]]}]]]

vectorGhost[d_, digits_, form_: Automatic] := With[{z = ghostOverlaps[d, refineVector[d, digits, form], digits]},
    checkSIC[ghostResidual[d, z] < 10^-digits, "VectorResidual"];
    z
]

(* Units commuting with L. Choose one first column modulo L and negation.
   In even dimensions retain both signs, quotienting by L^3 = (d+1) I. *)
units[d_, rep_] := Select[
    Function[p, With[{a = First[p], b = Last[p]}, {{a, -b}, {b, a - (d - 1) b}}]] /@
        Select[points[period[d]], MemberQ[rep, Mod[#, d]] &&
            (OddQ[d] || If[OddQ[First[#]], First[#] < d, Last[#] < d]) &],
    CoprimeQ[Det[#], period[d]] &
]

powers[y_, n_] := Prepend[y^Range[n], 1]

(* When v in Q(h) is integral over Z, f'(h) v belongs to Z[h] by
   trace duality. Reduce one lattice per field. Rounding the projection
   onto this basis only suggests coefficients. Check them independently. *)
recognizeAll[f_, base_, targets_, digits_] := Module[
    {m = Length[base], derivative, rows, projection, companion, multiply, decode, limit, batch},
    derivative = Rest[f] Range[m];
    rows = LatticeReduce[MapThread[Append, {IdentityMatrix[m], Round[10^digits base]}]];
    projection = LinearSolve[rows . Transpose[rows], rows[[All, -1]]];
    companion = Append[Rest[IdentityMatrix[m]], -Most[f]];
    multiply = Total[MapThread[Times, {derivative, NestList[# . companion &, IdentityMatrix[m], m - 1]}]];
    decode = Inverse[multiply];
    limit = 10^(Floor[digits/m] - 4);
    batch[targetsPart_] := With[
        {values = Round[10^digits (derivative . base) targetsPart]},
        {coords = Round[Outer[Times, values, projection]] . rows},
        checkSIC[Max[Abs[coords[[All, -1]] - values], Abs[coords[[All, 1 ;; m]]]] < limit, "IntegerRelation"];
        coords[[All, 1 ;; m]] . decode
    ];
    Catenate[batch /@ Partition[targets, UpTo[256]]]
]

(* Write J=d+1, z_p=J Tr[P D_p^dagger], y=z_(1,0), s=y+J/y.
   For each first-column image of s interpolate A_p=z_p+z_-p,
   B_p=(z_p-z_-p)(y-J/y) and C_k=tau^k+tau^-k. Multiplying each
   interpolant by R'(s) before recognition keeps its height small.
   Coefficients are in ascending powers of s, then h. *)
ghostSamples[d_, rep_, group_, z_, digits_] := Module[{j = d + 1, y, v, cosines},
    cosines = N[2 Cos[Pi j Range[0, period[d] - 1]/d], digits + 40];
    Table[
        y = extend[d, z, m[[All, 1]]];
        v = extend[d, z, m . #] & /@ rep;
        {y + j/y, Join[v + j/v, (v - j/v) (y - j/y),
            cosines[[1 + Mod[Det[m] Range[Floor[period[d]/2]], period[d]]]]]},
        {m, group}
    ]
]

(* If alpha is integral and its other real value is bounded by B, the
   traces of alpha u and Sqrt[rad] alpha u are the nearest integers at
   this place for a sufficiently large norm-one unit u=(p+q Sqrt[rad])/2.
   The physical roots have modulus <= 2 Sqrt[d+1] and the interpolation
   weights have modulus <= 4 (d+1). This bounds both coefficient lists.
   Numerical rounding only proposes a candidate for the exact verifier. *)
quadraticCoordinates[d_, rad_, n_, targets_, digits_] := Module[
    {p = 2, q = 0, c, bound, root, scale, batch},
    c = Sqrt[(d + 1) (d - 3)/rad];
    bound = 4 (d + 1) n (1 + 2 Ceiling[Sqrt[d + 1]])^n;
    While[p <= 16 rad bound,
        {p, q} = {(d - 1) p + c rad q, c p + (d - 1) q}/2
    ];
    root = N[Sqrt[rad], digits + 60];
    scale = (p + q root)/2;
    batch[v_] := Module[{x = scale v, t, u, a, b},
        t = Round[x];
        u = Round[root x];
        checkSIC[Max[Abs[x - t], Abs[root x - u]] < 1/4, "TraceRounding"];
        a = (p t - q u)/4;
        b = (p u - rad q t)/(4 rad);
        checkSIC[VectorQ[2 a, IntegerQ] && VectorQ[2 b, IntegerQ] &&
            VectorQ[a^2 - rad b^2, IntegerQ], "QuadraticIntegrality"];
        Thread[{a, b}]
    ];
    Catenate[batch /@ Partition[targets, UpTo[256]]]
]

interpolateSamples[samples_, f_, base_, digits_, d_: Automatic] := Module[
    {roots, values, x, polys, r, numerators},
    {roots, values} = Transpose[samples];
    checkSIC[Min[Differences[Sort[roots]]] > 10^(-digits/2), "RepeatedTrace"];
    polys = Table[CoefficientList[Expand[Times @@ (x - Delete[roots, i])], x], {i, Length[roots]}];
    r = CoefficientList[Expand[Times @@ (x - roots)], x];
    numerators = Transpose[values] . polys;
    With[{targets = Join[r, Flatten[numerators]]},
        {result = If[d === Automatic, recognizeAll[f, base, targets, digits],
            quadraticCoordinates[d, -First[f], Length[roots], targets, digits]]},
        {f, Take[result, Length[r]], Partition[Drop[result, Length[r]], Length[roots]]}
    ]
]

interpolateGhost[d_, rep_, group_, z_, digits_] := Module[
    {samples, roots, h, u, f},
    samples = ghostSamples[d, rep, group, z, digits];
    roots = samples[[All, 1]];
    h = Total[If[OddQ[d], roots, roots^2]];
    f = CoefficientList[MinimalPolynomial[RootApproximant[h, 8], u], u];
    checkSIC[VectorQ[f, IntegerQ] && Last[f] == 1 && Length[f] >= 2, "BaseField"];
    interpolateSamples[samples, f, powers[h, Length[f] - 2], digits]
]

(* Direct norm over K = Q(Sqrt[(d+1)(d-3)]). Collect the labelled rows
   from every wide class before interpolating. This computes F and
   T = Sum[T_i Product[R_j, j != i], i] without first finding h.
   Repeated rows (e.g. d=4) may be merged only if all their coordinates
   agree at search precision. Distinct rows with equal traces fail.
   Always pass the resulting candidate to verifyStarkSICCertificate. *)
quadraticSICCertificate[d_Integer /; d >= 4, digits_Integer?Positive] := Catch[Module[
    {rep = pairs[d], group, rad, samples, z, b},
    group = units[d, rep];
    rad = Times @@ (First /@ Select[FactorInteger[(d + 1) (d - 3)], OddQ[Last[#]] &]);
    samples = Catenate[Table[
        z = vectorGhost[d, digits + 90, form];
        b = classFrame[d, Last[form]];
        ghostSamples[d, rep, (b . # &) /@ group, z, digits],
        {form, classPeriods[d]}
    ]];
    samples = DeleteDuplicatesBy[samples, Round[10^Floor[digits/2] Flatten[#]] &];
    interpolateSamples[samples, {-rad, 0, 1}, Automatic, digits, d]
], starkSICProjector]

(* Analytic starting data for the high-precision experiment in OngoingProjects/SIC. *)
quadraticSICSeeds[d_Integer /; d >= 4, digits_Integer?Positive] := Catch[Module[
    {group = units[d, pairs[d]], sign, x, b},
    Table[
        {sign, x} = classSeed[d, digits, form];
        b = classFrame[d, Last[form]];
        {sign, Round[10^digits ReIm[x]], (b . # &) /@ group},
        {form, classPeriods[d]}
    ]
], starkSICProjector]

(* Lookup returns the displacement sign and a signed representative index.
   A negative index conjugates the coefficient. *)
labelMap[d_, rep_] := Association[Flatten[Table[
    (Mod[#, d] -> {phase[d, #], sign i}) & /@ lift[d, sign rep[[i]]],
    {i, Length[rep]}, {sign, {-1, 1}}
]], {0, 0} -> {1, 0}]

label[d_, map_, p_] := With[{v = map[Mod[p, d]]}, {phase[d, p] First[v], Last[v]}]

(* A split prime replaces multiplication in the full number field by
   scalar arithmetic. Require distinct roots on every fibre, so each
   embedding into the p-adics lifts uniquely by Newton iteration. *)
splitRoots[c_, p_] := Module[{x, factors, roots},
    factors = Rest[FactorList[c . powers[x, Length[c] - 1], Modulus -> p]];
    If[Length[factors] != Length[c] - 1, Return[{}]];
    roots = Mod[-(factors[[All, 1]] /. x -> 0), p];
    If[DuplicateFreeQ[roots] && AllTrue[roots, Mod[c . powers[#, Length[c] - 1], p] == 0 &], roots, {}]
]

splitPrime[d_, f_, r_, scale_] := Module[{p, hs, ss},
    Do[
        p = k period[d] + 1;
        If[! PrimeQ[p] || Mod[scale, p] == 0, Continue[]];
        hs = splitRoots[f, p];
        If[hs === {}, Continue[]];
        ss = splitRoots[Mod[PowerMod[scale, -1, p] (scale r) . powers[#, Length[f] - 2], p], p] & /@ hs;
        If[AllTrue[ss, Length[#] == Length[r] - 1 &], Return[{p, hs, ss}, Module]],
        {k, 10000}
    ];
    checkSIC[False, "SplitPrime"]
]

(* Fujiwara bound rounded up to powers of two for a monic polynomial. *)
rootBound[c_] := 2 Max[1, Table[
    2^Ceiling[IntegerLength[Ceiling[Abs[c[[-1 - i]]]], 2]/i], {i, Length[c] - 1}
]]

(* All R coefficients must be algebraic integers. Check this by
   characteristic polynomials in the power basis of h. Thus s is
   integral too. Bound the cleared residuals at every complex embedding.
   A nonzero residual divisible by p^k at every p-adic embedding has
   absolute norm >= (p^k)^degree. The strict upper bound rules this out. *)
residualBound[d_, f_, r_, nums_] := Module[
    {m = Length[f] - 1, h, basis, x, polys, hb, sb, top},
    h = Transpose[Append[Rest[IdentityMatrix[m]], -Most[f]]];
    basis = NestList[h . # &, IdentityMatrix[m], m - 1];
    polys = CoefficientList[CharacteristicPolynomial[Total[MapThread[Times, {#, basis}]], x], x] & /@ r;
    checkSIC[MatrixQ[polys, IntegerQ], "Integrality"];
    hb = rootBound[f];
    sb = rootBound[rootBound /@ polys];
    top = 2 (d + 1) Max[(Abs[nums] . powers[hb, m - 1]) . powers[sb, Length[r] - 2]];
    8 d^2 (sb^2 + 4 (d + 1)) top^3
]

modPowers[x_, n_, q_] := NestList[Mod[# x, q] &, 1, n]
liftRoot[c_, x_, q_] := With[
    {n = Length[c] - 1}, {v = modPowers[x, n, q]},
    Mod[x - (c . v) PowerMod[(Rest[c] Range[n]) . Most[v], -1, q], q]
]

(* Precompute the signed indices in every coefficient of P^2. The
   summands p and q-p have the same cosine and can be combined. *)
splitIndices[d_, rep_] := Module[{map = labelMap[d, rep], pt = points[d], e = period[d], rows, a, b, k},
    Table[
        rows = Table[
            If[! OrderedQ[{p, Mod[q - p, d]}], Nothing,
                a = map[p]; b = label[d, map, q - p];
                k = Mod[q[[1]] p[[2]] - q[[2]] p[[1]], e];
                {1 + Abs[Last[a]], 1 + Abs[Last[b]], Sign[Last[a]], Sign[Last[b]],
                    First[a] First[b] If[Mod[q - 2 p, d] === {0, 0}, 1, 2], 1 + Min[k, e - k]}
            ],
            {p, pt}
        ];
        Transpose[rows],
        {q, rep}
    ]
]

checkFibre[d_, rep_, indices_, x_, values_, modulus_] := Module[
    {j = d + 1, l = Length[rep], e = period[d], den = Last[values], a, b, c, delta, va, vb,
     target, u, v, su, sv, w, k, au, av, bu, bv, weights, lhs},
    {a, b, c} = TakeList[Most[values], {l, l, Floor[e/2]}];
    c = Prepend[c, 2 den];
    delta = Mod[x^2 - 4 j, modulus];
    checkSIC[Mod[c[[2]] Rest[c] - den (Most[c] + Append[Drop[c, 2], If[EvenQ[e], c[[-2]], Last[c]]]),
        modulus] === ConstantArray[0, Length[c] - 1], "Cyclotomic"];
    checkSIC[Mod[delta (a^2 - 4 j den^2) - b^2, modulus] === ConstantArray[0, l], "Norm"];
    Do[If[Mod[2 rep[[i]], d] === {0, 0}, checkSIC[b[[i]] == 0, "SelfInverse"]], {i, l}];
    va = Prepend[a, 2 j den];
    vb = Prepend[b, 0];
    target = Mod[4 d j den^2, modulus];
    Do[
        {u, v, su, sv, w, k} = indices[[i]];
        au = va[[u]]; av = va[[v]];
        bu = su vb[[u]]; bv = sv vb[[v]];
        weights = w c[[k]];
        lhs = {delta (weights . (au av)) + weights . (bu bv), weights . (au bv + av bu)};
        checkSIC[Mod[lhs - target {delta a[[i]], b[[i]]}, modulus] === {0, 0}, "Idempotence"],
        {i, l}
    ]
]

certifySplit[d_, rep_, {f_, r_, t_}] := Module[
    {m = Length[f] - 1, n = Length[r] - 1, scale, nums, p, hs, ss, bound, moduli, modulus,
     indices, h, xs, cp, numerators, values},
    checkSIC[Last[r] === UnitVector[m, 1], "Monic"];
    scale = LCM @@ Denominator[Flatten[{r, t}]];
    nums = scale Append[t, Rest[r] Range[n]];
    bound = residualBound[d, f, r, nums];
    {p, hs, ss} = splitPrime[d, f, r, scale];
    moduli = p^Rest[Reverse[NestWhileList[Ceiling[#/2] &, IntegerLength[bound, p], # > 1 &]]];
    modulus = Last[moduli];
    indices = splitIndices[d, rep];
    Do[
        h = hs[[i]]; xs = ss[[i]];
        Do[
            h = liftRoot[f, h, q];
            cp = Mod[(scale r) . modPowers[h, m - 1, q], q];
            xs = liftRoot[cp, #, q] & /@ xs,
            {q, moduli}
        ];
        checkSIC[Mod[f . modPowers[h, m, modulus], modulus] == 0, "BaseLift"];
        numerators = Mod[nums . modPowers[h, m - 1, modulus], modulus];
        Do[
            checkSIC[Mod[cp . modPowers[x, n, modulus], modulus] == 0, "TraceLift"];
            values = Mod[numerators . modPowers[x, n - 1, modulus], modulus];
            checkFibre[d, rep, indices, x, values, modulus],
            {x, xs}
        ],
        {i, m}
    ];
    {p, IntegerLength[modulus], m n}
]

(* The signed real traces come in orbits. Express the elementary
   symmetric functions in the base field so that each trace needs
   only two nested Root indices in the final measurement. *)
tracePolynomials[d_, rep_, group_, map_, a_, den_, mul_, mh_, one_, m_] := Module[
    {classes, ops, coeffs, poly, indices},
    indices[q_] := With[{v = label[d, map, q]}, First[v] Abs[Last[v]]];
    classes = DeleteDuplicatesBy[
        Table[Union[indices[# . q] & /@ group], {q, rep}], Union[Abs[#]] &
    ];
    ops = Transpose[NestList[mh . # &, #, m - 1]] & /@
        NestList[mul[den, #] &, one, Max[Length /@ classes]];
    Table[
        coeffs = Fold[Function[{v, i},
            Append[v, 0 one] - Prepend[mul[Sign[i] a[[Abs[i]]], #] & /@ v, 0 one]
        ], {one}, ids];
        poly = MapThread[LinearSolve, {Take[ops, Length[coeffs]], coeffs}];
        checkSIC[MatrixQ[poly, NumberQ] && MapThread[Dot, {Take[ops, Length[coeffs]], poly}] === coeffs, "TracePolynomial"];
        {ids, Reverse[poly]},
        {ids, classes}
    ]
]

(* Work in Q[h,s]/(f(h), R(h,s)), without expanding a primitive
   element over Q. Multiplication pads each row to prevent carries
   between powers of s, then reduces all monomials with a single dot
   product. The common integer scale cancels in homogeneous identities. *)
certify[d_, rep_, group_, {f_, r_, t_}] := Module[
    {n = Length[r] - 1, m = Length[f] - 1, h, mh, s, blocks, one, table, pad, mul, scale,
     den, num, a, b, c, delta, target, map, va, vb, product, term, index, buckets, lhs, rhs,
     l = Length[rep], e = period[d], pt = points[d], q},
    checkSIC[Last[r] === UnitVector[m, 1], "Monic"];
    h = Transpose[Append[Rest[IdentityMatrix[m]], -Most[f]]];
    mh = KroneckerProduct[IdentityMatrix[n], h];
    blocks = With[{basis = NestList[h . # &, IdentityMatrix[m], m - 1]},
        Total[MapThread[Times, {#, basis}]] & /@ Most[r]];
    s = Join[IdentityMatrix[m n][[All, m + 1 ;;]], -Join @@ blocks, 2];
    one = UnitVector[m n, 1];
    table = Flatten[NestList[# . Transpose[s] &, NestList[mh . # &, one, 2 m - 2], 2 n - 2], 1];
    table = table Apply[LCM, Flatten[Denominator[table]]];
    pad[v_] := Flatten[PadRight[Partition[v, m], {n, 2 m - 1}]][[;; -m]];
    mul[v_, w_] := ListConvolve[pad[v], pad[w], {1, -1}, 0] . table;
    den = Flatten[Rest[r] Range[n]];
    num = Flatten /@ t;
    scale = Apply[LCM, Denominator[Flatten[{den, num}]]];
    den = scale den;
    {a, b, c} = TakeList[scale num, {l, l, Floor[e/2]}];
    c = Join[{2 den}, c, Reverse[If[EvenQ[e], Most[c], c]]];
    delta = s . s - 4 (d + 1) IdentityMatrix[n m];

    (* Chebyshev recurrence with period e, and z_p z_-p = J. *)
    checkSIC[And @@ Table[mul[c[[2]], c[[i]]] === mul[den, c[[1 + Mod[i, e]]] + c[[i - 1]]],
        {i, 2, e}], "Cyclotomic"];
    target = 4 (d + 1) delta . mul[den, den];
    checkSIC[And @@ MapThread[delta . mul[#1, #1] - mul[#2, #2] === target &, {a, b}], "Norm"];
    map = labelMap[d, rep];
    Do[If[Mod[2 rep[[i]], d] === {0, 0}, checkSIC[b[[i]] === 0 one, "SelfInverse"]], {i, l}];

    (* Coefficients of P^2=P in the Weyl basis. Use
       2 z = A + B/(y-J/y). Group paired terms by symplectic product
       so each bucket needs a single multiplication by its cosine. *)
    va = Prepend[a, 2 (d + 1) den];
    vb = Prepend[b, 0 den];
    product[i_, j_] := product[i, j] = With[
        {ai = va[[i]], aj = va[[j]], bi = vb[[i]], bj = vb[[j]]},
        {delta . mul[ai, aj], mul[bi, bj], mul[ai, bj], mul[aj, bi]}
    ];
    term[{{si_, i_}, {sj_, j_}}] := With[{v = product[1 + Abs[i], 1 + Abs[j]]},
        si sj {v[[1]] + Sign[i j] v[[2]], Sign[j] v[[3]] + Sign[i] v[[4]]}
    ];
    Do[
        q = rep[[i]];
        index = Table[
            Append[SortBy[{map[p], label[d, map, q - p]}, Abs[Last[#]] &],
                Mod[q[[1]] p[[2]] - q[[2]] p[[1]], e] + 1],
            {p, pt}
        ];
        buckets = GroupBy[index, Last -> Most];
        lhs = Total[KeyValueMap[Function[{k, terms}, mul[c[[k]], #] & /@ Total[term /@ terms]], buckets]];
        rhs = 4 d (d + 1) {delta . mul[den, mul[den, a[[i]]]], mul[den, mul[den, b[[i]]]]};
        checkSIC[lhs === rhs, "Idempotence"],
        {i, l}
    ];
    tracePolynomials[d, rep, group, map, a, den, mul, mh, one, m]
]

(* Enclose the monomials once on a common rational grid. Dot products
   with integer coefficients then require only integer arithmetic. *)
encloseValues[matrices_, monomials_, digits_] := Module[
    {scale, nums, grid = 10^digits, lower, upper, center, radius},
    scale = LCM @@ Denominator[Flatten[matrices]];
    nums = scale (Flatten /@ matrices);
    lower = Floor[grid (Min /@ monomials)];
    upper = Ceiling[grid (Max /@ monomials)];
    center = nums . (lower + upper);
    radius = Abs[nums] . (upper - lower);
    MapThread[Interval[{#1 - #2, #1 + #2}/(2 grid scale)] &, {center, radius}]
]

(* Find a real embedding. The numerical search only suggests intervals.
   The sign change guarantees a real root s for the isolated h. At that
   root delta < 0, so conjugation is z_p -> z_-p. Among e-th roots of
   unity, tau and its conjugate uniquely have -2 < C_1 < -2 + 20/d^2
   (tau = -Exp[Pi I/d]). *)
embedding[d_, {f_, r_, t_}, l_] := Module[
    {m = Length[f] - 1, n = Length[r] - 1, u, x, poly, hs, cp, v, candidate, interval,
     i, h0, s0, hb, sb, hpow, den, iv, cos, tag, guard = Max[90, 3 (Length[r] - 1)]},
    poly = f . powers[u, m];
    hs = Sort[u /. NSolve[poly == 0, u, Reals, WorkingPrecision -> 3 guard + 80]];
    candidate = Catch[Do[
        (* Form coefficients before rounding. The two conjugates can differ
           by hundreds of digits in magnitude. *)
        hpow = powers[hs[[k]], m - 1];
        cp = N[r . hpow, 150];
        Do[
            If[s^2 >= 4 (d + 1), Continue[]];
            v = powers[s, n - 1];
            den = (Rest[cp] Range[n]) . v;
            If[! TrueQ[Abs[den] > 0], Continue[]];
            cos = v . (t[[2 l + 1]] . hpow)/den;
            If[Abs[cos + N[2 Cos[Pi/d], 120]] < 10^-15, Throw[{k, hs[[k]], s}, tag]],
            {s, SortBy[x /. NSolve[cp . powers[x, n] == 0, x, Reals, WorkingPrecision -> 120], Abs]}
        ],
        {k, Length[hs]}
    ], tag];
    checkSIC[ListQ[candidate], "Embedding"];
    {i, h0, s0} = candidate;
    interval[y_, p_] := Interval[(Floor[y 10^p] + {-1, 2})/10^p];
    hb = interval[h0, 3 guard];
    cp = r . powers[h0, m - 1];
    Do[
        s0 = SetPrecision[s0, 2 guard + 30];
        v = powers[s0, n];
        s0 -= (cp . v)/((Rest[cp] Range[n]) . Most[v]),
        {Ceiling[Log2[guard]]}
    ];
    sb = interval[s0, guard];
    checkSIC[CountRoots[poly, {u, Min[hb], Max[hb]}] == 1 &&
        CountRoots[poly, {u, -Infinity, Min[hb]}] == i - 1, "BaseRoot"];
    hpow = powers[hb, m - 1];
    cp = r . hpow;
    checkSIC[Max[(cp . powers[Min[sb], n]) (cp . powers[Max[sb], n])] < 0 &&
        Max[sb^2] < 4 (d + 1), "TraceRoot"];
    v = powers[sb, n - 1];
    iv = encloseValues[Prepend[t, Rest[r] Range[n]], Flatten[Outer[Times, v, hpow]], 3 guard];
    den = First[iv];
    checkSIC[Min[Abs[den]] > 0, "Derivative"];
    iv = Rest[iv]/den;
    cos = iv[[2 l + 1]];
    checkSIC[Min[cos] > -2 && Max[cos] < -2 + 20/d^2, "Phase"];
    {i, Take[iv, l], iv[[l + 1 ;; 2 l]]}
]

(* Every trace polynomial splits into the real linear factors computed
   above. Disjoint intervals order all its roots and identify each label.
   The sign of B fixes the imaginary part for y-J/y on the positive
   imaginary axis. *)
liveOverlaps[d_, f_, classes_, {i_, a_, b_}] := Module[
    {fp, real, signs, values, order, poly, ids, roots, m = Length[f] - 1},
    fp = Function[Evaluate[f . powers[Slot[1], m]]];
    real = ConstantArray[Missing[], Length[a]];
    signs = Map[Which[Max[#] < 0, 1, Min[#] > 0, -1, True, 0] &, b];
    Do[
        ids = First[class];
        values = Sign[ids] a[[Abs[ids]]];
        order = Ordering[Min /@ values];
        checkSIC[And @@ MapThread[Less, {Most[Max /@ values[[order]]], Rest[Min /@ values[[order]]]}], "RootOrder"];
        poly = Function[Evaluate[Expand[(Last[class] . powers[Slot[1], m - 1]) . powers[Slot[2], Length[ids]]]]];
        roots = Table[Root[{fp, poly}, {i, j}], {j, Length[ids]}];
        MapThread[(real[[Abs[#1]]] = Sign[#1] #2) &, {ids[[order]], roots}],
        {class, classes}
    ];
    checkSIC[VectorQ[real, NumericQ], "IncompleteOrbit"];
    (real + I signs Sqrt[4 (d + 1) - real^2])/2
]

weylProjector[d_, rep_, v_] := Module[{z, omega},
    z = Association[Flatten[Table[
        orbitRules[d, sign rep[[i]], If[sign == 1, v[[i]], Conjugate[v[[i]]]]],
        {i, Length[rep]}, {sign, {-1, 1}}
    ]], {0, 0} -> d + 1];
    omega = Exp[Pi I (d + 1) Range[0, period[d] - 1]/d];
    Table[
        Total[Table[extend[d, z, {row - col, j}] omega[[1 + Mod[(row + col) j, period[d]]]], {j, 0, d - 1}]]/(d (d + 1)),
        {row, 0, d - 1}, {col, 0, d - 1}
    ]
]

checkSIC[test_, stage_] := If[! TrueQ[test], Throw[Failure["SICConstruction", <|"Stage" -> stage|>], starkSICProjector]]

(* Keep the compressed certificate independent of any orbit or Kraus
   tensor. R and T are relative polynomials in s over the power basis
   of h. Candidate generation is deliberately separate from proof. *)
starkSICCertificate[d_Integer /; d >= 5, precision_: Automatic] := Catch[Module[
    {rep = pairs[d], digits = Replace[precision, Automatic :> Max[160, Ceiling[14 d^2/5]]]},
    interpolateGhost[d, rep, units[d, rep], vectorGhost[d, digits + 90], digits]
], starkSICProjector]

physicalEmbedding[d_, data_, rep_] := With[{place = embedding[d, data, Length[rep]]},
    Do[If[Mod[2 rep[[i]], d] =!= {0, 0},
        checkSIC[Min[Abs[place[[3, i]]]] > 0, "ImaginarySign"]], {i, Length[rep]}];
    place
]

verifyStarkSICCertificate[d_Integer /; d >= 4, data_] := Catch[Module[
    {rep = pairs[d], f, r, t, info, place, real, signs, v, p, l, width},
    checkSIC[MatchQ[data, {_List, _List, _List}], "Data"];
    {f, r, t} = data;
    l = Length[rep];
    checkSIC[Length[f] > 1 && Last[f] === 1 && VectorQ[f, IntegerQ] &&
        Length[r] > 1 && Dimensions[r] === {Length[r], Length[f] - 1} &&
        Dimensions[t] === {2 l + Floor[period[d]/2], Length[r] - 1, Length[f] - 1} &&
        AllTrue[Flatten[{r, t}], MatchQ[#, _Integer | _Rational] &], "Data"];
    info = certifySplit[d, rep, data];
    place = physicalEmbedding[d, data, rep];
    (* Only the preview is numerical. Each interval encloses an exact
       trace. The corresponding sign and norm determine its overlap. *)
    width = Max[(Max[#] - Min[#]) & /@ place[[2]]];
    checkSIC[width < 10^-45, "TraceEnclosure"];
    real = N[(Min[#] + Max[#])/2 & /@ place[[2]], 80];
    signs = Map[Which[Max[#] < 0, 1, Min[#] > 0, -1, True, 0] &, place[[3]]];
    v = (real + I signs Sqrt[4 (d + 1) - real^2])/2;
    p = N[weylProjector[d, rep, v], 55];
    <|"Prime" -> info[[1]], "ModulusDigits" -> info[[2]], "Branches" -> info[[3]],
      "TraceWidth" -> N[width, 8], "ProjectorPreview" -> p|>
], starkSICProjector]

starkSICGhostResidual[d_Integer /; d >= 5, digits_Integer?Positive] := Catch[
    With[{z = ghostOverlaps[d, vectorSeed[d, digits], digits + 35]},
        (* Measure the discrepancy of the stored approximations. Otherwise
           Max can report the first inexact zero after cancellation. *)
        <|"Dimension" -> d, "Residual" -> N[ghostResidual[d, Map[SetPrecision[#, 2 digits + 70] &, z]], 8],
          "MinimumPrecision" -> Min[Precision /@ Values[z]]|>
    ], starkSICProjector
]

starkSICProjector[d_Integer /; d >= 5, precision_] := Catch[Module[
    {rep = pairs[d], data = starkSICCertificate[d, precision], classes, place, v},
    If[FailureQ[data], Return[data]];
    classes = certify[d, rep, units[d, rep], data];
    place = physicalEmbedding[d, data, rep];
    v = liveOverlaps[d, First[data], classes, place];
    weylProjector[d, rep, v]
], starkSICProjector]
