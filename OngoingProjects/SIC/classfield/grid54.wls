(* The field presentation is checked separately by ray54.gp. Check its
   maps to the SIC grid and distinguish the four primitive elements. *)
dir = DirectoryName[$InputFileName];
If[Get[FileNameJoin[{ParentDirectory[dir], "frames54.wl"}]] === $Failed, Exit[1]];

equations[r_] := {
    {43180 r, 1737180, -11601 r, -448596, 747 r, 32589, 3 r, -459, 0, 1},
    {18 r - 952, 3 r - 183, 0, 1}
}

evaluate[f_, a_] := Fold[red[a #1 + #2] &, 0, Reverse[f]]

(* Sort before Hensel lifting. The permutations refer to that order. *)
roots[f_] := roots[f] = Module[{v, factors, rs, df, a},
    factors = Rest[FactorList[f . v^Range[0, Length[f] - 1], Modulus -> prime]];
    require[Length[factors] == Length[f] - 1 &&
        AllTrue[factors, Last[#] == 1 && Exponent[First[#], v] == 1 &], "Simple split"];
    rs = Sort[Mod[(-Coefficient[#, v, 0] PowerMod[Coefficient[#, v], -1, prime] &) /@
        factors[[All, 1]], prime]];
    df = Range[Length[f] - 1] Rest[f];
    Table[
        a = b;
        Do[a = red[a - evaluate[f, a] inv[evaluate[df, a]]], {6}];
        require[evaluate[f, a] == 0 && Mod[a, prime] == b, "Hensel lift"];
        a,
        {b, rs}
    ]
]
numerator[xs_, perm_, f_] := (
    require[Sort[perm] === Range[0, Length[xs] - 1], "Permutation"];
    red[xs . lagrange[roots[f]][[1 + perm]]]
)

radicals = {1, r5, r17, r5 r17, r33, r5 r33, r17 r33, r5 r17 r33};
minimal = w^9 - 9 w^7 + 27 w^5 - 30 w^3 + 9 w + 1;
cosines = {2, w};
Do[AppendTo[cosines, PolynomialRemainder[w Last[cosines] - cosines[[-2]], minimal, w]], {12}];
cosines[[1]] = 1;
lift[column_] := Expand[(radicals Quotient[2805, divs]) . Partition[column, 14] . cosines]

(* Work in the quotient ring over Q. All moduli are monic. *)
reduceBase[v_] := Fold[Expand[PolynomialRemainder[#1, First[#2], Last[#2]]] &, Expand[v],
    {{r5^2 - 5, r5}, {r17^2 - 17, r17}, {r33^2 - 33, r33}, {minimal, w}}]

checkMap[f_, grid_, num_] := Module[{a, polyA, den, image, multiply, power = 1, residual = h},
    polyA = f . a^Range[0, Length[f] - 1];
    den = h D[polyA, a];
    image = num . a^Range[0, Length[num] - 1];
    multiply[u_, v_] := reduceBase[PolynomialRemainder[Expand[u v], polyA, a]];
    Do[
        power = multiply[power, den];
        residual = multiply[residual, image] + multiply[coef, power],
        {coef, Reverse[grid]}
    ];
    require[Expand[residual] === 0, {"Polynomial map", Length[num]}]
]

checkSquare[t_, c_] := Module[{u, delta, r = Last[radicals], s},
    u = {2035, -891, -495, 231, 365, -157, -85, 37} . radicals/8;
    delta = reduceBase[u^2 - 220];
    s = {208055015437500 + 3928363312500 r, -2158263916875 - 40751060625 r,
        6191119275 + 116895075 r, -4144305 - 78265 r, 2};
    require[Fold[reduceBase[delta #1 + #2] &, Reverse[s]] === 0, "Quadratic generator"];
    require[c =!= 0 && reduceBase[(t^2 - 220 h^2) delta - c^2] === 0, "Quadratic map"]
]

(* Signed transported overlap at a label. *)
overlap[z_, {u_, v_}, {a_, b_}] := With[{i = u a - v b, j = v a + (u - 53 v) b},
    sg[i, j] z[[key[i, j]]]
]

gridRow[j_, perms_] := Module[{frame = frames[[Ceiling[j/9]]], coeff, pts, xs, ys, f, g, cross, z},
    {coeff, pts, xs, ys} = groups[[j, {1, 3, 4, 5}]];
    {f, g} = equations[First[frame]];
    z = Last[frame];
    cross = Table[With[{unit = units[[Last[p]]]},
        red[First[p] (overlap[z, unit, {18, 0}] - overlap[z, unit, {-18, 0}])]], {p, pts}];
    require[SameQ @@ cross, "Constant cross term"];
    Join[coeff, {First[cross]}, numerator[xs, First[perms], f], numerator[ys, Last[perms], g]]
]

distinguish[] := Module[{n = prime^2, rows, counts, unit, row, phase, rho, a},
    rows = Catenate[Table[With[{k = frames[[Ceiling[j/9], 2]], z = frames[[Ceiling[j/9], 3]]},
        Catenate[Table[
            unit = units[[Last[pt]]];
            phase = PowerMod[tau, Mod[k norm[unit], 108], n];
            require[Mod[phase + PowerMod[phase, -1, n] - pt[[2]], n] == 0, "Phase"];
            Flatten[Table[
                row = Mod[overlap[z, sign unit, {1, Range[0, 53]}], n];
                a = coef First[row];
                rho = coef root;
                Mod[{a^2, a, coef row . PowerMod[rho, Range[0, 53], n], rho + a^2}, n],
                {sign, {1, -1}}, {coef, {1, -1}}, {root, {phase, PowerMod[phase, -1, n]}}
            ], 2],
            {pt, groups[[j, 3]]}
        ]]
    ], {j, 72}]];
    counts = Length[DeleteDuplicates[#]] & /@ Transpose[rows];
    Print[{"Distinct residues", counts}];
    require[counts === {3888, 7776, 15552, 15552}, "Primitive elements"]
]

MemoryConstrained[Block[{$AllowInternet = False},
    witness = FileNameJoin[{ParentDirectory[dir], "frames54.json.gz"}];
    require[FileHash[witness, "SHA256", "HexString"] ===
        "a3a5c7b764a601ac1d326cbf9301cbfe482dc88f0a880c75dca2abc71a812bd0", "Witness"];
    loadFrames[witness];
    permutations = Import[FileNameJoin[{dir, "maps54.json"}], "RawJSON"];
    require[Length[permutations] == 72 && AllTrue[permutations, Length[#] == 2 &], "Map count"];
    columns = lift /@ Transpose[project[Table[gridRow[j, permutations[[j]]], {j, 72}]]];
    checkSquare[columns[[13]], columns[[14]]];
    {f, g} = equations[Last[radicals]];
    checkMap[f, columns[[1 ;; 9]], columns[[15 ;; 23]]];
    checkMap[g, columns[[10 ;; 12]], columns[[24 ;; 26]]];
    distinguish[];
    Print["PASS grid54"]
], 1050000000, Exit[1]]
