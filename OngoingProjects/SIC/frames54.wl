(* Shared exact frame and product-grid checks for verify54.wls and classfield/grid54.wls. *)
require[x_, err_] := If[! TrueQ[x], Print[{"Failure", err}]; Exit[1]]
prime = 5191129;
modulus = prime^64;
h = 8 27 2805;
divs = {1, 5, 17, 85, 33, 165, 561, 2805};
indices = Tuples[{Range[0, 8], Range[0, 2]}];
cosets = {1, 2, 4, 5, 7, 8, 10, 11, 13};
red[x_] := Mod[x, modulus]
inv[x_] := PowerMod[x, -1, modulus]
rt[n_] := Module[{a = Min[PowerModList[n, 1/2, prime]]},
    Do[a = red[a - (a^2 - n) inv[2 a]], {6}];
    require[red[a^2] == n, "Radical"];
    a
]
turn[{x_, y_}] := {53 x - y, x}
norm[{x_, y_}] := x^2 - 53 x y + y^2
canonical[g_] := With[{o = NestList[turn, g, 2]}, First[Sort[Mod[Join[o, -o], 54]]]]
key[x_, y_] := 1 + 54 Mod[x, 54] + Mod[y, 54]
sg[x_, y_] := 1 - 2 Mod[x Quotient[y, 54] + y Quotient[x, 54], 2]
(* Transform all labels by one unit, retaining the displacement signs. *)
images[{u_, v_}] := Module[{a, b},
    a = u ls - v rs;
    b = v ls + (u - 53 v) rs;
    {key[a, b], sg[a, b], key[-a, -b], sg[-a, -b]}
]
prepare[] := Module[{r, c, a, b, base, signs, angles},
    points = Rest[Tuples[Range[0, 53], 2]];
    labels = Select[points, canonical[#] === # &];
    units = Select[labels, CoprimeQ[norm[#], 108] &];
    require[Length[labels] == 487 && Length[units] == 243, "Orbits"];
    {ls, rs} = Transpose[labels];
    odd = Mod[ls + rs + ls rs, 2];
    ls = Join[{2, 9, 6}, ls];
    rs = Join[{0, 0, 6}, rs];
    maps = images /@ units;
    {r, c} = Transpose[points];
    id = key[r, c];
    neg = key[-r, -c];
    negSign = sg[-r, -c];
    rot = key[53 r - c, r];
    rotSign = sg[53 r - c, r];
    slots = Flatten[Table[1 + 108 Mod[a - b, 54] + Mod[a + b + If[a < b, 54, 0], 108],
        {a, 0, 53}, {b, 0, 53}]];
    base = {rt[5], rt[17], red[frames[[1, 1]] inv[rt[5] rt[17]]]};
    require[red[base^2] === {5, 17, 33}, "Quadratic places"];
    signs = {{1,1,1},{-1,-1,1},{-1,1,-1},{1,-1,-1},{1,-1,1},{-1,-1,-1},{-1,1,1},{1,1,-1}};
    places = Table[With[{x = base s}, {a, b, c} = x; red[{1, a, b, a b, c, a c, b c, a b c}]], {s, signs}];
    require[places[[All, 8]] === frames[[All, 1]] && Length[DeleteDuplicates[places]] == 8, "Sign table"];
    angles = Table[PowerMod[tau, 4 k, modulus], {k, 0, 26}];
    cosTransform = Table[red[angles[[1 + Mod[k u, 27]]] + angles[[1 + Mod[-k u, 27]]]],
        {k, 0, 13}, {u, cosets}];
    transform = red[KroneckerProduct[Transpose[places], cosTransform]];
    require[Dimensions[transform] === {112, 72}, "Transform"];
    weights = Flatten[ConstantArray[2 Quotient[2805, #] (Floor[Sqrt[#]] + 1), 14] & /@ divs]
]
verify[{place_, k_, z_}] := Module[{pow, ft, entries, p},
    require[Length[z] == 2916 && VectorQ[z, IntegerQ] && First[z] == 55 && CoprimeQ[k, 108], "Frame"];
    require[Max[red[z[[id]] z[[neg]] negSign - 55]] == 0, "Norms"];
    require[Max[red[z[[id]] - z[[rot]] rotSign]] == 0, "Symmetry"];
    pow = Table[PowerMod[tau, Mod[k b, 108], modulus], {b, 0, 107}];
    ft = Table[pow[[1 + Mod[b j, 108]]], {b, 0, 53}, {j, 0, 107}];
    entries = red[Flatten[Partition[z, 54] . ft]];
    p = Partition[entries[[slots]], 54];
    require[red[Tr[p]] == 2970 && Max[red[p . p - 2970 p]] == 0, "Idempotence"]
]
poly[xs_] := Fold[red[Append[-#2 #1, 0] + Prepend[#1, 0]] &, {1}, xs]
lagrange[xs_] := Table[poly[Delete[xs, i]], {i, Length[xs]}]
grid[rows_] := Module[{x, y, t, eta, sorted},
    sorted = Sort[rows];
    {x, y, t, eta} = Transpose[sorted[[All, 1 ;; 4]]];
    require[Length[DeleteDuplicates[t]] == 1 && Min[Mod[eta, prime]] > 0 &&
        Max[red[eta^2 - t^2 + 220]] == 0, "Imaginary coordinate"];
    x = DeleteDuplicates[x]; y = DeleteDuplicates[y];
    require[Length[DeleteDuplicates[Mod[x, prime]]] == 9 && Length[DeleteDuplicates[Mod[y, prime]]] == 3 &&
        sorted[[All, {1, 2}]] === Tuples[{x, y}], "Cartesian product"];
    {Join[Most[poly[x]], Most[poly[y]], {First[t]}],
        red[KroneckerProduct[lagrange[x], lagrange[y]]], sorted[[All, 4 ;; 6]], x, y}
]
grids[{place_, k_, z_}] := Module[{groups, e, c, f, g, rows, info},
    rows = Table[
        e = Mod[k norm[units[[i]]], 108];
        c = red[PowerMod[tau, e, modulus] + PowerMod[tau, 108 - e, modulus]];
        require[Mod[c, prime] != 0, "Nonunit cosine"];
        info = maps[[i, All, 1 ;; 3]];
        f = z[[info[[1]]]] info[[2]];
        g = z[[info[[3]]]] info[[4]];
        Join[{Min[Mod[e, 27], Mod[-e, 27]]},
            red[{f[[1]] + g[[1]], c (f[[2]] + g[[2]]), f[[3]] + g[[3]], f[[3]] - g[[3]], c, i}]],
        {i, 243}
    ];
    groups = GatherBy[Sort[rows], First];
    require[groups[[All, 1, 1]] === cosets && (Length /@ groups) === ConstantArray[27, 9], "Phase groups"];
    grid /@ groups[[All, All, 2 ;;]]
]
project[mat_] := red[transform . mat + Quotient[modulus, 2]] - Quotient[modulus, 2]

loadFrames[file_] := Module[{input},
    {input, tau, frames} = If[FileExtension[file] === "gz",
        Import[file, {"GZIP", "RawJSON"}], Import[file, "RawJSON"]];
    require[input == modulus && PrimeQ[prime] && Length[frames] == 8 &&
        PowerMod[tau, 54, modulus] == modulus - 1 && PowerMod[tau, 36, prime] != 1, "Modulus"];
    prepare[];
    Scan[verify, frames];
    groups = Catenate[grids /@ frames];
    require[Length[groups] == 72, "Grid count"]
]
