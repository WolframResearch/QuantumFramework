(* Exact 9 by 3 construction. See the appendix of paper/companion54.tex. *)
If[Length[$ScriptCommandLine] > 2, Exit[2]];
dir = DirectoryName[$InputFileName];
If[Get[FileNameJoin[{dir, "frames54.wl"}]] === $Failed, Exit[1]];
height[tr_] := weights . Abs[tr]
batch[lo_, hi_] := Module[{rows, vals, z, m, f, g, part, q, rowsum, phase, nu, oddpart},
    oddpart = odd[[lo ;; hi]];
    rows = Table[
        z = frames[[Ceiling[j/9], 3]];
        part = groups[[j, 3]];
        vals = Table[
            m = maps[[p[[3]], All, 3 + lo ;; 3 + hi]];
            f = z[[m[[1]]]] m[[2]];
            g = z[[m[[3]]]] m[[4]];
            phase = 1 + (p[[2]] - 1) oddpart;
            nu = red[p[[1]] phase];
            Join[red[(f + g) phase], red[(f - g) nu]],
            {p, part}
        ];
        red[Flatten[Transpose[vals] . groups[[j, 2]]]],
        {j, 72}
    ];
    q = Partition[height[project[rows]], 27];
    rowsum = Map[Max, Transpose[#]] & /@ Partition[q, hi - lo + 1];
    rowsum
]
reduction[low_] := Module[{n = Length[low], w},
    w = ConstantArray[h^(n - 1), n];
    Do[AppendTo[w, Ceiling[low . Take[w, -n]/h]], {n - 1}];
    w
]
finish[heights_, ab_] := Module[{f, g, w, l, r, wx, wy, limit},
    f = Append[heights[[1 ;; 9]], h];
    g = Append[heights[[10 ;; 12]], h];
    w = Last[heights] + 15 h;
    l = (4 w (1 + First[#]) (1 + Last[#]) f[[2 + First[#]]] g[[2 + Last[#]]] &) /@ indices;
    r = MapThread[Max, {55 l, 2 (h w First[ab] + h^2 Last[ab])}];
    wx = reduction[Most[f]];
    wy = reduction[Most[g]];
    limit = Total[Flatten[Table[
        With[{idx = indices[[i]] + indices[[j]] + 1},
            4 (2916 r[[i]] r[[j]] + 2970 l[[i]] r[[j]]) wx[[First[idx]]] wy[[Last[idx]]]
        ], {i, 27}, {j, 27}]]];
    Print[{"Exact upper bound", limit}];
    require[limit < modulus, "Bound"]
]
(* Exact rational enclosure for a real place. If beta=2 Cos[2 Pi/27],
   C9(beta)=-1. A root between 1.94 and 1.95 suffices. *)
checkPlace[coord_] := Module[{scale = 10^80, a, b, q, first, last, mid, step, vals, c, t},
    step[u_] := u^9 - 9 u^7 + 27 u^5 - 30 u^3 + 9 u + 1;
    first = 194/100; last = 195/100;
    require[step[first] step[last] < 0, "Cosine bracket"];
    Do[mid = (first + last)/2;
        If[step[first] step[mid] < 0, last = mid, first = mid],
        {280}
    ];
    require[step[first] step[last] < 0, "Cosine root"];
    (* Use a common fixed-point scale. With |beta|<2, errors in the
       recurrence for C_i are below 4^(i+1)/scale, including rounding.
       Each square-root product is rounded directly to the same grid. *)
    a = Floor[first scale];
    c = {2 scale, a};
    Do[AppendTo[c, Floor[a Last[c]/scale] - c[[-2]]], {12}];
    c[[1]] = scale;
    vals = Flatten[Table[If[Divisible[n, 33], -1, 1] Quotient[2805, n] Floor[Sqrt[n scale^2]] c, {n, divs}]];
    t = Abs[vals . coord] + Total[Abs[coord]] 2805 60 4^15 scale;
    require[t^2 < 220 h^2 scale^4, "Physical sign"]
]
MemoryConstrained[Block[{$AllowInternet = False},
    loadFrames[If[Length[$ScriptCommandLine] == 2, Last[$ScriptCommandLine], FileNameJoin[{dir, "frames54.json.gz"}]]];
    tr = project[groups[[All, 1]]];
    heights = height[tr];
    checkPlace[tr[[All, -1]]];
    Print[{"Field and polynomial heights", IntegerLength /@ heights}];
    ab = ConstantArray[0, {2, 27}];
    Do[
        timing = First[AbsoluteTiming[vals = batch[i, Min[487, i + 9]];]];
        ab = MapThread[Max, {ab, vals}, 2];
        If[Mod[i, 100] == 1, Print[{i, timing, IntegerLength[Max[ab]]}]],
        {i, 1, 487, 10}
    ];
    finish[heights, ab];
    Print["PASS verify54"]
], 670000000, Exit[1]]
