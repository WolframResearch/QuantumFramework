(* Package side of the matching comparison: for one and two rounds at p = 3/1000, the
   matching graph's edges and the decision on every detector pattern, as JSON in out/.
   With two rounds one fault can fire three detectors, so the approximate graph is asked for,
   which takes the X part and the Z part of a fault as independent. *)
PacletDirectoryLoad[FileNameJoin[{Directory[], "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Get[FileNameJoin[{Directory[], "OngoingProjects", "QEC", "QECCore", "QECCore.wl"}]];
Needs["Wolfram`QuantumFramework`QEC`"];
scope = "Wolfram`QuantumFramework`QEC`PackageScope`";
matching = {"Matching", "Approximate" -> True};
say[x___] := WriteString[$Output, x, "\n"];
here = FileNameJoin[{Directory[], "OngoingProjects", "QEC", "StimCrossCheck"}];
If[! DirectoryQ[FileNameJoin[{here, "matching", "out"}]], CreateDirectory[FileNameJoin[{here, "matching", "out"}]]];
Scan[
    Function[r, Module[{dem, a, m, nd, edges, dec, parts, ok, rate},
        dem = QECCircuit[File[FileNameJoin[{here, "import", "memory-d3-r" <> ToString[r] <> ".stim"}]], 3/1000 -> 3/1000]["DetectorModel"];
        a = First[dem];
        parts = a["PauliParts"];
        ok = Mod[parts["X"][[1]] + parts["Z"][[1]], 2] === a["DetectorMatrix"] && Mod[parts["X"][[2]] + parts["Z"][[2]], 2] === a["ObservableMatrix"];
        say["r=", r, " parts add to the response: ", ok];
        m = Symbol[scope <> "demMatching"][a, True];
        nd = a["Detectors"];
        say["r=", r, " edges ", Length[m["Edges"]], " dropped ", m["DroppedMechanisms"], " ambiguous ", m["AmbiguousEdges"]];
        edges = KeyValueMap[{#1[[1]] - 1, If[#1[[2]] === nd + 1, -1, #1[[2]] - 1], #2["Observable"], #2["Probability"]} &, m["Edges"]];
        dec = Lookup[Symbol[scope <> "decoderLookup"][Symbol[scope <> "matchingLookup"][m], Range[0, 2^nd - 1]], Range[0, 2^nd - 1], -1];
        rate = N[dem["LogicalErrorRate", matching], 16];
        Export[FileNameJoin[{here, "matching", "out", "package-r" <> ToString[r] <> ".json"}],
            <|"edges" -> edges, "decisions" -> dec, "rate" -> rate|>, "RawJSON"];
        say["r=", r, " matching rate at 3/1000: ", NumberForm[rate, 13]]
    ]],
    {1, 2}
];
