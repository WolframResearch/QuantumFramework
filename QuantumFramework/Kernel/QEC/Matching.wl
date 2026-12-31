(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[matchingLookup]
PackageScope[decoderLookup]
PackageScope[demMatching]
PackageScope[demMatchingGraph]
PackageScope[matchingDecodeIndices]
PackageScope[matchingDecodeKey]
PackageScope[matchingFromMechanisms]
PackageScope[matchingEdgePairs]
PackageScope[matchingGraph]


(* MINIMUM-WEIGHT PERFECT MATCHING (Got26 sec. 17.2.1-17.2.2; Dennis, Kitaev, Landahl, Preskill,
   J. Math.  Phys. 43, 4452 (2002); Edmonds, Can. J. Math. 17, 449 (1965); Higgott, ACM TQC 3, 16
   (2022)).

   THE GRAPH.  Detectors are nodes and errors that flip two of them are edges.  An error that
   flips one is an edge to a boundary node.  The errors that explain a record are paths that pair
   the fired detectors or send them to the boundary.  With independent errors of probability p_e
   the most probable set minimizes Sum_e w_e, w_e = log((1 - p_e)/p_e).  That is a perfect
   matching of minimum weight on the complete graph of the fired detectors, weighted by the
   lengths of the shortest paths.  FindIndependentEdgeSet gives the perfect matching of maximum
   weight, so it is used with the weights C - w (tested against brute force).  Each fired
   detector has its own copy of the boundary, and the copies are joined at weight 0, so any
   number of them can go there.  If every distance is finite the graph depends only on the number
   of fired detectors and is built once for each number.

   WHERE THE EDGES COME FROM.  Matching finds the most probable set of faults if
   - the outcomes of each location have the same joint law as independent faults
     (independentFaults), and
   - each of these faults fires at most two detectors.  A parity that rejects the run counts as a
     detector that was observed as 0, since two faults can cancel at it.
   Otherwise it is refused, unless {"Matching", "Approximate" -> True} is given
   (approximateFaults).  Then each fault is split into its X part and its Z part, which are
   treated as independent, as in Stim's decompose_errors.  A part that fires more than two
   detectors is taken apart into edges of the graph whose observables XOR to its own, or is
   dropped and counted.  Faults that reject the run by themselves are left out.

   Faults with the same flips are one fault, present when an odd number of them is.  One that is
   more probable than not is taken as present: its flips are added to the observation, and its
   weight is that of leaving it out.  Of two faults with the same detectors and different
   observables the more probable one is kept.  Symbolic rates are read at $QECDecoderProbeRate,
   because a matching needs numbers.

   The syndromes are decoded when they are asked for, and the paths found are remembered. *)

QECDecoder::matchcircuit = "Matching splits each fault into its X and Z parts, and this model carries neither a code nor the responses of the parts. Use \"MaximumLikelihood\", {\"MaximumLikelihood\", p0} or a decoder table for it.";
QECDecoder::notgraphlike = "Matching finds the most likely set of faults only if the faults are independent and each fires at most two detectors. `1`. Use the default, the most probable class, or accept an approximation with {\"Matching\", \"Approximate\" -> True}.";


(* ---- building the graph ---- *)

edgeKeyFor[dets_List, boundary_Integer] := If[Length[dets] === 1, {First[dets], boundary}, Sort[dets]]

(* the logarithm of the odds against an edge being flipped, from {even, odd}; an edge flipped
   half of the time costs next to nothing *)
edgeWeight[parity_] := edgeWeight @@ inDecimals[MachinePrecision][parity]
edgeWeight[even_, odd_] := If[odd > 1/2 - 10^-15, Log[(1/2 + 10^-15) / (1/2 - 10^-15)], Log[even / Max[odd, 10^-300]]]

(* The graph from mechanisms {detector indices, observable key, probability, payload, location,
   outcome}, or Missing with the condition that fails.  The payload is what the edge contributes
   to a correction: a symplectic vector for perfect checks, 0 where only the observable is ever
   reported.  The outcome names which of the exclusive outcomes of the location it is; a mechanism
   given without both is a location of its own.  The last `rejecting` detectors are the parities
   that were observed as 0. *)
matchingFromMechanisms[nd_Integer, mechs_List, approximate_ : False, rejecting_Integer : 0] := With[
    {boundary = nd + rejecting + 1, live = MapIndexed[withLocation, Select[mechs, TrueQ[#[[3]] > 0] &]]},
    Replace[If[approximate, approximateFaults[live, boundary], Catch[{independentFaults[live], 0}, "matching"]], {faults_List, dropped_} :> With[
        {merged = mergedFaults[faults]},
        {present = Select[merged, Last[#[[3]]] > 1/2 &], edges = matchingEdges[merged, boundary]},
        {graph = Graph[Range[boundary], UndirectedEdge @@@ Keys[edges], EdgeWeight -> (edgeWeight[#["Parity"]] & /@ Values[edges])]},
        <|
            "Detectors" -> nd, "Boundary" -> boundary, "Graph" -> graph, "Edges" -> (MapAt[N, KeyDrop[#, {"Labels", "Parity"}], "Probability"] & /@ edges),
            "Distances" -> GraphDistanceMatrix[graph], "Paths" -> matchingPathCache[graph, edges],
            "Present" -> {oddOnes[Catenate[present[[All, 1]]]], BitXor @@ Prepend[present[[All, 2]], 0], BitXor @@ Prepend[present[[All, 4]], 0]},
            "DroppedMechanisms" -> dropped,
            "AmbiguousEdges" -> Count[edges, e_ /; e["Labels"] > 1]
        |>
    ]]
]

withLocation[mech_List, {i_Integer}] := If[Length[mech] >= 6, mech, Join[Take[mech, 4], {{"Own", i}, {"Own", i}}]]

oddOnes[items_List] := Cases[Tally[items], {x_, _ ? OddQ} :> x]


(* INDEPENDENT FAULTS IN PLACE OF EXCLUSIVE ONES, {detectors, observable, {1 - q, q}, payload}.  The
   outcomes of a location span 2^k patterns of flips; the faults are these patterns, the one with
   coordinates t made of the outcomes in the basis that t names. *)
independentFaults[live_List] := With[
    {bits = BitLength[Max[0, live[[All, 2]]]]},
    {places = GatherBy[MapThread[Append, {live, 2^bits (Total[2^(# - 1)] & /@ live[[All, 1]]) + live[[All, 2]]}], #[[5]] &]},
    {spans = whtSpan[#[[All, 7]]] & /@ places},
    {laws = MapThread[
        With[{p = GroupBy[Transpose[{#1[[2]], #2[[All, 3]]}], First -> Last, Total]}, ReplacePart[Lookup[p, Range[0, 2^Length[#1[[1]]] - 1], 0], 1 -> 1 - Total[KeyDrop[p, 0]]]] &,
        {spans, places}]},
    {rates = AssociationMap[independentRates, DeleteDuplicates[laws]]},
    Catenate @ MapThread[
        Function[{place, basis, law}, With[
            {q = Replace[rates[law], None :> Throw[Missing["ExclusiveOutcomes", place[[1, 5]]], "matching"]],
             flips = Rest[Fold[Join[#1, BitXor[#1, #2]] &, {0}, basis]],
             payloads = Rest[Fold[Function[{sums, x}, Join[sums, BitXor[#, x] & /@ sums]], {0}, place[[FirstPosition[place[[All, 7]], #][[1]] & /@ basis, 4]]]]},
            MapThread[If[#2 === 0, Nothing, independentFault[demBitPositions[BitShiftRight[#1, bits]] + 1, BitAnd[#1, 2^bits - 1], #2, #3]] &, {flips, q, payloads}]]],
        {places, spans[[All, 1]], laws}]
]
independentFault[dets_List, _, _, _] /; Length[dets] > 2 := Throw[Missing["ManyDetectors", Length[dets]], "matching"]
independentFault[dets_List, obs_, q_, payload_] := {dets, obs, {1 - q, q}, payload}

(* The rates q[t] of independent faults, one for each nonzero string t of k bits, whose sum mod 2
   has the law v; None if there are none.  With the signs s[a, t] = (-1)^(a.t) and the mean values
   m = s.v, the faults obey m[a] = Product of 1 - 2 q[t] over the t with s[a, t] = -1, and so
   (1 - 2 q[t])^(2^(k - 1)) = Product of m[a]^-s[a, t] over the nonzero a.  The flips are counted from the
   most likely string, where every q is at most 1/2; its own fault is then present instead of absent. *)
independentRates[v_List] := With[
    {n = Length[v], top = First[Ordering[-N[v], 1]] - 1},
    {signs = 1 - 2 bitParity[Outer[BitAnd, Range[0, n - 1], Range[0, n - 1]]]},
    {means = Rest[signs . v[[BitXor[Range[0, n - 1], top] + 1]]]},
    If[ n > 2 && Min[means] <= 0, None, With[
        {powers = Replace[Times @@ (means^#) & /@ (-signs[[2 ;;, 2 ;;]]), x_ /; ! NumberQ[x] && PossibleZeroQ[x - 1] -> 1, {1}]},
        If[ Max[powers] > 1, None,
            If[top === 0, Identity, MapAt[1 - # &, top]][If[n === 2, (1 - powers) / 2, If[# === 1, 0, exactDigits[(1 - #^(2 / n)) / 2, 40]] & /@ powers]]]]]
]


(* THE APPROXIMATION: {the parts of the faults as if they were independent, how many had to be dropped}.
   One location's outcomes on the same edge and observable add, being exclusive. *)
approximateFaults[live_List, boundary_Integer] := With[
    {small = Select[live, Length[#[[1]]] <= 2 &], large = Select[live, Length[#[[1]]] > 2 &]},
    {edges = matchingEdges[mergedFaults[partsAsFaults[small]], boundary]},
    {parts = hyperDecompose[edges, boundary, #[[1]], #[[2]]] & /@ large},
    {partsAsFaults[Join[small, Catenate[MapThread[
        Function[{part, h}, If[FailureQ[part], {}, {DeleteCases[#[[1]], boundary], #[[2]], h[[3]], #[[3]], h[[5]], h[[6]]} & /@ part]],
        {parts, large}]]]], Count[parts, $Failed]}
]
partsAsFaults[pieces_List] := KeyValueMap[
    With[{s = Total[#2[[All, 3]]]}, {#1[[1]], #1[[2]], {1 - s, s}, likeliest[#2, #[[3]] &][[4]]}] &,
    GroupBy[outcomeParity[pieces], #[[{1, 2, 5}]] &]
]


(* Faults with the same flips as one fault, with the payload of the likeliest. *)
mergedFaults[faults_List] := KeyValueMap[
    {#1[[1]], #1[[2]], Fold[oddEvenStep, {1, 0}, #2[[All, 3]]], likeliest[#2, Last[#[[3]]] &][[4]]} &,
    GroupBy[faults, Take[#, 2] &]
]

(* One edge per detector pair, or detector and boundary: its more likely observable flip, and the
   number of flips there were.  The probability is that of the less likely of present and absent. *)
matchingEdges[faults_List, boundary_Integer] := Map[
    With[{best = likeliest[#, Min[#[[3]]] &]},
        <|"Observable" -> best[[2]], "Probability" -> Min[best[[3]]], "Parity" -> {Max[best[[3]]], Min[best[[3]]]}, "Payload" -> best[[4]], "Labels" -> Length[#]|>] &,
    GroupBy[Select[faults, First[#] =!= {} &], edgeKeyFor[First[#], boundary] &]
]

(* The first item whose probability f is the largest, by value and to the last digit given. *)
likeliest[items_List, f_] := With[{values = f /@ items}, {top = Max[values]},
    items[[First[FirstPosition[values, v_ /; TrueQ[v - top == 0], {1}, {1}, Heads -> False]]]]]

(* The pieces of each outcome, reduced modulo two: an edge it puts down an odd number of times is flipped
   once, with the sums of the observables and of the corrections.  What it puts down an even number of
   times fires no detector, but the observables can remain; together with its other undetected pieces that
   is one undetected flip. *)
outcomeParity[pieces_List] := With[{counts = Counts[pieces[[All, {6, 1}]]]}, KeyValueMap[
    Function[{key, group}, With[{obs = BitXor @@ group[[All, 2]]},
        If[key[[2]] === {} && obs === 0, Nothing, {key[[2]], obs, group[[1, 3]], BitXor @@ group[[All, 4]], group[[1, 5]], key[[1]]}]]],
    GroupBy[pieces, {#[[6]], If[OddQ[counts[#[[{6, 1}]]]], #[[1]], {}]} &]
]]

(* The detectors of a hyperedge as graph edges whose observables add up to its own:
   the first such set found, depth first, or $Failed.  Each is {edge, observable, payload}. *)
hyperDecompose[edges_Association, boundary_Integer, dets_List, obs_] := decomposeFrom[edges, boundary, obs, dets, {}]

decomposeFrom[_Association, _Integer, obs_, {}, acc_List] := If[BitXor @@ Append[acc[[All, 2]], 0] === obs, acc, $Failed]

decomposeFrom[edges_Association, boundary_Integer, obs_, rest_List, acc_List] := With[
    {d = First[rest]},
    (* the first detector goes to the boundary, or pairs with a later one *)
    {tries = Join[
        If[KeyExistsQ[edges, {d, boundary}], {{{d, boundary}, Rest[rest]}}, {}],
        If[KeyExistsQ[edges, Sort[{d, #}]], {Sort[{d, #}], DeleteCases[rest, d | #]}, Nothing] & /@ Rest[rest]
    ]},
    FirstCase[
        tries,
        t_ :> With[{r = decomposeFrom[edges, boundary, obs, t[[2]], Append[acc, {t[[1]], edges[t[[1]]]["Observable"], edges[t[[1]]]["Payload"]}]]},
            r /; ! FailureQ[r]
        ],
        $Failed
    ]
]

(* {observable, payload} of the shortest path between two nodes, worked out the
   first time it is asked for and remembered. *)
matchingPathCache[graph_Graph, edges_Association] := With[{c = Unique["matchingPath"]},
    c[u_, v_] := c[u, v] = With[{path = FindShortestPath[graph, u, v]},
        With[{steps = Sort /@ Partition[path, 2, 1]},
            {BitXor @@ Append[edges[#]["Observable"] & /@ steps, 0],
             If[steps === {}, 0, BitXor @@ (edges[#]["Payload"] & /@ steps)]}
        ]
    ];
    c
]


(* ---- decoding ---- *)

(* The lit detectors in, {observable key, payload} out, or Missing when no perfect
   matching exists (a lit detector with no path to anything).  The faults that are present from
   the start are taken out first and put back at the end. *)
matchingDecodeIndices[m_Association, lit_List] := With[{present = m["Present"]},
    Replace[matchedFaults[m, oddOnes[Join[lit, First[present]]]], pieces_List :> BitXor[pieces, Rest[present]]]]
matchedFaults[m_Association, {}] := {0, 0}

(* The edges of the auxiliary graph for k lit nodes, in a fixed order: lit to lit,
   each lit node to its own boundary copy, copy to copy.  The graph depends only on
   k, so it is built once per k and only the weights change from syndrome to
   syndrome. *)
matchingEdgePairs[k_Integer] := qecMemoKey[matchingEdgePairs[k]] = Join[
    Subsets[Range[k], {2}],
    Transpose[{Range[k], k + Range[k]}],
    Subsets[k + Range[k], {2}]
]
matchingGraph[k_Integer] := qecMemoKey[matchingGraph[k]] = Graph[Range[2 k], UndirectedEdge @@@ matchingEdgePairs[k]]

(* The weights are C - w with C above any total, so the matching is perfect and of
   minimum w; ties fall the same way as on a graph built with those weights. *)
matchedFaults[m_Association, lit_List] := With[
    {k = Length[lit], dist = m["Distances"], b = m["Boundary"]},
    With[{w = Join[
            Extract[dist[[lit, lit]], Subsets[Range[k], {2}]],
            dist[[lit, b]],
            ConstantArray[0, k (k - 1)/2]
        ]},
        If[ FreeQ[w, Infinity],
            matchingPieces[m, lit, FindIndependentEdgeSet[
                matchingGraph[k], EdgeWeight -> (1 + Total[w] - w)
            ]],
            matchingDecodeSparse[m, lit]
        ]
    ]
]

(* A lit detector with no path to some other node: only the finite pairs are edges,
   and a perfect matching may not exist. *)
matchingDecodeSparse[m_Association, lit_List] := Module[
    {k = Length[lit], dist = m["Distances"], b = m["Boundary"], pairs, big, matching},
    pairs = Join[
        {#, dist[[lit[[#[[1]]]], lit[[#[[2]]]]]]} & /@ Subsets[Range[k], {2}],
        {{#, k + #}, dist[[lit[[#]], b]]} & /@ Range[k],
        {k + #, 0} & /@ Subsets[Range[k], {2}]
    ];
    pairs = Select[pairs, NumericQ[#[[2]]] && #[[2]] < Infinity &];
    big = 1 + Total[pairs[[All, 2]]];
    matching = FindIndependentEdgeSet[
        Graph[Range[2 k], UndirectedEdge @@@ pairs[[All, 1]], EdgeWeight -> (big - pairs[[All, 2]])]
    ];
    matchingPieces[m, lit, matching]
]

(* A matching on the 2k vertices to {observable key, payload}, or Missing when it
   leaves a lit detector unmatched. *)
matchingPieces[m_Association, lit_List, matching_List] := Module[
    {k = Length[lit], b = m["Boundary"], pieces},
    If[Length[matching] < k, Return[Missing["UndecodableSyndrome"], Module]];
    pieces = Replace[List @@@ matching, {
        {i_, j_} /; i <= k && j <= k :> m["Paths"][lit[[i]], lit[[j]]],
        {i_, j_} /; i <= k :> m["Paths"][lit[[i]], b],
        {i_, j_} /; j <= k :> m["Paths"][lit[[j]], b],
        _ -> Nothing
    }, {1}];
    If[pieces === {}, {0, 0}, {BitXor @@ pieces[[All, 1]], BitXor @@ pieces[[All, 2]]}]
]

(* A syndrome or detector key -- the integer whose binary digits, most significant
   first, are the detector bits -- to the predicted observable key. *)
matchingDecodeKey[m_Missing, _] := m
matchingDecodeKey[m_Association, key_Integer] := Replace[
    matchingDecodeIndices[m, Flatten @ Position[IntegerDigits[key, 2, m["Detectors"]], 1]],
    {{obs_, _} :> obs}
]

(* The rate machinery reads decoders as key -> key associations.  A matching decoder
   is materialised only on the keys asked about; a key it cannot decode is left out,
   which the rate counts as a failure, exactly as for a table that does not cover it. *)
decoderLookup[d_Association, _] := d
decoderLookup[matchingLookup[m_Association], keys_List] :=
    DeleteMissing @ AssociationMap[matchingDecodeKey[m, #] &, DeleteDuplicates[keys]]




(* ---- the graph of an experiment ---- *)

(* The matching of a detector model, or the reason there is none. *)
demMatching[a_Association, approximate_ : False] := Which[
    ! referenceResolvedQ[a], decoderReference[a],
    approximate && ! KeyExistsQ[a, "Code"] && ! partsOfRowsQ[a], qecMessageFailure[QECDecoder::matchcircuit],
    True, Replace[demMatchingGraph[readTable[a, {"Matching", "Approximate" -> approximate}], approximate], {
        Missing["ManyDetectors", n_] :> qecMessageFailure[QECDecoder::notgraphlike, StringTemplate["Here one fault fires `1` of them"][n]],
        Missing["ExclusiveOutcomes", at_] :> qecMessageFailure[QECDecoder::notgraphlike, StringTemplate["Here the outcomes at `1` exclude each other, and no independent faults with probabilities below 1/2 do the same"][at]]}]
]

demMatchingGraph[a_Association, approximate_ : False] := qecMemoKey[demMatchingGraph[a, approximate]] = With[
    {keys = demRowKeys[a], p = probeProbabilities[a], heralds = Lookup[a, "Heralds", 0]},
    {mechs = MapThread[{Flatten[Position[#1, 1]], #2, #3, #4, #5, #6} &,
        {If[heralds > 0, Join[a["DetectorMatrix"], a["HeraldMatrix"], 2], a["DetectorMatrix"]], keys[[2]], p, dataErrors[a], a["Locations"], Range[Length[p]]}]},
    If[ approximate,
        matchingFromMechanisms[a["Detectors"], splitMechanisms[a, Pick[mechs, keys[[3]], 0]], True],
        matchingFromMechanisms[a["Detectors"], mechs, False, heralds]]
]

(* The type of the check behind each detector, for a CSS code whose checks are all read; None
   otherwise.  Detector (round, i) is check i, rounds major. *)
detectorTypes[a_Association] := If[
    KeyExistsQ[a, "Code"] && typedChecksQ[a["Code"]] && Lookup[a, "Results", "AllChecks"] === "AllChecks",
    codeCheckTypes[a["Code"]][[Mod[Lookup[a, "Read", Range[a["Detectors"]]], codeStabilizerCount[a["Code"]], 1]]],
    None]

(* What each fault does to the data, as a symplectic vector, where the checks are perfect and the
   correction is a Pauli; 0 where it is a flip of logical values. *)
dataErrors[a_Association] := If[KeyExistsQ[a, "Errors"],
    With[{n = a["Code"]["Qubits"]}, Function[faults, Mod[Total[
        Function[{q, xz}, ReplacePart[ConstantArray[0, 2 n], {q -> xz[[1]], n + q -> xz[[2]]}]] @@@ faults], 2]] /@ a["Errors"]],
    ConstantArray[0, Length[a["Probabilities"]]]
]

(* SPLITTING BY BASIS.  On a CSS code a fault's X part and Z part are seen by different
   checks: the X part trips Z-check detectors and flips the observables that read Zbar,
   the Z part trips X-check detectors and flips the ones that read Xbar.  A Y, or a
   two-qubit fault with both, is therefore two independent edges, not one edge between
   an X-check detector and a Z-check detector -- an edge like that is a shortcut the
   matching would take between two unrelated defects.  This is the decomposition Stim
   performs for PyMatching, done here from the detector's check type: detector
   (round, i) is check i, rounds major; the observable bits are the Xbar products first,
   then the Zbar ones, or those of the one readout that is scored.  A part that trips no
   detector but flips an observable is an undetectable logical flip.  It is no edge of the graph,
   and it is taken as present if it is more probable than not.  A part that does neither is left out. *)
splitByBasis[mech_List, zCheckQ_List, {xMask_Integer, zMask_Integer}] :=
    Select[
        {
            (* the X part: Z-check detectors, the Zbar bits *)
            Join[{Select[mech[[1]], zCheckQ[[#]] &], BitAnd[mech[[2]], zMask], mech[[3]], onHalf[mech[[4]], {1, 0}]}, Drop[mech, 4]],
            (* the Z part: X-check detectors, the Xbar bits *)
            Join[{Select[mech[[1]], ! zCheckQ[[#]] &], BitAnd[mech[[2]], xMask], mech[[3]], onHalf[mech[[4]], {0, 1}]}, Drop[mech, 4]]
        },
        #[[1]] =!= {} || #[[2]] =!= 0 &
    ]
onHalf[0, _] := 0
onHalf[v_List, half_] := v Flatten[ConstantArray[#, Length[v] / 2] & /@ half]

(* decimal rates read as fractions; symbolic ones at $QECDecoderProbeRate *)
probeProbabilities[a_Association] := exactModel[a]["Probabilities"] /. demProbeRules[a]

(* On a CSS code every mechanism is split into its X and Z parts.  A model kept to the checks
   of one readout has one kind of detector already. *)
splitMechanisms[a_Association, mechs_List] /; detectorTypes[a] =!= None := With[
    {zCheck = # === "Z" & /@ detectorTypes[a]},
    Catenate[splitByBasis[#, zCheck, readoutMasks[Lookup[a, "Basis", All], codeLogicalQubits[a["Code"]]]] & /@ mechs]
]
(* the observable bits that read Xbar, and those that read Zbar *)
readoutMasks[All, k_Integer] := {2^(2 k) - 2^k, 2^k - 1}
readoutMasks["X", k_Integer] := {2^k - 1, 0}
readoutMasks["Z", k_Integer] := {0, 2^k - 1}

(* A model read from a circuit carries the response of each outcome's X part and Z
   part, the Pauli split by letter, so each mechanism becomes those two. *)
splitMechanisms[a_Association, mechs_List] /; partsOfRowsQ[a] := With[
    {parts = Function[part, {Flatten[Position[#, 1]] & /@ part[[1]], bitRowsToIntegers[part[[2]]]}] /@ a["PauliParts"], halves = <|"X" -> {1, 0}, "Z" -> {0, 1}|>},
    Select[
        Catenate[Function[mech, {parts[#][[1, mech[[6]]]], parts[#][[2, mech[[6]]]], mech[[3]], onHalf[mech[[4]], halves[#]], mech[[5]], mech[[6]]} & /@ {"X", "Z"}] /@ mechs],
        #[[1]] =!= {} || #[[2]] =!= 0 &
    ]
]
splitMechanisms[_Association, mechs_List] := mechs

(* whether the parts of every outcome add up to what its row says *)
partsOfRowsQ[a_Association] := MatchQ[Lookup[a, "PauliParts"], KeyValuePattern[{"X" -> {_, _}, "Z" -> {_, _}}]] &&
    Dimensions[a["PauliParts"]["X"][[1]]] === Dimensions[a["PauliParts"]["Z"][[1]]] === Dimensions[a["DetectorMatrix"]] &&
    BitXor @@ Values[KeyTake[a["PauliParts"], {"X", "Z"}]] === {a["DetectorMatrix"], a["ObservableMatrix"]}
