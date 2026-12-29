(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[matchingLookup]
PackageScope[decoderLookup]
PackageScope[demMatching]
PackageScope[demMatchingGraph]
PackageScope[matchingDecodeIndices]
PackageScope[matchingDecodeKey]
PackageScope[matchingFromMechanisms]


(* ============================================================================ *)
(* Minimum-weight perfect matching (Got26 sec. 17.2.1-17.2.2).                   *)
(*                                                                              *)
(* The decoder the surface code is decoded with in practice, and the first one  *)
(* in this layer that does not enumerate.  Every decoder before it is a table   *)
(* over errors up to a weight or over all patterns, and a table is what stops   *)
(* at d = 3.                                                                    *)
(*                                                                              *)
(* THE GRAPH.  When every elementary error flips at most two detectors, errors  *)
(* are edges and detectors are nodes; an error that flips one detector is an    *)
(* edge to a single virtual BOUNDARY node.  A syndrome is a set of lit nodes,   *)
(* and an error that explains it is a set of paths pairing them up (or sending  *)
(* them to the boundary).  With independent errors of probability p_e, the most  *)
(* likely such set is the one minimising Sum_e w_e, w_e = log((1 - p_e)/p_e).   *)
(* That is a minimum-weight perfect matching on the complete graph of lit       *)
(* nodes, weighted by shortest-path distance -- Edmonds' problem, solved        *)
(* exactly here by the built-in FindIndependentEdgeSet.  On a weighted graph    *)
(* that has a perfect matching it returns the perfect matching of maximum       *)
(* weight, so the weights C - w give the perfect matching of minimum w.         *)
(* (Checked against brute force, and pinned by a test.)  Each lit node also     *)
(* gets its own copy of the boundary, the copies joined to each other at        *)
(* weight 0, so any subset of nodes may go to the boundary independently.       *)
(* When every distance is finite that graph depends only on the number of lit   *)
(* nodes, so it is built once per number and only the weights change.          *)
(*                                                                              *)
(* WHERE THE EDGES COME FROM.  Every experiment is a list of locations whose      *)
(* outcomes exclude each other (faultTable).  Matching is exact, in the sense    *)
(* that it names the most likely set of faults, under two conditions:            *)
(*  - The outcomes of each location have the same joint law as independent       *)
(*    faults (independentFaults).                                                *)
(*  - Each of these faults fires at most two detectors.  A parity that rejects   *)
(*    the run counts as a detector: it was observed as 0, but two faults can     *)
(*    cancel at it.                                                              *)
(* Otherwise it is refused, unless {"Matching", "Approximate" -> True} asks for  *)
(* the usual approximation (approximateFaults).  There each fault is split into  *)
(* its X part and its Z part, a part that fires more than two detectors is taken *)
(* apart into edges the graph already has, whose observables must XOR to its     *)
(* own, and the parts are treated as independent.  This is what Stim's           *)
(* decompose_errors does for PyMatching.  A part that cannot be taken apart is   *)
(* dropped and counted.  Faults that reject the run by themselves are left out.  *)
(*                                                                              *)
(* Faults with the same flips are one fault, present when an odd number of them  *)
(* is.  One that is more likely than not is taken as present from the start: its *)
(* flips are added to the observation, and its weight is that of leaving it out. *)
(* Of two faults that fire the same detectors and differ in the logical flip the *)
(* more likely one is kept.  Symbolic rates are read at $QECDecoderProbeRate,    *)
(* because a matching needs numbers.                                             *)
(*                                                                              *)
(* The decoder is lazy: it decodes the syndromes it is asked about and          *)
(* remembers the paths it found, so a sampled rate costs one matching per       *)
(* distinct syndrome in the sample rather than one per syndrome in 2^m.         *)
(*                                                                              *)
(* References: Got26 sec. 17.2 (decoding as matching); Dennis, Kitaev, Landahl, *)
(* Preskill, J. Math. Phys. 43, 4452 (2002); Edmonds, Can. J. Math. 17, 449     *)
(* (1965); Higgott, PyMatching, ACM TQC 3, 16 (2022).                           *)
(* ============================================================================ *)

QECDecoder::matchcircuit = "Matching splits each fault into its X and Z parts, and this model carries neither a code nor the responses of the parts. Use \"MaximumLikelihood\", {\"MaximumLikelihood\", p0} or a decoder table for it.";
QECDecoder::notgraphlike = "Matching finds the most likely set of faults only if the faults are independent and each fires at most two detectors. `1`. Use the default, the most probable class, or accept an approximation with {\"Matching\", \"Approximate\" -> True}.";


(* ---- building the graph ---- *)

edgeKeyFor[dets_List, boundary_Integer] := If[Length[dets] === 1, {First[dets], boundary}, Sort[dets]]

(* the logarithm of the odds against an edge being flipped, from {even, odd}; an edge flipped
   half of the time costs next to nothing *)
edgeWeight[parity_] := edgeWeight @@ N[parity]
edgeWeight[even_, odd_] := If[odd > 1/2 - 10^-12, Log[(1/2 + 10^-12) / (1/2 - 10^-12)], Log[even / Max[odd, 10^-300]]]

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
            If[top === 0, Identity, MapAt[1 - # &, top]][If[n === 2, (1 - powers) / 2, If[# === 1, 0, N[(1 - #^(2 / n)) / 2, 40]] & /@ powers]]]]]
]


(* THE APPROXIMATION: {the parts of the faults as if they were independent, how many had to be dropped}.
   One location's outcomes on the same edge and observable add, being exclusive. *)
approximateFaults[live_List, boundary_Integer] := With[
    {small = Select[live, Length[#[[1]]] <= 2 &], large = Select[live, Length[#[[1]]] > 2 &]},
    {edges = matchingEdges[mergedFaults[partsAsFaults[small]], boundary]},
    {parts = hyperDecompose[edges, boundary, #[[1]], #[[2]]] & /@ large},
    {partsAsFaults[Join[small, Catenate[MapThread[
        Function[{part, h}, If[FailureQ[part], {}, {DeleteCases[#[[1]], boundary], #[[2]], h[[3]], 0, h[[5]], h[[6]]} & /@ part]],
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
        <|"Observable" -> best[[2]], "Probability" -> Min[best[[3]]], "Parity" -> ReverseSort[best[[3]]], "Payload" -> best[[4]], "Labels" -> Length[#]|>] &,
    GroupBy[Select[faults, First[#] =!= {} &], edgeKeyFor[First[#], boundary] &]
]

(* The first item whose probability f is the largest, by value and to the last digit given. *)
likeliest[items_List, f_] := With[{values = f /@ items}, {top = Max[values]},
    items[[First[FirstPosition[values, v_ /; TrueQ[v - top == 0], {1}, {1}, Heads -> False]]]]]

(* The pieces of each outcome, reduced modulo two: an edge it puts down an even
   number of times is not flipped, and the observables of an odd number add. *)
outcomeParity[pieces_List] := Catenate @ KeyValueMap[
    Function[{key, group}, If[OddQ[Length[group]],
        {{key[[2]], BitXor @@ group[[All, 2]], group[[1, 3]], group[[1, 4]], group[[1, 5]], key[[1]]}},
        {}]],
    GroupBy[pieces, {#[[6]], #[[1]]} &]
]

(* The detectors of a hyperedge as graph edges whose observables add up to its own:
   the first such set found, depth first, or $Failed. *)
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
        t_ :> With[{r = decomposeFrom[edges, boundary, obs, t[[2]], Append[acc, {t[[1]], edges[t[[1]]]["Observable"]}]]},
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
    Replace[matchedFaults[m, Complement[oddOnes[Join[lit, First[present]]], Lookup[m, "Unread", {}]]], pieces_List :> BitXor[pieces, Rest[present]]]]
matchedFaults[m_Association, {}] := {0, 0}

(* The edges of the auxiliary graph for k lit nodes, in a fixed order: lit to lit,
   each lit node to its own boundary copy, copy to copy.  The graph depends only on
   k, so it is built once per k and only the weights change from syndrome to
   syndrome. *)
matchingEdgePairs[k_Integer] := matchingEdgePairs[k] = Join[
    Subsets[Range[k], {2}],
    Transpose[{Range[k], k + Range[k]}],
    Subsets[k + Range[k], {2}]
]
matchingGraph[k_Integer] := matchingGraph[k] = Graph[Range[2 k], UndirectedEdge @@@ matchingEdgePairs[k]]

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
    approximate && ! KeyExistsQ[a, "Code"] && ! KeyExistsQ[a, "PauliParts"], qecMessageFailure[QECDecoder::matchcircuit],
    True, Replace[demMatchingGraph[a, approximate], {
        Missing["ManyDetectors", n_] :> qecMessageFailure[QECDecoder::notgraphlike, StringTemplate["Here one fault fires `1` of them"][n]],
        Missing["ExclusiveOutcomes", at_] :> qecMessageFailure[QECDecoder::notgraphlike, StringTemplate["Here the outcomes at `1` exclude each other, and no independent faults with probabilities below 1/2 do the same"][at]]}]
]

demMatchingGraph[a_Association, approximate_ : False] := qecMemoKey[demMatchingGraph[a, approximate]] = With[
    {keys = demRowKeys[a], p = probeProbabilities[a], heralds = Lookup[a, "Heralds", 0], types = detectorTypes[a], basis = Lookup[a, "Basis", All]},
    {mechs = MapThread[{Flatten[Position[#1, 1]], #2, #3, #4, #5, #6} &,
        {If[heralds > 0, Join[a["DetectorMatrix"], a["HeraldMatrix"], 2], a["DetectorMatrix"]], keys[[2]], p, dataErrors[a], a["Locations"], Range[Length[p]]}]},
    If[ approximate,
        matchingFromMechanisms[a["Detectors"], splitMechanisms[a, Pick[mechs, keys[[3]], 0]], True],
        With[{unread = If[basis === All || types === None, {}, Flatten[Position[types, Except[basis, _String], {1}]]]},
            Replace[matchingFromMechanisms[a["Detectors"], If[unread === {}, mechs, MapAt[Complement[#, unread] &, mechs, {All, 1}]], False, heralds],
                m_Association :> Append[m, "Unread" -> unread]]]]
]

(* The type of the check behind each detector, for a CSS code whose checks are all read; None
   otherwise.  Detector (round, i) is check i, rounds major.  For one readout matching reads the
   detectors of its type only: the others see the errors that leave it alone. *)
detectorTypes[a_Association] := If[
    KeyExistsQ[a, "Code"] && typedChecksQ[a["Code"]] && Lookup[a, "Results", "AllChecks"] === "AllChecks",
    codeCheckTypes[a["Code"]][[Mod[Range[a["Detectors"]], codeStabilizerCount[a["Code"]], 1]]],
    None]

(* What each fault does to the data, as a symplectic vector, where the checks are perfect and the
   correction is a Pauli; 0 where it is a flip of logical values. *)
dataErrors[a_Association] := If[KeyExistsQ[a, "Errors"],
    With[{n = a["Code"]["Qubits"]}, Function[{q, xz}, ReplacePart[ConstantArray[0, 2 n], {q -> xz[[1]], n + q -> xz[[2]]}]] @@@ a["Errors"]],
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
   detector is an undetectable logical flip, and no decoder can see it, so it is left out
   of the graph. *)
splitByBasis[mech_List, zCheckQ_List, {xMask_Integer, zMask_Integer}] :=
    Select[
        {
            (* the X part: Z-check detectors, the Zbar bits *)
            Join[{Select[mech[[1]], zCheckQ[[#]] &], BitAnd[mech[[2]], zMask], mech[[3]], onHalf[mech[[4]], {1, 0}]}, Drop[mech, 4]],
            (* the Z part: X-check detectors, the Xbar bits *)
            Join[{Select[mech[[1]], ! zCheckQ[[#]] &], BitAnd[mech[[2]], xMask], mech[[3]], onHalf[mech[[4]], {0, 1}]}, Drop[mech, 4]]
        },
        #[[1]] =!= {} &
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
splitMechanisms[a_Association, mechs_List] /; KeyExistsQ[a, "PauliParts"] := With[
    {parts = Function[part, {Flatten[Position[#, 1]] & /@ part[[1]], bitRowsToIntegers[part[[2]]]}] /@ a["PauliParts"]},
    Select[
        Catenate[Function[mech, {parts[#][[1, mech[[6]]]], parts[#][[2, mech[[6]]]], mech[[3]], 0, mech[[5]], mech[[6]]} & /@ {"X", "Z"}] /@ mechs],
        #[[1]] =!= {} &
    ]
]
splitMechanisms[_Association, mechs_List] := mechs
