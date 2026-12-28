(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[matchingLookup]
PackageScope[decoderLookup]
PackageScope[codeMatching]
PackageScope[demMatching]
PackageScope[codeGraphlikeQ]
PackageScope[notGraphlikeFailure]
PackageScope[codeMatchingGraph]
PackageScope[demMatchingGraph]
PackageScope[codeNonGraphlikeLetter]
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
(* WHERE THE EDGES COME FROM.                                                   *)
(*  - Code capacity: the single-qubit errors X_q (probability p_X + p_Y) and     *)
(*    Z_q (p_Z + p_Y), with the syndrome bits as detectors and the logical      *)
(*    class bits as the observable.  This is the standard independent-X-and-Z  *)
(*    approximation: a Y is decoded as an X and a Z.  It needs every X_q and    *)
(*    Z_q to trip at most two checks (and every Y_q, on a code that is not     *)
(*    CSS), which holds for the repetition, surface, toric and Shor codes and   *)
(*    fails for the 5-qubit and Steane codes: those are refused, with a         *)
(*    message, at every noise level, rather than decoded wrongly.               *)
(*  - A detector model: its rows, with the rows a herald rejects left out, since *)
(*    the runs in which it fires are not counted.  On a CSS code                *)
(*    each row is first SPLIT into its X part and its Z part (splitByBasis),    *)
(*    since the two are seen by disjoint sets of detectors.  A model read from  *)
(*    a circuit has no code, and carries instead the responses of each          *)
(*    outcome's X letters alone and Z letters alone; those are its two parts.   *)
(*    A part that still                                                         *)
(*    trips more than two detectors -- a fault that spreads -- is               *)
(*    DECOMPOSED into edges the graph already has, whose observables must XOR   *)
(*    to its own; its probability is then added to each of them, which is what *)
(*    Stim's decompose_errors does for PyMatching.  A row with no consistent    *)
(*    decomposition is dropped and counted, not guessed at.                    *)
(*                                                                              *)
(* Parallel edges are merged.  The outcomes of one noise location are mutually  *)
(* exclusive, so outcomes of one location that put the same observable flip on  *)
(* the same edge add; distinct locations combine as independent flips,          *)
(* p + q - 2 p q.  Across different observables the more likely one is kept,   *)
(* and the number of edges where that choice was made is reported.  A          *)
(* probability above 1/2 is clipped to an edge of nearly zero weight, and those  *)
(* edges are counted too.  Symbolic rates are evaluated at $QECDecoderProbeRate, as *)
(* the maximum-likelihood decoder does, because a matching needs numbers.       *)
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
QECDecoder::notgraphlike = "Matching needs every single-qubit error to trip at most two checks; on this code `1` trips `2`. Use the default, the most probable class, for it.";


(* ---- building the graph ---- *)

edgeKeyFor[dets_List, boundary_Integer] := If[Length[dets] === 1, {First[dets], boundary}, Sort[dets]]

(* the logarithm of the odds against an edge being flipped, from {even, odd}; an edge flipped
   at least half of the time costs next to nothing *)
edgeWeight[parity_] := edgeWeight @@ N[parity]
edgeWeight[even_, odd_] := If[odd > 1/2 - 10^-12, Log[(1/2 + 10^-12) / (1/2 - 10^-12)], Log[even / Max[odd, 10^-300]]]

(* mechanisms: {detector indices, observable key, probability, payload, location,
   outcome}.  The payload is what the edge contributes to a correction: a symplectic
   vector at code capacity, 0 for a detector model, where only the observable is ever
   reported.  The location names the noise location the mechanism belongs to and the
   outcome names which of its mutually exclusive outcomes it is; a mechanism given
   without them is a location of its own. *)
matchingFromMechanisms[nd_Integer, mechs_List] := With[
    {boundary = nd + 1, live = MapIndexed[withLocation, Select[mechs, Length[#[[1]]] > 0 && TrueQ[#[[3]] > 0] &]]},
    {graphlike = Select[live, Length[#[[1]]] <= 2 &], hyper = Select[live, Length[#[[1]]] > 2 &]},
    {pieces = {edgeKeyFor[#[[1]], boundary], #[[2]], #[[3]], #[[4]], #[[5]], #[[6]]} & /@ graphlike},
    (* a mechanism that trips more than two detectors is split into edges that carry
       the same observable flip, when it can be; one that cannot is dropped *)
    {parts = hyperDecompose[matchingEdges[pieces], boundary, #[[1]], #[[2]]] & /@ hyper},
    {merged = matchingEdges[Join[pieces, Catenate[MapThread[
        Function[{part, h}, If[FailureQ[part], {}, {#[[1]], #[[2]], h[[3]], 0, h[[5]], h[[6]]} & /@ part]],
        {parts, hyper}]]]]},
    {graph = Graph[Range[boundary], UndirectedEdge @@@ Keys[merged], EdgeWeight -> (edgeWeight[#["Parity"]] & /@ Values[merged])]},
    <|
        "Detectors" -> nd, "Boundary" -> boundary, "Graph" -> graph, "Edges" -> (MapAt[N, KeyDrop[#, {"Labels", "Parity"}], "Probability"] & /@ merged),
        "Distances" -> GraphDistanceMatrix[graph], "Paths" -> matchingPathCache[graph, merged],
        "DroppedMechanisms" -> Count[parts, $Failed],
        "AmbiguousEdges" -> Count[merged, e_ /; e["Labels"] > 1],
        "ClippedEdges" -> Count[merged, e_ /; e["Probability"] > 1/2]
    |>
]

withLocation[mech_List, {i_Integer}] := If[Length[mech] >= 6, mech, Join[Take[mech, 4], {{"Own", i}, {"Own", i}}]]

(* One edge per detector pair (or detector and boundary).  Pieces are
   {edge, observable, probability, payload, location, outcome}.  An outcome that puts
   one edge down twice leaves it unflipped; one location's outcomes on the same edge
   and observable add, being exclusive; different locations combine by odd parity.
   Each edge keeps the observable flip with the most probability, the payload of its
   likeliest piece, and the number of observable flips that had any. *)
matchingEdges[pieces_List] := Map[
    Function[group,
        With[{byLabel = KeyValueMap[
                {#1, Fold[oddEvenStep, {1, 0}, Values[GroupBy[#2, #[[5]] &, With[{s = Total[#[[All, 3]]]}, {1 - s, s}] &]]], likeliest[#2, #[[3]] &][[4]]} &,
                GroupBy[group, #[[2]] &]]},
            With[{best = likeliest[byLabel, Last[#[[2]]] &]},
                <|"Observable" -> best[[1]], "Probability" -> Last[best[[2]]], "Parity" -> best[[2]], "Payload" -> best[[3]], "Labels" -> Length[byLabel]|>
            ]
        ]
    ],
    GroupBy[outcomeParity[pieces], First]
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
   matching exists (a lit detector with no path to anything). *)
matchingDecodeIndices[m_Association, {}] := {0, 0}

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
matchingDecodeIndices[m_Association, lit_List] := With[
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




(* ---- the two sources of a graph ---- *)

numericProbabilities[noise_Association /; noiseSymbolicQ[noise]] :=
    exactNoise[noise]["Probabilities"] /. noiseProbeRules[noise]
numericProbabilities[noise_Association] := exactNoise[noise]["Probabilities"]

(* The test comes first and is not memoised with the graph, so a refused code says
   why every time it is asked, not only the first. *)
codeMatching[a_Association /; codeGraphlikeQ[a], noise_Association] :=
    If[referenceResolvedQ[noise], codeMatchingGraph[a, noise], decoderReference[noise]]
codeMatching[a_Association, _Association] := notGraphlikeFailure[a]

codeMatchingGraph[a_Association, noise_Association] := qecMemoKey[codeMatchingGraph[a, noise]] = With[
    {n = a["Qubits"], p = numericProbabilities[noise]},
    matchingFromMechanisms[codeStabilizerCount[a], Flatten[Table[
        With[{row = ReplacePart[pauliIdentity[n], If[letter === "X", q, n + q] -> 1]},
            {Flatten @ Position[codeSyndromeVector[a, row], 1],
             First[Last[codeLabelKeys[a, {row}]]],
             harmfulProbability[p, If[letter === "X", "Z", "X"]],
             Most[row]}
        ],
        {q, n}, {letter, {"X", "Z"}}
    ], 1]]
]

(* WHICH CODES MATCH.  Matching pairs up defects, so it needs every single-qubit X and
   every single-qubit Z to trip at most two checks: then each is an edge, and a
   pattern of defects is a set of paths.  A code where one letter trips three -- the
   Steane code, any color code -- is a hypergraph, and pairing its defects is not
   decoding it.  On a code that is not CSS a Y is not an X and a Z seen by separate
   checks, so it has to be an edge too: that is what refuses the 5-qubit code, whose
   X's and Z's trip two checks each but whose Y's trip three.  This is a property of
   the code, not of the noise or the circuit, so both the code-capacity and the
   detector-model decoders ask it, and refuse the same codes for the same reason. *)
codeGraphlikeQ[a_Association] := codeNonGraphlikeLetter[a] === None

(* What matching says on a code it cannot pair: the letter that trips too many checks. *)
notGraphlikeFailure[a_Association] := With[{bad = codeNonGraphlikeLetter[a]},
    qecMessageFailure[QECDecoder::notgraphlike, pauliString[bad], Total[codeSyndromeVector[a, bad]]]
]

codeNonGraphlikeLetter[a_Association] := qecMemoKey[codeNonGraphlikeLetter[a]] = With[
    {n = a["Qubits"]},
    SelectFirst[
        Flatten[Table[
            ReplacePart[pauliIdentity[n], Thread[positions -> 1]],
            {q, n},
            {positions, If[codeCSSQ[a], {{q}, {n + q}}, {{q}, {n + q}, {q, n + q}}]}
        ], 1],
        Total[codeSyndromeVector[a, #]] > 2 &,
        None
    ]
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
            Join[{Select[mech[[1]], zCheckQ[[#]] &], BitAnd[mech[[2]], zMask], mech[[3]], 0}, Drop[mech, 4]],
            (* the Z part: X-check detectors, the Xbar bits *)
            Join[{Select[mech[[1]], ! zCheckQ[[#]] &], BitAnd[mech[[2]], xMask], mech[[3]], 0}, Drop[mech, 4]]
        },
        #[[1]] =!= {} &
    ]

demMatching[a_Association /; ! KeyExistsQ[a, "Code"]] /; ! KeyExistsQ[a, "PauliParts"] := qecMessageFailure[QECDecoder::matchcircuit]
demMatching[a_Association /; ! KeyExistsQ[a, "Code"] || codeGraphlikeQ[a["Code"]]] :=
    If[referenceResolvedQ[a], demMatchingGraph[a], decoderReference[a]]
demMatching[a_Association] := notGraphlikeFailure[a["Code"]]

demMatchingGraph[a_Association] := qecMemoKey[demMatchingGraph[a]] = With[
    {keys = demRowKeys[a], p = probeProbabilities[a]},
    (* the rows no herald rejects *)
    {mechs = {Flatten @ Position[a["DetectorMatrix"][[#]], 1], keys[[2, #]], p[[#]], 0, a["Locations"][[#]], #} & /@ Pick[Range[Length[keys[[1]]]], keys[[3]], 0]},
    matchingFromMechanisms[a["Detectors"], splitMechanisms[a, mechs]]
]

(* decimal rates read as fractions; symbolic ones at $QECDecoderProbeRate *)
probeProbabilities[a_Association] := exactModel[a]["Probabilities"] /. demProbeRules[a]

(* On a CSS code every mechanism is split into its X and Z parts; detector (round, i) is
   check i, rounds major.  A model kept to the checks of one readout has one kind of
   detector already. *)
splitMechanisms[a_Association, mechs_List] /; codeCSSQ[a["Code"]] && Lookup[a, "Results", "AllChecks"] === "AllChecks" := With[
    {code = a["Code"]},
    {zCheck = (# === "Z" & /@ codeCheckTypes[code])[[Mod[Range[a["Detectors"]] - 1, codeStabilizerCount[code]] + 1]]},
    Catenate[splitByBasis[#, zCheck, readoutMasks[Lookup[a, "Basis", All], codeLogicalQubits[code]]] & /@ mechs]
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
