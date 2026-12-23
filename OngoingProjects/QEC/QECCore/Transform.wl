(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECTransformChunk]

PackageScope[syndromeVector]
PackageScope[whtTransform]
PackageScope[whtSpan]
PackageScope[demBits]
PackageScope[whtLocationTables]
PackageScope[demTransformFailure]
PackageScope[demDistribution]
PackageScope[demMaximumLikelihoodTable]
PackageScope[demMaximumLikelihoodData]
PackageScope[demTableVector]
PackageScope[demSignatures]


(* ============================================================================ *)
(* Exact rates through the Walsh-Hadamard transform.                            *)
(*                                                                              *)
(* The exact route of Memory.wl folds every fault location into a distribution  *)
(* over x = (detectors, observables, heralds), a vector of length 2^N with N the *)
(* number of those bits.  With symbolic rates every entry of that vector is a    *)
(* polynomial, and the fold expands 2^N of them once per location: it is what    *)
(* capped the exact route at N = 16.                                             *)
(*                                                                              *)
(* The fold is a convolution over GF(2)^N, and the Walsh-Hadamard transform      *)
(* turns a convolution into a product.  For a location whose mutually exclusive  *)
(* outcomes have probabilities p_r and effects s_r (bit vectors over x),          *)
(*                                                                              *)
(*     f(k) = sum_x P_location(x) (-1)^(k.x) = 1 - 2 sum_(r : k.s_r odd) p_r,     *)
(*                                                                              *)
(* and the transform of the whole distribution is the product of these factors.  *)
(* A decoder's failure probability is the overlap of its failure indicator W     *)
(* with the distribution, and Parseval moves the overlap to the other side:       *)
(*                                                                              *)
(*     P_fail = 2^-N sum_k What(k) prod_locations f_location(k).                  *)
(*                                                                              *)
(* What is a transform of a 0/1 vector, so it is an integer vector computed in    *)
(* machine arithmetic with no rounding error (|What| <= 2^N < 2^53).  The product *)
(* is where the symbols live, and it takes very few distinct values: at a two-    *)
(* qubit depolarizing location exactly 0 or 8 of the 15 Paulis are odd under any  *)
(* k, so the factor is 1 or 1 - 16 p/15, and similarly elsewhere.  So the k are   *)
(* grouped by how many locations contribute each distinct factor, the integers   *)
(* What are summed within each group, and the symbolic part is a short sum of     *)
(* monomials -- one per group, not one per k.                                   *)
(*                                                                              *)
(* The idea comes from surface-code.nb (November 2026), which used it for the   *)
(* d = 3 surface code with one noisy round; here it is general: any detector      *)
(* model, any mutually exclusive outcomes per location, heralds included.         *)
(*                                                                              *)
(* MAKING IT FAST.  Everything per k is a pass over 2^N entries, so the cost is   *)
(* the number of passes.  The factor of a location depends on k only through the *)
(* parities of k against a basis of the span of its effects (at most four bits for *)
(* a CNOT), a "code".  Splitting k into a high and a low half, a parity is the XOR *)
(* of a parity of each half, so the codes of several locations at once come from  *)
(* two short tables and one Outer, and their joint contribution from one lookup.  *)
(* Locations are batched up to ten code bits, and k is walked in blocks of         *)
(* $QECTransformChunk so that no per-k array but the transform itself is ever     *)
(* held whole.                                                                    *)
(*                                                                              *)
(* THE BEST DECODER.  The decoder that picks, for each syndrome, the most        *)
(* probable observable class is maximum likelihood over the whole detector       *)
(* history: no decoder does better on this model.  Its table is a vector over all *)
(* 2^(detectors) syndromes, chosen at one rate, and the exact route above then    *)
(* gives its rate as a polynomial.  The probabilities it compares are NOT taken   *)
(* from an inverse transform, whose rounding is absolute and would leave rare     *)
(* syndromes with no correct digit; they are built with non-negative steps only,  *)
(* so every entry is accurate relative to itself (see the last section).          *)
(* ============================================================================ *)

$QECTransformChunk = 2^22;

$whtBatchBits = 10;


(* ---- the transform ---- *)

(* Natural (Hadamard) ordering: entry k pairs with x through (-1)^popcount(k & x),
   unnormalised.  The 2^n vector is read as a 2^b x 2^(n-b) matrix and multiplied by
   the 2^b x 2^b Hadamard matrix, which transforms b bits at once; the transpose then
   brings the next b bits to the front, and after all the blocks every bit is back in
   place.  Blocks of 6 bits keep each pass a dense matrix product.  For a 0/1 input
   every partial sum is an integer of size at most 2^n, exact in machine arithmetic
   below 2^53, so rounding returns the exact integers. *)
whtHadamardBlock[b_Integer] := whtHadamardBlock[b] = Nest[KroneckerProduct[#, {{1., 1.}, {1., -1.}}] &, {{1.}}, b]

whtUnnormalised[x_List, n_Integer] := Fold[
    Flatten[Transpose[whtHadamardBlock[#2] . ArrayReshape[#1, {2^#2, Length[#1] / 2^#2}]]] &,
    Developer`ToPackedArray[N[x]],
    DeleteCases[Append[ConstantArray[6, Quotient[n, 6]], Mod[n, 6]], 0]
]

whtTransform[v_List, n_Integer] := Round[whtUnnormalised[v, n]]


(* ---- one location ---- *)

(* A basis of the span of the effects, taken from the effects themselves, and each
   effect's coordinates in it as a bit mask -- Gaussian elimination on the integers. *)
whtSpan[vs_List] := Part[Fold[whtSpanStep, {{}, {}, {}, {}, {}}, vs], {4, 5}]

(* One vector into the running elimination {reduced rows, their pivots, their masks,
   kept vectors, coordinates}: reduce it against the rows, pivot first-highest, and
   either record its coordinates or keep it as a new basis vector. *)
whtSpanStep[{red_, piv_, msk_, kept_, coords_}, u_Integer] := With[
    {r = Fold[
        If[BitGet[#1[[1]], #2[[2]]] == 1, {BitXor[#1[[1]], #2[[1]]], BitXor[#1[[2]], #2[[3]]]}, #1] &,
        {u, 0},
        Transpose[{red, piv, msk}]
    ]},
    whtSpanKeep[{red, piv, msk, kept, coords}, u, First[r], Last[r]]
]

(* reduced to zero: in the span, with mask m *)
whtSpanKeep[{red_, piv_, msk_, kept_, coords_}, _, 0, m_Integer] := {red, piv, msk, kept, Append[coords, m]}

(* a new basis vector, the rows kept in order of decreasing pivot *)
whtSpanKeep[{red_, piv_, msk_, kept_, coords_}, u_Integer, v_Integer, m_Integer] := With[
    {o = Ordering[Append[piv, BitLength[v] - 1], All, Greater]},
    {
        Append[red, v][[o]],
        Append[piv, BitLength[v] - 1][[o]],
        Append[msk, BitXor[m, 2^Length[kept]]][[o]],
        Append[kept, u],
        Append[coords, 2^Length[kept]]
    }
]

(* {basis, factor for every code value}: the code's bit i is the parity of k against
   basis vector i, and an outcome is odd exactly when its coordinate mask meets the
   code in an odd number of bits. *)
whtLocationTables[sigs_List, probs_List, groups_List] := Function[rows,
    With[{span = whtSpan[sigs[[rows]]]},
        {basis = First[span], coords = Last[span]},
        {
            basis,
            Function[c,
                Expand[1 - 2 Total[Pick[probs[[rows]], bitParity[BitAnd[coords, c]], 1]]]
            ] /@ Range[0, 2^Length[basis] - 1]
        }
    ]
] /@ groups


(* ---- walking k ---- *)

(* The code of one location on one half of k. *)
whtHalfCode[basis_List, shift_Integer, bits_Integer] := With[{ks = Range[0, 2^bits - 1]},
    Total[MapIndexed[
        2^(First[#2] - 1) bitParity[BitAnd[ks, BitAnd[BitShiftRight[#1, shift], 2^bits - 1]]] &,
        basis
    ]]
]

(* Batches of locations, each {bits, high-half codes, low-half codes, table}; the table
   is indexed by (high code, low code) and holds the batch's combined contribution, inc
   giving one location's contribution for each of its code values. *)
whtBatches[tables_List, n_Integer, inc_, combine_] := With[
    {lo = Floor[n/2], hi = n - Floor[n/2]},
    {maxBits = Min[$whtBatchBits, Max[4, Floor[(n - 4)/2]]]},
    whtBatch[#, lo, hi, inc, combine] & /@ whtBatchRuns[Select[tables, #[[1]] =!= {} &], maxBits]
]

(* Consecutive tables, cut so that a batch's bits stay within maxBits; a table wider than
   that on its own is a batch by itself. *)
whtBatchRuns[tables_List, maxBits_Integer] := With[
    {r = Reap[Fold[
        Function[{st, t},
            If[ st[[2]] + Length[t[[1]]] > maxBits && st[[1]] =!= {},
                Sow[st[[1]]]; {{t}, Length[t[[1]]]},
                {Append[st[[1]], t], st[[2]] + Length[t[[1]]]}
            ]
        ],
        {{}, 0},
        tables
    ]]},
    DeleteCases[Append[Flatten[Last[r], 1], First[First[r]]], {}]
]

whtBatch[batch_List, lo_Integer, hi_Integer, inc_, combine_] := With[
    {offs = Most[FoldList[Plus, 0, Length[#[[1]]] & /@ batch]], bb = Total[Length[#[[1]]] & /@ batch]},
    {xs = With[{rr = Range[0, 2^bb - 1]},
        BitXor[Flatten[Transpose[ConstantArray[rr, 2^bb]]], Flatten[ConstantArray[rr, 2^bb]]]
    ]},
    {
        bb,
        Total[MapThread[2^#2 whtHalfCode[#1[[1]], lo, hi] &, {batch, offs}]],
        Total[MapThread[2^#2 whtHalfCode[#1[[1]], 0, lo] &, {batch, offs}]],
        combine @@ MapThread[
            inc[#1][[BitAnd[BitShiftRight[xs, #2], 2^Length[#1[[1]]] - 1] + 1]] &,
            {batch, offs}
        ]
    }
]

(* f[{first, last}, values] for consecutive blocks of k, values being the combination
   over all batches. *)
whtScan[batches_List, n_Integer, init_, combine_, f_, acc_] := With[
    {lo = Floor[n/2], hi = n - Floor[n/2]},
    {step = Max[1, Quotient[$QECTransformChunk, 2^lo]]},
    Fold[
        Function[{state, s},
            With[{hs = Range[s + 1, Min[s + step, 2^hi]]},
                f[
                    state,
                    {s 2^lo + 1, Last[hs] 2^lo},
                    Fold[
                        combine[#1, #2[[4]][[Flatten[Outer[Plus, 2^#2[[1]] #2[[2]][[hs]], #2[[3]]]] + 1]]] &,
                        init,
                        batches
                    ]
                ]
            ]
        ],
        acc,
        Range[0, 2^hi - 1, step]
    ]
]


(* ---- the model's side ---- *)

(* The effect of each row as one integer over x = (detectors, observables, heralds),
   detectors most significant -- the same packing as demExactFailure's state index. *)
demSignatures[a_Association] := With[{keys = demRowKeys[a], no = a["Observables"], nh = Lookup[a, "Heralds", 0]},
    BitShiftLeft[keys[[1]], no + nh] + BitShiftLeft[keys[[2]], nh] + keys[[3]]
]

demBits[a_Association] := a["Detectors"] + a["Observables"] + Lookup[a, "Heralds", 0]

(* Group the k by how many locations contribute each distinct factor, and sum each
   integer vector in ws within the groups.  Returns the factors and, for every vector,
   an Association group -> sum.  A group is a mixed-radix integer of counts. *)
whtGroupSums[a_Association, ws_List] := With[
    {n = demBits[a], tables = whtLocationTables[demSignatures[a], a["Probabilities"], demGroups[a]]},
    {factors = DeleteCases[DeleteDuplicates[Catenate[tables[[All, 2]]]], 1]},
    {maxCount = Function[f, Count[tables[[All, 2]], t_ /; MemberQ[t, f]]] /@ factors},
    (* Most after FoldList, not before: with no factors at all -- a model with no
       faults -- the radix is empty rather than Most[{}] *)
    {radix = Most[FoldList[Times, 1, maxCount + 1]]},
    {kmax = If[factors === {}, 1, Last[radix] (Last[maxCount] + 1)]},
    If[ kmax > 2^60,
        $Failed,
        {
            factors, radix, maxCount,
            whtSums[
                whtBatches[tables, n, Function[t, Prepend[radix, 0][[Lookup[AssociationThread[factors, Range[Length[factors]]], t[[2]], 0] + 1]]], Plus],
                n, ws, kmax
            ]
        }
    ]
]

(* For every vector in ws, the Association group -> sum, scanned in chunks. *)
whtSums[batches_List, n_Integer, ws_List, kmax_Integer] := With[
    {old = SystemOptions["SparseArrayOptions" -> "TreatRepeatedEntries"]},
    Internal`WithLocalSettings[
        (* repeated positions of a SparseArray are summed: a bucket sum without sorting *)
        SetSystemOptions["SparseArrayOptions" -> {"TreatRepeatedEntries" -> 1}],
        If[ batches === {},
            Function[w, <|0 -> Total[w]|>] /@ ws,
            whtScan[batches, n, 0, Plus,
                Function[{sums, span, keys},
                    MapThread[
                        Merge[{#1, Association[
                            Most[ArrayRules[SparseArray[Transpose[{keys + 1}] -> #2[[span[[1]] ;; span[[2]]]], {kmax}]]] /.
                                ({k_} -> v_) :> (k - 1 -> v)
                        ]}, Total] &,
                        {sums, ws}
                    ]
                ],
                ConstantArray[<||>, Length[ws]]
            ]
        ],
        SetSystemOptions[old]
    ]
]

(* The product of the factors, each to its count in the group.  At a rate such as 1/2 a
   factor is 0 itself; to the count 0 it contributes 1, as every other factor does,
   while 0^0 has no value.  1 + f is that 1, exact or decimal as f is. *)
whtMonomial[key_Integer, factors_List, radix_List, maxCount_List] := Times @@ MapThread[
    Function[{f, count}, If[count === 0 && NumberQ[f] && f == 0, 1 + f, f ^ count]],
    {factors, Mod[Quotient[key, radix], maxCount + 1]}
]

whtCollect[{factors_, radix_, maxCount_, _}, sums_Association, n_Integer] :=
    Expand[2^-n Total[KeyValueMap[#2 whtMonomial[#1, factors, radix, maxCount] &, sums]]]


(* The decoder as a vector over all syndromes, -1 where it gives no answer. *)
demTableVector[a_Association, syndromeVector[v_List]] := v
demTableVector[a_Association, table_] := With[{keys = Range[0, 2^a["Detectors"] - 1]},
    Lookup[decoderLookup[table, keys], keys, -1]
]

(* {failure and acceptance, acceptance} probabilities of a decoder table, exactly:
   symbolic if the rates are.  $Failed when the factors are too varied to group, which
   needs a model whose locations nearly all have different rates.

   The transform reaches a small failure by subtracting numbers of order one, which in
   machine arithmetic leaves an error of about 10^-16 however small the answer is.
   Decimal rates, of any precision, are therefore read as the fractions they stand for
   (exactModel), and only the result is made decimal, in the precision of the rates. *)
demTransformFailure[a_Association, table_] /; ! FreeQ[modelRates[a], _Real] :=
    N[demTransformFailure[exactModel[a], table], decimalPrecision[modelRates[a]]]

(* The rates of a model with the Pauli probabilities its rows came from: the probability of
   no error has no row of its own, and may be the one that was given as a decimal. *)
modelRates[a_Association] := {a["Probabilities"], Lookup[Replace[Lookup[a, "Noise"], Except[_Association] -> <||>], "Probabilities", {}]}

demTransformFailure[a_Association, table_] := With[
    {nd = a["Detectors"], no = a["Observables"], nh = Lookup[a, "Heralds", 0], vec = demTableVector[a, table]},
    (* failure over (syndrome, observables), then the heralds: only x with no herald
       fired is accepted *)
    {n = nd + no + nh, wrong = Unitize[Outer[Plus, vec, -Range[0, 2^no - 1]]]},
    Replace[
        whtGroupSums[a, transformInputs[wrong, n, nd, no, nh]],
        g_List :> (whtCollect[g, #, n] & /@ Last[g])
    ]
]

(* the failure vector alone, or with heralds the failure and the acceptance, each
   accepted only where no herald fired *)
transformInputs[wrong_, n_Integer, _, _, 0] := {whtTransform[Flatten[wrong], n]}
transformInputs[wrong_, n_Integer, nd_Integer, no_Integer, nh_Integer] := {
    whtTransform[Flatten[Outer[Times, wrong, UnitVector[2^nh, 1]]], n],
    whtTransform[Flatten[ConstantArray[UnitVector[2^nh, 1], 2^(nd + no)]], n]
}


(* ---- numeric distribution and maximum likelihood ---- *)

(* The probability of every x at numeric rates, in machine reals, each entry to
   about 10^-13 of its own size (see below). *)
demDistribution[a_Association, rules_] :=
    demMixDistribution[demMixPlan[a, rules], demBits[a], demMixArithmetic["Real"]]

(* ---- the distribution with no cancellation ---- *)

(* The transform above subtracts large numbers to reach small ones, so its error is
   about 10^-16 of the LARGEST probability, and a syndrome far rarer than that keeps
   no correct digit.  Here the distribution is built in the probability domain, where
   every step only adds non-negative numbers: each entry, however small, keeps a
   relative error of about 10^-13.

   A location mixes the distribution with copies of itself shifted (by XOR) by its
   effects.  Its effects touch only a few bits of x, so on those bits it is a small
   matrix with non-negative entries, M[y, y'] = P_location(y XOR y').  Locations whose
   bits together stay within $demMixBits are merged into one such matrix (the XOR
   convolution of their local distributions).  The 2^n vector is held as an array
   with one axis of length 2 per bit; a group's axes are moved last by one
   Transpose and the group applied by one product with its 2^k x 2^k matrix.

   The same steps run in two arithmetics: machine reals (the decoder's values),
   integers modulo a prime below 2^22 (exact; a 2^8-term product of such residues
   stays below 2^53, so the real matrix product is exact before the Mod).  A
   location whose own effects span more than $demMixBits bits is applied by one
   whole-vector gather per effect instead. *)

$demMixBits = 8;

(* Bit numbers (0 = least significant) set in v. *)
demBitPositions[v_Integer] := Flatten[Position[Reverse[IntegerDigits[v, 2]], 1]] - 1

(* Integers vs read on the bits bs, packed into 0 .. 2^Length[bs] - 1. *)
demLocalKeys[vs_List, bs_List] :=
    Total[MapIndexed[BitShiftLeft[BitAnd[BitShiftRight[vs, #1], 1], First[#2] - 1] &, bs]]

(* Locations in order of their support, cut into runs whose supports together span
   at most b bits; a location wider than b on its own is a run by itself. *)
demMixRuns[supp_List, b_Integer] := Module[{last, runs},
    {last, runs} = Reap[Fold[
        Function[{st, i},
            If[ st[[1]] =!= {} && DigitCount[BitOr[st[[2]], supp[[i]]], 2, 1] > b,
                Sow[st[[1]]]; {{i}, supp[[i]]},
                {Append[st[[1]], i], BitOr[st[[2]], supp[[i]]]}
            ]
        ],
        {{}, 0},
        Ordering[supp]
    ]];
    DeleteCases[Append[Flatten[runs, 1], First[last]], {}]
]

(* The plan, in exact arithmetic: {"Block", bits, {{local keys, probabilities} ..}}
   for a run that fits, {"Gather", {effects, probabilities}} for a wide location. *)
demMixPlan[a_Association, rules_] := Module[{sigs = demSignatures[a], pr = a["Probabilities"] /. rules, locs, supp},
    locs = Function[r, KeyDrop[GroupBy[Transpose[{sigs[[r]], pr[[r]]}], First -> Last, Total], 0]] /@ demGroups[a];
    locs = Select[locs, Length[#] > 0 &];
    supp = BitOr @@ Prepend[Keys[#], 0] & /@ locs;
    Function[run,
        With[{bs = demBitPositions[BitOr @@ supp[[run]]]},
            If[ Length[bs] <= $demMixBits,
                {"Block", bs, {demLocalKeys[Keys[#], bs], Values[#]} & /@ locs[[run]]},
                Sequence @@ ({"Gather", {Keys[#], Values[#]}} & /@ locs[[run]])
            ]
        ]
    ] /@ demMixRuns[supp, $demMixBits]
]

(* One location on a vector indexed by its keys: weight 1 - sum on itself, each
   probability on the copy shifted by its key.  wt converts exact weights, red
   reduces (Mod for the modular arithmetic), each term before the sum, so that a sum of
   any length stays below 2^53. *)
demMixVector[vec_, {keys_List, ps_List}, wt_, red_] := With[{r = Range[0, Length[vec] - 1]},
    red[wt[1 - Total[ps]] vec + Total[MapThread[red[#2 vec[[BitXor[r, #1] + 1]]] &, {keys, wt[ps]}]]]
]

(* The distribution over the 2^n values of x, in the arithmetic {wt, red, post}: post
   is applied to every block product (Round and Mod for the modular arithmetic). *)
demMixDistribution[_List, 0, {_, _, post_}] := post[{1}]   (* nothing observed: one value of x, certain *)
demMixDistribution[plan_List, n_Integer, {wt_, red_, post_}] := Module[
    {canonical = Range[n - 1, 0, -1], toCanonical, t, cur},
    t = ArrayReshape[UnitVector[2^n, 1] 1, ConstantArray[2, n]] // post;
    cur = canonical;
    toCanonical[] := (t = Transpose[t, Lookup[First /@ PositionIndex[canonical], cur]]; cur = canonical);
    Scan[
        Function[step, Switch[First[step],
            "Block", Module[{bs = step[[2]], k, g, new},
                k = Length[bs];
                g = Fold[demMixVector[#1, #2, wt, red] &, UnitVector[2^k, 1], step[[3]]];
                new = Join[Select[cur, ! MemberQ[bs, #] &], Reverse[bs]];
                t = Transpose[t, Lookup[First /@ PositionIndex[new], cur]];
                cur = new;
                t = ArrayReshape[
                    post[ArrayReshape[t, {2^(n - k), 2^k}] . N[Partition[g[[Flatten[BitXor[ConstantArray[Range[0, 2^k - 1], 2^k], Range[0, 2^k - 1]]] + 1]], 2^k], Precision[t]]],
                    ConstantArray[2, n]
                ]
            ],
            "Gather", (
                toCanonical[];
                t = ArrayReshape[post[demMixVector[Flatten[t], step[[2]], wt, red]], ConstantArray[2, n]]
            )
        ]],
        plan
    ];
    toCanonical[];
    Flatten[t]
]

(* read to twenty digits first: a term too small for a machine number may stand beside a
   large one *)
demMixArithmetic["Real"] = {N[N[#, 20]] &, Identity, N};

(* The same sums of non-negative terms in long decimal arithmetic, for rates that are exact
   but irrational. *)
$demMixDigits = {100, $exactDigits};
$demMixDigitsBits = 20;
demMixArithmetic[{"Digits", d_Integer}] := {exactDigits[#, d] &, Identity, N[#, d] &};

(* 1 for every class whose probability in arithmetic of d digits agrees with the largest at
   its syndrome to all but the last tenth of the digits. *)
demMixLargest[f_List, d_Integer] := With[{top = Max /@ Transpose[f]},
    Boole[MapThread[#1 >= (1 - 10^(-9 d / 10)) #2 &, {#, top}]] & /@ f
]

(* The candidates that survive arithmetic of more and more digits, stopping when one is left
   at every syndrome.  open says which syndromes the columns are. *)
demMixSeparate[plan_List, n_Integer, shape_, open_List, candidates_List] := Fold[
    Function[{cand, d}, If[Max[Total[cand]] < 2, cand,
        cand demMixLargest[cand shape[demMixDistribution[plan, n, demMixArithmetic[{"Digits", d}]]][[All, open]], d]]],
    candidates, $demMixDigits
]
demMixArithmetic[{"Mod", q_Integer}] = {
    Mod[Numerator[#] PowerMod[Denominator[#], -1, q], q] &,
    Mod[#, q] &,
    N[Mod[Round[#], q]] &
};

(* The probabilities of each location of the plan. *)
demMixWeights[plan_List] := Join[
    Catenate @ Cases[plan, {"Block", _, locs_} :> locs[[All, 2]]],
    Cases[plan, {"Gather", {_, ps_}} :> ps]
]

(* The first k primes below 2^22 that divide no denominator of the weights.  A
   denominator d has at most Log2[d] / 21 prime factors above 2^21, which bounds how many
   primes there can be to skip. *)
demMixPrimes[plan_List, k_Integer] := With[{dens = DeleteDuplicates[Denominator[Flatten[demMixWeights[plan]]]]},
    Take[Select[
        NestList[NextPrime[#, -1] &, NextPrime[2^22, -1], k + Total[Floor[Log2[N[dens]] / 21]]],
        Function[q, AllTrue[dens, Mod[#, q] != 0 &]]], k]
]

(* P[class] - P[first candidate] for the candidate classes of each syndrome, exactly, as
   integers over one common denominator; candidates and the result are arrays of classes by
   syndromes.  den, the product over the locations of a common denominator of their
   weights, makes every probability an integer between 0 and den, so a difference is known
   from its residues modulo primes whose product exceeds 2 den.  A difference with all
   residues 0 is 0, so only the others are kept and put together.  shape turns the
   distribution into classes by syndromes, at the syndromes asked for. *)
demMixExactDifferences[plan_List, n_Integer, shape_, candidates_List] := With[
    {den = Times @@ (LCM @@ Denominator[#] & /@ demMixWeights[plan]),
     first = candidates (1 - Unitize[Accumulate[candidates] - 1])},
    {primes = demMixPrimes[plan, Ceiling[BitLength[2 den] / 21]]},
    {residues = SparseArray[Function[q, With[{f = shape[Round[demMixDistribution[plan, n, demMixArithmetic[{"Mod", q}]]]]},
        {reference = Total[first f]},
        SparseArray[Flatten[candidates Mod[(# - reference) Mod[den, q] & /@ f, q]]]]] /@ primes]},
    {columns = Union[residues["NonzeroPositions"][[All, 2]]]},
    ArrayReshape[
        Normal @ SparseArray[
            Thread[columns -> (With[{r = ChineseRemainder[#, primes]}, If[r > den, r - Times @@ primes, r]] & /@
                Transpose[Normal[residues[[All, columns]]]])],
            Length[First[residues]]
        ],
        Dimensions[candidates]
    ]
]


(* 1 for every syndrome, a column of candidates, at which all the candidate classes have the
   same probability as functions of the irrational numbers in the rates.  The plan has a
   generic rational number for each of those (genericNumbers), and is compared exactly. *)
demMixIdentical[plan_List, n_Integer, shape_, open_List, candidates_List] := If[
    ! VectorQ[Flatten[demMixWeights[plan]], MatchQ[#, _Integer | _Rational] &],
    0 First[candidates],
    1 - Unitize[Total[Abs[demMixExactDifferences[plan, n, shape[#][[All, open]] &, candidates]]]]
]

(* A bound on the relative error of every entry of the machine-real distribution.  All
   the arithmetic adds non-negative terms, so a sum of m of them carries at most m
   roundings of its own size: each block product adds 2^k + 1, each location in a
   block matrix or a gather adds one per effect plus a few. *)
demMixErrorBound[plan_List] := $MachineEpsilon/2 Total[Replace[plan, {
    {"Block", bs_, locs_} :> 2^Length[bs] + 1 + Total[Length[First[#]] + 3 & /@ locs],
    {"Gather", {keys_, _}} :> Length[keys] + 3
}, {1}]]

(* 1 for every class whose machine-real probability is within the relative error bound of
   the largest at its syndrome, 0 for the others.  The absolute term bounds what underflow
   can take from a probability: at most $MinMachineNumber at every rounding. *)
demMixCandidates[f_List, tol_] := With[{top = Max /@ Transpose[f]},
    UnitStep[# - (1 - tol) top + tol/$MachineEpsilon $MinMachineNumber] & /@ f
]

(* For every syndrome the observable class with the most accepted probability, and the
   number of syndromes where machine arithmetic cannot make that choice.  The machine-real
   distribution leaves, at each syndrome, the classes that its error bound cannot tell from
   the most probable one.  When more than one is left, the exact differences of their
   probabilities decide, and the first class wins an exact tie.  Syndromes whose remaining
   classes are not all equal are the near-ties that are counted.  Irrational rates have no
   residues: there the distribution is computed again with more digits, on up to
   2^$demMixDigitsBits patterns, and of the classes that still agree to nearly all of them the
   first is taken.  They are an exact tie when they agree whatever the values of the
   irrational numbers; the other syndromes are counted, and a message says that there are
   some.  Decimal rates and
   references are read as fractions before any arithmetic (see exactRates).  Symbolic
   rates are read where the largest physical error rate is
   $QECDecoderProbeRate, or the number given instead, or at the point the rules
   given set. *)
(* The table needs the whole joint distribution of detectors, observables and
   heralds, so its size is checked here, before anything is built or stored.  Every
   route that wants the likelihood decoder -- exact, sampled, a sweep, the
   code-capacity transform -- comes through this function. *)
demMaximumLikelihoodData[a_Association, ref_] /; ! referenceResolvedQ[a, ref] := decoderReference[a, ref]
demMaximumLikelihoodData[a_Association, _] /; 2^demBits[a] > $QECExactDetectorLimit :=
    qecMessageFailure[QECLogicalErrorRate::detbig, a["Detectors"], a["Observables"] + Lookup[a, "Heralds", 0],
        2^demBits[a], $QECExactDetectorLimit]

demMaximumLikelihoodData[a_Association, ref_] := qecMemoKey[demMaximumLikelihoodData[a, ref]] = Module[
    {exact, reference = exactRates[ref], rules, plan, n = demBits[a], shape, f, candidates, open, exactQ, values, best, nearTies,
        no = a["Observables"], nh = Lookup[a, "Heralds", 0]},
    exact = exactModel[a];
    rules = decoderReference[exact, reference];
    plan = demMixPlan[exact, rules];
    (* the accepted entries, one row per class: x = (syndrome, observables, heralds)
       with no herald fired *)
    shape = Transpose[ArrayReshape[#, {2^a["Detectors"], 2^no, 2^nh}][[All, All, 1]]] &;
    f = shape[demMixDistribution[plan, n, demMixArithmetic["Real"]]];
    candidates = demMixCandidates[f, 4 demMixErrorBound[plan]];
    best = Total[Range[2^no] candidates];
    open = Pick[Range[Length[best]], UnitStep[Total[candidates] - 2], 1];
    If[ open === {}, Return[<|"Table" -> syndromeVector[best - 1], "NearTies" -> 0|>, Module]];
    candidates = candidates[[All, open]];
    exactQ = VectorQ[Flatten[demMixWeights[plan]], MatchQ[#, _Integer | _Rational] &];
    If[ ! exactQ,
        (* irrational rates: only the classes the longer arithmetic cannot separate stay, and
           those are tied exactly, or not known to be *)
        If[n <= $demMixDigitsBits, candidates = demMixSeparate[plan, n, shape, open, candidates]];
        best[[open]] = First /@ (Flatten[Position[#, 1]] & /@ Transpose[candidates]);
        nearTies = If[Max[Total[candidates]] < 2, 0,
            Count[UnitStep[Total[candidates] - 2] Unitize[Max /@ Transpose[f[[All, open]]]] (1 -
                demMixIdentical[demMixPlan[Append[exact, "Probabilities" -> genericNumbers[exact["Probabilities"] /. rules]], {}],
                    n, shape, open, candidates]), 1]];
        If[nearTies > 0, Message[QECLogicalErrorRate::neartie, 2^a["Detectors"]]];
        Return[<|"Table" -> syndromeVector[best - 1], "NearTies" -> nearTies|>, Module]
    ];
    values = Transpose[demMixExactDifferences[plan, n, shape[#][[All, open]] &, candidates]];
    values = MapThread[Pick[#1, #2, 1] &, {values, Transpose[candidates]}];
    best[[open]] = MapThread[Pick[Range[2^no], #2, 1][[First[Ordering[-#1, 1]]]] &, {values, Transpose[candidates]}];
    <|"Table" -> syndromeVector[best - 1], "NearTies" -> Count[values, Except[{x_ ..}]]|>
]

demMaximumLikelihoodTable[a_Association] := demMaximumLikelihoodTable[a, Automatic]
demMaximumLikelihoodTable[a_Association, ref_] := Replace[demMaximumLikelihoodData[a, ref], d_Association :> d["Table"]]

decoderLookup[syndromeVector[v_List], keys_List] := AssociationThread[keys, v[[keys + 1]]]
