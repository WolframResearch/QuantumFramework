(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]


PackageScope[$QECTransformChunk]
PackageScope[syndromeVector]
PackageScope[whtTransform]
PackageScope[whtSpan]
PackageScope[demBits]
PackageScope[whtLocationTables]
PackageScope[whtGroups]
PackageScope[keptSums]
PackageScope[demJointLaw]
PackageScope[jointLaw]
PackageScope[failureWeights]
PackageScope[unansweredWeights]
PackageScope[everyRun]
PackageScope[leftSums]
PackageScope[exactly]
PackageScope[inDecimals]
PackageScope[demMaximumLikelihoodTable]
PackageScope[demMaximumLikelihoodData]
PackageScope[demTableVector]
PackageScope[locationLaws]
PackageScope[demBitPositions]
PackageScope[demLocalKeys]
PackageScope[demMixVector]
PackageScope[demMixArithmetic]
PackageScope[idleWeight]
PackageScope[demSignatures]
PackageScope[demBestFailure]
PackageScope[demBestReport]
PackageScope[demBestLeft]
PackageScope[demBestClasses]
PackageScope[onPieces]
PackageScope[progressMap]
PackageScope[minimumRanges]
PackageScope[rationalPolynomialsQ]
PackageScope[whtHadamardBlock]


(* EXACT RATES BY THE WALSH-HADAMARD TRANSFORM.  Let x be the N bits of a record: detectors,
   observables and heralds.  The law of x is the convolution over GF(2)^N of the laws of the
   locations, and the transform turns it into a product.  A location whose outcomes exclude each
   other, with probabilities p_r and effects s_r, has

       f(k) = sum_x P_location(x) (-1)^(k.x) = 1 - 2 sum_(r : k.s_r odd) p_r,

   and with W the indicator of failure of a decision, and What its transform,

       P_fail = 2^-N sum_k What(k) prod_locations f_location(k).

   What is a vector of integers and is computed in machine arithmetic without rounding (|What| <=
   2^N < 2^53).  The product takes few distinct values: at a depolarizing CNOT 0 or 8 of the 15
   Paulis are odd under any k, so the factor is 1 or 1 - 16 p/15.  So the k are grouped by how
   many locations contribute each factor, What is summed in each group, and the symbolic part is
   a short sum of monomials.

   SPEED.  The factor of a location depends on k through a few parities, at most four for a CNOT.
   With k split into a high and a low half, a parity is the XOR of one of each half, so the
   parities of several locations come from two short tables and one Outer, and their joint factor
   from one lookup.  Locations are taken together up to ten bits, and k in blocks of
   $QECTransformChunk.

   THE MOST PROBABLE CLASS for each syndrome is chosen from probabilities built with non-negative
   steps only, since the rounding of an inverse transform would leave rare syndromes without a
   correct digit (see the last section). *)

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
whtHadamardBlock[b_Integer] := qecMemoKey[whtHadamardBlock[b]] = Nest[KroneckerProduct[#, {{1., 1.}, {1., -1.}}] &, {{1.}}, b]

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
whtGroupSums[a_Association, ws_List] := Replace[whtGroups[a], {factors_, radix_, maxCount_, kmax_, batches_} :>
    {factors, radix, maxCount, whtSums[batches, demBits[a], ws, kmax]}]

(* {factors, radix, the largest count of each factor, number of possible groups, batches of
   the group of k}, or $Failed when the groups cannot be numbered.  With byClass the k are also
   told apart by their class bits: each is counted like one more location, above the others. *)
whtGroups[a_Association, byClass_ : False] := With[
    {n = demBits[a], tables = whtLocationTables[demSignatures[a], a["Probabilities"], demGroups[a]]},
    {factors = DeleteCases[DeleteDuplicates[Catenate[tables[[All, 2]]]], 1]},
    {maxCount = Function[f, Count[tables[[All, 2]], t_ /; MemberQ[t, f]]] /@ factors},
    (* Most after FoldList, not before: with no factors at all -- a model with no
       faults -- the radix is empty rather than Most[{}] *)
    {radix = Most[FoldList[Times, 1, maxCount + 1]]},
    {size = If[factors === {}, 1, Last[radix] (Last[maxCount] + 1)]},
    {scoredBits = If[byClass, Range[0, a["Observables"] - 1], {}]},
    {kmax = size 2^Length[scoredBits]},
    If[ kmax > 2^60,
        $Failed,
        {
            factors, radix, maxCount, kmax,
            whtBatches[
                Join[tables, {{2^(Lookup[a, "Heralds", 0] + #)}, scoredBit[#]} & /@ scoredBits], n,
                Function[t, Replace[t[[2]], {
                    scoredBit[j_] :> {0, size 2^j},
                    fs_ :> Prepend[radix, 0][[Lookup[AssociationThread[factors, Range[Length[factors]]], fs, 0] + 1]]}]],
                Plus]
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

(* THE COMMON SUM.  With w(r, c) the probability of a kept run with results r and logical class
   c, it gives for every array W of weights, records by classes,

       sum_(r, c) W(r, c) w(r, c) .

   The weights are the question.  With d(r) the class a decision names, -1 for no answer:
   the run is kept, W = 1; the decision fails, W = 1 where c != d(r); the logical error e is
   left, W = 1 where c = d(r) xor e.  Only runs in which no herald fired are kept.  One pass
   over the groups serves all the arrays.  Exact, and symbolic if the rates are.  Where nearly
   every location has its own rate there are too many groups to number, and w itself is
   worked out. *)
keptSums[a_Association, ws_List] := With[
    {n = demBits[a], kept = UnitVector[2^Lookup[a, "Heralds", 0], 1]},
    Replace[whtGroupSums[a, whtTransform[Flatten[Outer[Times, #, kept]], n] & /@ ws], {
        g_List :> (whtCollect[g, #, n] & /@ Last[g]),
        _ :> With[{law = jointLaw[a, demSignatures[a], n][[;; ;; Length[kept]]]}, Expand[Flatten[#] . law] & /@ ws]}]
]

(* THE JOINT LAW: the probability of every x < 2^bits, the xor of the effects of what happens,
   an integer for each row.  One location at a time, its outcomes exclusive:

       P'[x] = P[x] (1 - sum_r p_r) + sum_r p_r P[x xor s_r]

   Rational rates are scaled to integer weights over each location's own denominator, so the
   fold is integer arithmetic and one division at the end; symbols give polynomials. *)
jointLaw[a_Association, effects_List, bits_Integer] := With[
    {p = a["Probabilities"], start = UnitVector[2^bits, 1]},
    {locations = Function[rows, Normal[GroupBy[Transpose[{effects[[rows]], p[[rows]]}], First -> Last, Total]]] /@ demGroups[a]},
    {step = Function[{law, d, l}, convolutionStep[law, d - d Total[Values[l]], Keys[l], d Values[l]]]},
    If[ VectorQ[p, MatchQ[#, _Integer | _Rational] &],
        With[{ds = LCM @@ Denominator[Values[#]] & /@ locations}, Fold[step[#1, #2[[1]], #2[[2]]] &, start, Transpose[{ds, locations}]] / Times @@ ds],
        Fold[Expand[step[#1, 1, #2]] &, start, locations]
    ]
]

(* That of detectors and observables, detectors first and most significant, whatever the
   heralds read, at the rates that the rules give. *)
demJointLaw[a_Association, rules_] := jointLaw[Append[a, "Probabilities" -> (a["Probabilities"] /. rules)],
    BitShiftRight[demSignatures[a], Lookup[a, "Heralds", 0]], a["Detectors"] + a["Observables"]]

failureWeights[d_List, observables_Integer] := Unitize[Outer[Plus, d, -Range[0, 2^observables - 1]]]
unansweredWeights[d_List, observables_Integer] := ConstantArray[UnitStep[-1 - d], 2^observables] // Transpose
everyRun[a_Association] := ConstantArray[1, {2^a["Detectors"], 2^a["Observables"]}]

(* The probability of each logical error e = 0, 1, ... left behind, all from one transform.  The
   weights of e are those of e = 0, W(r, c) = 1 where c = d(r), moved by e in the class, which
   multiplies their transform by the sign (-1)^(e.s), s being the class bits of k.  So the k are
   grouped by their factors and by s, and a transform over s gives every e.  Where there are too
   many groups to number, w itself is worked out, as in keptSums. *)
leftSums[a_Association, d_List] := With[{kept = UnitVector[2^Lookup[a, "Heralds", 0], 1]},
    Replace[classSums[a, whtTransform[Flatten[Outer[Times, 1 - failureWeights[d, a["Observables"]], kept]], demBits[a]]], {
        {vectors_List, monomials_List} :> Expand[monomials . vectors + ConstantArray[0, 2^a["Observables"]]],
        $Failed :> With[{law = Partition[jointLaw[a, demSignatures[a], demBits[a]][[;; ;; Length[kept]]], 2^a["Observables"]], answered = Flatten[Position[d, _ ? NonNegative, {1}, Heads -> False]]},
            Expand[Total[MapThread[leftOf, {law[[answered]], d[[answered]]}]] + ConstantArray[0, 2^a["Observables"]]]]}]
]

(* {integers, groups by classes; the monomial of each group} of the sum over k of signs, the transform of the
   weights of class 0, for every class that the weights are moved by; $Failed where the groups cannot be numbered *)
classSums[a_Association, signs_List] := Replace[whtGroups[a, True], {factors_, radix_, maxCount_, kmax_, batches_} :> With[
    {n = demBits[a], no = a["Observables"]},
    {size = kmax / 2^no, sums = First[whtSums[batches, n, {signs}, kmax]]},
    {byGroup = GroupBy[Normal[sums], Mod[First[#], size] & -> (Quotient[First[#], size] + 1 -> Last[#] &)]},
    If[ Length[byGroup] 2^no > qecLimit["SymbolicTerms"],
        symbolicRefusal[a, Length[byGroup] 2^no],
        {whtTransform[Normal[SparseArray[#, 2^no]], no] & /@ Values[byGroup],
         2^-n (whtMonomial[#, factors, radix, maxCount] & /@ Keys[byGroup])}
    ]
]]

(* DECIMAL RATES.  A sum reaches a small failure by subtracting numbers of order one, which in
   machine arithmetic leaves an error of about 10^-16 however small the answer is.  So f is
   worked out on the model with its decimal rates read as the fractions they stand for
   (exactModel), and only its result is made decimal, in the precision of the rates. *)
exactly[f_, a_Association] := If[decimalQ[modelRates[a]],
    With[{digits = decimalPrecision[modelRates[a]], exact = exactModel[a]}, onCoefficients[inDecimals[digits], inNoise[f[exact], exact]]],
    inNoise[f[a], a]
]

(* An exact result to this many digits.  Its irrational constants are first taken to 150 digits, since a small
   failure is a difference of numbers of order one, as in 1 - 3 q^2 - ... with q = (1 + Exp[-10^-8])/2. *)
inDecimals[digits_][x_] := N[If[FreeQ[x, _ ? irrationalQ], x, decimalConstants[x /. y : Power[E, _ ? NumericQ] :> With[{d = N[y, 150]}, d /; True]]], digits]
irrationalQ[x_] := NumericQ[x] && Precision[x] === Infinity && ! MatchQ[x, _Integer | _Rational]

(* A FORMULA THAT IS SMALL WHERE THE NOISE IS SMALL loses its digits there if it is written in powers of a symbol that is
   not small at that point: 1 - 3 F^2 + 2 F^3 at a fidelity F close to 1.
   - If every rate with the symbol F vanishes at F = 1, a polynomial that vanishes there too is written in powers of 1 - F.
   - If the rates vanish nowhere, as 1/1000 + (1 - F)^2, it is written in powers of a rate, where that is possible. *)
inNoise[x_, a_Association] := With[{rates = DeleteDuplicates[a["Probabilities"]]}, {symbols = freeSymbols[rates]},
    If[ VectorQ[rates, PolynomialQ[#, symbols] &] && VectorQ[rates /. Thread[symbols -> 0], # === 0 &], x,
        With[{points = DeleteCases[noiselessPoint[rates, #] & /@ symbols, None]}, {others = Complement[symbols, Keys[points]]},
            Fold[inPowersOfRate[#1, Select[rates, Function[r, ! FreeQ[r, #2]]], #2] &,
                If[points === {}, x, onPolynomials[aroundPoints[points], Keys[points], x]],
                (* a symbol whose rates all vanish at 0 is small there itself *)
                Select[others, Function[s, ! VectorQ[Select[rates, ! FreeQ[#, s] &], PolynomialQ[#, s] && (# /. s -> 0) === 0 &]]]]]]
]
noiselessPoint[rates_List, x_] := With[{own = Select[rates, ! FreeQ[#, x] &]},
    If[ ! AllTrue[own, PolynomialQ[#, x] &], None,
        With[{zeros = Cases[FactorList[First[own]], {factor_, _} /; Exponent[factor, x] === 1 && VectorQ[CoefficientList[factor, x], MatchQ[_Integer | _Rational]] &&
            Coefficient[factor, x, 0] =!= 0 && AllTrue[own, Expand[# /. x -> - Coefficient[factor, x, 0] / Coefficient[factor, x]] === 0 &] :>
                - Coefficient[factor, x, 0] / Coefficient[factor, x]]},
            (* of several such values the one that a fidelity can have *)
            If[zeros === {}, None, x -> SelectFirst[zeros, 0 < # <= 1 &, First[zeros]]]]]
]
aroundPoints[points_][x_] := If[Expand[x /. points] =!= 0, x, With[{small = Array[\[FormalU], Length[points]]},
    Expand[x /. MapThread[First[#1] -> Last[#1] - Sign[Last[#1]] #2 &, {points, small}]] /. MapThread[#2 -> Sign[Last[#1]] (Last[#1] - First[#1]) &, {points, small}]]]

(* c0 + c1 r + c2 r^2 + ... with a rate r that is not linear in the symbol: the remainders of repeated division by r, if
   none of them contains the symbol; the rates are tried from the lowest degree up. *)
inPowersOfRate[x_, rates_List, s_] := With[{own = SortBy[Select[rates, PolynomialQ[#, s] && Exponent[#, s] > 1 && NumericQ[Coefficient[#, s, Exponent[#, s]]] &], {Exponent[#, s] &, LeafCount}]},
    If[own === {}, x, onPolynomials[Function[y, SelectFirst[powersOf[y, #, s] & /@ own, FreeQ[$Failed], y]], {s}, x]]
]
powersOf[x_, r_, s_] := With[{digits = Rest[NestWhileList[PolynomialQuotientRemainder[First[#], r, s] &, {x, 0}, First[#] =!= 0 &]][[All, 2]]},
    If[FreeQ[digits, s], digits . r^Range[0, Length[digits] - 1], $Failed]
]

(* f put on the polynomials in the symbols that an expression is made of *)
onPolynomials[f_, symbols_, x : _Association | _List | _Min] := onPolynomials[f, symbols, #] & /@ x
onPolynomials[f_, symbols_, HoldPattern[Piecewise[pieces_, other_]]] :=
    Piecewise[{onPolynomials[f, symbols, First[#]], Last[#]} & /@ pieces, onPolynomials[f, symbols, other]]
onPolynomials[_, symbols_, x_] /; FreeQ[x, Alternatives @@ symbols] := x
(* sums and multiples of the smallest of several polynomials *)
onPolynomials[f_, symbols_, x_Times] /; ! FreeQ[x, Min] := onPolynomials[f, symbols, #] & /@ x
onPolynomials[f_, symbols_, x_Plus] /; ! FreeQ[x, Min] := With[{terms = GroupBy[List @@ x, FreeQ[Min]]},
    onPolynomials[f, symbols, Total[Lookup[terms, True, {}]]] + Total[onPolynomials[f, symbols, #] & /@ Lookup[terms, False, {}]]]
onPolynomials[f_, symbols_, x_] /; PolynomialQ[x, symbols] := f[x]
onPolynomials[f_, symbols_, x_] := With[{top = Numerator[x], bottom = Denominator[x]},
    If[bottom =!= 1 && PolynomialQ[top, symbols] && PolynomialQ[bottom, symbols], f[top] / bottom, x]]

(* The rates of a model with the Pauli probabilities its rows came from: the probability of
   no error has no row of its own, and may be the one that was given as a decimal. *)
modelRates[a_Association] := {a["Probabilities"], Lookup[Replace[Lookup[a, "Noise"], Except[_Association] -> <||>], "Probabilities", {}]}


(* ---- the best decision at every rate ---- *)

(* With w(r, c) the probability of an accepted run with detector pattern r and class c, a table
   that answers d at r fails there with probability F(r, d) = sum_(c != d) w(r, c), and the best
   table answers the d with the smallest one.  So the smallest failure probability of all tables
   is, at every value of the symbols in the rates,

       P_fail = sum_r min_d F(r, d) .

   The transform gives all w(r, c) at once.  The k with the same location factors form a group
   with one monomial in the rates, and the inverse transform of the indicator of a group, an
   integer vector over all x, is what that monomial contributes to every probability.  Patterns
   with the same integers have the same polynomials, so each different minimum is written once,
   with the number of its patterns.  $QECLimits["SymbolicTerms"] bounds the 2^bits integers of all groups
   and the terms of the polynomials, a term counted as 16 numbers. *)
QECLogicalErrorRate::symbolbig = "The best decision at every value of `1` needs `2` numbers, past $QECLimits[\"SymbolicTerms\"] (`3`). Put in a number for the rate, or name the rate at which one table is made and kept, as in \"Decoder\" -> {\"MaximumLikelihood\", 1/1000}, or for one readout of a CSS code let the decision use fewer checks, \"Results\" -> \"ReadoutChecks\", or raise the limit.";

(* {failure}, or with heralds {failure, acceptance}, or the refusal *)
demBestFailure[a_Association] := Replace[symbolicWeights[a], {weights_List, monomials_List} :> smallestFailures[a, weights, monomials]]

(* {integers, records by classes by groups, of the runs that are kept; the monomial of each
   group}, whose product is w(r, c), or the refusal *)
symbolicWeights[a_Association] /; 2^demBits[a] > qecLimit["Results"] := patternsRefusal[a]
symbolicWeights[a_Association] := Replace[whtGroups[a], {
    $Failed :> symbolicRefusal[a, Infinity],
    {factors_, radix_, maxCount_, _, batches_} :> With[{n = demBits[a]},
        {keys = If[batches === {}, ConstantArray[0, 2^n], whtScan[batches, n, 0, Plus, Join[#1, #3] &, {}]]},
        {groups = Union[keys]},
        If[ Length[groups] 2^n > qecLimit["SymbolicTerms"],
            symbolicRefusal[a, Length[groups] 2^n],
            {Transpose[ArrayReshape[progressMap[whtTransform[1 - Unitize[keys - #], n] &, groups, "Adding up the probabilities"],
                {Length[groups], 2^a["Detectors"], 2^a["Observables"], 2^Lookup[a, "Heralds", 0]}][[All, All, All, 1]], {3, 1, 2}],
             2^-n whtMonomial[#, factors, radix, maxCount] & /@ groups}
        ]
    ]
}]

symbolicRefusal[a_Association, size_] := qecMessageFailure[QECLogicalErrorRate::symbolbig, Row[Lookup[a, "Symbols", freeSymbols[modelRates[a]]], ", "], size, qecLimit["SymbolicTerms"]]

smallestFailures[a_Association, weights_List, monomials_List] := With[
    {nh = Lookup[a, "Heralds", 0], variables = Variables[modelRates[a]]},
    {totals = Total[weights, {2}]},
    {patterns = Tally[MapThread[Union[Transpose[Transpose[-#1] + #2]] &, {weights, totals}]]},
    {terms = Total[Length /@ patterns[[All, 1]]] writtenTerms[monomials, variables]},
    If[ terms > qecLimit["SymbolicTerms"] / 2^4,
        symbolicRefusal[a, terms 2^4],
        With[{failures = TakeList[polynomialsIn[Join @@ patterns[[All, 1]], monomials, variables], Length /@ patterns[[All, 1]]]},
            Prepend[If[nh === 0, {}, polynomialsIn[{Total[totals]}, monomials, variables]],
                patterns[[All, 2]] . (smallest /@ failures)]]
    ]
]

(* The most terms that a sum of the monomials can have when it is written out. *)
writtenTerms[monomials_List, variables_List] := If[AllTrue[monomials, PolynomialQ[#, variables] &],
    Times @@ Table[1 + Max[Exponent[#, x] & /@ monomials], {x, variables}],
    Length[monomials]]

(* Integer vectors over the groups as the polynomials they stand for: the monomials are
   written out as rows of coefficients first, one column for each power of the variables.  In several
   variables these rows are long and nearly empty, and a few vectors are expanded one by one instead. *)
$expandedOneByOne = 16;
polynomialsIn[vectors_List, monomials_List, {_, __}] /; Length[vectors] <= $expandedOneByOne :=
    progressMap[Expand[# . monomials] &, vectors, "Writing out the probabilities"]
polynomialsIn[vectors_List, monomials_List, variables : {__}] /; rationalPolynomialsQ[monomials, variables] := With[
    {rules = progressMap[CoefficientRules[#, variables] &, monomials, "Writing out the probabilities"]},
    {powers = Union @@ (Keys /@ rules)},
    {rows = Lookup[Association[#], powers, 0] & /@ rules},
    {scale = LCM @@ Denominator[Flatten[rows]]},
    ((vectors . (scale rows)) / scale) . (Times @@ (variables^#) & /@ powers)
]
polynomialsIn[vectors_List, monomials_List, _] := Expand[vectors . monomials]

(* A failure that is zero is the smallest one, whatever the others are. *)
smallest[polynomials_List] := If[MemberQ[polynomials, 0], 0, Min @@ polynomials]

rationalPolynomialsQ[expressions_List, x_] := AllTrue[expressions, PolynomialQ[#, x] &] &&
    VectorQ[Flatten[Values[CoefficientRules[#, x] & /@ expressions]], MatchQ[#, _Integer | _Rational] &]

(* THE RANGES OF THE BEST DECISION.  When the noise is described by one number x, the best
   table stays the same over a range of x, and the rate is written as one polynomial for
   each range.  The number is the one symbol in the rates, or, when all rates are in fixed
   ratios, the largest of them, whatever function of the symbols it is.  Rates that start with
   a higher power of the symbol are described by the largest one, since the values of p^2 end
   at zero and those of p do not.  Where the decision
   can change at more than $rangesDifferences places, only the range next to x = 0 is
   written as a polynomial, and the rate above it is the sum of minima. *)
$rangesDifferences = 400;

demBestReport[a_Association] := exactly[inOneNumber[bestReportIn], a]

(* f[model, x, nonnegative] with the number x that describes the noise and what has to be at
   least zero for the rates to be probabilities; x is None if there is no such number. *)
inOneNumber[f_][a_Association] := With[
    {rates = a["Probabilities"], totals = Total[a["Probabilities"][[#]]] & /@ demGroups[a], symbols = freeSymbols[a["Probabilities"]]},
    {largest = largestInRatio[totals]},
    {inRatio = largest =!= None && VectorQ[Together[rates / largest], MatchQ[#, _Integer | _Rational] &]},
    Which[
        Length[symbols] === 1 && rationalPolynomialsQ[rates, First[symbols]] && ! (inRatio && Exponent[largest, First[symbols], Min] > 1),
            f[a, First[symbols], Union[rates, 1 - totals]],
        inRatio,
            Module[{x}, Replace[f[Join[a, <|"Probabilities" -> Together[rates / largest] x, "Symbols" -> symbols|>], x, {x, 1 - x}],
                r : (_Association | _List) :> (r /. x -> largest)]],
        True,
            f[a, None, {}]
    ]
]

(* The largest of several rates in rational ratios to each other, or None. *)
largestInRatio[totals_List] := With[{base = SelectFirst[totals, ! zeroRateQ[#] &, None]},
    {ratios = If[base === None, {}, Together[totals / base]]},
    If[ratios =!= {} && VectorQ[ratios, MatchQ[#, _Integer | _Rational] &], base Max[ratios], None]
]

(* The probability of keeping the run depends on no decision, so it is given also where the
   best decision is too large to calculate. *)
bestReport[a_Association] := Replace[demBestFailure[a], {
    r_List :> bestReportOf[r, a],
    f_ ? FailureQ /; Lookup[a, "Heralds", 0] > 0 :> <|"Rate" -> f, "Acceptance" -> demAcceptance[a], "Failure" -> f|>
}]
bestReportOf[{failure_}, _] := Append[rateReport[failure, None], "NearTies" -> 0]
bestReportOf[weights : {_, _}, a_Association] := Append[conditionalReport[weights, a], "NearTies" -> 0]

bestReportIn[a_Association, None, _] := bestReport[a]
bestReportIn[a_Association, x_, nonnegative_List] := Replace[bestReport[a], r_Association /; ! FailureQ[r["Failure"]] :>
    bestReportOf[{minimumRanges[r["Failure"], x, nonnegative], If[Lookup[a, "Heralds", 0] > 0, r["Acceptance"], Nothing]}, a]]

minimaIn[expression_] := DeleteDuplicates[Cases[{expression}, _Min, {0, Infinity}]]

(* An expression in x that takes the smallest of several polynomials, written out for each
   range of x in which every minimum keeps its place.  Only the values of x at which all of
   nonnegative are at least zero are described. *)
minimumRanges[expression_, x_, nonnegative_List] := With[
    {minima = minimaIn[expression]},
    {differences = differencesIn[List @@@ minima]},
    Which[
        minima === {}, expression,
        differences === None, firstRange[expression, minima, x, nonnegative],
        True, allRanges[expression, minima, differences, x, nonnegative]
    ]
]

(* the different differences of two polynomials of the same row, or None if they are more than
   $rangesDifferences or more pairs than $pairsTried would have to be written down to find out *)
$pairsTried = 2^16;
differencesIn[rows_List] := If[Total[Binomial[Length[#], 2] & /@ rows] > $pairsTried, None,
    With[{differences = DeleteCases[Union[Subtract @@@ Catenate[Subsets[#, {2}] & /@ rows]], 0]},
        If[Length[differences] > $rangesDifferences, None, differences]]]

(* The ranges end at roots of the differences, found exactly. *)
allRanges[expression_, minima_List, differences_List, x_, nonnegative_List] := With[
    {ranges = rangesBetweenRoots[differences, x, nonnegative]},
    If[ ranges === {},
        expression,
        With[{sum = chosenSum[List @@@ minima, minimaCounts[expression, minima], expression /. _Min -> 0, x]},
            rangesPiecewise[Transpose[{
                progressMap[Function[range, sum[Function[values, First[Ordering[values, 1]]], range[[2]]]], ranges, "Writing the failure rate in ranges"],
                ranges[[All, 3]]}], x]]
    ]
]

(* the factors of the minima in a sum of multiples of them *)
minimaCounts[expression_, minima_List] := With[{terms = If[Head[expression] === Plus, List @@ expression, {expression}]},
    Lookup[Association[Cases[terms, c_. m_Min :> (m -> c)]], minima, 0]]

(* chosenSum[rows, counts, rest, x][choose, v] is rest plus the sum over the rows of counts times the
   polynomial that choose names by its position, from the values of the row's polynomials at v.  The polynomials
   are kept as arrays of coefficients, so nothing is expanded again for another v. *)
chosenSum[rows_List, counts_List, rest_, x_] := With[
    {powers = 1 + Max[0, Exponent[Flatten[rows], x]]},
    {coefficients = Map[PadRight[CoefficientList[#, x], powers] &, rows, {2}]},
    Function[{choose, v}, With[{at = If[MatchQ[v, _Integer | _Rational], v, N[v, 100]]},
        {monomials = Prepend[at^Range[powers - 1], 1]},
        Expand[rest + (counts . MapThread[Part, {coefficients, choose[# . monomials] & /@ coefficients}]) . x^Range[0, powers - 1]]
    ]]
]

(* {start, a value inside, end} of each range between the roots of the differences, at whose
   values of x all of nonnegative are at least zero.  A root at which they are, between two ranges
   where they are not, is a range by itself, {root, root, root}. *)
rangesBetweenRoots[differences_List, x_, nonnegative_List] := With[
    (* different irreducible factors have no root in common *)
    {factors = DeleteCases[Union[Catenate[FactorList[#][[All, 1]] & /@ Union[differences, nonnegative]]], _ ? NumericQ]},
    {roots = NumericalSort[Flatten[polynomialRoots[#, x] & /@ factors]]},
    {samples = If[roots === {}, {1/2}, Join[{Floor[First[roots]] - 1}, midpoint @@@ Partition[roots, 2, 1], {Ceiling[Last[roots]] + 1}]]},
    {allowed = Function[v, AllTrue[nonnegative, atLeastZero[#, x, v] &]] /@ samples},
    {alone = MapThread[! #1 && ! #2 && AllTrue[nonnegative, Function[f, atLeastZero[f, x, #3]]] &, {Most[allowed], Rest[allowed], roots}]},
    (* in the order of x: a range, then the root at its end *)
    Pick[
        Riffle[Transpose[{Prepend[roots, -Infinity], samples, Append[roots, Infinity]}], {#, #, #} & /@ roots],
        Riffle[allowed, alone]
    ]
]

(* POLYNOMIALS AT AN EXACT NUMBER v, a fraction or the root of a polynomial: their values, exact or
   to 100 digits; whether two of them have the same value, to many digits first, since nearly all
   differ there, and then exactly; and whether one is at least zero. *)
valuesAt[fs_List, x_, v : (_Integer | _Rational)] := fs /. x -> v
valuesAt[fs_List, x_, v_] := fs /. x -> N[v, 100]
equalAt[f_, g_, x_, v_] := f === g || Abs[First[valuesAt[{f - g}, x, v]]] < 10^-40 && PossibleZeroQ[(f - g) /. x -> v, Method -> "ExactAlgebraics"]
atLeastZero[f_, x_, v_] := First[valuesAt[{f}, x, v]] > 0 || equalAt[f, 0, x, v]

(* THE RANGE NEXT TO x = 0.  Just above zero the smaller of two polynomials is the one with
   the smaller coefficient at the lowest power where they differ, so the smallest one comes
   first among the lists of coefficients.  It stays the smallest up to the first positive
   root of its difference from another one.  The range is written out if the values of x
   that are described start at zero. *)
firstRange[expression_, minima_List, x_, nonnegative_List] := With[
    {smallest = Function[ps, ps[[First[Ordering[PadRight[CoefficientList[ps, x]]]]]]] /@ (List @@@ minima)},
    {ends = progressFold[smallestRoot[x], Infinity, positiveRootsPart[x] /@ DeleteCases[Union[Catenate[List @@@ minima - smallest]], 0],
        "Finding where the best decision first changes"]},
    If[ AllTrue[nonnegative, signAbove[x][#] >= 0 &] && AnyTrue[nonnegative, signAbove[x][# /. x -> -x] < 0 &] && ends < Infinity,
        (* values of x below zero are named where there are any, as for the rate p + p^2 *)
        With[{below = AnyTrue[rangesBetweenRoots[{}, x, nonnegative], First[#] < 0 &]},
            Piecewise[{{Expand[expression /. Thread[minima -> smallest]], If[below, 0 <= x <= ends, x <= ends]}}, expression]],
        expression
    ]
]

signAbove[x_][f_] := Sign[FirstCase[CoefficientList[f, x], Except[0], 0]]

(* f without its powers of x, with integer coefficients *)
positiveRootsPart[x_][f_] := With[{c = CoefficientList[f, x]}, {k = LengthWhile[c, # === 0 &]},
    (LCM @@ Denominator[c]) FromDigits[Reverse[Drop[c, k]], x]]

(* The smallest positive root of f if it is below end, which is Infinity or a root found
   before; the count of roots, up to a rational number just above end, settles most f. *)
smallestRoot[x_][end_, f_] := If[
    CountRoots[f, {x, 0, If[end === Infinity, Infinity, Rationalize[N[end, 30], 10^-25] + 10^-24]}] === 0,
    end,
    First[NumericalSort[Append[Flatten[Values[Solve[f == 0 && 0 < x < end, x, Reals]]], end]]]
]

polynomialRoots[f_, x_] := DeleteDuplicates[Flatten[Values[Solve[f == 0, x, Reals]]]]

(* {expression, end of its range} in order; neighbours with the same one are one range *)
rangesPiecewise[ranges_List, x_] := With[{joined = Last /@ SplitBy[ranges, First]},
    If[Length[joined] === 1, joined[[1, 1]],
        Piecewise[{#1, x <= #2} & @@@ Most[joined], joined[[-1, 1]]]]
]


(* ---- the logical error that the best decision leaves ---- *)

(* With d(r) the most probable class of the record r, the lowest one in a tie, the logical error
   e is left with probability

       q(e) = sum_r w(r, d(r) xor e) .

   d changes with the rates.  For noise that is described by one number x, each q(e) is one
   polynomial for each range of x in which d stays the same.  The failure does not jump where d
   changes, but the other q(e) can, so the two ranges say which of them has the end point.  For
   several numbers, or more than $rangesDifferences places where d can change, q(e) is a sum
   over the records, each with the condition for its most probable class. *)
demBestLeft[a_Association] := exactly[inOneNumber[bestLeftIn], a]

bestLeftIn[a_Association, x_, nonnegative_List] := Replace[symbolicWeights[a], {weights_List, monomials_List} :> With[
    {variables = Variables[modelRates[a]], records = Tally[weights], classes = 2^a["Observables"]},
    {terms = Length[records] classes writtenTerms[monomials, variables]},
    If[ terms > qecLimit["SymbolicTerms"] / 2^4,
        symbolicRefusal[a, terms 2^4],
        With[
            {w = Partition[polynomialsIn[Join @@ records[[All, 1]], monomials, variables], classes], counts = records[[All, 2]]},
            {differences = If[x === None, None, differencesIn[Union /@ w]]},
            Which[
                differences =!= None,
                    leftByRange[w, counts, rangesBetweenRoots[differences, x, nonnegative], x],
                conditionTerms[w] > qecLimit["SymbolicTerms"] / 2^2,
                    symbolicRefusal[a, 2^2 conditionTerms[w]],
                True,
                    counts . progressMap[leftByCondition, w, "Comparing the classes of each record"]
            ]
        ]
    ]
]]

(* w(r, d xor e) for e = 0, 1, ... *)
leftOf[row_List, d_Integer] := row[[BitXor[d, Range[0, Length[row] - 1]] + 1]]

(* The most probable class of a record as a function of the rates, from the probabilities of its
   classes, by conditions that are read in order.  Classes that are equally probable at all rates count
   as the lowest of them. *)
classByCondition[row_List] := With[{d = First /@ Values[PositionIndex[row]]},
    If[ Length[d] === 1,
        First[d] - 1,
        Piecewise[{# - 1, And @@ Function[f, factored[row[[#]] - f] >= 0] /@ row[[DeleteCases[d, #]]]} & /@ Most[d], Last[d] - 1]
    ]
]
(* the most terms of the differences of the classes of each record, all pairs of them *)
conditionTerms[w_List] := Total[Function[row, With[{d = Union[row]},
    (Length[d] - 1) Total[If[Head[#] === Plus, Length[#], 1] & /@ d]]] /@ w]
(* a long difference stays as it is: factors would not make it shorter to read, and finding them can take hours *)
factored[f_] := If[Head[f] === Plus && Length[f] > $factoredTerms, f, Factor[f]]
$factoredTerms = 1000;
leftByCondition[row_List] := With[{class = classByCondition[row]},
    Table[onPieces[row[[BitXor[#, e] + 1]] &, class], {e, 0, Length[row] - 1}]]

(* f of a value, or of each of the values that a Piecewise takes *)
onPieces[f_, HoldPattern[Piecewise[pieces_, rest_]]] := Piecewise[{f[#1], #2} & @@@ pieces, f[rest]]
onPieces[f_, value_] := f[value]

leftByRange[w_List, counts_List, {}, _] := counts . (leftByCondition /@ w)
leftByRange[w_List, counts_List, ranges_List, x_] := With[
    {left = Function[v, Expand[counts . MapThread[leftOf, {w, firstLargest[#, x, v] & /@ w}]]], ends = endsOf[ranges]},
    {values = progressMap[left, Join[ranges[[All, 2]], ends], "Writing the logical errors in ranges"]},
    {inside = values[[;; Length[ranges]]], at = values[[Length[ranges] + 1 ;;]]},
    Table[piecewiseInRanges[inside[[All, e]], AssociationThread[ends, at[[All, e]]], ranges, x, equalAt[#1, #2, x, #3] &], {e, Length[First[w]]}]
]
endsOf[ranges_List] := Select[DeleteDuplicates[Flatten[ranges[[All, {1, 3}]]]], NumericQ]

(* The first of the classes, from 0, whose polynomial has the largest value at v. *)
firstLargest[row_List, x_, v_] := With[{values = valuesAt[row, x, v]}, {top = First[Ordering[values, -1]]},
    {near = Flatten[Position[values, value_ /; Abs[value - values[[top]]] < 10^-40, {1}, Heads -> False]]},
    SelectFirst[near, equalAt[row[[#]], row[[top]], x, v] &] - 1]

(* One function of x as one expression, from what it is inside the ranges and at their ends.  An end
   belongs to a range beside it that has the right value there, same[inside, at the end, end], or
   stands by itself. *)
piecewiseInRanges[inside_List, at_Association, ranges_List, x_, same_] := With[
    {alone = Select[Keys[at], Function[end,
        NoneTrue[Pick[inside, MemberQ[#[[{1, 3}]], end] & /@ ranges], same[#, at[end], end] &]]],
     joined = Last /@ SplitBy[Transpose[{inside, ranges[[All, 3]]}], First]},
    {pieces = Join[{at[#], x == #} & /@ alone, {#1, If[same[#1, at[#2], #2], x <= #2, x < #2]} & @@@ Most[joined]]},
    If[pieces === {}, joined[[1, 1]], Piecewise[pieces, joined[[-1, 1]]]]
]


(* ---- the best decision itself, at every rate ---- *)

(* The most probable class of one record, or of All, as a function of the symbols in the rates: a class,
   or a Piecewise of classes.  One record needs only the probabilities of its own classes, so it is
   answered also where the array for all records is too large.  Decimal rates are read as fractions,
   and the conditions are exact. *)
demBestClasses[a_Association, records_] := inOneNumber[classesIn[records]][exactModel[a]]

classesIn[records_][a_Association, x_, nonnegative_List] := Replace[classProbabilities[a, records], w_List :> With[
    {rows = DeleteDuplicates[w]},
    If[ x === None && conditionTerms[rows] > qecLimit["SymbolicTerms"] / 2^2,
        symbolicRefusal[a, 2^2 conditionTerms[rows]],
        Lookup[AssociationThread[rows, progressMap[classOf[x, nonnegative], rows, "Comparing the classes of each record"]], w]]
]]

(* At an end where the record cannot occur every class is as good as another, so nothing is said there. *)
classOf[None, _][row_List] := classByCondition[row]
classOf[x_, nonnegative_List][row_List] := With[
    {ranges = rangesOfLargest[Union[row], x, nonnegative]},
    If[ ranges === {},
        classByCondition[row],
        piecewiseInRanges[firstLargest[row, x, #[[2]]] & /@ ranges,
            AssociationMap[firstLargest[row, x, #] &, Select[endsOf[ranges], ! equalAt[Total[row], 0, x, #] &]],
            ranges, x, MissingQ[#2] || #1 === #2 &]
    ]
]

(* THE RANGES OF THE LARGEST of several different polynomials.  Few of them are the largest one anywhere, so
   the ranges are first made from the roots of the differences of a few, the largest ones at some points.  Then it
   is shown exactly that inside each range none of the others reaches the largest one there.  Where one does, the
   factor of the difference that is zero there gives one more end, until there are none.  Which one is taken
   at an end is left to be read off there.  Up to $comparedInPairs polynomials, all pairs are the quicker way. *)
$comparedInPairs = 8;
rangesOfLargest[polynomials_List, x_, nonnegative_List] /; Length[polynomials] <= $comparedInPairs :=
    rangesBetweenRoots[Subtract @@@ Subsets[polynomials, {2}], x, nonnegative]
rangesOfLargest[polynomials_List, x_, nonnegative_List] := Module[{ranges, zeros},
    ranges[ends_] := ranges[ends] = rangesBetweenRoots[ends, x, nonnegative];
    (* a range that a pass does not divide is not looked at again *)
    zeros[range_] := zeros[range] = zeroInside[polynomials, x][range];
    ranges[FixedPoint[
        Function[ends, Union[ends, Catenate[zeros /@ ranges[ends]]]],
        Union[Subtract @@@ Subsets[largestAtSome[polynomials, x, ranges[{}]], {2}]]]]
]

(* the largest ones at some points of the ranges *)
$pointsInRange = 32;
largestAtSome[polynomials_List, x_, ranges_List] := With[
    {coefficients = PadRight[CoefficientList[#, x] & /@ polynomials], points = N[Union[Catenate[pointsIn /@ ranges]], 100]},
    {powers = Range[0, Length[First[coefficients]] - 1]},
    Union[polynomials[[First[Ordering[coefficients . Prepend[#^Rest[powers], 1], -1]]]] & /@ points]
]
pointsIn[{start_, inside_, end_}] := If[start === end || ! NumericQ[start] || ! NumericQ[end], {inside},
    Append[start + (end - start) Range[$pointsInRange] / ($pointsInRange + 1), inside]]

(* The irreducible factors of the differences from the polynomial that is the largest one inside the range, those
   that are zero at some x with start < x < end.  Their roots are simple, so the roots in the closed range and
   those at its ends are counted alike. *)
zeroInside[_, _][{end_, _, end_}] := {}
zeroInside[polynomials_List, x_][{start_, inside_, end_}] := With[
    {largest = polynomials[[firstLargest[polynomials, x, inside] + 1]]},
    {others = Expand[largest - #] & /@ DeleteCases[polynomials, largest]},
    {factors = DeleteCases[Union[Catenate[FactorList[#][[All, 1]] & /@ Pick[others, positiveInside[others, x, start, end], False]]], _ ? NumericQ]},
    Select[factors, CountRoots[#, {x, start, end}] > Count[{start, end}, v_ /; NumericQ[v] && equalAt[#, 0, x, v]] &]
]

(* True for the polynomials that are seen to be positive wherever start < x < end, without finding roots: a
   polynomial of degree n is a sum of the products t^i (1 - t)^(n - i), which are positive for 0 < t < 1, and
   it is positive if none of its coefficients there is negative.  t runs from 0 to 1 over the range, whose
   irrational ends are moved out to a fraction. *)
positiveInside[fs_List, x_, start_, end_] /; ! (NumericQ[start] && NumericQ[end]) := ConstantArray[False, Length[fs]]
positiveInside[fs_List, x_, start_, end_] := With[
    {coefficients = PadRight[CoefficientList[#, x] & /@ fs], from = fractionBeside[start, -1], to = fractionBeside[end, 1]},
    {n = Length[First[coefficients]] - 1},
    {inT = Table[If[j > k, 0, Binomial[k, j] If[k === j, 1, from^(k - j)] If[j === 0, 1, (to - from)^j]], {k, 0, n}, {j, 0, n}],
     inProducts = Table[Binomial[i, j] / Binomial[n, j], {j, 0, n}, {i, 0, n}]},
    AllTrue[#, NonNegative] && AnyTrue[#, Positive] & /@ (coefficients . inT . inProducts)
]
fractionBeside[v : (_Integer | _Rational), _] := v
fractionBeside[v_, side_] := Rationalize[N[v, 40], 10^-30] + side 10^-29

(* w(r, c), records by classes *)
classProbabilities[a_Association, records_] := Replace[If[records === All, symbolicWeights[a], recordWeights[a, records]], {weights_List, monomials_List} :> With[
    {variables = Variables[modelRates[a]], classes = 2^a["Observables"]},
    {terms = Length[weights] classes writtenTerms[monomials, variables]},
    If[ terms > qecLimit["SymbolicTerms"] / 2^4,
        symbolicRefusal[a, terms 2^4],
        Partition[polynomialsIn[Join @@ weights, monomials, variables], classes]]
]]

(* what symbolicWeights gives, for the one record r *)
recordWeights[a_Association, _] /; 2^demBits[a] > qecLimit["SymbolicTerms"] := symbolicRefusal[a, 2^demBits[a]]
recordWeights[a_Association, _] /; 2^demBits[a] > qecLimit["Results"] := patternsRefusal[a]
recordWeights[a_Association, r_] := With[{n = demBits[a], unscored = 2^(a["Observables"] + Lookup[a, "Heralds", 0])},
    Replace[classSums[a, whtTransform[Normal[SparseArray[{r unscored + 1} -> 1, 2^n]], n]], {
        {vectors_List, monomials_List} :> {{Transpose[vectors]}, monomials},
        $Failed :> symbolicRefusal[a, Infinity]
    }]
]


(* ---- progress ---- *)

(* The report that QuantumEvolve gives while a calculation runs: what is being done, and how many of its
   steps are done.  It is renewed between the steps and never inside one: an exact calculation that it
   interrupts can end in SystemException["MemoryAllocationFailure"], with little memory in use. *)
progressMap[f_, list_List, text_String] := inSteps[Function[step, (step[PreemptProtect[f[#]]] &) /@ list], Length[list], text]
progressFold[f_, start_, list_List, text_String] := inSteps[Function[step, Fold[step[PreemptProtect[f[#1, #2]]] &, start, list]], Length[list], text]

(* run gets a function that counts one step and gives back its value *)
inSteps[run_, steps_Integer, text_String] := Module[{done = 0},
    Progress`EvaluateWithProgress[
        run[Function[value, done++; value]],
        <|"Text" -> text, "Progress" :> done / Max[steps, 1], "Percentage" :> done / Max[steps, 1], "ElapsedTime" -> Automatic, "RemainingTime" -> Automatic|>
    ]
]


(* ---- numeric distribution and maximum likelihood ---- *)

(* The transform subtracts large numbers to reach small ones, so its error is about 10^-16 of the
   largest probability.  Here the law is built from non-negative numbers only, and every entry
   keeps a relative error of about 10^-13.

   The effects of a location touch a few bits of x, and on them it is a matrix with non-negative
   entries, M[y, y'] = P_location(y XOR y').  Locations whose bits together stay within
   $demMixBits are merged into one matrix.  The 2^n vector is an array with one axis of length 2
   for each bit; the axes of a group are moved last by one Transpose, and the group is applied by
   one product.  A location with more bits is applied by one shift of the whole vector for each
   effect.

   The same steps run with machine numbers and with integers modulo a prime below 2^22, which is
   exact: a sum of 2^8 products of such residues stays below 2^53. *)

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

(* Effect -> probability for the outcomes of each location that do something. *)
locationLaws[a_Association, rules_] := With[{effects = demSignatures[a], p = a["Probabilities"] /. rules},
    DeleteCases[Function[r, KeyDrop[GroupBy[Transpose[{effects[[r]], p[[r]]}], First -> Last, Total], 0]] /@ demGroups[a], <||>]
]

(* The plan, in exact arithmetic: {"Block", bits, {{local keys, probabilities} ..}}
   for a run that fits, {"Gather", {effects, probabilities}} for a wide location. *)
demMixPlan[a_Association, rules_] := Module[{locs = locationLaws[a, rules], supp},
    supp = BitOr @@ Keys[#] & /@ locs;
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
demMixVector[vec_, {keys_List, ps_List}, wt_, red_] := convolutionStep[vec, wt[idleWeight[ps]], keys, wt[ps], red]

(* The probability that a location does nothing, with a sum that is 1 recognized as such also
   for irrational probabilities. *)
idleWeight[ps_List] := With[{rest = 1 - Total[ps]}, If[NumericQ[rest] && ! NumberQ[rest] && PossibleZeroQ[rest], 0, rest]]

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
demMixArithmetic["Real"] = {machineOrZero[exactDigits[#, 20]] &, Identity, N};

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
   the largest at its syndrome, 0 for the others.  The absolute term bounds what a
   probability can lose to numbers too small for the machine: at most $leastWeight at every
   rounding, since a weight below it is used as 0. *)
demMixCandidates[f_List, tol_] := With[{top = Max /@ Transpose[f]},
    UnitStep[# - (1 - tol) top + tol/$MachineEpsilon $leastWeight] & /@ f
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
   rates are read where the largest physical error rate with a symbol in it is
   $QECDecoderProbeRate, or the number given instead, or at the point the rules
   given set. *)
(* The table needs the whole joint distribution of detectors, observables and
   heralds, so its size is checked here, before anything is built or stored. *)
demMaximumLikelihoodData[a_Association, ref_] /; ! referenceResolvedQ[a, ref] := decoderReference[a, ref]
demMaximumLikelihoodData[a_Association, _] /; 2^demBits[a] > qecLimit["Results"] := patternsRefusal[a]

demMaximumLikelihoodData[a_Association, ref_] := demMaximumLikelihoodData[a, ref, qecLimits[]]
demMaximumLikelihoodData[a_Association, ref_, limits_List] := qecMemoKey[demMaximumLikelihoodData[a, ref, limits]] = Module[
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
(* where the table is too large, a rule that works out the records it is asked about *)
demMaximumLikelihoodTable[a_Association, ref_] /; 2^demBits[a] > qecLimit["Results"] && referenceResolvedQ[a, ref] := demRunDecision[a, ref]
demMaximumLikelihoodTable[a_Association, ref_] := Replace[demMaximumLikelihoodData[a, ref], d_Association :> d["Table"]]

decoderLookup[syndromeVector[v_List], keys_List] := AssociationThread[keys, v[[keys + 1]]]
