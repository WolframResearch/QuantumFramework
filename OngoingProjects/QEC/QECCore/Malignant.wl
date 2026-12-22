(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[exRecMalignantCounts]
PackageScope[exRecMalignantSingles]
PackageScope[exRecAtomEffects]
PackageScope[exRecAtomFields]
PackageScope[blockTables]


(* ============================================================================ *)
(* Malignant sets of locations (Got26 sec. 14.3.3, 14.5.1).                     *)
(*                                                                              *)
(* A set S of locations of an exRec is MALIGNANT if some choice of Pauli errors *)
(* at those locations, in a run the heralds accept, makes the exRec incorrect;  *)
(* BENIGN otherwise (Def 14.7).  Theorem 14.1 says every set of at most t       *)
(* locations is benign; the bad-exRec bound assumes every set of t + 1 is       *)
(* malignant, and most are not.  Counting the ones that are replaces            *)
(* Binomial[A, t + 1] by M_(t+1) in the bound (eq. 14.31-14.32).  Pauli errors  *)
(* suffice (end of sec. 14.3.3), and the identity is allowed at a location --   *)
(* but a set with an identity in it is a smaller set, already counted.          *)
(*                                                                              *)
(* CORRECT, computed.  The rectangle is correct when decoding after it gives    *)
(* the ideal gate applied to the decoding of what entered it (Def 14.5).  In    *)
(* the Pauli frame: E_mid is the residual on the data at the seam, the leading  *)
(* EC's correction included; E_ref is E_mid times the ideal decoder's            *)
(* correction of it, block by block, pushed through the gate gadget alone;      *)
(* E_out is the residual at the end, both corrections included.  The exRec is   *)
(* correct iff the ideal decoder puts E_out and E_ref in the same logical       *)
(* class.  Decoding comes before the gate because a gate between two blocks, or *)
(* one that mixes X and Z, can turn a correctable error on each block into one  *)
(* that is not correctable after it.                                            *)
(* For a preparation only the logical X part counts (a logical                  *)
(* Z does nothing to |0_L>); for a measurement, the decoded readout is compared *)
(* with the ideal decoding of E_mid.                                            *)
(*                                                                              *)
(* WHY THE INPUT CAN BE A PERFECT CODEWORD, though Def 14.7 quantifies over     *)
(* faults outside the exRec, i.e. over the input.  The leading EC measures      *)
(* s = syn(E_in) + f and leaves E_in + F + c(s), whose syndrome is              *)
(* syn(F) + f: free of E_in.  Two residuals with one syndrome differ by a       *)
(* stabilizer times a logical; the stabilizer does nothing and the logical      *)
(* passes through the transversal gadget and both decoders alike, so both      *)
(* sides of the comparison shift together.  The verdict depends on the input    *)
(* only through syn(E_in), and not at all.  (This is the ECRP at work.)         *)
(*                                                                              *)
(* HOW IT IS FAST ENOUGH.  Everything but the decoders is linear over GF(2).    *)
(* Each single-qubit X or Z at each place is propagated once, and its effect is *)
(* kept as a handful of integers -- herald parities, leading and trailing       *)
(* syndromes, the seam frame, the final frame, the readout.  A fault is the XOR *)
(* of its parts, a pair the XOR of two faults, and the decoders are table        *)
(* lookups.  The verdict on a pair depends only on that XOR, so it is computed  *)
(* once for every pair of distinct fault effects, each with itself included,    *)
(* as one table.                                                                *)
(* ============================================================================ *)


(* ---- bits and tables ---- *)

bitsToInt[bits_List] := FromDigits[Reverse[bits], 2]

(* The syndrome key of every frame row: bit i is check i, the lowest bit first. *)
syndromeKeys[frames_List, {}] := ConstantArray[0, Length[frames]]
syndromeKeys[frames_List, h_List] := Mod[frames . Transpose[h], 2] . 2^Range[0, Length[h] - 1]

(* All 2^Length[bv] XORs of the rows of bv, indexed by the integer whose set bits
   pick the rows (bit 0 picks row 1).  Doubling: the second half of every stage is
   the first half XORed with the next row. *)
xorSpan[bv_List] := Fold[
    Join[#1, BitXor[#1, ConstantArray[#2, Length[#1]]]] &,
    {ConstantArray[0, Length[First[bv]]]},
    bv
]

(* The per-block tables, over all 2^n frames: the syndrome a frame gives, the
   lightest correction of a syndrome, and the logical bit of the decoded frame. *)
blockTables[a_Association] := qecMemoKey[blockTables[a]] = Module[
    {n = a["Qubits"], hz, hx, zbar, xbar, corrX, corrZ, synZ, synX, frames},
    hz = verificationChecks[a, "Z"][[1 ;; -1 - codeLogicalQubits[a]]];
    hx = verificationChecks[a, "X"][[1 ;; -1 - codeLogicalQubits[a]]];
    zbar = First[codeLogicalVectors[a]["Z"]][[n + 1 ;; 2 n]];
    xbar = First[codeLogicalVectors[a]["X"]][[1 ;; n]];
    (* every frame on n qubits as a 0/1 row, qubit 1 in column 1 = the lowest bit *)
    frames = integersToBitRows[Range[0, 2^n - 1], n];
    synZ = syndromeKeys[frames, hz];
    synX = syndromeKeys[frames, hx];
    corrX = bitsToInt[cssCorrection[a, "X", #]] & /@ integersToBitRows[Range[0, 2^Length[hz] - 1], Length[hz]];
    corrZ = bitsToInt[cssCorrection[a, "Z", #]] & /@ integersToBitRows[Range[0, 2^Length[hx] - 1], Length[hx]];
    <|
        "n" -> n, "mz" -> Length[hz], "mx" -> Length[hx],
        "SynZ" -> synZ, "SynX" -> synX, "CorrX" -> corrX, "CorrZ" -> corrZ,
        (* the logical X-type bit (anticommutes with Zbar) of the decoded X frame,
           and the logical Z-type bit of the decoded Z frame *)
        "ClassX" -> bitParity[BitAnd[BitXor[Range[0, 2^n - 1], corrX[[synZ + 1]]], bitsToInt[zbar]]],
        "ClassZ" -> bitParity[BitAnd[BitXor[Range[0, 2^n - 1], corrZ[[synX + 1]]], bitsToInt[xbar]]]
    |>
]


(* ---- the effect of one single-qubit Pauli ---- *)

(* For a list of elementary faults {index, qubit, {x, z}, rectQ}, the effect of
   each, as an association from field name to one integer per fault.  Blocks are
   packed side by side, n bits (or m bits of syndrome) per block.  All faults go
   through the circuit's backward sensitivity table in one batch.  The herald,
   seam-frame, final-frame and readout fields are 0/1 matrices times a column of
   powers of two; the syndrome fields pack each block's EC record halves the same
   way and look them up in the block's syndrome table. *)
exRecAtomFields[_Association, {}] := AssociationThread[$atomFields -> ConstantArray[{}, Length[$atomFields]]]
exRecAtomFields[d_Association, elementary_List] := With[
    {instr = d["Instructions"], nq = d["Qubits"], n = d["Code"]["Qubits"], B = d["Blocks"], order = d["Order"],
     hc = d["HeraldChecks"], tb = blockTables[d["Code"]],
     seam = Length[Lookup[d["Parts"], "LeadingEC", {}]],
     lead = Count[Lookup[d["Parts"], "LeadingEC", {}], {"M", _}],
     meas = Count[Lookup[d["Parts"], "Measurement", {}], {"M", _}],
     len = Length[elementary]},
    {run = framePropagateBatch[instr, nq, List /@ elementary],
     (* the faults whose seam frame is read: in the leading EC, and not flagged as
        ones the seam frame must not see *)
     seen = If[ lead > 0, Flatten @ Position[elementary, {i_, _, _, r_} /; i <= seam && ! TrueQ[r], {1}, Heads -> False], {}]},
    {rec = run["Record"],
     w = If[ seen === {}, {ConstantArray[0, len], ConstantArray[0, len]},
        With[{fr = framePropagateBatch[Take[instr, seam], nq, List /@ elementary[[seen, 1 ;; 3]]]["Frame"]},
            ReplacePart[ConstantArray[0, len], Thread[seen -> packFrames[#, n B]]] & /@ fr]]},
    {s1 = packSyndromes[rec[[All, 1 ;; lead]], n, order, tb],
     s2 = packSyndromes[rec[[All, lead + meas + 1 ;;]], n, order, tb]},
    <|
        "H" -> If[ hc === {}, ConstantArray[0, len],
            packFrames[Join[##, 2] & @@ (Mod[run["Heralds"][[All, #[[1]]]] . Transpose[#[[2]]], 2] & /@ hc), Total[Length[#[[2]]] & /@ hc]]],
        "S1x" -> s1[[1]], "S1z" -> s1[[2]], "S2x" -> s2[[1]], "S2z" -> s2[[2]],
        "Wx" -> w[[1]], "Wz" -> w[[2]],
        "Fx" -> packFrames[run["Frame"][[1]], n B], "Fz" -> packFrames[run["Frame"][[2]], n B],
        "R" -> packFrames[rec[[All, lead + 1 ;; lead + meas]], meas]
    |>
]

(* The same, one association per fault. *)
exRecAtomEffects[_Association, {}] := {}
exRecAtomEffects[d_Association, elementary_List] := With[{f = exRecAtomFields[d, elementary]},
    AssociationThread[Keys[f] -> #] & /@ Transpose[Values[f]]
]

(* The first w columns of 0/1 rows as integers, column 1 the lowest bit. *)
packFrames[rows_List, 0] := ConstantArray[0, Length[rows]]
packFrames[rows_List, w_Integer] := rows[[All, 1 ;; w]] . 2^Range[0, w - 1]

(* The 2n records of each EC on each block, for every fault at once -> the packed
   X and Z syndromes. *)
packSyndromes[r_List, n_Integer, order_String, tb_Association] /; Length[First[r, {}]] === 0 :=
    {ConstantArray[0, Length[r]], ConstantArray[0, Length[r]]}
packSyndromes[r_List, n_Integer, order_String, tb_Association] := With[
    {blocks = Quotient[Length[First[r]], 2 n]},
    {zHalf = If[order === "BitFlipFirst", 0, n], xHalf = If[order === "BitFlipFirst", n, 0]},
    {Total[Table[tb["SynZ"][[packFrames[r[[All, (b - 1) 2 n + zHalf + 1 ;; (b - 1) 2 n + zHalf + n]], n] + 1]] 2^((b - 1) tb["mz"]), {b, blocks}]],
     Total[Table[tb["SynX"][[packFrames[r[[All, (b - 1) 2 n + xHalf + 1 ;; (b - 1) 2 n + xHalf + n]], n] + 1]] 2^((b - 1) tb["mx"]), {b, blocks}]]}
]


(* ---- counting ---- *)

(* The fields of a fault, as integers, from its elementary parts.  An elementary
   part is {index, qubit, {x, z}} and is split into its X and its Z part, each of
   which was propagated once. *)
$atomFields = {"H", "S1x", "S1z", "S2x", "S2z", "Wx", "Wz", "Fx", "Fz", "R"};

exRecMalignantCounts[rect_QECExtendedRectangle] := exRecMalignantCounts[First[rect]]

exRecMalignantCounts[d_Association] := qecMemoKey[exRecMalignantCounts[d]] = exRecMalignantSearch[d, True]

(* The single-location search alone, without the pair pass that dominates the cost:
   what the fault-tolerance check before every bound needs. *)
exRecMalignantSingles[d_Association] := qecMemoKey[exRecMalignantSingles[d]] = exRecMalignantSearch[d, False]

exRecMalignantSearch[d_Association, withPairs : (True | False)] := Module[
    {a = d["Code"], n = d["Code"]["Qubits"], B = d["Blocks"], tb, locs, seam, lastLead, elem, elemIndex,
     effects, faultVec, faults, corrXP, corrZP, perBlock, classXP, classZP, fixedX, fixedZ, c1x, c1z, gadget, refTables,
     verdict, singles, pairs, kind = d["Location"], size, nloc},

    tb = blockTables[a];
    locs = d["LocationList"];
    nloc = Length[locs];
    seam = Length[Lookup[d["Parts"], "LeadingEC", {}]];
    size = 2^(n B);

    (* A data-qubit wait after that qubit's last leading-EC instruction belongs to
       the rectangle, not to the leading EC, even though it is anchored there. *)
    lastLead = Association @ Table[
        q -> Max[0, Max @ Flatten @ Position[Take[d["Instructions"], seam], {_, ___, q, ___}, {1}, Heads -> False]],
        {q, n B}];

    (* every elementary X and Z, with a flag for parts that belong to the rectangle *)
    elem = DeleteDuplicates @ Flatten[Table[faultParts[loc, f, lastLead, seam, n B], {loc, locs}, {choice, loc["Faults"]}, {f, choice}], 3];
    elemIndex = AssociationThread[elem -> Range[Length[elem]]];
    effects = Lookup[exRecAtomFields[d, elem], $atomFields];  (* field -> list over elem *)

    (* each fault choice as a vector of field integers *)
    faultVec[loc_, choice_] := BitXor @@@ (effects[[All, Lookup[elemIndex, Catenate[faultParts[loc, #, lastLead, seam, n B] & /@ choice]]]] /. {} -> {0});
    faults = Table[faultVec[loc, ch], {loc, locs}, {ch, loc["Faults"]}];   (* loc -> choice -> 10 ints *)

    (* packed tables over the blocks *)
    corrXP = With[{s = Range[0, 2^(tb["mz"] B) - 1]}, Total[Table[tb["CorrX"][[BitAnd[BitShiftRight[s, (b - 1) tb["mz"]], 2^tb["mz"] - 1] + 1]] 2^((b - 1) n), {b, B}]]];
    corrZP = With[{s = Range[0, 2^(tb["mx"] B) - 1]}, Total[Table[tb["CorrZ"][[BitAnd[BitShiftRight[s, (b - 1) tb["mx"]], 2^tb["mx"] - 1] + 1]] 2^((b - 1) n), {b, B}]]];
    (* a table over the frames of one block, read on every block, w bits each *)
    perBlock = Function[{t, w}, With[{x = Range[0, size - 1]}, Total[Table[t[[BitAnd[BitShiftRight[x, (b - 1) n], 2^n - 1] + 1]] 2^((b - 1) w), {b, B}]]]];
    classXP = perBlock[tb["ClassX"], 1];
    classZP = perBlock[tb["ClassZ"], 1];
    (* every frame with the ideal decoder's correction applied: a logical operator *)
    fixedX = BitXor[Range[0, size - 1], perBlock[tb["CorrX"][[tb["SynZ"] + 1]], n]];
    fixedZ = BitXor[Range[0, size - 1], perBlock[tb["CorrZ"][[tb["SynX"] + 1]], n]];

    (* the leading correction's own effect downstream: a data Pauli placed at the
       seam, propagated through the rest -- linear, so tabulated over all values *)
    {c1x, c1z} = If[ seam === 0, {ConstantArray[{0, 0, 0, 0}, size], ConstantArray[{0, 0, 0, 0}, size]},
        Module[{basis = Transpose @ Lookup[exRecAtomFields[d, Catenate @ Table[{seam, q, p, True}, {p, {{1, 0}, {0, 1}}}, {q, n B}]], {"S2x", "S2z", "Fx", "Fz"}], bx, bz},
            bx = basis[[1 ;; n B]];
            bz = basis[[n B + 1 ;;]];
            {xorSpan[bx], xorSpan[bz]}
        ]
    ];

    (* the reference: decoded E_mid through the gate gadget alone *)
    gadget = Lookup[d["Parts"], "Gate", {}];
    refTables = If[ gadget === {}, None,
        Module[{gq = d["Qubits"], basis, bx, bz},
            basis = Table[With[{fr = framePropagate[gadget, gq, {{0, q, p}}]["Frame"]},
                    {Total[Table[bitsToInt[fr[[1, (b - 1) n + 1 ;; b n]]] 2^((b - 1) n), {b, B}]],
                     Total[Table[bitsToInt[fr[[2, (b - 1) n + 1 ;; b n]]] 2^((b - 1) n), {b, B}]]}],
                {p, {{1, 0}, {0, 1}}}, {q, n B}];
            {xorSpan[basis[[1]]], xorSpan[basis[[2]]]}
        ]
    ];

    (* the verdict on a batch of combined faults, given as field arrays: True where
       the run is accepted and the exRec incorrect *)
    verdict[{h_, s1x_, s1z_, s2x_, s2z_, wx_, wz_, fx_, fz_, r_}] := With[
        {cx1 = corrXP[[s1x + 1]], cz1 = corrZP[[s1z + 1]]},
        (* downstream of the leading correction *)
        {dx = c1x[[cx1 + 1]], dz = c1z[[cz1 + 1]]},
        {s2xc = BitXor[s2x, dx[[All, 1]], dz[[All, 1]]], s2zc = BitXor[s2z, dx[[All, 2]], dz[[All, 2]]]},
        {fxc = BitXor[fx, dx[[All, 3]], dz[[All, 3]], corrXP[[s2xc + 1]]], fzc = BitXor[fz, dx[[All, 4]], dz[[All, 4]], corrZP[[s2zc + 1]]],
         mx = BitXor[wx, cx1], mz = BitXor[wz, cz1]},
        (* {the decoded output, the ideal one} *)
        (1 - Unitize[h]) Unitize[BitXor @@ Switch[kind,
            "Preparation", {classXP[[fxc + 1]], 0},
            "Measurement", {classXP[[BitXor[r, cx1] + 1]], classXP[[mx + 1]]},
            _, With[{e = referenceFrame[refTables, fixedX[[mx + 1]], fixedZ[[mz + 1]]]},
                {classXP[[fxc + 1]] + 2^B classZP[[fzc + 1]], classXP[[e[[1]] + 1]] + 2^B classZP[[e[[2]] + 1]]}]
        ]]
    ];

    (* single locations: Theorem 14.1 says none is malignant, and this checks it *)
    singles = Max[verdict[Transpose[#]]] & /@ faults;

    If[ ! withPairs,
        Return[<|"Singles" -> Total[singles], "Locations" -> nloc, "SingleList" -> Flatten @ Position[singles, 1]|>, Module]
    ];

    (* pairs.  The verdict on a pair depends only on the XOR of the two faults'
       field vectors, and many choices share a vector, so it is computed once for
       every pair of distinct vectors, a vector with itself included (the upper
       triangle and diagonal of a symmetric table V).  With
       A the location-by-vector incidence matrix, an entry of A . V . Transpose[A]
       is nonzero exactly when some choice at one location and some choice at the
       other are malignant together. *)
    pairs = With[{uniq = DeleteDuplicates[Catenate[faults]]},
        {nu = Length[uniq], uT = Transpose[uniq], id = AssociationThread[uniq -> Range[Length[uniq]]]},
        {incidence = SparseArray[
            Catenate @ MapIndexed[Thread[{First[#2], DeleteDuplicates[Lookup[id, #1]]}] &, faults] -> 1,
            {nloc, nu}],
         table = SparseArray[Catenate @ Table[
            Thread[{k, k - 1 + Flatten[Position[verdict[uT[[All, k ;;]] ~ BitXor ~ uniq[[k]]], 1]]}],
            {k, nu}] -> 1, {nu, nu}]},
        Sort @ SparseArray[UpperTriangularize[
            incidence . (table + Transpose[table] - DiagonalMatrix[Diagonal[table]]) . Transpose[incidence], 1]]["NonzeroPositions"]
    ];

    <|"Singles" -> Total[singles], "Pairs" -> Length[pairs], "Locations" -> nloc,
      "SingleList" -> Flatten @ Position[singles, 1], "PairList" -> pairs,
      "PairsByType" -> KeySort @ Counts[Sort[{locs[[#[[1]]]]["Type"], locs[[#[[2]]]]["Type"]}] & /@ pairs]|>
]

(* The elementary parts of one fault component f = {index, qubit, {x, z}} at loc: its X
   and its Z, each flagged when the seam frame must leave it out although it may be
   placed at or before the seam: a rectangle wait anchored in the leading EC, or a
   fault of an instruction after the seam, such as the flip placed before the first
   measurement. *)
faultParts[loc_Association, f_List, lastLead_Association, seam_Integer, nB_Integer] := With[
    {rectQ = If[loc["Type"] === "Wait",
        f[[2]] <= nB && f[[1]] >= Lookup[lastLead, f[[2]], 0] && TrueQ[loc["Gadget"] || f[[1]] === Lookup[lastLead, f[[2]], -1]],
        loc["Index"] > seam]},
    {If[f[[3, 1]] === 1, {f[[1]], f[[2]], {1, 0}, rectQ}, Nothing],
     If[f[[3, 2]] === 1, {f[[1]], f[[2]], {0, 1}, rectQ}, Nothing]}
]

(* E_ref: the decoded seam frame pushed through the gate gadget alone, or left as it is when there is none. *)
referenceFrame[None, mx_, mz_] := {mx, mz}
referenceFrame[{tx_, tz_}, mx_, mz_] := {BitXor[tx[[mx + 1, 1]], tz[[mz + 1, 1]]], BitXor[tx[[mx + 1, 2]], tz[[mz + 1, 2]]]}
