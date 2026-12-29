(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Foundation.wlt

   The package held to its foundation, Foundation-work/QEC-Foundation.md:

       K(a, Q) = nu(a, Q) K0(a, Q)

   the noiseless value, 0 or a signed Pauli, times the noise factor, a product over
   independent locations of 1 - 2 (the probability of the errors that flip the path).

   Every expected result here is derived in this file, from Pauli matrices, from the
   anticommutation of Pauli strings, or from a sum over all fault patterns.  The package
   supplies only what is tested, and the generators and logical operators that say which
   code it is.
   - Noiseless values: the code space, the sign or zero of every Pauli on it, and the
     action of transversal gates, for codes with positive and with negative signs.
   - Noise: the law of syndromes and logical flips with a separate symbol for every rate,
     of repeated noisy measurement, and of a circuit simulated as a density matrix.
   - Logical error rates, as polynomials and at p = 0, 1/2, 1.
   - Gates: decoding the output has to equal the ideal gate on the decoded input.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

QECClearCache[];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];

fndSym[name_String] := Symbol["Wolfram`QuantumFramework`QEC`PackageScope`" <> name];


(* ---- the reference: Pauli matrices ---- *)

fndLetter = <|"I" -> {{1, 0}, {0, 1}}, "X" -> {{0, 1}, {1, 0}}, "Y" -> {{0, -I}, {I, 0}}, "Z" -> {{1, 0}, {0, -1}}|>;
fndKron[ms_List] := Fold[KroneckerProduct, SparseArray[{{1}}], SparseArray /@ ms]
fndMatrix[s_String] := If[StringStartsQ[s, "-"], -1, 1] fndKron[Lookup[fndLetter, Characters[StringDelete[s, "-" | "+"]]]]
fndZeroQ[m_] := Max[Abs[Flatten[{Normal[m]}]]] === 0
fndSameQ[a_, b_] := fndZeroQ[Simplify[Normal[a - b]]]
fndProjector[gens_List] := Dot @@ ((IdentityMatrix[Length[#], SparseArray] + #) / 2 & /@ fndMatrix /@ gens)

(* The gates as matrices, on every qubit of a block or between two blocks of n. *)
fndGate = With[{h = {{1, 1}, {1, -1}} / Sqrt[2], s = {{1, 0}, {0, I}}},
    <|"H" -> h, "S" -> s, "Sdg" -> ConjugateTranspose[s], "V" -> h . s . h, "X" -> fndLetter["X"], "Y" -> fndLetter["Y"], "Z" -> fndLetter["Z"]|>];
fndControlled[n_, c_, t_] := With[{on = Function[{m, q}, fndKron[ReplacePart[ConstantArray[IdentityMatrix[2], n], q -> m]]]},
    on[{{1, 0}, {0, 0}}, c] + on[{{0, 0}, {0, 1}}, c] . on[{{0, 1}, {1, 0}}, t]
]
fndBlockCNOT[n_] := Dot @@ Table[fndControlled[2 n, q, n + q], {q, n}]


(* ---- the reference: strings and laws ---- *)

(* 1 when two Pauli strings anticommute: an odd number of places with different letters. *)
fndAnti[p_String, q_String] := Mod[
    Total[MapThread[Boole[#1 =!= "I" && #2 =!= "I" && #1 =!= #2] &, Characters[StringDelete[{p, q}, "-" | "+"]]]], 2]
fndAt[n_Integer, q_Integer, l_String] := StringJoin[ReplacePart[ConstantArray["I", n], q -> l]]

(* The parities a code reads: its generators, then its logical X and logical Z. *)
fndReads[code_] := Join[code["Generators"], code["LogicalX"], code["LogicalZ"]]

(* A location is a list of exclusive outcomes {probability, flipped parities}.  The law of
   the parities, all patterns with the first parity most significant: through the noise
   factors, and by adding up every choice of one outcome, or none, at each location. *)
fndLaw[locs_List, m_Integer] := With[{ks = Tuples[{0, 1}, m]},
    {nu = Function[k, Times @@ Function[loc, 1 - 2 Total[Mod[k . #[[2]], 2] #[[1]] & /@ loc]] /@ locs] /@ ks},
    Expand[2^-m Table[(-1)^(ks . v) . nu, {v, ks}]]
]
fndLawBySum[locs_List, m_Integer] := With[
    {full = Prepend[#, {1 - Total[#[[All, 1]]], ConstantArray[0, m]}] & /@ locs},
    {sum = GroupBy[{Mod[Total[#[[All, 2]]], 2], Times @@ #[[All, 1]]} & /@ Tuples[full], First -> Last, Total]},
    Expand[Lookup[sum, Tuples[{0, 1}, m], 0]]
]

(* Independent Pauli errors on the data: rates[[q]] are those of X, Y, Z on qubit q. *)
fndDataLocations[code_, rates_List] := With[{reads = fndReads[code]},
    Table[{rates[[q, j]], fndAnti[#, fndAt[code["Qubits"], q, {"X", "Y", "Z"}[[j]]]] & /@ reads}, {q, Length[rates]}, {j, 3}]
]

(* The failure probability when each syndrome is answered by its most probable logical
   class, the comparison made at the point `at`. *)
fndFailure[law_List, syndromes_Integer, at_] := Expand[1 - Total[
    First[MaximalBy[#, Function[x, x /. at], 1]] & /@ Partition[law, Length[law] / 2^syndromes]]]

(* The package's model of data errors, with its rates replaced by the given ones. *)
fndModel[code_, rates_List] := QECDetectorModel[Append[
    KeyDrop[fndSym["codeDetectorModel"][First[code], qecNoise["Depolarizing"[p]], 1], "Noise"],
    "Probabilities" -> Flatten[rates]
]]
fndPackageLaw[QECDetectorModel[a_Association]] := Expand[fndSym["demJointLaw"][a, {}]]

fndBitFlip = QECCode["BitFlipCode"];
fndFive = QECCode["5QubitCode"];
fndSteane = QECCode["SteaneCode"];
fndNegate[gens_List, k_List] := MapAt["-" <> # &, gens, List /@ k];
fndSmall = QECCode /@ {{"ZZI", "IZZ"}, {"-ZZI", "IZZ"}, {"-ZZI", "-IZZ"}, {"-XXI", "IXX"}, {"-ZZZ"}};
fndCodes = Join[fndSmall, {fndFive, QECCode[fndNegate[fndFive["Generators"], {1, 4}]]}];


(* ============================================================================
   Noiseless values
   ============================================================================ *)

(* The encoder V is an isometry onto the joint +1 space of the signed generators, and it
   carries the logical operators to the Paulis of the logical qubits. *)
VerificationTest[
    Table[With[{v = SparseArray[fndSym["codeEncoderMatrix"][First[code]]], k = code["LogicalQubits"]},
        {fndSameQ[ConjugateTranspose[v] . v, IdentityMatrix[2^k]],
         fndSameQ[v . ConjugateTranspose[v], fndProjector[code["Generators"]]],
         And @@ Flatten @ Table[
            fndSameQ[ConjugateTranspose[v] . fndMatrix[code["Logical" <> l][[j]]] . v, fndMatrix[fndAt[k, j, l]]],
            {l, {"X", "Z"}}, {j, k}]}],
        {code, fndCodes}],
    ConstantArray[True, {7, 3}],
    TestID -> "QEC-Foundation-encoder-is-onto-the-signed-code-space"
]

(* Every signed Pauli Q on three qubits, by P Q P, with P the projector: P for a stabilizer,
   -P for the negative of one, 0 for a Pauli with a syndrome, and a logical operator
   otherwise. *)
fndValue[proj_, q_String] := With[{c = proj . fndMatrix[q] . proj},
    Which[fndZeroQ[c], "Zero", fndZeroQ[c - proj], "Plus", fndZeroQ[c + proj], "Minus", True, "Logical"]]
fndPackageValue[code_, q_String] := Which[
    Max[code["Syndrome", q]] === 1, "Zero",
    code["StabilizerMemberQ", q], "Plus",
    code["StabilizerMemberQ", If[StringStartsQ[q, "-"], StringDrop[q, 1], "-" <> q]], "Minus",
    code["LogicalPauliQ", q], "Logical"
]

VerificationTest[
    Table[With[{proj = fndProjector[code["Generators"]], paulis = StringJoin /@ Tuples[{{"", "-"}, {"I", "X", "Y", "Z"}, {"I", "X", "Y", "Z"}, {"I", "X", "Y", "Z"}}]},
        With[{ref = fndValue[proj, #] & /@ paulis}, {(fndPackageValue[code, #] & /@ paulis) === ref, KeySort[Counts[ref]]}]],
        {code, fndSmall}],
    Append[
        ConstantArray[{True, <|"Logical" -> 24, "Minus" -> 4, "Plus" -> 4, "Zero" -> 96|>}, 4],
        {True, <|"Logical" -> 60, "Minus" -> 2, "Plus" -> 2, "Zero" -> 64|>}],
    TestID -> "QEC-Foundation-sign-or-zero-of-every-Pauli"
]

(* The projector on syndrome s is the product of (1 + (-1)^s_i g_i)/2 over the signed
   generators, so syndrome zero is the code space itself. *)
VerificationTest[
    Table[With[{gens = code["Generators"], one = IdentityMatrix[8, SparseArray]},
        {ref = Table[Dot @@ MapThread[(one + (-1)^#1 fndMatrix[#2]) / 2 &, {s, gens}], {s, Tuples[{0, 1}, Length[gens]]}]},
        {And @@ MapThread[fndSameQ, {fndSym["codeSyndromeProjectors"][First[code]], ref}], fndSameQ[Total[ref], one]}],
        {code, fndSmall}],
    ConstantArray[{True, True}, 5],
    TestID -> "QEC-Foundation-syndrome-projectors-with-signs"
]

(* A one-qubit gate on every qubit is a logical gate exactly when it keeps the projector,
   and then its images of the logical X and Z are the compressed ones, signs included.  The
   second entry counts the gates that are not logical: H and V for the bit-flip code, H, S
   and its inverse for the phase-flip code, none for the Steane code, and H and V again
   once one of its generators is negative. *)
fndOneQubitName[m_] := SelectFirst[{"X", "Y", "Z", "-X", "-Y", "-Z"}, fndSameQ[m, fndMatrix[#]] &]
fndTransversal[code_, g_String] := With[
    {u = fndKron[ConstantArray[fndGate[g], code["Qubits"]]], proj = fndProjector[code["Generators"]], v = SparseArray[fndSym["codeEncoderMatrix"][First[code]]]},
    If[ fndSameQ[u . proj . ConjugateTranspose[u], proj],
        fndOneQubitName[ConjugateTranspose[v] . u . fndMatrix[First[code["Logical" <> #]]] . ConjugateTranspose[u] . v] & /@ {"X", "Z"},
        None]
]

VerificationTest[
    With[{gates = {"H", "S", "Sdg", "V", "X", "Y", "Z"}},
        Table[With[{ref = fndTransversal[code, #] & /@ gates},
            {Lookup[code["TransversalGate", All], gates, None] === ref, Count[ref, None]}],
            {code, {fndSmall[[1]], fndSmall[[2]], fndSmall[[4]], fndSteane, QECCode[fndNegate[fndSteane["Generators"], {1}]]}}]
    ],
    {{True, 2}, {True, 2}, {True, 3}, {True, 0}, {True, 2}},
    TestID -> "QEC-Foundation-transversal-gates-with-signs"
]

(* The CNOT between two blocks, against its matrix: a logical gate only when it keeps the
   projector of the pair, and then each reported image acts on the code space as the true
   one. *)
VerificationTest[
    Table[With[{code = QECCode[gens]}, With[
        {n = code["Qubits"], u = fndBlockCNOT[code["Qubits"]], act = code["TransversalGate", "CNOT"]["LogicalOperatorImages"],
         pair = KroneckerProduct[fndProjector[gens], fndProjector[gens]]},
        With[{logicalQ = fndSameQ[u . pair . ConjugateTranspose[u], pair]},
            {logicalQ, If[ logicalQ,
                And @@ KeyValueMap[Function[{key, image}, With[
                    {id = StringRepeat["I", n], l = code["Logical" <> key[[1]]][[key[[3]]]]},
                    fndSameQ[pair . u . fndMatrix[If[key[[2]] === 1, l <> id, id <> l]] . ConjugateTranspose[u] . pair, pair . fndMatrix[image] . pair]]], act],
                act === Missing["NotTransversal"]]}]]],
        {gens, {{"ZZ"}, {"XX"}, {"ZZI", "IZZ"}, {"-ZZ"}, {"ZZI", "-IZZ"}, {"-XXI", "IXX"}}}],
    {{True, True}, {True, True}, {True, True}, {False, True}, {False, True}, {False, True}},
    TestID -> "QEC-Foundation-CNOT-of-two-blocks-with-signs"
]


(* ============================================================================
   The law of the syndrome
   ============================================================================ *)

(* Three bit flips with separate rates.  The four syndrome probabilities, written out by
   hand, add up to 1, and signs in the code change none of them. *)
fndThree = {{p1, 0, 0}, {p2, 0, 0}, {p3, 0, 0}};
fndSyndromes[law_List, d_Integer] := Expand[Total /@ Partition[law, Length[law] / 2^d]]

VerificationTest[
    With[{s = fndSyndromes[fndPackageLaw[fndModel[#, fndThree]], 2]}, {
        Expand[s - {
            (1 - p1) (1 - p2) (1 - p3) + p1 p2 p3,
            (1 - p1) (1 - p2) p3 + p1 p2 (1 - p3),
            p1 (1 - p2) (1 - p3) + (1 - p1) p2 p3,
            (1 - p1) p2 (1 - p3) + p1 (1 - p2) p3}],
        Expand[Total[s]],
        Expand[First[s /. {p1 -> p, p2 -> p, p3 -> p}]]
    }] & /@ fndSmall[[;; 3]],
    ConstantArray[{{0, 0, 0, 0}, 1, 1 - 3 p + 3 p^2}, 3],
    TestID -> "QEC-Foundation-syndrome-probabilities-three-rates"
]

(* The joint law of syndrome and logical class with a separate rate for each of X, Y and Z
   on every qubit: the noise factors, the sum over all errors and the package agree. *)
VerificationTest[
    Table[With[{rates = Array[r, {code["Qubits"], 3}], m = Length[fndReads[code]]},
        With[{locs = fndDataLocations[code, rates]}, {ref = fndLaw[locs, m]},
            {ref === fndLawBySum[locs, m], fndPackageLaw[fndModel[code, rates]] === ref, Expand[Total[ref]]}]],
        {code, fndSmall}],
    ConstantArray[{True, True, 1}, 5],
    TestID -> "QEC-Foundation-joint-law-a-rate-for-every-error"
]

(* The same for the five-qubit code, whose generators mix X and Z. *)
VerificationTest[
    With[{rates = Table[{x[q], 0, z[q]}, {q, 5}]},
        fndPackageLaw[fndModel[fndFive, rates]] === fndLaw[fndDataLocations[fndFive, rates], 6]],
    True,
    TestID -> "QEC-Foundation-joint-law-five-qubit-code"
]

(* Two rounds of checks misread with probability q, then a perfect one.  A detector is the
   change of a check between rounds, so a data flip fires the detectors of its own round
   and a misread check those of its round and the next. *)
VerificationTest[
    With[{checks = fndBitFlip["Generators"], logicals = Join[fndBitFlip["LogicalX"], fndBitFlip["LogicalZ"]]},
        {locs = Join[
            Flatten[Table[{{p, Join[Flatten[Table[Boole[t === round] fndAnti[g, fndAt[3, qubit, "X"]], {t, 3}, {g, checks}]],
                fndAnti[#, fndAt[3, qubit, "X"]] & /@ logicals]}}, {round, 2}, {qubit, 3}], 1],
            Flatten[Table[{{q, Join[Flatten[Table[Boole[(t === round || t === round + 1) && g === check], {t, 3}, {g, 2}]], {0, 0}]}},
                {round, 2}, {check, 2}], 1]]},
        {ref = fndLaw[locs, 8], pkg = fndPackageLaw[QECDetectorModel[fndBitFlip, {"BitFlip"[p], "MeasurementError" -> q}, 2]]},
        {pkg === ref, Expand[Total[ref]]}],
    {True, 1},
    TestID -> "QEC-Foundation-law-of-repeated-noisy-measurement"
]

(* A circuit with entangling gates and noise in the middle, followed as a density matrix
   with the rate left symbolic, against the law of its detectors. *)
fndEvolve[rho_, {"U", u_}] := u . rho . ConjugateTranspose[u]
fndEvolve[rho_, {"Noise", rate_, errs_List}] := (1 - Length[errs] rate) rho + rate Total[# . rho . ConjugateTranspose[#] & /@ fndMatrix /@ errs]

VerificationTest[
    With[{
        h = {"U", fndKron[{fndGate["H"], IdentityMatrix[2], IdentityMatrix[2]}]}, c12 = {"U", fndControlled[3, 1, 2]}, c23 = {"U", fndControlled[3, 2, 3]},
        two = Rest[StringJoin[#] <> "I" & /@ Tuples[{"I", "X", "Y", "Z"}, 2]],
        stim = "R 0 1 2\nH 0\nCX 0 1\nDEPOLARIZE2(0.1) 0 1\nCX 1 2\nX_ERROR(0.1) 2\nCX 1 2\nDEPOLARIZE1(0.1) 0\nCX 0 1\nH 0\nM 0 1 2\nDETECTOR rec[-3]\nDETECTOR rec[-2]\nOBSERVABLE_INCLUDE(0) rec[-1]"},
        {rho = Fold[fndEvolve, SparseArray[{{1, 1} -> 1}, {8, 8}],
            {h, c12, {"Noise", p / 15, two}, c23, {"Noise", p, {"IIX"}}, c23, {"Noise", p / 3, {"XII", "YII", "ZII"}}, c12, h}]},
        {ref = Expand[Normal[Diagonal[rho]]], pkg = fndPackageLaw[QECCircuit[stim, 1/10 -> p]["DetectorModel"]]},
        {Expand[pkg - ref], Expand[Total[ref]], ! FreeQ[ref, p^3]}],
    {ConstantArray[0, 8], 1, True},
    TestID -> "QEC-Foundation-detector-law-is-that-of-the-density-matrix"
]


(* ============================================================================
   Logical error rates
   ============================================================================ *)

(* Majority vote fails on two or three flips. *)
VerificationTest[
    {Expand[fndModel[#, fndThree]["LogicalErrorRate", {"MaximumLikelihood", {p1 -> 1/1000, p2 -> 1/1000, p3 -> 1/1000}}]] & /@ fndSmall[[;; 3]],
     Simplify[QECLogicalErrorRate[fndBitFlip, "BitFlip"[p]] - (3 q^2 - 2 q^3 /. q -> Min[p, 1 - p]), 0 <= p <= 1]},
    {ConstantArray[p1 p2 + p1 p3 + p2 p3 - 2 p1 p2 p3, 3], 0},
    TestID -> "QEC-Foundation-majority-vote-rate"
]

(* p = 0, 1/2, 1: never, half of the time and always wrong when the lightest error is
   corrected.  At p = 1 every qubit is known to be flipped, and the most probable
   correction never fails. *)
VerificationTest[
    {QECLogicalErrorRate[fndBitFlip, "BitFlip"[p]] /. {{p -> 0}, {p -> 1/2}, {p -> 1}},
     Table[QECLogicalErrorRate[fndBitFlip, "BitFlip"[rate], "Decoder" -> d],
        {d, {"MinimumWeight", "MaximumLikelihood"}}, {rate, {0, 1/2, 1}}]},
    {{0, 1/2, 0}, {{0, 1/2, 1}, {0, 1/2, 0}}},
    TestID -> "QEC-Foundation-rate-at-zero-half-one"
]

(* The whole cycle as a map on the logical observables, from matrices: encode, flip each
   qubit with probability p, project on a syndrome, undo the lightest flip that gives it,
   decode.  X stays, and Y and Z are multiplied by (3 u - u^3)/2, which is what the
   package's logical Pauli probabilities say. *)
fndCycle[code_, l_String] := With[
    {v = SparseArray[fndSym["codeEncoderMatrix"][First[code]]], signed = fndMatrix /@ code["Generators"], one = IdentityMatrix[8, SparseArray]},
    {recover = Table[
        fndMatrix[SelectFirst[{"III", "XII", "IXI", "IIX"}, Function[e, (fndAnti[#, e] & /@ code["Generators"]) === s]]] .
            Dot @@ MapThread[(one + (-1)^#1 #2) / 2 &, {s, signed}], {s, Tuples[{0, 1}, 2]}]},
    Simplify @ Normal @ Total @ Flatten[Table[
        With[{k = ConjugateTranspose[v] . rec . fndMatrix[StringJoin[e]] . v},
            p^Count[e, "X"] (1 - p)^Count[e, "I"] ConjugateTranspose[k] . fndLetter[l] . k],
        {rec, recover}, {e, Tuples[{"I", "X"}, 3]}], 1]
]

VerificationTest[
    (* the correction of the lightest flip, the most probable one below p = 1/2 *)
    Table[With[{q = Simplify[#, 0 < p < 1/2] & /@ code["LogicalPauliProbabilities", "BitFlip"[p]], u = 1 - 2 p},
        {factor = Table[Expand[Total[KeyValueMap[(-1)^fndAnti[#1, l] #2 &, q]]], {l, {"X", "Y", "Z"}}]},
        {factor === Expand[{1, (3 u - u^3) / 2, (3 u - u^3) / 2}],
         And @@ MapThread[fndSameQ[fndCycle[code, #1], #2 fndLetter[#1]] &, {{"X", "Y", "Z"}, factor}]}],
        {code, fndSmall[[;; 3]]}],
    ConstantArray[{True, True}, 3],
    TestID -> "QEC-Foundation-logical-channel-of-the-cycle"
]

(* The five-qubit and Steane codes under depolarizing and under unequal X, Y, Z rates, the
   most probable class chosen at p = 1/1000. *)
VerificationTest[
    Table[With[{n = code["Qubits"], d = Length[code["Generators"]]},
        {ref = fndFailure[fndLaw[fndDataLocations[code, ConstantArray[rates, n]], d + 2], d, p -> 1/1000]},
        {Expand[ref - QECLogicalErrorRate[code, AssociationThread[{"X", "Y", "Z"} -> rates],
            "Decoder" -> {"MaximumLikelihood", {p -> 1/1000}}]], ref /. p -> 0, Coefficient[ref, p]}],
        {code, {fndFive, fndSteane}}, {rates, {{p, p, p} / 3, {p / 10, p / 70, p / 2}}}],
    ConstantArray[{0, 0, 0}, {2, 2}],
    TestID -> "QEC-Foundation-rates-of-the-five-qubit-and-Steane-codes"
]


(* ============================================================================
   Gates: decoding the output against the gate on the decoded input
   ============================================================================ *)

(* The CNOT rectangle of a CSS code with the faults replaced by single Paulis on the data
   just before the gate, qubits 1..n the control block and n+1..2n the target.  Pairs that
   break the equality, as the package judges them. *)
fndIncoming[code_, pauli_List] := With[{d = KeyDrop[First[QECCircuit[code, "ExtendedRectangle"["CNOT"]]], "Kind"]},
    {seam = Length[d["Parts"]["LeadingEC"]]},
    {c = fndSym["exRecMalignantCounts"][Append[d, "LocationList" ->
        Table[<|"Type" -> "CNOT", "Index" -> seam, "Faults" -> {{{seam, q, pauli}}}|>, {q, 2 code["Qubits"]}]]]},
    {c["Singles"], Sort[c["PairList"]]}
]

(* Majority vote as an operator, one projector and its lightest flip for each syndrome.  A
   definite set of flips gives one syndrome only, so a single term of the sum acts. *)
fndVote = With[{one = IdentityMatrix[8, SparseArray]}, Total @ Table[
    fndMatrix[SelectFirst[{"III", "XII", "IXI", "IIX"}, Function[e, {fndAnti["ZZI", e], fndAnti["IZZ", e]} === s]]] .
        (one + (-1)^s[[1]] fndMatrix["ZZI"]) . (one + (-1)^s[[2]] fndMatrix["IZZ"]) / 4,
    {s, Tuples[{0, 1}, 2]}]];

(* With W the encoder of two bit-flip blocks, R the vote on both, C the CNOT on every pair
   of qubits and E the flips on the qubits qs, the gate is right when
   W^+ R C E W = CNOT W^+ R E W.  An equality of operators holds on every input, entangled
   ones included. *)
fndGateRightQ[qs_List] := With[{v = SparseArray[{{1, 1} -> 1, {8, 2} -> 1}, {8, 2}]},
    {w = KroneckerProduct[v, v], e = Dot @@ (fndMatrix[fndAt[6, #, "X"]] & /@ qs)},
    {decode = ConjugateTranspose[w] . KroneckerProduct[fndVote, fndVote]},
    fndSameQ[decode . fndBlockCNOT[3] . e . w, fndControlled[2, 1, 2] . decode . e . w]
]

(* One flip on each block, at control qubit i and target qubit j.  Each is correctable
   before the gate.  The CNOT copies the flip of the control, so the target is left with
   two flips when i and j differ, and with none when they agree: six of the nine patterns
   fail and three are harmless. *)
VerificationTest[
    With[{nine = Tuples[{{1, 2, 3}, {4, 5, 6}}], pkg = fndIncoming[fndBitFlip, {1, 0}]},
        {wrong = Select[nine, ! fndGateRightQ[#] &]},
        {wrong, Complement[nine, wrong], Select[pkg[[2]], MemberQ[nine, #] &] === wrong}],
    {{{1, 5}, {1, 6}, {2, 4}, {2, 6}, {3, 4}, {3, 5}}, {{1, 4}, {2, 5}, {3, 6}}, True},
    TestID -> "QEC-Foundation-CNOT-six-of-nine-patterns-fail"
]

(* One flip in all is within what the code corrects, and is always harmless.  Two flips on
   one block are a logical flip before the gate already, which the ideal gate acts on too,
   so the gate itself is right. *)
VerificationTest[
    With[{pkg = fndIncoming[fndBitFlip, {1, 0}]},
        {pkg[[1]], AllTrue[Range[6], fndGateRightQ[{#}] &],
         pkg[[2]] === Select[Subsets[Range[6], {2}], ! fndGateRightQ[#] &], Length[pkg[[2]]]}],
    {0, True, True, 6},
    TestID -> "QEC-Foundation-CNOT-every-pair-of-incoming-flips"
]

(* The Steane code corrects both kinds of error, and the CNOT copies X from control to
   target and Z from target to control.  Either way two different qubits leave two errors
   on one block, which the lightest correction completes to a logical operator: 42 of the
   49 patterns fail. *)
VerificationTest[
    fndIncoming[fndSteane, #] & /@ {{1, 0}, {0, 1}},
    ConstantArray[{0, Sort @ Flatten[Table[If[i === j, Nothing, {i, 7 + j}], {i, 7}, {j, 7}], 1]}, 2],
    TestID -> "QEC-Foundation-CNOT-incoming-errors-on-the-Steane-code"
]


(* ============================================================================
   Error correction and acceptance for any incoming state
   ============================================================================ *)

fndSteaneGadget = First[QECCircuit[fndSteane, "SteaneCorrection", "Ancilla" -> "Verified"]];

(* The X part of what a run leaves on the block, after its correction. *)
fndLeft[faults_List] := With[{a = fndSteaneGadget},
    {run = fndSym["framePropagate"][a["Instructions"], a["Qubits"], faults]},
    {fix = fndSym["halvesCorrection"][First[fndSteane], run["Record"], a["Order"]]},
    StringJoin[Mod[run["Frame"][[1, ;; 7]] + First[fix], 2] /. {0 -> "I", 1 -> "X"}]]

(* X on qubits 6 and 7 is corrected by X on qubit 1: a logical error, but a codeword.  One
   more fault late in the gadget leaves one error next to a codeword.  So s faults leave
   at most s errors whatever came in, although the logical state may have changed. *)
VerificationTest[
    With[{in = {{0, 6, {1, 0}}, {0, 7, {1, 0}}}, late = {131, 6, {1, 0}}},
        {left = fndLeft /@ {in, Append[in, late]}},
        {fndSym["steaneResidual"][First[fndSteane], fndSteaneGadget["Instructions"], fndSteaneGadget["Qubits"],
            fndSteaneGadget["HeraldChecks"], fndSteaneGadget["Order"], #] & /@ {in, Append[in, late]},
         (* the errors away from the nearest codeword: none for a zero syndrome, else one *)
         Max[fndSteane["Syndrome", #]] & /@ left}],
    {{3, 2}, {0, 1}},
    TestID -> "QEC-Foundation-correction-of-any-incoming-error"
]

(* Which runs are kept says nothing about the logical state: with any single fault, a
   logical flip of the input changes the outcome and never the acceptance.  With one fault
   of a verification check at rate 1/4 and inputs 0 and 1 of weight 3/4 and 1/4, the
   accepted outcomes have probability 9/16 and 3/16. *)
VerificationTest[
    With[{a = First[QECCircuit[fndSteane, "ExtendedRectangle"["Measurement"]]], flip = {0, #, {1, 0}} & /@ Range[7]},
        {run = Function[sets, fndSym["framePropagateBatch"][a["Instructions"], a["Qubits"], sets]],
         kept = Function[r, fndSym["acceptedQ"][#, a["HeraldChecks"]] & /@ r["Heralds"]],
         outcome = Function[r, Mod[Total[#[[-7 ;;]]], 2] & /@ r["Record"]],
         single = List /@ Catenate[Values[fndSym["gadgetLocationFaults"][a["Instructions"], a["Qubits"]]]]},
        {same = run[single], flipped = run[Join[flip, #] & /@ single], check = {{45, 15, {1, 0}}}},
        {cases = run[{{}, flip, check, Join[flip, check]}]},
        {kept[same] === kept[flipped], Union[Mod[outcome[same] + outcome[flipped], 2]],
         Table[Total[Pick[{9, 3, 3, 1} / 16, MapThread[And, {kept[cases], Thread[outcome[cases] == o]}]]], {o, 0, 1}]}],
    {True, {1}, {9/16, 3/16}},
    TestID -> "QEC-Foundation-acceptance-independent-of-the-logical-state"
]


(* ============================================================================
   One random event at two locations, and a decoder that changes its mind
   ============================================================================ *)

(* A flip after each of two preparations, happening together with probability p, or
   independently with probability p each.  Only the first law has p at both bits and
   nothing at one, and only the second is a product over the locations. *)
VerificationTest[
    With[{flips = {{1, 1, {1, 0}}, {3, 1, {1, 0}}}, instr = {{"R", 1}, {"M", 1}, {"R", 1}, {"M", 1}}},
        {rows = fndSym["framePropagateBatch"][instr, 1, #]["Record"] & /@ {{flips}, List /@ flips}},
        {laws = fndPackageLaw[QECDetectorModel[<|"DetectorMatrix" -> #, "ObservableMatrix" -> ConstantArray[0, {Length[#], 1}],
            "Probabilities" -> ConstantArray[p, Length[#]], "Locations" -> Table[{"Event", j}, {j, Length[#]}],
            "Detectors" -> 2, "Observables" -> 1, "Rounds" -> 1, "Checks" -> 2|>]] & /@ rows},
        {law = Total /@ Partition[#, 2] & /@ laws},
        {First[rows], Expand[law - {{1 - p, 0, 0, p}, {(1 - p)^2, p (1 - p), p (1 - p), p^2}}],
         Expand[{1, -1, -1, 1} . # & /@ law - {1, (1 - 2 p)^2}]}],
    {{{1, 1}}, ConstantArray[0, {2, 4}], {0, 0}},
    TestID -> "QEC-Foundation-correlated-and-independent-faults"
]

(* Two faults of rate p, kept when none or both happened, which are opposite logical
   classes.  The better guess changes at p = 1/2, and the rate among kept runs is
   Min[p^2, (1-p)^2] over p^2 + (1-p)^2 on both sides of it. *)
fndKeptModel[x_] := QECDetectorModel[<|"DetectorMatrix" -> {{0}, {0}}, "ObservableMatrix" -> {{1}, {0}}, "HeraldMatrix" -> {{1}, {1}},
    "Probabilities" -> {x, x}, "Locations" -> {{"A", 1}, {"B", 2}}, "Detectors" -> 1, "Observables" -> 1, "Heralds" -> 1, "Rounds" -> 1, "Checks" -> 1|>]

VerificationTest[
    With[{report = fndKeptModel[p]["LogicalErrorRate", All], kept = Function[x, Min[x^2, (1 - x)^2] / (x^2 + (1 - x)^2)]},
        {Simplify[report["Failure"] - Min[p^2, (1 - p)^2], 0 <= p <= 1], Expand[report["Acceptance"] - (1 - 2 p + 2 p^2)],
         fndKeptModel[#]["LogicalErrorRate"] - kept[#] & /@ {1/4, 1/2, 3/4}, kept[3/4]}],
    {0, 0, {0, 0, 0}, 1/10},
    TestID -> "QEC-Foundation-decoder-switches-among-kept-runs"
]
