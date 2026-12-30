(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECDenseQubitLimit]

PackageScope[codeEncoderMatrix]
PackageScope[codeEncoderOperator]
PackageScope[codeCodewords]
PackageScope[codeCodespace]
PackageScope[codeSyndromeProjectors]
PackageScope[codeSyndromeMeasurement]
PackageScope[codeRecovery]
PackageScope[codeLogicalClassPaulis]
PackageScope[codeLogicalPauliProbabilities]
PackageScope[codeLogicalChannel]
PackageScope[codeKnillLaflammeMatrix]
PackageScope[denseAllowedQ]


(* THE CODE AS AN ENCODING, A CHANNEL AND A RECOVERY (Knill, Laflamme, Viola, PRL 84, 2525
   (2000); Rahn, Doherty, Mabuchi, PRA 66, 032304 (2002); Got26 ch. 2-3).  With the encoding
   isometry V, the projector P = V V^dagger, the noise N, the syndrome measurement {M_s} and the
   recoveries {R_s}, a cycle is the logical channel

       L = D o ( Sum_s R_s o M_s ) o N o E .

   THE LOGICAL CHANNEL is not built from these matrices, which would have 4^n x 4^n entries.  For
   Pauli noise on a stabilizer code an error E with syndrome s leaves R_s E, a logical Pauli
   times a stabilizer.  So L is a Pauli channel on the k logical qubits, given by the 4^k
   probabilities of the logical classes, and the failure rate is 1 - q_I.

   THE ENCODER is given in the basis of the code's own logical operators.  |0_L> is the output of
   the encoding circuit for |0...0>, moved into the +1 eigenspace of every Zbar_j, and |c_L> =
   Xbar^c |0_L>.  Then V^dagger Zbar V = Z and V^dagger Xbar V = X.

   THE KNILL-LAFLAMME MATRIX needs no vector of 2^n numbers.  <W_i| E_a^dagger E_b |W_j> is 0 if
   E_a^dagger E_b anticommutes with a check, i^c delta_ij if it is i^c times a stabilizer, and
   otherwise breaks the condition.

   The encoder, the codewords, the projector and the syndrome measurement have 2^n rows, and
   $QECDenseQubitLimit bounds them. *)

$QECDenseQubitLimit::usage = "$QECDenseQubitLimit is the largest number of physical qubits for which a code materializes its dense operational objects (\"Encoder\", \"Codewords\", \"Codespace\", \"SyndromeMeasurement\", \"Recovery\").";

$QECDenseQubitLimit = 10;

QECCode::dense = "`1` materializes a dense object on `2` qubits, above $QECDenseQubitLimit = `3`. The logical channel, the Knill-Laflamme matrix and the detector model carry the same information without it; raise $QECDenseQubitLimit to force it.";
QECCode::nolevel = "The logical channel is built from code-capacity noise, where it is exact. At the `1` level the rate, its acceptance and its failure are read from the detector model: QECDetectorModel[code, noise].";
QECCode::noisespec = "`1` is not a description of noise. Give a channel and its rate as \"Depolarizing\"[p], probabilities as <|\"X\" -> px, \"Z\" -> pz|>, noise at every place of the circuit as \"Circuit\"[p], or a single-qubit Pauli QuantumChannel.";
QECCode::klerrors = "`1` is not an error set. Give a list of Pauli strings or rows on the code's qubits, or \"Weight\"[t] for every Pauli of weight at most t.";
QECCode::zbarsign = "The encoding circuit's output is not an eigenstate of Zbar_`1`; the codewords cannot be put in the code's logical basis.";


denseAllowedQ[a_Association, _String] := a["Qubits"] <= $QECDenseQubitLimit


(* ---- the isometry and its codewords ---- *)

(* The circuit's |0...0> output, moved into the +1 eigenspace of every Zbar_j, and the
   other codewords generated from it by the Xbar's.  Column c (0-based) is the codeword
   for logical input c, logical qubit 1 most significant. *)
codeEncoderMatrix[a_Association] := qecMemoKey[codeEncoderMatrix[a]] = encoderColumns[
    a,
    codeLogicalQubits[a],
    Normal[Wolfram`QuantumFramework`QuantumCircuitOperator[
        Join[Thread["I" -> Range[a["Qubits"]]], codeEncodingGates[a]]
    ]["QuantumOperator"]["MatrixRepresentation"][[All, 1]]]
]

(* v0 is the circuit's |0...0> output.  With no logical qubits it is the codeword. *)
encoderColumns[_Association, 0, v0_List] := Transpose[{v0}]

encoderColumns[a_Association, k_Integer, v0_List] := With[
    {xs = pauliRowMatrix /@ codeLogicalVectors[a]["X"], zs = pauliRowMatrix /@ codeLogicalVectors[a]["Z"]},
    Replace[
        Catch[Fold[zbarEigenvector[#1, xs[[#2]], zs[[#2]], #2] &, v0, Range[k]], "zbar"],
        v_List :> Transpose[Fold[#2 . #1 &, v, Pick[xs, IntegerDigits[#, 2, k], 1]] & /@ Range[0, 2^k - 1]]
    ]
]

(* Into the +1 eigenspace of Zbar_j: kept if already there, flipped by Xbar_j if in the -1
   one, and refused if the state is not an eigenstate at all. *)
zbarEigenvector[v_List, x_, z_, j_Integer] := Replace[Simplify[Conjugate[v] . (z . v)], {
    1 -> v,
    -1 :> x . v,
    _ :> Throw[qecMessageFailure[QECCode::zbarsign, j], "zbar"]
}]

codeEncoderOperator[a_Association] := Replace[codeEncoderMatrix[a],
    v_List :> Wolfram`QuantumFramework`QuantumOperator[v, {Range[a["Qubits"]], Range[Max[codeLogicalQubits[a], 1]]}]
]

codeCodewords[a_Association] := Replace[codeEncoderMatrix[a],
    v_List :> Wolfram`QuantumFramework`QuantumState /@ Transpose[v]
]

(* P = V V^dagger.  The tests check it against the product of (1 + g)/2 over the
   generators, which is the same projector reached without the encoder. *)
codeCodespace[a_Association] := Replace[codeEncoderMatrix[a],
    v_List :> Wolfram`QuantumFramework`QuantumOperator[v . ConjugateTranspose[v], Range[a["Qubits"]]]
]


(* ---- the syndrome instrument ---- *)

(* One projector per syndrome, P_s = Prod_i (1 + (-1)^(s_i) g_i) / 2.  Outcome i of the
   measurement is the syndrome IntegerDigits[i - 1, 2, m], the order code["Syndrome", e]
   reports its bits in. *)
codeSyndromeProjectors[a_Association] := qecMemoKey[codeSyndromeProjectors[a]] = With[
    {gens = pauliRowMatrix /@ codeVectors[a], one = IdentityMatrix[2^a["Qubits"], SparseArray]},
    Function[s, Fold[#1 . ((one + (-1)^#2[[1]] #2[[2]]) / 2) &, one, Transpose[{s, gens}]]] /@
        Tuples[{0, 1}, Length[gens]]
]

codeSyndromeMeasurement[a_Association] := With[{n = a["Qubits"]},
    Wolfram`QuantumFramework`QuantumMeasurementOperator[
        Wolfram`QuantumFramework`QuantumOperator[#, Range[n]] & /@ codeSyndromeProjectors[a],
        Range[n]
    ]
]


(* ---- recovery ---- *)

(* The unitary channel of the correction the code's decoder applies for syndrome s:
   one Kraus operator, a Pauli, so it goes in as that operator (see krausChannel). *)
codeRecovery[a_Association, syn_List] := Replace[codeDecode[a, syn],
    corr : Except[_ ? FailureQ | _Missing] :> krausChannel[{pauliRowMatrix[pauliVector[corr]]}, Range[a["Qubits"]]]
]


(* ---- the logical channel, from the coset engine ---- *)

(* Which logical Pauli each class key names.  Read off by labelling a representative of
   every logical Pauli with the same function that labels errors, so the mapping cannot
   drift from the one the decoder and the rate use. *)
codeLogicalClassPaulis[a_Association] := qecMemoKey[codeLogicalClassPaulis[a]] = With[
    {n = a["Qubits"], k = codeLogicalQubits[a], xs = codeLogicalVectors[a]["X"], zs = codeLogicalVectors[a]["Z"]},
    (* every logical Pauli as its exponents {ex | ez} and a representative row *)
    {reps = Function[e,
        {Append[e, 0], Fold[pauliProduct, pauliIdentity[n], Join[Pick[xs, e[[1 ;; k]], 1], Pick[zs, e[[k + 1 ;; 2 k]], 1]]]}
    ] /@ Tuples[{0, 1}, 2 k]},
    AssociationThread[Last @ codeLabelKeys[a, reps[[All, 2]]], pauliString[#[[1]]] & /@ reps]
]

(* THE PROBABILITIES OF THE LOGICAL ERRORS LEFT, keyed by the logical Pauli.  An error of class c
   that is corrected as class d leaves c XOR d.  A syndrome without an answer has no recovery, so
   its probability is kept apart under "Undecoded" and counts as a failure; 1 - q_I is the
   failure rate for every decoder.  With symbolic rates the default is the most probable class at
   every value of the symbol, and a named or given decision is one table. *)
codeLogicalPauliProbabilities[a_Association, left_List] := Join[
    KeySort @ Association @ KeyValueMap[#2 -> simplifiedPieces[left[[#1 + 1]]] &, logicalLetters /@ codeLogicalClassPaulis[a]],
    undecodedWeight[Total[Drop[left, 4^codeLogicalQubits[a]]]]
]

(* The probabilities of the logical errors that a decision leaves, in the order of the class
   keys, and last that of no answer. *)
leftBehind[m_Association, spec_, reachSpec_] := If[bestEverywhereQ[m, spec],
    demBestLeft[m],
    Replace[decisionTable[m, spec, reachSpec], table : Except[_ ? FailureQ] :> exactly[leftByTable[demTableVector[m, table]], m]]
]
leftByTable[d_List][m_Association] := Append[leftSums[m, d],
    If[MemberQ[d, -1], First[keptSums[m, {unansweredWeights[d, m["Observables"]]}]], 0]]

undecodedWeight[w_ /; PossibleZeroQ[w]] := <||>
undecodedWeight[w_] := <|"Undecoded" -> Simplify[w]|>

(* The expression in each range by itself.  A sum over the records, each with its own conditions, stays
   as it is: it can have many thousand pieces, which are written out already. *)
simplifiedPieces[f_] := Which[
    FreeQ[f, Piecewise], Simplify[f],
    Head[f] === Piecewise, onPieces[Simplify, f],
    True, f
]

logicalLetters[s_String] := StringDelete[s, "+" | "-" | "i"]

QECCode::undecoded = "The decoder leaves syndromes carrying probability `1` without a recovery, so the cycle does not return to the code space and has no logical channel. Use a decoder that covers every syndrome (the default on a code this size), or read that weight from code[\"LogicalPauliProbabilities\", noise].";

(* sqrt(q_L) L for every logical Pauli with nonzero weight, on the k logical qubits. *)
codeLogicalChannel[a_Association, left_List] :=
    pauliChannel[codeLogicalPauliProbabilities[a, left], codeLogicalQubits[a]]

pauliChannel[probs_Association /; KeyExistsQ[probs, "Undecoded"], _] :=
    qecMessageFailure[QECCode::undecoded, probs["Undecoded"]]

(* one Kraus operator Sqrt[q_P] P per logical Pauli with nonzero weight *)
pauliChannel[probs_Association, k_Integer] := krausChannel[
    KeyValueMap[Sqrt[#2] Normal[pauliRowMatrix[pauliVector[#1]]] &, Select[probs, ! PossibleZeroQ[#] &]],
    Range[k]
]


(* ---- Knill-Laflamme, symplectically ---- *)

knillLaflammeErrors[a_Association, "Weight"[t_Integer ? NonNegative]] :=
    Catenate[weightKVectors[a["Qubits"], #] & /@ Range[0, Min[t, a["Qubits"]]]]

knillLaflammeErrors[a_Association, errs_List] := Replace[pauliVector /@ errs,
    rows_ /; ! AllTrue[rows, codePauliQ[a, #] &] :> $Failed
]

knillLaflammeErrors[_, _] := $Failed

(* E^dagger for E = i^e E(x, z): the Hermitian part is its own dagger, the phase
   conjugates. *)
pauliDagger[row_List] := MapAt[Mod[-#, 4] &, row, -1]

(* h_ab, or Missing naming the first pair whose product is a nontrivial logical. *)
codeKnillLaflammeMatrix[a_Association, spec_] := Replace[knillLaflammeErrors[a, spec], {
    _ ? FailureQ :> qecMessageFailure[QECCode::klerrors, spec],
    rows_ :> Catch[Outer[klEntry[a, #1, #2, pauliProduct[pauliDagger[#1], #2]] &, rows, rows, 1], "kl"]
}]

(* <E_a^dagger E_b> on the code space: zero unless the product commutes with every check,
   and then the product's phase against the stabilizer element it is -- or, if it is not
   one, the pair is not correctable and the whole matrix answers that. *)
klEntry[a_Association, _, _, prod_List] /; Total[codeSyndromeVector[a, prod]] > 0 := 0
klEntry[a_Association, ea_List, eb_List, prod_List] := Replace[codeStabilizerElement[a, prod], {
    _Missing :> Throw[Missing["NotCorrectable", <|"Errors" -> pauliString /@ {ea, eb}, "Product" -> pauliString[prod]|>], "kl"],
    elt_ :> I^Mod[Last[prod] - Last[elt], 4]
}]


(* ---- the properties ---- *)

Options[codeOperationalChannel] = {"Decoder" -> Automatic, "DecoderReach" -> Automatic};

(* The checks the exact rate makes, in the same order and with the same messages. *)
operationalChannelData[a_Association, spec_, opts : OptionsPattern[codeOperationalChannel]] := With[
    {noise = noiseRecord[spec]},
    Which[
        FailureQ[noise], noise,
        codeLogicalQubits[a] === 0, qecMessageFailure[QECLogicalErrorRate::nological],
        noiseLevel[noise] =!= "CodeCapacity",
            Message[QECCode::nolevel, noiseLevel[noise]]; Missing["NotAvailable", noiseLevel[noise]],
        ! reachValidQ[OptionValue[codeOperationalChannel, {opts}, "DecoderReach"]],
            reachFailure[OptionValue[codeOperationalChannel, {opts}, "DecoderReach"]],
        ! codeCapacityTransformQ[a],
            sumTooLarge[a],
        True,
            leftBehind[codeDetectorModel[a, noise, 1], OptionValue[codeOperationalChannel, {opts}, "Decoder"], OptionValue[codeOperationalChannel, {opts}, "DecoderReach"]]
    ]
]

(* The dense objects, refused past $QECDenseQubitLimit with the property named. *)
QECCode[a_Association]["Encoder"] := denseProperty[a, "Encoder"]
QECCode[a_Association]["Codewords"] := denseProperty[a, "Codewords"]
QECCode[a_Association]["Codespace"] := denseProperty[a, "Codespace"]
QECCode[a_Association]["SyndromeMeasurement"] := denseProperty[a, "SyndromeMeasurement"]
QECCode[a_Association]["Recovery", syn_List] := denseProperty[a, "Recovery", syn]

denseProperty[a_Association, prop_String, args___] := If[
    denseAllowedQ[a, prop],
    denseValue[a, prop, args],
    qecMessageFailure[QECCode::dense, prop, a["Qubits"], $QECDenseQubitLimit]
]

denseValue[a_, "Encoder"] := codeEncoderOperator[a]
denseValue[a_, "Codewords"] := codeCodewords[a]
denseValue[a_, "Codespace"] := codeCodespace[a]
denseValue[a_, "SyndromeMeasurement"] := codeSyndromeMeasurement[a]
denseValue[a_, "Recovery", syn_] := codeRecovery[a, syn]

QECCode[a_Association]["LogicalPauliProbabilities", noise_, opts : OptionsPattern[codeOperationalChannel]] :=
    Replace[operationalChannelData[a, noise, opts], left_List :> codeLogicalPauliProbabilities[a, left]]

QECCode[a_Association]["LogicalChannel", noise_, opts : OptionsPattern[codeOperationalChannel]] :=
    Replace[operationalChannelData[a, noise, opts], left_List :> codeLogicalChannel[a, left]]

QECCode[a_Association]["KnillLaflammeMatrix", errors_] := codeKnillLaflammeMatrix[a, errors]

QECCode[a_Association]["CorrectableQ", errors_] := Replace[codeKnillLaflammeMatrix[a, errors], {
    f_ ? FailureQ :> f,
    h_ :> ! MissingQ[h]
}]
