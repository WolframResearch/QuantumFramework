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
PackageScope[pauliRowMatrix]
PackageScope[denseAllowedQ]


(* ============================================================================ *)
(* The code as the objects quantum theory uses for error correction.            *)
(*                                                                              *)
(* The operational formulation (Knill-Laflamme-Viola; Rahn-Doherty-Mabuchi) is  *)
(* built from five things QuantumFramework already ships: an encoding ISOMETRY  *)
(* V from k logical qubits into n physical ones, the code-space PROJECTOR       *)
(* P = V V^dagger, noise as a CHANNEL, syndrome extraction as an INSTRUMENT     *)
(* {M_s}, and recovery as a syndrome-indexed family of channels {R_s}.  The     *)
(* whole cycle composes to one more channel, the effective logical channel      *)
(*                                                                              *)
(*     L = D o ( Sum_s R_s o M_s ) o N o E .                                    *)
(*                                                                              *)
(* This file makes a QECCode present those objects, so the cycle composes with  *)
(* the rest of the framework.  It is a change of FACE, not of engine: every     *)
(* object here is either small, or computed by machinery that already exists.   *)
(*                                                                              *)
(* THE LOGICAL CHANNEL IS NOT BUILT BY COMPOSING PHYSICAL CHANNELS, and this is *)
(* the one decision in the file that matters.  Taken literally, the formula     *)
(* above puts a 4^n x 4^n superoperator in the middle -- about 2.7 x 10^8       *)
(* entries on the 7-qubit code, each a polynomial in p -- which neither fits    *)
(* nor keeps the rate symbolic.  But for Pauli noise on a stabilizer code the   *)
(* logical channel is ALWAYS a Pauli channel on the k logical qubits: an error  *)
(* E has syndrome s, the recovery R_s is a Pauli, so the residue R_s E lies in  *)
(* the normalizer -- a logical Pauli times a stabilizer -- and its whole effect *)
(* on the encoded state is that logical Pauli.  The channel is therefore 4^k    *)
(* numbers, the probability of each logical residue, and those are exactly the  *)
(* coset probabilities the maximum-likelihood decoder already computes, exactly *)
(* and symbolically.  So the logical channel comes from the coset engine, and   *)
(* the rate is 1 - q_I, a functional of it, with nothing lost: on the Steane     *)
(* code the two agree identically.                                             *)
(*                                                                              *)
(* THE ENCODER IS STATED IN THE CODE'S OWN LOGICAL BASIS.  The encoding circuit *)
(* (Encoder.wl) is a valid encoder, but its labelling of the logical basis is   *)
(* its own: on the 5-qubit code it sends |0> to the -1 eigenstate of the Zbar   *)
(* that code["LogicalZ"] reports.  An isometry whose codewords disagree with    *)
(* the code's declared logical operators would make every property built on it *)
(* quietly relabelled, so the codewords are rebuilt here from the circuit's     *)
(* |0...0> output the textbook way: |0_L> is that output moved into the +1      *)
(* eigenspace of every Zbar_j, and |c_L> = Xbar^c |0_L>.  Then V^dagger Zbar V  *)
(* = Z and V^dagger Xbar V = X exactly, on every code, and a test says so.      *)
(*                                                                              *)
(* THE KNILL-LAFLAMME MATRIX IS COMPUTED SYMPLECTICALLY, NOT DENSELY.  For      *)
(* Pauli errors E_a, E_b the overlap <W_i| E_a^dagger E_b |W_j> is decided by   *)
(* where the Pauli E_a^dagger E_b sits: anticommuting with some check gives 0;  *)
(* in the stabilizer with phase i^c gives i^c delta_ij; a nontrivial logical    *)
(* breaks the condition.  No 2^n vector is formed, so it runs at any size the   *)
(* rest of the layer does, and the dense definition is checked against it in    *)
(* the tests.  It is also the property the bosonic sibling is specified around  *)
(* (Bosonic-QEC-PartA-Spec.md: "KnillLaflammeMatrix", "CorrectableQ"), so both  *)
(* branches answer "does this code correct this error set" with one spelling.   *)
(*                                                                              *)
(* WHAT IS DENSE, and guarded: the encoder, the codewords, the projector and    *)
(* the syndrome instrument are 2^n-sized.  $QECDenseQubitLimit bounds them, and *)
(* the refusal names the cheap route instead of just refusing.                  *)
(*                                                                              *)
(* References: Knill, Laflamme, Viola, PRL 84, 2525 (2000); Rahn, Doherty,      *)
(* Mabuchi, PRA 66, 032304 (2002); Got26 ch. 2-3 (the stabilizer formalism and  *)
(* the normalizer); QEC-API-Audit-and-Redesign.md sec. 3.                       *)
(* ============================================================================ *)

$QECDenseQubitLimit::usage = "$QECDenseQubitLimit is the largest number of physical qubits for which a code materializes its dense operational objects (\"Encoder\", \"Codewords\", \"Codespace\", \"SyndromeMeasurement\", \"Recovery\").";

$QECDenseQubitLimit = 10;

QECCode::dense = "`1` materializes a dense object on `2` qubits, above $QECDenseQubitLimit = `3`. The logical channel, the Knill-Laflamme matrix and the detector model carry the same information without it; raise $QECDenseQubitLimit to force it.";
QECCode::nolevel = "The logical channel is built from code-capacity noise, where it is exact. At the `1` level the rate, its acceptance and its failure are read from the detector model: QECDetectorModel[code, noise].";
QECCode::noisespec = "`1` is not a noise model. Give a QECNoiseModel, or a single-qubit Pauli QuantumChannel.";
QECCode::klerrors = "`1` is not an error set. Give a list of Pauli strings or rows on the code's qubits, or \"Weight\"[t] for every Pauli of weight at most t.";
QECCode::zbarsign = "The encoding circuit's output is not an eigenstate of Zbar_`1`; the codewords cannot be put in the code's logical basis.";


denseAllowedQ[a_Association, _String] := a["Qubits"] <= $QECDenseQubitLimit


(* ---- a Pauli row as a matrix ---- *)

(* i^e times the tensor product of E(x, z) = i^(x z) X^x Z^z, qubit 1 most significant,
   which is the framework's own ordering.  Sparse, since every Pauli is. *)
pauliRowMatrix[row_List] := I^Last[row] Fold[
    KroneckerProduct,
    MapThread[
        SparseArray[I^(#1 #2) MatrixPower[PauliMatrix[1], #1] . MatrixPower[PauliMatrix[3], #2]] &,
        xzParts[row]
    ]
]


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

(* The 4^k probabilities of the logical residue, keyed by the logical Pauli (phase
   dropped: a Pauli channel does not see it).  The residue of an error in class c that
   the decoder assigns to class d is the logical Pauli c XOR d -- labels are linear.

   A syndrome the decoder does not cover (a minimum-weight table of limited reach) has
   no recovery, so its weight is not a logical Pauli; it is kept apart under
   "Undecoded", which is exactly the part QECLogicalErrorRate counts as failure on top
   of the wrong-class part.  So 1 - q_I equals the rate for every decoder. *)
codeLogicalPauliProbabilities[a_Association, noise_Association, decoder_Association] := With[
    {probs = Merge[
        KeyValueMap[residueClass[Lookup[decoder, #1[[1]], Missing[]], #1[[2]]] -> #2 &, cosetProbabilities[a, noise]],
        Total
    ]},
    Join[
        KeySort @ Association @ KeyValueMap[#2 -> Simplify[Lookup[probs, #1, 0]] &, logicalLetters /@ codeLogicalClassPaulis[a]],
        undecodedWeight[Lookup[probs, "Undecoded", 0]]
    ]
]

(* the logical residue of class c under a decoder that picks d; no pick, no recovery *)
residueClass[_Missing, _] := "Undecoded"
residueClass[d_, c_] := BitXor[c, d]

undecodedWeight[w_ /; PossibleZeroQ[w]] := <||>
undecodedWeight[w_] := <|"Undecoded" -> Simplify[w]|>

logicalLetters[s_String] := StringDelete[s, "+" | "-" | "i"]

QECCode::undecoded = "The decoder leaves syndromes carrying probability `1` without a recovery, so the cycle does not return to the code space and has no logical channel. Use a decoder that covers every syndrome (the default on a code this size), or read that weight from code[\"LogicalPauliProbabilities\", noise].";

(* sqrt(q_L) L for every logical Pauli with nonzero weight, on the k logical qubits. *)
codeLogicalChannel[a_Association, noise_Association, decoder_Association] :=
    pauliChannel[codeLogicalPauliProbabilities[a, noise, decoder], codeLogicalQubits[a]]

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
    rows_ /; AnyTrue[rows, FailureQ] || ! AllTrue[rows, Length[#] === 2 a["Qubits"] + 1 &] :> $Failed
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

(* The noise a property is given: a QECNoiseModel, or a single-qubit Pauli
   QuantumChannel, which QECNoiseModel reads back into one (and refuses otherwise). *)
operationalNoise[QECNoiseModel[noise_Association]] := noise
operationalNoise[qc_Wolfram`QuantumFramework`QuantumChannel] := Replace[QECNoiseModel[qc], {
    QECNoiseModel[noise_Association] :> noise,
    f_ ? FailureQ :> f,
    _ -> $Failed
}]
operationalNoise[spec_] := qecMessageFailure[QECCode::noisespec, spec]

Options[codeOperationalChannel] = {"Decoder" -> Automatic, "DecoderReach" -> Automatic};

(* The checks the exact rate makes on the enumeration route, in the same order and
   with the same messages.  The channel needs every error's coset, so it refuses a
   code past the enumeration limit even where the rate goes through the transform. *)
operationalChannelData[a_Association, spec_, opts : OptionsPattern[codeOperationalChannel]] := With[
    {noise = operationalNoise[spec]},
    Which[
        FailureQ[noise], noise,
        codeLogicalQubits[a] === 0, qecMessageFailure[QECLogicalErrorRate::nological],
        noiseLevel[noise] =!= "CodeCapacity",
            Message[QECCode::nolevel, noiseLevel[noise]]; Missing["NotAvailable", noiseLevel[noise]],
        ! reachValidQ[OptionValue[codeOperationalChannel, {opts}, "DecoderReach"]],
            reachFailure[OptionValue[codeOperationalChannel, {opts}, "DecoderReach"]],
        ! exactEnumerableQ[a],
            qecMessageFailure[QECLogicalErrorRate::toobig, a["Qubits"], 4^a["Qubits"], $QECExactEnumerationLimit],
        True,
            Replace[
                decoderFor[a, noise, OptionValue[codeOperationalChannel, {opts}, "Decoder"],
                    decoderReachFor[a, OptionValue[codeOperationalChannel, {opts}, "DecoderReach"]]],
                decoder : Except[_ ? FailureQ] :> {noise, decoderLookup[decoder, Keys[cosetProbabilities[a, noise]][[All, 1]]]}
            ]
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
    Replace[operationalChannelData[a, noise, opts], {
        {n_Association, d_Association} :> codeLogicalPauliProbabilities[a, n, d]
    }]

QECCode[a_Association]["LogicalChannel", noise_, opts : OptionsPattern[codeOperationalChannel]] :=
    Replace[operationalChannelData[a, noise, opts], {
        {n_Association, d_Association} :> codeLogicalChannel[a, n, d]
    }]

QECCode[a_Association]["KnillLaflammeMatrix", errors_] := codeKnillLaflammeMatrix[a, errors]

QECCode[a_Association]["CorrectableQ", errors_] := Replace[codeKnillLaflammeMatrix[a, errors], {
    f_ ? FailureQ :> f,
    h_ :> ! MissingQ[h]
}]
