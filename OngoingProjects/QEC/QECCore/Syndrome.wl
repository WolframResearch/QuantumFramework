(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[codeSwapped]
PackageScope[codeSyndromes]
PackageScope[codeCorrectableWeight]
PackageScope[firstForEach]
PackageScope[codeDecoderToWeight]
PackageScope[codeDecoderReach]


(* ============================================================================ *)
(* Syndromes and decoding.                                                      *)
(*                                                                              *)
(* The syndrome of an error is the pattern of anticommutations with the checks,  *)
(* which over GF(2) is one matrix-vector product: with the halves of the check    *)
(* matrix swapped, syndrome = E . swap(M)^T mod 2.  Whole weight classes go       *)
(* through as a single matrix product.                                           *)
(* ============================================================================ *)

(* Check matrix with its X and Z halves exchanged: multiplying by its transpose
   is the symplectic form. Memoised per code. *)
codeSwapped[a_Association] := qecMemoKey[codeSwapped[a]] = swapHalves[a["CheckMatrix"]]

(* The syndromes of a list of errors, and of one. *)
codeSyndromes[a_Association, rows_List] := rowProducts[rows, codeSwapped[a]]

codeSyndromeVector[a_Association, v_List] := First[codeSyndromes[a, {v}]]

QECCode::errsize = "The error must act on `1` qubits.";

(* an error as a row on the qubits of the code, or the refusal *)
codeErrorVector[a_Association, err_] := With[{v = pauliVector[err]},
    Which[
        FailureQ[v], v,
        ! codePauliQ[a, v], qecMessageFailure[QECCode::errsize, a["Qubits"]],
        True, v
    ]
]

codeSyndrome[a_Association, err_] := Replace[codeErrorVector[a, err], v_List :> codeSyndromeVector[a, v]]

(* Syndromes of every weight-one error, keyed by the error. *)
codeSyndromeTable[a_Association] := qecMemoKey[codeSyndromeTable[a]] = With[
    {errors = weightOneVectors[a["Qubits"]]},
    AssociationThread[pauliString /@ errors, codeSyndromes[a, errors]]
]


(* ---- the lookup decoder ---- *)

(* The weight the code is guaranteed to correct, t = floor((d-1)/2). *)
codeCorrectableWeight[a_Association] := correctableWeight[codeDistance[a]]

(* The same from a distance.  A code with no logical qubit has no finite one, and nothing to
   correct. *)
correctableWeight[Infinity] := 0
correctableWeight[d_] := Floor[(d - 1) / 2]

(* Minimum-weight lookup: walk the error weights upwards and keep the first error
   found for each syndrome, so every stored correction has least weight for it.

   How far up to walk is a real choice.  Correctness is only guaranteed to
   t = floor((d-1)/2), but a table built past t is still the maximum-likelihood
   guess under independent low-probability noise, and stopping at t would gut the
   distance-one teaching codes: the bit-flip code has d = 1, hence t = 0, yet
   correcting its single X errors is the whole point of it.  So the default reach
   is Max[t, 1] -- never less than the weight-one table the prototype always
   built, and more whenever the code earns it.  code["Decoder", w] asks for any
   other reach.

   This is a table, i.e. exact but exponential in the reach.  The matching and
   belief-propagation decoders of roadmap item 2 replace it for the codes where a
   table is not an option. *)
codeDecoderToWeight[a_Association, maxWeight_Integer] := qecMemoKey[codeDecoderToWeight[a, maxWeight]] = With[
    (* every error of weight 0 to maxWeight, lightest first; their syndromes in one
       matrix product *)
    {errors = Catenate[weightKVectors[a["Qubits"], #] & /@ Range[0, maxWeight]]},
    firstForEach[codeSyndromes[a, errors], errors]
]

(* THE LIGHTEST ERROR of each syndrome, from errors listed lightest first: the first one. *)
firstForEach[syndromes_List, errors_List] := GroupBy[Transpose[{syndromes, errors}], First -> Last, First]

codeDecoderReach[a_Association] := Max[codeCorrectableWeight[a], 1]

codeDecoder[a_Association] := codeDecoderToWeight[a, codeDecoderReach[a]]

QECCode::badsyn = "The syndrome must be a binary vector of length `1`.";

codeDecode[a_Association, syn : {(0 | 1) ...}] /; Length[syn] === codeStabilizerCount[a] :=
    Replace[Lookup[codeDecoder[a], Key[syn], Missing["UndecodableSyndrome", syn]], v : {__Integer} :> pauliString[v]]

codeDecode[a_Association, _List] := qecMessageFailure[QECCode::badsyn, codeStabilizerCount[a]]


(* ---- the cycle ---- *)

(* Error in, syndrome out, correction inferred, residual reported as an actual
   Pauli including its phase.
   The residual always commutes with every check, so it is either in the
   stabilizer group (up to the unobservable global phase: the correction worked)
   or in N(S) \ S (a silent logical error).  Those two are reported apart, in
   "Outcome": a decoder that returns the wrong coset is not the same failure as a
   syndrome it cannot decode at all, and the prototype's single Success boolean
   could not tell them apart. *)
codeCorrectionCycle[a_Association, err_] := Replace[codeErrorVector[a, err], v_List :> With[
    {syn = codeSyndromeVector[a, v]},
    Join[
        <|"Error" -> pauliString[v], "Syndrome" -> syn|>,
        Replace[Lookup[codeDecoder[a], Key[syn], Missing["UndecodableSyndrome", syn]], {
            corr_Missing :> <|"Correction" -> corr, "Residual" -> Missing["Undecodable"], "Outcome" -> "Undecodable", "Success" -> False|>,
            corr_ :> With[{residual = pauliProduct[v, corr]}, {ok = gf2MemberQ[codeBasis[a], symplecticPart[residual]]},
                <|"Correction" -> pauliString[corr], "Residual" -> pauliString[residual],
                  "Outcome" -> If[ok, "Corrected", "LogicalError"], "Success" -> ok|>
            ]
        }]
    ]
]]

(* The same cycle run on an actual encoded state through the engine: the error and
   the correction are applied as gates and the stabilizers are compared with their
   signs.  This checks restoration of that one state, logical zero, so a residual that
   fixes it (a logical Z) counts as success here and as a
   logical error in the symplectic cycle above.  The two are meant to disagree
   there; the difference is the point of running both. *)
codePhysicalCorrectionCycle[a_Association, err_] := Replace[codeErrorVector[a, err], v_List :> physicalCycle[a, v]]

physicalCycle[a_Association, v_List] := With[
        {reference = Wolfram`QuantumFramework`PauliStabilizer[pauliString /@ codeCompletedGenerators[a]]},
        {damaged = applyPauliVector[reference, v]},
        {syn = (1 - (damaged["Expectation", #] & /@ (pauliString /@ codeVectors[a]))) / 2},
        Join[
            <|"Error" -> pauliString[v], "Syndrome" -> syn|>,
            Replace[Lookup[codeDecoder[a], Key[syn], Missing["UndecodableSyndrome", syn]], {
                corr_Missing :> <|"Correction" -> corr, "Success" -> False|>,
                corr_ :> <|"Correction" -> pauliString[corr],
                    "Success" -> applyPauliVector[damaged, corr]["Stabilizers"] === reference["Stabilizers"]|>
            }]
        ]
]


(* ---- the quantum Hamming bound ---- *)

(* A code is perfect when the errors it corrects, translated by the codespace,
   exactly fill the Hilbert space: sum_(w<=t) 3^w Binomial[n,w] * 2^k == 2^n.
   The prototype hardcoded t = 1; with the distance available this is the general
   statement. *)
codePerfectQ[a_Association] := With[{n = a["Qubits"], k = codeLogicalQubits[a], t = codeCorrectableWeight[a]},
    Sum[3^w Binomial[n, w], {w, 0, t}] 2^k === 2^n
]
