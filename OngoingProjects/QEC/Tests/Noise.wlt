(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Noise.wlt

   The noise model, maximum-likelihood decoding, and the logical error rate.

   Two independent oracles carry this file.  The engine's own QuantumChannel,
   applied to a stabilizer state, returns the {probability, state} mixture, and
   our declared probabilities must equal it symbolically.  And the repetition
   code under bit-flip noise fails exactly when a majority of qubits flips, so
   its logical error rate must equal the binomial tail term for term -- a
   closed-form answer that owes nothing to this package.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

(* Transitional: the rebuilt QEC core still lives under OngoingProjects/QEC/.
   Once it moves into Kernel/QEC/ and PacletInfo.wl lists its context, this Get
   disappears and the Needs above is enough.  The repo root is found from the
   loaded paclet, which RunTests.wls points at this checkout through
   PacletDirectoryLoad, so the tests always run against the source tree. *)
Get[FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC", "QECCore", "QECCore.wl"
}]];

(* Derived properties are memoised on the code's data.  A kernel that already
   held results from an earlier load would let those outrank the definitions just
   read, so the tests would silently check the old package. *)
QECClearCache[];

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];
qecSymbolicQ = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseSymbolicQ"];

(* The row functions and helpers that Pauli strings and QECCode["CSS"[...]]
   stand on, in PackageScope since step 5 of the API redesign. *)
qecPauliString = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliString"];
qecPauliWeight = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pauliWeight"];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";

(* Failure probability of the n-qubit repetition code under independent bit
   flips, from first principles: the majority is wrong. *)
qecBinomialTail[n_, p_] := Sum[Binomial[n, j] p^j (1 - p)^(n - j), {j, Floor[n/2] + 1, n}];


(* ============================================================================
   Building a noise model
   ============================================================================ *)

VerificationTest[AssociationQ[qecNoise["Depolarizing"[1/10]]], True, TestID -> "QEC-Noise-is-described-by-its-name"]

VerificationTest[
    qecNoise["Depolarizing"[qecP]]["Probabilities"],
    {1 - qecP, qecP/3, qecP/3, qecP/3},
    TestID -> "QEC-Noise-depolarizing-rates"
]

VerificationTest[
    qecNoise["BitFlip"[qecP]]["Probabilities"],
    {1 - qecP, qecP, 0, 0},
    TestID -> "QEC-Noise-bitflip-rates"
]

VerificationTest[
    qecNoise["PhaseFlip"[qecP]]["Probabilities"],
    {1 - qecP, 0, 0, qecP},
    TestID -> "QEC-Noise-phaseflip-rates"
]

VerificationTest[
    qecNoise["BitPhaseFlip"[qecP]]["Probabilities"],
    {1 - qecP, 0, qecP, 0},
    TestID -> "QEC-Noise-bitphaseflip-rates"
]

VerificationTest[
    qecNoise[<|"X" -> 1/100, "Z" -> 2/100|>]["Probabilities"],
    {97/100, 1/100, 0, 2/100},
    TestID -> "QEC-Noise-general-pauli"
]

VerificationTest[qecSymbolicQ[qecNoise["Depolarizing"[qecP]]], True, TestID -> "QEC-Noise-symbolic-flag"]

VerificationTest[qecSymbolicQ[qecNoise["Depolarizing"[1/10]]], False, TestID -> "QEC-Noise-numeric-flag"]

VerificationTest[qecNoise["Depolarizing"[qecP]]["Parameters"], {qecP}, TestID -> "QEC-Noise-parameters"]

VerificationTest[QECCode["SteaneCode"]["MeanWeight", "Depolarizing"[qecP]], qecP, TestID -> "QEC-Noise-mean-weight"]

VerificationTest[Quiet[qecNoise["NoSuchModel"[1/10]]][[1]], "InvalidName", TestID -> "QEC-Noise-unknown-model"]

VerificationTest[
    Quiet[Check[qecNoise["NoSuchModel"[1/10]], "fired", QECCode::noisename]],
    "fired",
    TestID -> "QEC-Noise-unknown-message"
]

(* Rates that cannot be probabilities are rejected; symbolic ones are taken on
   trust, since that is the point of allowing them. *)
VerificationTest[FailureQ[Quiet[qecNoise[{1/2, 9/10, 0, 0}]]], True, TestID -> "QEC-Noise-reject-bad-rates"]

VerificationTest[AssociationQ[qecNoise[{1 - qecP, qecP, 0, 0}]], True, TestID -> "QEC-Noise-accept-symbolic-rates"]

(* Every number a model is given is a probability.  A circuit rate or a readout
   error outside [0, 1] is refused where the model is made, before any decoder or
   sample can be built from it; otherwise a readout error of 2 gives detectors
   that fire with probability 2. *)
VerificationTest[
    FailureQ[qecNoise["Circuit"[<|"Measurement" -> 2|>]]],
    True,
    {QECCode::circuitprob},
    TestID -> "QEC-10-circuit-rate-above-one"
]

VerificationTest[
    FailureQ[qecNoise["Circuit"[-1/100]]],
    True,
    {QECCode::circuitprob},
    TestID -> "QEC-10-negative-circuit-rate"
]

VerificationTest[
    FailureQ[qecNoise[{"BitFlip"[1/50], "MeasurementError" -> 2}]],
    True,
    {QECCode::readout},
    TestID -> "QEC-10-readout-above-one"
]

VerificationTest[
    FailureQ[qecNoise[{"BitFlip"[1/50], "MeasurementError" -> -0.1}]],
    True,
    {QECCode::readout},
    TestID -> "QEC-10-negative-readout"
]

(* A symbolic channel whose weights cannot sum to one is refused: {1, p} sums to
   1 + p, and the three-qubit logical probabilities built from it sum to (1 + p)^3.
   A numeric weight among symbolic ones is still checked on its own. *)
VerificationTest[
    FailureQ[qecNoise[<|"I" -> 1, "X" -> qecP|>]],
    True,
    {QECCode::rates},
    TestID -> "QEC-10-unnormalized-symbolic-weights"
]

VerificationTest[
    FailureQ[qecNoise[<|"X" -> qecP, "Y" -> 2|>]],
    True,
    {QECCode::rates},
    TestID -> "QEC-10-numeric-weight-among-symbolic"
]

VerificationTest[
    Simplify[Total[Values[QECCode["BitFlipCode"]["LogicalPauliProbabilities", <|"I" -> 1 - qecP, "X" -> qecP|>]]]],
    1,
    TestID -> "QEC-10-normalized-symbolic-control"
]

(* A symbolic readout error makes the model symbolic, even over numeric data
   noise, and a readout error of zero is the code-capacity level whether it is
   written exactly or as a machine number. *)
VerificationTest[
    qecSymbolicQ[qecNoise[{"BitFlip"[1/100], "MeasurementError" -> qecQ}]],
    True,
    TestID -> "QEC-10-symbolic-readout"
]

VerificationTest[
    qecNoise[{"BitFlip"[1/100], "MeasurementError" -> #}]["Level"] & /@ {0, 0.},
    {"CodeCapacity", "CodeCapacity"},
    TestID -> "QEC-10-zero-readout-forms"
]

VerificationTest[
    {qecNoise[{"Depolarizing"[qecP], "MeasurementError" -> qecQ}]["Level"],
     qecSymbolicQ[qecNoise["Circuit"[<|"TwoQubit" -> qecP, "Measurement" -> 1000 qecP^2|>]]]},
    {"Phenomenological", True},
    TestID -> "QEC-10-symbolic-families-kept"
]


(* ============================================================================
   Error probabilities

   P(E) depends only on how many X, Y and Z the error carries, never on where
   they sit.  Everything exact downstream rests on that.
   ============================================================================ *)

VerificationTest[
    QECCode["5QubitCode"]["ErrorProbability", "Depolarizing"[qecP], "IIIII"],
    (1 - qecP)^5,
    TestID -> "QEC-Noise-probability-identity"
]

VerificationTest[
    Simplify[QECCode["5QubitCode"]["ErrorProbability", "Depolarizing"[qecP], "XIIII"] - (qecP/3) (1 - qecP)^4],
    0,
    TestID -> "QEC-Noise-probability-weight-one"
]

(* Position cannot matter. *)
VerificationTest[
    Module[{errors},
        errors = {"XYIII", "IXYII", "IIXYI", "YXIII"};
        Length[DeleteDuplicates[Simplify[QECCode["5QubitCode"]["ErrorProbability", "Depolarizing"[qecP], #]] & /@ errors]]
    ],
    1,
    TestID -> "QEC-Noise-probability-depends-only-on-profile"
]

(* A channel with a Pauli switched off still gives an ordinary product: the
   zero-probability factors have multiplicity zero, an empty product, not 0^0. *)
VerificationTest[
    QECCode["Repetition"[4]]["ErrorProbability", "BitFlip"[qecP], "XIII"],
    qecP (1 - qecP)^3,
    TestID -> "QEC-Noise-probability-with-zero-rate"
]

VerificationTest[
    QECCode["Repetition"[4]]["ErrorProbability", "BitFlip"[qecP], "ZIII"],
    0,
    TestID -> "QEC-Noise-impossible-error"
]

(* Over all 4^n errors the probabilities sum to one. *)
VerificationTest[
    Module[{all},
        all = qecPauliString /@ Flatten[Table[Wolfram`QuantumFramework`QEC`PackageScope`weightKVectors[3, w], {w, 0, 3}], 1];
        Simplify[Total[QECCode["BitFlipCode"]["ErrorProbability", "Depolarizing"[qecP], #] & /@ all]]
    ],
    1,
    TestID -> "QEC-Noise-probabilities-normalise"
]


(* ============================================================================
   Agreement with the engine's own channels

   The strongest check available: apply the engine's QuantumChannel to a
   stabilizer state and read back the mixture it produces.  Note the
   depolarizing convention differs -- the engine's parameter q gives each Pauli
   q/4, this model's p spreads p over three Paulis -- so the constructor
   converts.  If that conversion were wrong, this test fails.
   ============================================================================ *)

VerificationTest[
    Module[{noise, mixture},
        noise = "Depolarizing"[qecP];
        mixture = QECCode["BitFlipCode"]["QuantumChannel", noise, {1}][PauliStabilizer[1]];
        Simplify[Sort[mixture[[All, 1]]] == Sort[qecNoise[noise]["Probabilities"]]]
    ],
    True,
    TestID -> "QEC-Noise-depolarizing-matches-engine"
]

VerificationTest[
    Module[{noise, mixture},
        noise = "BitFlip"[qecP];
        mixture = QECCode["BitFlipCode"]["QuantumChannel", noise, {1}][PauliStabilizer[1]];
        Simplify[Sort[mixture[[All, 1]]] == Sort[DeleteCases[qecNoise[noise]["Probabilities"], 0]]]
    ],
    True,
    TestID -> "QEC-Noise-bitflip-matches-engine"
]

VerificationTest[
    Module[{noise, mixture},
        noise = "PhaseFlip"[qecP];
        mixture = QECCode["BitFlipCode"]["QuantumChannel", noise, {1}][PauliStabilizer[1]];
        Simplify[Sort[mixture[[All, 1]]] == Sort[DeleteCases[qecNoise[noise]["Probabilities"], 0]]]
    ],
    True,
    TestID -> "QEC-Noise-phaseflip-matches-engine"
]

(* The bit-flip channel really does flip the sign of the Z stabilizer. *)
VerificationTest[
    Module[{mixture},
        mixture = QECCode["BitFlipCode"]["QuantumChannel", "BitFlip"[qecP], {1}][PauliStabilizer[2]];
        Sort[mixture[[All, 2]] /. ps_PauliStabilizer :> First[ps["Stabilizers"]]]
    ],
    Sort[{"ZI", "-ZI"}],
    TestID -> "QEC-Noise-bitflip-flips-the-sign"
]


(* ============================================================================
   Sampling
   ============================================================================ *)

VerificationTest[
    Module[{},
        SeedRandom[1];
        Length[QECCode["5QubitCode"]["RandomErrors", "Depolarizing"[1/2], 20]]
    ],
    20,
    TestID -> "QEC-Noise-sample-count"
]

VerificationTest[
    Module[{},
        SeedRandom[2];
        AllTrue[QECCode["Repetition"[6]]["RandomErrors", "Depolarizing"[1/2], 30], StringLength[#] === 6 &]
    ],
    True,
    TestID -> "QEC-Noise-sample-width"
]

(* A bit-flip channel can only produce X errors. *)
VerificationTest[
    Module[{},
        SeedRandom[3];
        AllTrue[QECCode["Repetition"[6]]["RandomErrors", "BitFlip"[1/2], 50], StringFreeQ[#, "Y" | "Z"] &]
    ],
    True,
    TestID -> "QEC-Noise-sample-respects-channel"
]

(* Sampled weights track the model's mean. *)
VerificationTest[
    Module[{sample},
        SeedRandom[4];
        sample = QECCode["Repetition"[20]]["RandomErrors", "Depolarizing"[1/10], 5000];
        Abs[Mean[N[qecPauliWeight /@ sample]] - 2] < 0.15
    ],
    True,
    TestID -> "QEC-Noise-sample-mean-weight"
]


(* ============================================================================
   The logical error rate, exactly

   The repetition code oracle: under independent bit flips the code fails
   exactly when more than half the qubits flip.  Term for term against the
   binomial tail, for three sizes, and again for the phase-flip dual.
   ============================================================================ *)

VerificationTest[
    Simplify[QECLogicalErrorRate[QECCode["Repetition"[3]], "BitFlip"[qecP]] == qecBinomialTail[3, qecP], 0 < qecP < 1/2],
    True,
    TestID -> "QEC-Rate-repetition-3-vs-binomial"
]

VerificationTest[
    Simplify[QECLogicalErrorRate[QECCode["Repetition"[5]], "BitFlip"[qecP]] == qecBinomialTail[5, qecP], 0 < qecP < 1/2],
    True,
    TestID -> "QEC-Rate-repetition-5-vs-binomial"
]

VerificationTest[
    Simplify[QECLogicalErrorRate[QECCode["Repetition"[7]], "BitFlip"[qecP]] == qecBinomialTail[7, qecP], 0 < qecP < 1/2],
    True,
    TestID -> "QEC-Rate-repetition-7-vs-binomial"
]

VerificationTest[
    Simplify[QECLogicalErrorRate[QECCode["PhaseRepetition"[5]], "PhaseFlip"[qecP]] == qecBinomialTail[5, qecP], 0 < qecP < 1/2],
    True,
    TestID -> "QEC-Rate-phase-repetition-dual"
]

(* A distance-3 code corrects one error, so it cannot fail below weight two:
   the rate must vanish to second order. *)
VerificationTest[
    Module[{rate = QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[qecP]]},
        {rate /. qecP -> 0, Exponent[Normal[Series[rate, {qecP, 0, 4}]], qecP, Min]}
    ],
    {0, 2},
    TestID -> "QEC-Rate-five-qubit-vanishes-to-second-order"
]

(* The [[5,1,3]] code is perfect: every weight-one error is corrected and every
   weight-two error fails, so the leading coefficient is exactly the number of
   weight-two errors times their probability, 9 Binomial[5,2] / 9 = 10. *)
VerificationTest[
    Coefficient[Normal[Series[QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[qecP]], {qecP, 0, 2}]], qecP, 2],
    10,
    TestID -> "QEC-Rate-five-qubit-leading-coefficient"
]

VerificationTest[
    Module[{rate = QECLogicalErrorRate[QECCode["SteaneCode"], "Depolarizing"[qecP]]},
        Exponent[Normal[Series[rate, {qecP, 0, 4}]], qecP, Min]
    ],
    2,
    TestID -> "QEC-Rate-steane-vanishes-to-second-order"
]

(* Rate zero at rate zero, and no code protects what it does not hold. *)
VerificationTest[
    QECLogicalErrorRate[QECCode["SteaneCode"], "Depolarizing"[0]],
    0,
    TestID -> "QEC-Rate-no-noise-no-error"
]

VerificationTest[
    FailureQ[Quiet[QECLogicalErrorRate[QECCode[QECCode["5QubitCode"]["CompletedGenerators"]], "Depolarizing"[qecP]]]],
    True,
    TestID -> "QEC-Rate-no-logical-qubits"
]


(* ============================================================================
   The logical error rate, by sampling

   The two routes are independent implementations of the same quantity -- one
   enumerates, one draws -- so they check each other.
   ============================================================================ *)

VerificationTest[
    Module[{code = QECCode["5QubitCode"], exact, sampled, n = 100000},
        exact = N[QECLogicalErrorRate[code, "Depolarizing"[1/20]]];
        SeedRandom[11];
        sampled = QECLogicalErrorRate[code, "Depolarizing"[1/20], n];
        Abs[sampled - exact] <= 4 Sqrt[exact (1 - exact)/n]
    ],
    True,
    TestID -> "QEC-Rate-sampled-agrees-with-exact-five"
]

VerificationTest[
    Module[{code = QECCode["SteaneCode"], exact, sampled, n = 100000},
        exact = N[QECLogicalErrorRate[code, "Depolarizing"[1/20]]];
        SeedRandom[12];
        sampled = QECLogicalErrorRate[code, "Depolarizing"[1/20], n];
        Abs[sampled - exact] <= 4 Sqrt[exact (1 - exact)/n]
    ],
    True,
    TestID -> "QEC-Rate-sampled-agrees-with-exact-steane"
]

VerificationTest[
    Module[{code = QECCode["Repetition"[5]], exact, sampled, n = 100000},
        exact = N[QECLogicalErrorRate[code, "BitFlip"[1/10]]];
        SeedRandom[13];
        sampled = QECLogicalErrorRate[code, "BitFlip"[1/10], n];
        Abs[sampled - exact] <= 4 Sqrt[exact (1 - exact)/n]
    ],
    True,
    TestID -> "QEC-Rate-sampled-agrees-with-exact-repetition"
]

(* The sampled route needs a number to draw from. *)
VerificationTest[
    FailureQ[Quiet[QECLogicalErrorRate[QECCode["5QubitCode"], "Depolarizing"[qecP], 100]]],
    True,
    TestID -> "QEC-Rate-sampling-needs-a-numeric-rate"
]


(* ============================================================================
   Maximum-likelihood decoding

   Minimum weight is the p -> 0 limit of maximum likelihood, so under symmetric
   noise the two agree and there is nothing to show.  Under biased noise -- Z
   ten times likelier than X, as on real hardware -- they part company, and the
   inference wins.  That is what the decoder is for.
   ============================================================================ *)

VerificationTest[
    Module[{decoder = QECCode["SteaneCode"]["Decoder", "Depolarizing"[1/100]]},
        {AssociationQ[decoder], Length[decoder], AllTrue[Values[decoder], StringQ]}
    ],
    {True, 64, True},
    TestID -> "QEC-Decoder-covers-every-syndrome"
]

(* Every stored correction really does produce the syndrome it is stored under. *)
VerificationTest[
    Module[{code = QECCode["SteaneCode"], decoder},
        decoder = code["Decoder", "Depolarizing"[1/100]];
        AllTrue[Normal[decoder], FromDigits[code["Syndrome", Last[#]], 2] === First[#] &]
    ],
    True,
    TestID -> "QEC-Decoder-corrections-match-their-syndromes"
]

VerificationTest[
    Module[{code = QECCode["5QubitCode"], decoder},
        decoder = code["Decoder", "Depolarizing"[1/100]];
        AllTrue[Normal[decoder], FromDigits[code["Syndrome", Last[#]], 2] === First[#] &]
    ],
    True,
    TestID -> "QEC-Decoder-corrections-match-their-syndromes-five"
]

(* Under biased noise maximum likelihood on the Steane code starts at 651/25 p^2,
   against 756/25 for the weight-one table and 273/10 for the complete table built
   here (see QEC-Decoder-complete-table-depends-on-tie-order-under-bias). *)
VerificationTest[
    Module[{code = QECCode["SteaneCode"], biased, ml},
        biased = qecNoise[<|"X" -> qecP/10, "Y" -> qecP/10, "Z" -> qecP|>];
        ml = QECLogicalErrorRate[code, biased];
        Coefficient[Normal[Series[ml, {qecP, 0, 2}]], qecP, 2]
    ],
    651/25,
    TestID -> "QEC-Decoder-biased-noise-steane"
]

(* The property on the code object and the free function are the same thing. *)
VerificationTest[
    Module[{code = QECCode["Repetition"[5]], noise = qecNoise["BitFlip"[qecP]]},
        Simplify[code["LogicalErrorRate", noise] - QECLogicalErrorRate[code, noise]]
    ],
    0,
    TestID -> "QEC-Rate-property-matches-function"
]

(* Adding qubits helps below threshold and hurts above it -- the fact the whole
   subject is about.  For repetition codes under bit flips the crossing is at
   p = 1/2 exactly. *)
VerificationTest[
    Module[{r3, r5},
        r3 = QECLogicalErrorRate[QECCode["Repetition"[3]], "BitFlip"[qecP], "Decoder" -> {"MaximumLikelihood", 1/1000}];
        r5 = QECLogicalErrorRate[QECCode["Repetition"[5]], "BitFlip"[qecP], "Decoder" -> {"MaximumLikelihood", 1/1000}];
        {N[(r5 - r3) /. qecP -> 1/10] < 0, N[(r5 - r3) /. qecP -> 9/10] > 0,
         Simplify[(r5 - r3) /. qecP -> 1/2]}
    ],
    {True, True, 0},
    TestID -> "QEC-Rate-repetition-threshold-is-one-half"
]


(* ============================================================================
   Choosing the decoder

   The sampled route exists for codes too large for the exact one, and for a while
   it did not deliver: it built a maximum-likelihood decoder, which weighs every
   coset and so needs all 4^n errors after all. These tests pin the fix. The
   second one is the regression guard: it runs on a code above both exact limits
   and must finish, which the old code could not do.  The [[24,22,2]] code is past
   the enumeration (4^24 errors) and past the transform (2^(2 + 44) labels).
   ============================================================================ *)

VerificationTest[
    FailureQ[Quiet[QECLogicalErrorRate[QECCode["DistanceTwo"[24]], "Depolarizing"[1/100]]]],
    True,
    TestID -> "QEC-Decoder-exact-refuses-above-the-limit"
]

(* The estimate must still come back, and quickly, on the minimum-weight decoder. *)
VerificationTest[
    Module[{r},
        SeedRandom[21];
        r = TimeConstrained[
            QECLogicalErrorRate[QECCode["DistanceTwo"[24]], "Depolarizing"[1/50], 20000, "Decoder" -> "MinimumWeight"],
            30, $Aborted];
        {NumericQ[r], 0 < r < 1}
    ],
    {True, True},
    {QECLogicalErrorRate::reachone},
    TestID -> "QEC-Decoder-sampled-works-above-the-limit"
]

(* And it says which decoder the number describes rather than switching quietly. *)
VerificationTest[
    FailureQ[QECLogicalErrorRate[QECCode["DistanceTwo"[24]], "Depolarizing"[1/50], 500]],
    True,
    {QECLogicalErrorRate::carried},
    TestID -> "QEC-Decoder-too-large-is-refused-not-replaced"
]

(* Asking for maximum likelihood on a code that cannot supply it is refused, not
   silently downgraded. *)
VerificationTest[
    FailureQ[Quiet[QECLogicalErrorRate[QECCode["DistanceTwo"[24]], "Depolarizing"[1/50], 500,
        "Decoder" -> "MaximumLikelihood"]]],
    True,
    TestID -> "QEC-Decoder-explicit-ML-refused-above-the-limit"
]

(* A distance-4 surface code (16 qubits) and a [[12,10,2]] code, both past the
   enumeration limit, get exact rates: zero at zero noise, and starting at p^2 for
   distance 4 and at p for distance 2. *)
VerificationTest[
    Function[c,
        With[{r = QECLogicalErrorRate[QECCode[c], "Depolarizing"[qecP], "Decoder" -> {"MaximumLikelihood", 1/1000}]},
            {r /. qecP -> 0, Exponent[r, qecP, Min]}
        ]
    ] /@ {"Surface"[4], "DistanceTwo"[12]},
    {{0, 2}, {0, 1}},
    TestID -> "QEC-Rate-exact-past-the-enumeration-limit"
]

(* Past the enumeration limit a sampled rate uses the maximum-likelihood decoder
   from the transform by default, with no fallback to minimum weight. *)
VerificationTest[
    With[{code = QECCode["Surface"[4]], noise = qecNoise["Depolarizing"[1/20]]},
        SeedRandom[17]; QECLogicalErrorRate[code, noise, 500] ===
            (SeedRandom[17]; QECLogicalErrorRate[code, noise, 500, "Decoder" -> "MaximumLikelihood"])
    ],
    True,
    {},
    TestID -> "QEC-Rate-sampled-default-is-ML-past-the-enumeration-limit"
]

(* On a code that can be enumerated, the option reproduces both decoders exactly.
   Under biased noise they differ, for two separate reasons.  The weight-one table
   answers 22 of the 64 syndromes and its leading coefficient is 756/25.  A complete
   table (reach 3, every syndrome answered) gives 273/10 with the enumeration's tie
   order, which keeps the first of several equally light errors in the order I, X,
   Y, Z, so the rarer X wins a tie against Z.  Maximum likelihood
   gives 651/25; a complete table that breaks ties toward Z, the likelier error,
   gives the same polynomial exactly (next test).  What likelihood adds here is
   choosing among equally light errors by probability. *)
VerificationTest[
    Module[{code = QECCode["SteaneCode"], biased, ml, mw, full, lead},
        biased = qecNoise[<|"X" -> qecP/10, "Y" -> qecP/10, "Z" -> qecP|>];
        ml = QECLogicalErrorRate[code, biased, "Decoder" -> "MaximumLikelihood"];
        mw = QECLogicalErrorRate[code, biased, "Decoder" -> "MinimumWeight"];
        full = QECLogicalErrorRate[code, biased, "Decoder" -> "MinimumWeight", "DecoderReach" -> 3];
        lead[e_] := Coefficient[Normal[Series[e, {qecP, 0, 2}]], qecP, 2];
        {lead[ml], lead[mw], lead[full], Length[QECDecoder[code]["Table"]], Length[QECDecoder[code, "DecoderReach" -> 3]["Table"]]}
    ],
    {651/25, 756/25, 273/10, 22, 64},
    TestID -> "QEC-Decoder-complete-table-depends-on-tie-order-under-bias"
]

VerificationTest[
    Module[{code = QECCode["SteaneCode"], biased, table, dec},
        biased = qecNoise[<|"X" -> qecP/10, "Y" -> qecP/10, "Z" -> qecP|>];
        table = Association @ KeyValueMap[#1 -> First[SortBy[#2, {StringCount[#, Except["I"]] &, -StringCount[#, "Z"] &}]] &,
            GroupBy[StringJoin /@ Tuples[{"I", "X", "Y", "Z"}, 7], code["Syndrome", #] &]];
        dec = QECDecoder[code, Function[s, table[s]]];
        Expand[QECLogicalErrorRate[code, biased, "Decoder" -> dec] - QECLogicalErrorRate[code, biased, "Decoder" -> {"MaximumLikelihood", 1/1000}]]
    ],
    0,
    TestID -> "QEC-Decoder-complete-table-with-Z-ties-matches-likelihood-under-bias"
]

(* On a perfect code the table is already optimal: every weight-one error has its
   own syndrome and there is nothing for the coset weighing to improve, so the two
   decoders give the same leading coefficient under symmetric noise. *)
VerificationTest[
    Module[{code = QECCode["5QubitCode"], noise, lead},
        noise = "Depolarizing"[qecP];
        lead[e_] := Coefficient[Normal[Series[e, {qecP, 0, 2}]], qecP, 2];
        {lead[QECLogicalErrorRate[code, noise, "Decoder" -> "MaximumLikelihood"]],
         lead[QECLogicalErrorRate[code, noise, "Decoder" -> "MinimumWeight"]]}
    ],
    {10, 10},
    TestID -> "QEC-Decoder-agree-on-a-perfect-code"
]

(* On Shor's code under symmetric noise the weight-one table starts at 31 p^2 against
   13 p^2 for maximum likelihood.  The gap is the table's coverage, not degeneracy:
   it answers 22 of the 256 syndromes and counts the rest as failures, and a table
   that answers every syndrome (reach 3) gives the maximum-likelihood polynomial
   exactly, at every order. *)
VerificationTest[
    Module[{code = QECCode["ShorCode"], noise, lead, full},
        noise = "Depolarizing"[qecP];
        lead[e_] := Coefficient[Normal[Series[e, {qecP, 0, 2}]], qecP, 2];
        full = QECLogicalErrorRate[code, noise, "Decoder" -> "MinimumWeight", "DecoderReach" -> 3];
        {lead[QECLogicalErrorRate[code, noise, "Decoder" -> {"MaximumLikelihood", 1/1000}]],
         lead[QECLogicalErrorRate[code, noise, "Decoder" -> "MinimumWeight"]],
         Length[QECDecoder[code]["Table"]],
         Expand[full - QECLogicalErrorRate[code, noise, "Decoder" -> {"MaximumLikelihood", 1/1000}]]}
    ],
    {13, 31, 22, 0},
    TestID -> "QEC-Decoder-shallow-table-coverage-separates-them-on-shor"
]

(* The same comparison on all three distance-three codes: coverage of the default
   table and of the reach-3 table, the p^2 coefficients of the default table, the
   complete table and maximum likelihood, and the complete table's whole polynomial
   against maximum likelihood.  Under symmetric noise a complete lookup table and
   maximum likelihood agree on each of these codes. *)
VerificationTest[
    Module[{noise = qecNoise["Depolarizing"[qecP]], row},
        row[code_] := With[
            {rates = QECLogicalErrorRate[code, noise, "Decoder" -> #] & /@ {QECDecoder[code], QECDecoder[code, "DecoderReach" -> 3], {"MaximumLikelihood", 1/1000}}},
            {Length[QECDecoder[code]["Table"]], Length[QECDecoder[code, "DecoderReach" -> 3]["Table"]],
             Coefficient[Normal[Series[#, {qecP, 0, 2}]], qecP, 2] & /@ rates, Expand[rates[[2]] - rates[[3]]]}
        ];
        row /@ {QECCode["5QubitCode"], QECCode["SteaneCode"], QECCode["ShorCode"]}
    ],
    {{16, 16, {10, 10, 10}, 0}, {22, 64, {21, 49/3, 49/3}, 0}, {22, 256, {31, 13, 13}, 0}},
    TestID -> "QEC-Decoder-complete-tables-match-likelihood-on-symmetric-noise"
]

(* Automatic on a small code is maximum likelihood, so nothing changed there. *)
VerificationTest[
    Module[{code = QECCode["5QubitCode"], noise = qecNoise["Depolarizing"[qecP]]},
        Simplify[
            QECLogicalErrorRate[code, noise] -
            QECLogicalErrorRate[code, noise, "Decoder" -> "MaximumLikelihood"]
        ]
    ],
    0,
    TestID -> "QEC-Decoder-automatic-is-ML-when-affordable"
]

(* A deeper table is a deliberate choice with a cost, so the reach is an option. *)
VerificationTest[
    Module[{code = QECCode["SteaneCode"], noise = qecNoise["Depolarizing"[1/50]], shallow, deep},
        SeedRandom[22];
        shallow = QECLogicalErrorRate[code, noise, 20000, "Decoder" -> "MinimumWeight", "DecoderReach" -> 1];
        SeedRandom[22];
        deep = QECLogicalErrorRate[code, noise, 20000, "Decoder" -> "MinimumWeight", "DecoderReach" -> 2];
        {NumericQ[shallow], NumericQ[deep], deep <= shallow}
    ],
    {True, True, True},
    TestID -> "QEC-Decoder-reach-is-an-option"
]


(* ============================================================================
   Named objects, the framework's way: the rate goes inside the name
   ============================================================================ *)

VerificationTest[
    {qecNoise["BitFlip"]["Probabilities"], qecNoise["Circuit"]["Rates"]["TwoQubit"], $QECNoiseNames},
    {{99/100, 1/100, 0, 0}, 1/100, {"Depolarizing", "BitFlip", "PhaseFlip", "BitPhaseFlip", "Circuit"}},
    TestID -> "QEC-Noise-bare-name-is-the-default-rate"
]

VerificationTest[
    qecNoise[{"Depolarizing", "MeasurementError" -> qecQ}]["Level"],
    "Phenomenological",
    TestID -> "QEC-Noise-bare-name-takes-options"
]

VerificationTest[
    qecNoise[{"Depolarizing", qecP}][[1]],
    "noisespec",
    {QECCode::noisespec},
    TestID -> "QEC-Noise-old-form-refused"
]

(* ============================================================================
   A rate written as an expression in the symbol

   "Depolarizing"[2 p], "Depolarizing"[p^2] and "Depolarizing"[1000 p] are the
   depolarizing channel at physical rate r(p), so every result must be the one at
   rate r, read through r(p).  A decoder for a symbolic rate has to be fixed at
   one small rate before the rate is left free.  The tests above all use a bare
   symbol, and for a bare symbol substituting the small number for the rate as
   written is the same as substituting it for the symbol, which is the same as
   setting the physical rate.  Written as 2 p, the rate occurs nowhere inside the
   class probabilities 1 - 2 p and 2 p/3, so the substitution did nothing and the
   decoder compared unevaluated expressions; and even a substitution into the
   symbol would put "Depolarizing"[1000 p] at physical rate 1.  The tests above
   could not tell these apart.  Each check below is a fact about the codes and
   channels, not about this package.  Each fails on the code before the decoder
   was fixed at a small physical rate, except the two marked as guarding a
   fallback, which held before and must keep holding.
   ============================================================================ *)

qecScaledRates = {2 qecP, qecP^2, 1000 qecP};
qecRateOf[code_, noise_, opts___] := QECLogicalErrorRate[QECCode[code], noise, opts];
qecLeading[expr_] := With[{s = Normal[Series[expr, {qecP, 0, 8}]]},
    With[{k = Exponent[s, qecP, Min]}, {k, Coefficient[s, qecP, k]}]];

(* The [[5,1,3]] code is perfect: at physical rate r its rate starts as 10 r^2
   (see QEC-Rate-five-qubit-leading-coefficient), whatever r is as a function of p. *)
Table[
    VerificationTest[
        qecLeading[qecRateOf["5QubitCode", "Depolarizing"[r]]],
        qecLeading[10 r^2],
        TestID -> "QEC-Rate-scaled-five-qubit-leading-term-" <> ToString[r, InputForm]
    ],
    {r, qecScaledRates}
]

(* Distance three: no failure below two errors, so the rate is of order r^2, and
   exactly the rate at r: the channel does not know how its rate was written. *)
Table[
    VerificationTest[
        With[{rate = qecRateOf[code, "Depolarizing"[r]]},
            {First[qecLeading[rate]], Simplify[rate - (qecRateOf[code, "Depolarizing"[qecQ]] /. qecQ -> r)]}],
        {2 First[qecLeading[r]], 0},
        TestID -> "QEC-Rate-scaled-" <> code <> "-" <> ToString[r, InputForm]
    ],
    {code, {"SteaneCode", "ShorCode"}}, {r, qecScaledRates}
]

(* Matching on the distance-3 surface code: order r^2 as well. *)
Table[
    VerificationTest[
        First[qecLeading[qecRateOf["Surface"[3], "Depolarizing"[r], "Decoder" -> {"Matching", "Approximate" -> True}]]],
        2 First[qecLeading[r]],
        TestID -> "QEC-Rate-scaled-surface-matching-" <> ToString[r, InputForm]
    ],
    {r, {2 qecP, 1000 qecP}}
]

(* The symbolic rate at a point is the rate of the numeric model at that point. *)
VerificationTest[
    {qecRateOf["SteaneCode", "Depolarizing"[2 qecP]] /. qecP -> 1/100,
        qecRateOf["Surface"[3], "Depolarizing"[1000 qecP], "Decoder" -> {"Matching", "Approximate" -> True}] /. qecP -> 1/100000},
    {qecRateOf["SteaneCode", "Depolarizing"[1/50]],
        qecRateOf["Surface"[3], "Depolarizing"[1/100], "Decoder" -> {"Matching", "Approximate" -> True}]},
    TestID -> "QEC-Rate-scaled-matches-numeric"
]

(* Majority vote fails at flip probability 1/2 whatever the length, so the
   repetition threshold sits where r(p) = 1/2: p = 1/4, 1/Sqrt[2], Pi/2.  The last
   lies above p = 1, inside the range where p/Pi is a probability. *)
Table[
    VerificationTest[
        r /. qecP -> QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[r]],
        1/2,
        TestID -> "QEC-Threshold-scaled-majority-vote-" <> ToString[r, InputForm]
    ],
    {r, {2 qecP, qecP^2, qecP/Pi}}
]

(* The pseudothreshold is the physical rate x at which the encoded rate L(x) equals
   x; r at the returned p must be that x. *)
Table[
    VerificationTest[
        With[{x = r /. qecP -> QECPseudothreshold[QECCode["SteaneCode"], "Depolarizing"[r]]},
            RootReduce[(qecRateOf["SteaneCode", "Depolarizing"[qecQ]] /. qecQ -> x) - x]],
        0,
        TestID -> "QEC-Pseudothreshold-scaled-" <> ToString[r, InputForm]
    ],
    {r, {2 qecP, 1000 qecP}}
]

(* A circuit at "Circuit"[2 p] runs every location at 2 p; its break-even point is
   where the encoded rate equals 2 p, which is half the p of "Circuit"[q]. *)
VerificationTest[
    With[{
        c2 = QECPseudothreshold[QECCode["BitFlipCode"], "Circuit"[2 qecP], All, "Rounds" -> 1],
        c1 = QECPseudothreshold[QECCode["BitFlipCode"], "Circuit"[qecQ], All, "Rounds" -> 1]},
        RootReduce[2 c2["Crossings"] - c1["Crossings"]]
    ],
    {0},
    TestID -> "QEC-Pseudothreshold-scaled-circuit"
]

(* A constant in the rate is part of the rate: bit flips and readout errors at p/E
   break even where p/E is the rate at which q breaks even.  The crossing carries E,
   which exact root reduction does not take, so it is compared to 40 digits. *)
VerificationTest[
    With[{
        e = QECPseudothreshold[QECCode["BitFlipCode"], {<|"X" -> qecP/E|>, "MeasurementError" -> qecP/E}, All, "Rounds" -> 1],
        b = QECPseudothreshold[QECCode["BitFlipCode"], {"BitFlip"[qecQ], "MeasurementError" -> qecQ}, All, "Rounds" -> 1]},
        {Length[b["Crossings"]], Max[Abs[N[e["Crossings"]/E, 40] - N[b["Crossings"], 40]]] < 10^-30}
    ],
    {1, True},
    TestID -> "QEC-Pseudothreshold-scaled-constant"
]

(* An indexed variable is one variable: majority vote still fails at flip
   probability 1/2, and a distance-3 code still fails at second order. *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[Subscript[qecR, 1]]],
        First[qecLeading[qecRateOf["SteaneCode", "Depolarizing"[2 qecR[1]]] /. qecR[1] -> qecP]]},
    {1/2, 2},
    TestID -> "QEC-Rate-scaled-indexed-variables"
]

(* A built-in name with no value, such as K, is a variable like any other: majority
   vote fails at flip probability 1/2, and the Steane pseudothreshold does not
   depend on the letter. *)
VerificationTest[
    {QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[K]],
        RootReduce[QECPseudothreshold[QECCode["SteaneCode"], "Depolarizing"[K]] -
            QECPseudothreshold[QECCode["SteaneCode"], "Depolarizing"[qecQ]]]},
    {1/2, 0},
    TestID -> "QEC-Rate-scaled-builtin-name"
]

(* Circuit noise whose locations run at different rates, written in two variables
   that differ by a factor of 1000: the same channel, so the same rate.  The
   decoder must be fixed where the two-qubit gates, the noisiest location, fail
   with the probe probability, for maximum likelihood and for matching alike. *)
qecLoudCNOT[p_] := <|"OneQubit" -> p, "TwoQubit" -> 1000 p, "Measurement" -> p, "Reset" -> p, "Idle" -> p|>;
Table[
    VerificationTest[
        Simplify[
            QECLogicalErrorRate[QECCode["Repetition"[3]], "Circuit"[qecLoudCNOT[qecP]], "Rounds" -> 2, "Decoder" -> decoder] -
                (QECLogicalErrorRate[QECCode["Repetition"[3]], "Circuit"[qecLoudCNOT[qecQ/1000]], "Rounds" -> 2, "Decoder" -> decoder] /.
                    qecQ -> 1000 qecP)
        ],
        0,
        TestID -> "QEC-Rate-scaled-circuit-mixed-rates-" <> decoder
    ],
    {decoder, {"MaximumLikelihood", "Matching"}}
]

(* A rate that is not monotone: 4 p (1 - p) flips with probability 1/2 at
   p = (2 - Sqrt[2])/4 first, and majority vote has its threshold there.  This
   guards a fallback: it held before the change. *)
VerificationTest[
    QECThreshold["Repetition"[{3, 5, 7}], "BitFlip"[4 qecP (1 - qecP)]],
    (2 - Sqrt[2])/4,
    SameTest -> (PossibleZeroQ[#1 - #2] &),
    TestID -> "QEC-Threshold-scaled-non-monotone"
]

(* A rate Solve cannot invert, Sin[p], is still the depolarizing channel at rate
   Sin[p]: the symbolic rate at a point is the numeric model's rate there.  This
   guards a fallback: it held before the change. *)
VerificationTest[
    PossibleZeroQ[(qecRateOf["SteaneCode", "Depolarizing"[Sin[qecP]]] /. qecP -> 1/100) -
        qecRateOf["SteaneCode", "Depolarizing"[Sin[1/100]]]],
    True,
    TestID -> "QEC-Rate-scaled-uninvertible-rate"
]

(* With readout noise the encoded rate is compared with the data qubit's error
   probability, here 2 p while readout fails at p, so at the returned p the
   encoded rate equals 2 p rather than p. *)
VerificationTest[
    With[{n = qecNoise[{<|"X" -> 2 qecP|>, "MeasurementError" -> qecP}]},
        With[{x = QECPseudothreshold[QECCode["BitFlipCode"], n, "Rounds" -> 2]},
            RootReduce[(QECLogicalErrorRate[QECCode["BitFlipCode"], n, "Rounds" -> 2] - 2 qecP) /. qecP -> x]]],
    0,
    TestID -> "QEC-Pseudothreshold-phenomenological-reference"
]

(* A location rate that does not depend on the variable plays no part in fixing the
   decoder: two-qubit gates at 10 p with one-qubit gates held at 1/1000 is the
   same circuit as two-qubit gates at q with q = 10 p.  The code before the scaled-
   rate fix passed this; it guards the decoder point against a fixed rate that
   happens to equal the probe rate. *)
VerificationTest[
    With[{rate = QECLogicalErrorRate[QECCode["Repetition"[3]],
            "Circuit"[<|"OneQubit" -> 1/1000, "TwoQubit" -> #|>], "Rounds" -> 2, "Decoder" -> "Matching"] &},
        Simplify[rate[10 qecP] - (rate[qecQ] /. qecQ -> 10 qecP)]],
    0,
    TestID -> "QEC-Rate-scaled-fixed-location-rate"
]

(* A decoder reference point given as a number is a physical rate, as the default
   is: "Circuit"[1000 p] read at 1/1000 is read where every location fails with
   probability 1/1000, and its rate vanishes as p does. *)
VerificationTest[
    QECLogicalErrorRate[QECCode["Repetition"[3]], "Circuit"[1000 qecP], "Rounds" -> 1,
        "Decoder" -> {"MaximumLikelihood", 1/1000}] /. qecP -> 0,
    0,
    TestID -> "QEC-Rate-scaled-numeric-reference-point"
]


(* A model made invalid by substitution is refused when it is next evaluated, before
   any detector model or rate is computed from it. *)
VerificationTest[
    {FailureQ[qecNoise[qecNoise["BitFlip"[qecP]] /. qecP -> 2]],
     FailureQ[qecNoise[qecNoise[{"BitFlip"[qecP], "MeasurementError" -> qecQ}] /. qecQ -> 3]],
     FailureQ[qecNoise[qecNoise["Circuit"[qecP]] /. qecP -> 2]]},
    {True, True, True},
    {QECCode::rates, QECCode::readout, QECCode::circuitprob},
    TestID -> "QEC-10-substitution-revalidated"
]

VerificationTest[
    FailureQ[QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[qecP] /. qecP -> 2]],
    True,
    {QECCode::rates},
    TestID -> "QEC-10-substituted-model-gives-no-rate"
]

(* The control: a valid substitution keeps the model. *)
VerificationTest[
    (qecNoise[{"BitFlip"[qecP], "MeasurementError" -> qecQ}] /. {qecP -> 1/10, qecQ -> 1/20})["Probabilities"],
    {9/10, 1/10, 0, 0},
    TestID -> "QEC-10-valid-substitution-kept"
]

(* A complex readout error is refused with its own message and no comparison error. *)
VerificationTest[
    FailureQ[qecNoise[{"BitFlip"[1/10], "MeasurementError" -> I}]],
    True,
    {QECCode::readout},
    TestID -> "QEC-10-complex-readout-refused"
]

(* Infinity and Indeterminate are not probabilities: each constructor refuses them, and
   so does a model they are substituted into. *)
VerificationTest[
    FailureQ[qecNoise["BitFlip"[#]]] & /@ {Infinity, Indeterminate},
    {True, True},
    {QECCode::rates, QECCode::rates},
    TestID -> "QEC-Noise-infinite-rate-refused"
]

VerificationTest[
    FailureQ /@ {
        qecNoise["Circuit"[<|"TwoQubit" -> Infinity|>]],
        qecNoise[{"BitFlip"[1/10], "MeasurementError" -> ComplexInfinity}],
        qecNoise[qecNoise["Circuit"[qecP]] /. qecP -> Indeterminate]},
    {True, True, True},
    {QECCode::circuitprob, QECCode::readout, QECCode::circuitprob},
    TestID -> "QEC-Noise-infinite-rate-refused-at-every-level"
]


(* ============================================================================
   One reading of a noise description
   ============================================================================ *)

(* A description means the same wherever it is given: in the rate, the decoder, the detector
   model, the circuit, the properties of a code and the pseudothreshold. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], flip = QuantumChannel["BitFlip"[1/10]]}, {
        SameQ @@ (QECLogicalErrorRate[c, #] & /@ {"BitFlip"[1/10], <|"X" -> 1/10|>, {9/10, 1/10, 0, 0}, flip}),
        SameQ @@ (QECDecoder[c, #]["Table"] & /@ {"BitFlip"[1/10], <|"X" -> 1/10|>, {9/10, 1/10, 0, 0}, flip}),
        SameQ @@ (c["Decoder", #] & /@ {"BitFlip"[1/10], <|"X" -> 1/10|>, flip}),
        SameQ @@ (c["LogicalErrorRate", #] & /@ {"BitFlip"[1/10], <|"X" -> 1/10|>, flip}),
        SameQ @@ (QECDetectorModel[c, {#, "MeasurementError" -> qecP}, 1]["LogicalErrorRate"] & /@ {"BitFlip"[1/10], <|"X" -> 1/10|>, flip}),
        SameQ @@ (QECCircuit[c, {#, "MeasurementError" -> 1/50}, 1]["Stim"] & /@ {"BitFlip"[1/10], <|"X" -> 1/10|>}),
        QECPseudothreshold[c, "BitFlip"[qecP]],
        QECThreshold["Repetition"[{3, 5}], "BitFlip"[qecP]]
    }],
    {True, True, True, True, True, True, 1/2, 1/2},
    TestID -> "QEC-Noise-one-reading-everywhere"
]

(* A description that is not a channel is refused with the same reason wherever it is given. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], bad = "BitFlip"[2]},
        FailureQ /@ {QECLogicalErrorRate[c, bad], QECDecoder[c, bad], c["Decoder", bad], c["LogicalErrorRate", bad], QECDetectorModel[c, bad, 1],
            QECCircuit[c, bad, 1], QECPseudothreshold[c, bad, All], QECThreshold["Repetition"[{3, 5}], bad, All]}],
    ConstantArray[True, 8],
    {QECCode::rates, QECCode::rates, QECCode::rates, General::stop},
    TestID -> "QEC-Noise-one-refusal-everywhere"
]

(* The weights of depolarizing noise, p over the number of Paulis other than the identity,
   against its action on a density matrix: rho -> (1 - q) rho + q Id/d with q = p d^2/(d^2 - 1). *)
VerificationTest[
    Table[
        With[{d = 2^n, w = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`depolarizingWeight"][qecP, n],
              rho = DiagonalMatrix[UnitVector[2^n, 1]], paulis = Rest[Fold[KroneckerProduct, {{1}}, #] & /@ Tuples[PauliMatrix /@ {0, 1, 2, 3}, n]]},
            Simplify[(1 - qecP) rho + w Total[# . rho . ConjugateTranspose[#] & /@ paulis] -
                (1 - qecP d^2 / (d^2 - 1)) rho - qecP d^2 / (d^2 - 1) IdentityMatrix[d] / d] === ConstantArray[0, {d, d}]],
        {n, 2}],
    {True, True},
    TestID -> "QEC-Noise-depolarizing-weights-against-the-channel"
]


(* One round of the bit-flip code with data error 1/10 and wrong check result q, by hand, for the
   table that undoes no fault and each single one, on any of the three qubits or the two checks:
   the run succeeds with no fault or with one.  The detectors are the two readings and the two
   changes after them; the class is that of the first qubit, for a flip of all three. *)
VerificationTest[
    With[{p = 1/10, dem = QECDetectorModel[QECCode["BitFlipCode"], {"BitFlip"[1/10], "MeasurementError" -> qecQ}, 1]},
        {single = Append[AssociationThread[dem["DetectorMatrix"], dem["ObservableMatrix"]], {0, 0, 0, 0} -> {0, 0}]},
        {Length[single], Expand[dem["LogicalErrorRate", single] -
            (1 - (1 - p)^3 (1 - qecQ)^2 - 3 p (1 - p)^2 (1 - qecQ)^2 - 2 qecQ (1 - qecQ) (1 - p)^3)]}],
    {6, 0},
    TestID -> "QEC-Noise-readout-error-by-hand"
]

(* No error on the data and wrong check results alone: the data are never touched. *)
VerificationTest[
    {QECLogicalErrorRate[QECCode["BitFlipCode"], {<||>, "MeasurementError" -> 1/10}, "Rounds" -> 1, "Decoder" -> "Matching"], QECLogicalErrorRate[QECCode["BitFlipCode"], <||>]},
    {0, 0},
    TestID -> "QEC-Noise-readout-error-alone"
]

(* Circuit noise holds its own rate for a wrong reading, and gives no probability for an error
   of the data by itself. *)
VerificationTest[
    First /@ {QECLogicalErrorRate[QECCode["BitFlipCode"], {"Circuit"[1/10], "MeasurementError" -> None}], QECCode["BitFlipCode"]["Decoder", "Circuit"[0]]},
    {"InvalidArguments", "datanoise"},
    {QECCode::circuitrates, QECCode::datanoise},
    TestID -> "QEC-Noise-what-circuit-noise-does-not-take"
]

(* A choice is compared as it is written: a pattern that a method would match is not one. *)
VerificationTest[
    First /@ {
        QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[9/10], "Decoder" -> ("Matching" | "MinimumWeight")],
        QECDecoder[QECCode["BitFlipCode"], "BitFlip"[9/10], "Method" -> _],
        QECCircuit[QECCode["SteaneCode"], "SteaneCorrection", "Order" -> _]},
    {"decoder", "method", "order"},
    {QECLogicalErrorRate::decoder, QECDecoder::method, QECCircuit::order},
    TestID -> "QEC-Noise-a-pattern-is-not-a-choice"
]

(* Weak depolarizing noise, written as a rate or as its channel. *)
VerificationTest[
    Abs[QECLogicalErrorRate[QECCode["BitFlipCode"], QECCode["BitFlipCode"]["QuantumChannel", "Depolarizing"[10.^-20]]] / (2 10^-20) - 1] < 10^-10,
    True,
    TestID -> "QEC-Noise-weak-depolarizing-channel"
]


(* The probabilities of a channel are numbers or expressions, not text. *)
VerificationTest[
    {qecNoise[{9/10, "1/10", 0, 0}][[1]], QECLogicalErrorRate[QECCode["BitFlipCode"], {9/10, "1/10", 0, 0}][[1]]},
    {"InvalidArguments", "InvalidArguments"},
    {QECCode::rates, QECCode::rates},
    TestID -> "QEC-Noise-text-is-not-a-probability"
]

(* The readout error may be given by a delayed rule, and beside a bare name. *)
VerificationTest[
    {qecNoise[{"BitFlip"[1/10], "MeasurementError" :> 1/5}]["MeasurementError"],
     qecNoise[{"BitFlip", "MeasurementError" -> 1/10}] === qecNoise[{"BitFlip"[1/100], "MeasurementError" -> 1/10}],
     QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[1/10], "MeasurementError" :> 1/5}, "Rounds" -> 1]
        === QECLogicalErrorRate[QECCode["BitFlipCode"], {"BitFlip"[1/10], "MeasurementError" -> 1/5}, "Rounds" -> 1]},
    {1/5, True, True},
    TestID -> "QEC-Noise-ways-to-give-the-readout-error"
]


(* An object that carries noise gives the description it was built with, and the description
   gives back the same noise: the data error, the readout error, the rates of the places. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], specs = {
            "Depolarizing"[qecP], {"BitFlip"[1/10], "MeasurementError" -> 1/5}, {"Depolarizing"[qecP], "MeasurementError" -> qecQ},
            "Circuit"[1/100], "Circuit"[<|"OneQubit" -> 1/100, "TwoQubit" -> 1/50, "Measurement" -> 1/30, "Reset" -> 0, "Idle" -> qecP|>]}},
        {qecNoise[QECDetectorModel[c, #, 2]["Noise"]] === qecNoise[#] & /@ Rest[specs],
         QECDetectorModel[c, #, 2]["Noise"] & /@ Rest[specs] === Rest[specs],
         QECDecoder[c, #]["Noise"] & /@ Take[specs, 1] === Take[specs, 1]}],
    {{True, True, True, True}, True, True},
    TestID -> "QEC-Noise-an-object-gives-back-its-description"
]

(* Noise at the places of a circuit gives no probability to an error of the data by itself. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], n = "Circuit"[1/100]},
        First /@ {c["ErrorProbability", n, "XII"], c["QuantumChannel", n]}],
    {"datanoise", "datanoise"},
    {QECCode::datanoise, QECCode::datanoise},
    TestID -> "QEC-Noise-no-data-error-from-circuit-noise"
]


(* Two rounds of a majority vote with perfect readings, reached by setting the readout error to
   zero in a two-round memory: the noise the memory gives back is still that of two rounds, and
   fails when one round of them does, 2 f (1 - f) with f = 3 p^2 - 2 p^3. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], f = 7/250}, {m = QECCircuit[c, {"BitFlip"[1/10], "MeasurementError" -> qecQ}, 2] /. qecQ -> 0},
        {m["LogicalErrorRate", "MaximumLikelihood"], QECLogicalErrorRate[c, m["Noise"], "Rounds" -> 2, "Decoder" -> "MaximumLikelihood"]} - 2 f (1 - f)],
    {0, 0},
    TestID -> "QEC-Noise-a-memory-keeps-its-rounds"
]

(* Rates that differ in the last digit are different rates: at p = 1 the gates are perfect and
   each reading is wrong with probability 2^-53. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], u = 1. - 1. qecP, v = 1. - (1. - 2.^-53) qecP},
        {n = QECCircuit[c, "Circuit"[<|"OneQubit" -> u, "TwoQubit" -> u, "Measurement" -> v, "Reset" -> u|>], 1]["Noise"]},
        Max[Abs[QECDetectorModel[c, n /. qecP -> 1, 1]["DetectorRates"] 2^53 - 1]] < 10^-10],
    True,
    TestID -> "QEC-Noise-nearly-equal-rates-stay-apart"
]

(* The identity probability 1 - 0.9 - 0.1 is zero but for a rounding below it. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"]},
        {c["ErrorProbability", QECDecoder[c, <|"X" -> qecP, "Z" -> qecQ|>]["Noise"] /. {qecP -> 0.9, qecQ -> 0.1}, "XXX"],
         c["ErrorProbability", <|"X" -> 0.9, "Z" -> 0.1|>, "XXX"]}],
    {0.729, 0.729},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-14 &),
    TestID -> "QEC-Noise-a-rounding-below-zero"
]

VerificationTest[
    QECCode["BitFlipCode"]["RandomError", "BitFlip"[1]],
    "XXX",
    TestID -> "QEC-Noise-one-random-error"
]


(* The phase of an error changes neither its qubits nor its probability: X and Y, p/3 each. *)
VerificationTest[
    QECCode[{"ZZ"}]["ErrorProbability", "Depolarizing"[qecP], "-iXY"],
    qecP^2/9,
    SameTest -> (Simplify[#1 - #2] === 0 &),
    TestID -> "QEC-Noise-the-phase-of-an-error-does-not-count"
]

(* Rates put in by substitution leave a circuit, a detector model or a decoder what it is,
   though 1 - 0.9 - 0.1 comes out a rounding below zero. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], n = {<|"X" -> qecP, "Z" -> qecQ|>, "MeasurementError" -> 1/4}, s = {qecP -> 0.9, qecQ -> 0.1}},
        {d = QECDetectorModel[c, n, 1]},
        {Head /@ ({d, QECCircuit[c, n, 1], QECDecoder[c, First[n]], QECDecoder[c, n, "Rounds" -> 1]} /. s),
         Max[Abs[(d /. s)["Probabilities"] - QECDetectorModel[c, n /. s, 1]["Probabilities"]]] < 10^-14}],
    {{QECDetectorModel, QECCircuit, QECDecoder, QECDecoder}, True},
    TestID -> "QEC-Noise-substitution-keeps-the-object"
]

(* A negative probability, or a total above one, that the digits given do show is refused. *)
VerificationTest[
    First /@ {QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[N[-10^-13, 40]]],
        QECLogicalErrorRate[QECCode["BitFlipCode"], N[{9/10, 1/10, 0, 10^-13}, 40]]},
    {"InvalidArguments", "InvalidArguments"},
    {QECCode::rates, QECCode::rates},
    TestID -> "QEC-Noise-impossible-rates-at-high-precision"
]

(* The probability of an error on one qubit is one number: the mean weight, the unencoded
   reference, and what the reference rate of a decoder is set from. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], b = <|"X" -> qecP, "Y" -> 2 qecP, "Z" -> 3 qecP|>},
        {c["MeanWeight", b], QECPseudothreshold[c, b, All]["Reference"], QECDecoder[QECCode["Surface"[3]], b, "Method" -> {"Matching", "Approximate" -> True}]["ReferenceRates"]}],
    {6 qecP, 6 qecP, {qecP -> 1/6000}},
    TestID -> "QEC-Noise-one-error-probability-of-a-qubit"
]


(* A fault that cannot happen helps no decoder: rates of X and Y put in as 0.9 and 0.1 leave
   the identity to a rounding of zero, and the failure probability of the table of single errors
   and readouts is the one worked out by hand, whether the numbers come before or after. *)
VerificationTest[
    With[{c = QECCode[{"XXYI", "ZIXX", "IZZZ"}], s = {qecP -> 0.9, qecQ -> 0.1}, n = {{qecP, qecQ, 1 - qecP - qecQ, 0}, "MeasurementError" -> 1/100}},
        {d = QECDetectorModel[c, n, 1] /. s, m = QECDetectorModel[c, n /. {qecP -> 9/10, qecQ -> 1/10}, 1]},
        (* the most probable flip that one possible fault gives *)
        {rows = Select[Transpose[{m["DetectorMatrix"], m["ObservableMatrix"], m["Probabilities"]}], Last[#] > 0 &]},
        {table = Append[GroupBy[rows, First -> Rest, With[{mass = GroupBy[#, First -> Last, Total]}, First[Sort[MaximalBy[Keys[mass], mass]]]] &],
            ConstantArray[0, m["Detectors"]] -> ConstantArray[0, m["Observables"]]]},
        {d["LogicalErrorRate", table], QECDetectorModel[c, n /. s, 1]["LogicalErrorRate", table], QECDecoder[c, n, "Rounds" -> 1] /. s // Head}],
    {263782253/2000000000, 263782253/2000000000, QECDecoder},
    SameTest -> (Max[Abs[Most[#1] - Most[#2]]] < 10^-12 && Last[#1] === Last[#2] &),
    TestID -> "QEC-Noise-no-decoding-by-impossible-faults"
]

(* A negative probability its digits do show is refused when it is put in later too, and
   the few digits of another probability do not excuse it. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"]},
        First /@ {QECDetectorModel[c, {"BitFlip"[qecP], "MeasurementError" -> 1/4}, 1] /. qecP -> N[-10^-13, 40],
            QECLogicalErrorRate[c, <|"X" -> N[1/10, 3], "Z" -> N[-1/10000, 40]|>]}],
    {"InvalidArguments", "InvalidArguments"},
    {QECCode::rates, QECCode::rates},
    TestID -> "QEC-Noise-each-rate-by-its-own-digits"
]

(* PAULI NOISE IS PROVED.  The right answers come from the superoperator Tr[P_i E(P_j)]/2: it is
   diagonal for Pauli noise only, and the rates are the characters of its diagonal. *)
With[{one = IdentityMatrix[2], x = PauliMatrix[1], y = PauliMatrix[2], z = PauliMatrix[3], s = PauliMatrix /@ Range[0, 3],
      at = {p -> 13/100, q -> 7/100, a -> 3/10, b -> 11/10, g -> 1/5, w -> 4/3, t -> 3/7, l -> 2/9}},
    {super = Function[ks, With[{k = N[ks /. at, 40]}, Table[Tr[s[[i]] . Total[# . s[[j]] . ConjugateTranspose[#] & /@ k]]/2, {i, 4}, {j, 4}]]],
     signs = {{1, 1, 1, 1}, {1, 1, -1, -1}, {1, -1, 1, -1}, {1, -1, -1, 1}}},
    VerificationTest[
        Function[ks, Max[Abs[N[qecNoise[QuantumChannel[ks]]["Probabilities"] /. at, 30] - signs . Diagonal[super[ks]]/4]] < 10^-13] /@ {
            (* a flip whose two operators are mixed by a unitary with a phase *)
            {Cos[a] Sqrt[1 - p] one + Exp[I b] Sin[a] Sqrt[p] y, -Exp[-I b] Sin[a] Sqrt[1 - p] one + Cos[a] Sqrt[p] y},
            (* a rotation of random sign, by an exact angle and by any angle *)
            {MatrixExp[-I Pi/5 x], MatrixExp[I Pi/5 x]}/Sqrt[2],
            {MatrixExp[-I a x/2]/Sqrt[2], MatrixExp[I a x/2]/Sqrt[2]},
            (* amplitude damping at infinite temperature *)
            {{{1, 0}, {0, Sqrt[1 - g]}}/Sqrt[2], {{0, Sqrt[g]}, {0, 0}}/Sqrt[2], {{Sqrt[1 - g], 0}, {0, 1}}/Sqrt[2], {{0, 0}, {Sqrt[g], 0}}/Sqrt[2]},
            (* dephasing with a damped wave, and with a power of the time that is a symbol *)
            {Sqrt[(1 + Exp[-g t] Cos[w t])/2] one, Sqrt[(1 - Exp[-g t] Cos[w t])/2] z},
            {Sqrt[(1 + Exp[-(g t)^b])/2] one, Sqrt[(1 - Exp[-(g t)^b])/2] z},
            (* a root inside the rate: phase damping as a flip, two rates in quadrature *)
            {Sqrt[(1 + Sqrt[1 - l])/2] one, Sqrt[(1 - Sqrt[1 - l])/2] z},
            {Sqrt[(1 + Exp[-Sqrt[g^2 + w^2] t])/2] one, Sqrt[(1 - Exp[-Sqrt[g^2 + w^2] t])/2] z},
            (* a pulse that ends *)
            {Sqrt[1 - p UnitStep[t - 1/4] UnitStep[2 - t]] one, Sqrt[p UnitStep[t - 1/4] UnitStep[2 - t]] x},
            (* decimal operators mixed by a rotation, and a rotation by a decimal angle *)
            N[RotationMatrix[2/5]] . {Sqrt[1 - 0.3 q] one, Sqrt[0.3 q] x},
            {MatrixExp[-0.15 I t x], MatrixExp[0.15 I t x]}/Sqrt[2],
            (* decimals inside complex numbers: a phase of random sign, one operator with a phase *)
            {MatrixExp[-0.35 I t z], MatrixExp[0.35 I t z]}/Sqrt[2],
            {Exp[0.3 I] Sqrt[1 - p] one, Sqrt[p] x},
            (* what is left of a sum of decimals next to a rate that decays, and next to three rates *)
            N[RotationMatrix[2/5]] . {Sqrt[(1 + Exp[-g t])/2] one, Sqrt[(1 - Exp[-g t])/2] x},
            MatrixExp[I {{0.3, 0.7, 0.2 I}, {0.7, -1.1, 0.4}, {-0.2 I, 0.4, 0.9}}] . {Sqrt[1 - p - 0.2 q] one, Sqrt[p] x, Sqrt[0.2 q] z},
            (* an exponent with a rounding of its own *)
            {MatrixExp[-I Sqrt[0.3 t] x], MatrixExp[I Sqrt[0.3 t] x]}/Sqrt[2],
            (* angles that are real only for some values of the symbols *)
            {MatrixExp[-I (g t)^b x], MatrixExp[I (g t)^b x]}/Sqrt[2],
            RotationMatrix[Log[l]] . {Sqrt[1 - p] one, Sqrt[p] x},
            (* the dephasing of a thermal bath *)
            {Sqrt[(1 + (Sinh[g t]/(g t))^(-7/50))/2] one, Sqrt[(1 - (Sinh[g t]/(g t))^(-7/50))/2] z},
            (* numbers only: a flip and a depolarization between decimal gates *)
            N[HadamardMatrix[2]] . # . N[HadamardMatrix[2]] & /@ {Sqrt[0.9] one, Sqrt[0.1] x},
            MatrixExp[-0.2 I y] . # . MatrixExp[0.2 I y] & /@ {Sqrt[0.9] one, Sqrt[0.1/3] x, Sqrt[0.1/3] y, Sqrt[0.1/3] z}},
        ConstantArray[True, 21],
        TestID -> "QEC-Noise-Pauli-noise-is-proved"
    ];
    (* Noise in a rotating frame, and between decimal gates, has the rates it has without them, also as the
       noise of a pseudothreshold. *)
    With[{around = Function[{v, ks}, v . # . ConjugateTranspose[v] & /@ ks], rates = Function[ks, qecNoise[QuantumChannel[ks]]["Probabilities"]],
          noise = Function[{px, py, pz}, {Sqrt[1 - px - py - pz] one, Sqrt[px] x, Sqrt[py] y, Sqrt[pz] z}]},
        VerificationTest[
            {rates[around[MatrixExp[-I w t z/2], noise[p, p, q]]], rates[around[MatrixExp[-I w t x/2], noise[p/3, p/3, p/3]]],
             QECPseudothreshold[QECCode["SteaneCode"], QuantumChannel[around[MatrixExp[-I w t z/2], noise[p/3, p/3, p/3]]]] ===
                 QECPseudothreshold[QECCode["SteaneCode"], "Depolarizing"[p]]},
            {{1 - 2 p - q, p, p, q}, {1 - p, p/3, p/3, p/3}, True},
            TestID -> "QEC-Noise-rotating-frame"
        ];
        VerificationTest[
            With[{gates = {MatrixExp[-1.3 I x], MatrixExp[-0.7 I y] . MatrixExp[-1.3 I x] . MatrixExp[-0.4 I z]}},
                Max[Abs[(rates[around[#, noise[p/3, p/3, p/3]]] /. p -> 0.12) - {0.88, 0.04, 0.04, 0.04}]] < 10^-14 & /@ gates],
            {True, True},
            TestID -> "QEC-Noise-between-decimal-gates"
        ];
        (* The operators from the eigenvectors of the Choi matrix of a master equation with weak rates;
           the probabilities are the characters of the decays Exp[-2 (g_i + g_j)]. *)
        VerificationTest[
            With[{g = {2, 1, 5}/1000},
                {generator = Total[MapThread[#1 (KroneckerProduct[#2, Conjugate[#2]] - IdentityMatrix[4]) &, {N[g], {x, y, z}}]]},
                {choi = Flatten[Transpose[ArrayReshape[MatrixExp[generator], {2, 2, 2, 2}], {1, 3, 2, 4}], {{1, 2}, {3, 4}}]},
                Max[Abs[rates[MapThread[Sqrt[Max[#1, 0]] ArrayReshape[#2, {2, 2}] &, Eigensystem[choi]]] -
                    N[signs . Prepend[Exp[-2 (Total[g] - g)], 1]/4]]] < 10^-13],
            True,
            TestID -> "QEC-Noise-operators-of-a-Choi-matrix"
        ]
    ];
    VerificationTest[
        FailureQ[qecNoise[QuantumChannel[#]]] & /@ {
            (* a rotation that starts at t = 2, after every value between 0 and 1 *)
            {Sqrt[9/10] one, Sqrt[1/10] MatrixExp[-I Pi/8 UnitStep[t - 2] x] . z},
            (* a coherence of 3*10^-16 *)
            {Sqrt[(1 + 10^-14 p)/2] MatrixExp[-I a x/2], Sqrt[(1 - 10^-14 p)/2] MatrixExp[I a x/2]},
            {{{1, 0}, {0, Sqrt[1 - g]}}, {{0, Sqrt[g]}, {0, 0}}},
            (* Pauli noise up to t = 10 only, where ArcSin leaves the real numbers *)
            With[{h = ArcSin[t/10]/20}, {one/10 + h x, h one - x/10, Sqrt[49/50 - 2 Abs[h]^2] one}],
            (* a decimal rotation of random sign, one sign more likely by 10^-4 *)
            {Sqrt[0.50005] MatrixExp[-0.15 I t x], Sqrt[0.49995] MatrixExp[0.15 I t x]},
            (* a coherence that is tiny near t = 0 and grows: 0.1 at t = 10^16, 0.34 at t = 99 *)
            {Sqrt[1 - (1.*^-17 t)^2] one + 1.*^-17 I t x},
            {Sqrt[1 - Exp[2 (t - 100.)]] one + I Exp[t - 100.] x},
            (* a phase during a pulse of width 10^-6 *)
            {{{1, 0.}, {0., Exp[0.7 I Exp[-1.*^12 (t - 0.5)^2]]}}},
            (* no coherence for positive t, but 0.012 at t = -1/2 *)
            With[{h = t^(1/4)/10}, {one/10 + h x, h one - x/10, Sqrt[49/50 - 2 Abs[h]^2] one}],
            (* numbers only, a coherence of 10^-13 *)
            {Sqrt[0.9] MatrixExp[-1.*^-13 I x], Sqrt[0.1] x}},
        ConstantArray[True, 10],
        {QECCode::notpauli, QECCode::notpauli, QECCode::notpauli, General::stop},
        TestID -> "QEC-Noise-a-coherence-is-refused"
    ]
]

(* A decimal stands for the simplest fraction that is stored as the same number: no fraction with
   a smaller denominator is. *)
VerificationTest[
    With[{read = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`exactRates"], some = N[{1/3, 1/15, 17/123, 355/1131, 57088241/203980955}]},
        {read[some], N[read[some]] === some, NoneTrue[Range[1130], N[Round[355 # / 1131] / #] === N[355/1131] &],
         (* next to 1, where a denominator that is smaller by one is stored as the same number *)
         read[0.9999999999864968]}],
    {{1/3, 1/15, 17/123, 355/1131, 57088241/203980955}, True, True, 74056223394/74056223395},
    TestID -> "QEC-Noise-a-decimal-is-the-simplest-fraction"
]
