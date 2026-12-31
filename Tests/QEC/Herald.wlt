(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Herald.wlt

   Post-selection in the rate machinery.

   A herald ("MH") is a verification outcome that discards the shot rather than
   contributing a syndrome bit.  Once a circuit has one, a logical error rate is
   CONDITIONAL on acceptance, and a conditional rate reported as a bare number is
   meaningless -- so the two routes return an association carrying their own
   acceptance instead, and return a plain number only when there is nothing to
   condition on.

   The synthetic detector model below is deliberately hand-built: it isolates the
   conditioning algebra from the gadget that will produce heralds for real (the cat
   state measurement of sec. 12.1, phase B).  The row filter's herald clause in
   codeDetectorModel gets its first end-to-end exercise there.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

qecScope = "Wolfram`QuantumFramework`QEC`PackageScope`";

qecExact  = Symbol[qecScope <> "demExactFailure"];
(* drawn runs, corrected by a table *)
qecSamp = Symbol[qecScope <> "demSampledWith"];
(* the table that never flips the observable, which is right for both patterns of the toy *)
toyTable = <|0 -> 0, 1 -> 0|>;
qecKeys   = Symbol[qecScope <> "demRowKeys"];
(* what one set of faults does *)
qecEffect[a_, instr_, nq_, m_, rounds_, faults_, blocks_ : Automatic] := First @
    Symbol[qecScope <> "faultEffectsBatch"][a, instr, nq, m, rounds, {faults}, Replace[blocks, Automatic :> ConstantArray[1, m]]];
qecCodeData = Symbol[qecScope <> "codeData"];
qecCircInstr = Symbol[qecScope <> "codeCircuitInstructions"];

(* One detector, one observable, one herald, three independent mechanisms:
     A  fires the detector and nothing else   -- detectable and correctable
     B  flips the observable and nothing else -- an undetectable logical fault
     C  trips the herald and nothing else     -- a rejected preparation           *)
toy = <|
    "DetectorMatrix"   -> {{1}, {0}, {0}},
    "ObservableMatrix" -> {{0}, {1}, {0}},
    "HeraldMatrix"     -> {{0}, {0}, {1}},
    "Probabilities"    -> {pd, pl, ph},
    "Locations"        -> {{"A", 1}, {"B", 2}, {"C", 3}},
    "Detectors" -> 1, "Observables" -> 1, "Heralds" -> 1,
    "Rounds" -> 1, "Checks" -> 1
|>;

toyN = <|toy, "Probabilities" -> {0.05, 0.02, 0.30}|>;


(* ============================================================================
   Nothing changes when there are no heralds
   ============================================================================ *)

(* THE REGRESSION.  Both routes still return a bare number, and the numbers are the
   ones they always were, so the rest of the suite is untouched by this file. *)
VerificationTest[
    Expand[Refine[QECLogicalErrorRate[QECCode["BitFlipCode"], "BitFlip"[p]], 0 < p < 1/2]],
    3 p^2 - 2 p^3,
    TestID -> "QEC-Herald-code-capacity-unchanged"
]

VerificationTest[
    Normal @ Series[
        QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[p], "Rounds" -> 1],
        {p, 0, 1}],
    32 p / 15,
    TestID -> "QEC-Herald-circuit-level-unchanged"
]

VerificationTest[
    Head[QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[0.01],
        20000, "Rounds" -> 1]],
    Real,
    TestID -> "QEC-Herald-no-heralds-gives-a-bare-number"
]

VerificationTest[
    With[{dem = QECDetectorModel[QECCode["BitFlipCode"], "Circuit"[p], 1]},
        {dem["Heralds"], dem["PostSelectedQ"], dem["HeraldRates"]}
    ],
    {0, False, {}},
    TestID -> "QEC-Herald-extraction-circuit-has-none"
]

(* The third component of a fault's effect is empty for a circuit with no heralds. *)
VerificationTest[
    With[{a = qecCodeData[QECCode["BitFlipCode"]]},
        With[{eff = qecEffect[a, qecCircInstr[a, 1], 5, 2, 1, {{0, 1, {1, 0}}}]},
            {Length[eff], Last[eff]}
        ]
    ],
    {3, {}},
    TestID -> "QEC-Herald-faultEffect-has-three-components"
]


(* ============================================================================
   The conditioning algebra
   ============================================================================ *)

(* The herald column reaches the packed keys as a third list. *)
VerificationTest[
    qecKeys[toy],
    {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
    TestID -> "QEC-Herald-keys-carry-three-columns"
]

(* THE ALGEBRA, exactly and symbolically.  Mechanism C rejects with probability ph, so
   acceptance is 1 - ph.  The joint failure is the logical fault AND acceptance.  And
   the conditional rate is just pl: post-selection here is independent of the logical
   fault, so conditioning divides it back out.  At ph = 1 every run is rejected and there is no
   rate. *)
VerificationTest[
    With[{ex = qecExact[toy, toyTable]},
        {Simplify[{ex["Rate"], ex["Acceptance"], ex["Failure"]} == {pl, 1 - ph, pl (1 - ph)}, ph != 1], ex["Rate"] /. ph -> 1}
    ],
    {True, Indeterminate},
    TestID -> "QEC-Herald-exact-conditioning-is-correct"
]

(* And it comes back as an association, not a number: a conditional rate must carry
   its acceptance or it cannot be read. *)
VerificationTest[
    Sort[Keys[qecExact[toy, toyTable]]],
    {"Acceptance", "Failure", "Rate"},
    TestID -> "QEC-Herald-exact-returns-rate-with-acceptance"
]

VerificationTest[
    Sort[Keys[qecSamp[toyN, 2000, toyTable]]],
    {"Acceptance", "Accepted", "Failure", "Rate", "Shots"},
    TestID -> "QEC-Herald-sampled-returns-rate-with-acceptance"
]

(* The two routes agree.  Fixed seed so the tolerance is a statement about the
   estimator and not about luck. *)
VerificationTest[
    Block[{}, SeedRandom[20260909];
        With[{s = qecSamp[toyN, 200000, toyTable], e = qecExact[toyN, toyTable]},
            {Abs[s["Rate"] - e["Rate"]] < 0.003,
             Abs[s["Acceptance"] - e["Acceptance"]] < 0.01}
        ]
    ],
    {True, True},
    TestID -> "QEC-Herald-sampled-agrees-with-exact"
]

(* Acceptance is the probability the heralds all read zero, and nothing else. *)
VerificationTest[
    Simplify[qecExact[<|toy, "Probabilities" -> {pd, pl, 0}|>, toyTable]["Acceptance"]],
    1,
    TestID -> "QEC-Herald-no-rejection-means-full-acceptance"
]

(* A herald that fires with certainty rejects everything, and the exact route says so
   rather than dividing by zero. *)
VerificationTest[
    qecExact[<|toy, "Probabilities" -> {0, 0, 1}|>, toyTable],
    <|"Rate" -> Indeterminate, "Acceptance" -> 0, "Failure" -> 0|>,
    {QECLogicalErrorRate::noacceptance},
    TestID -> "QEC-Herald-certain-rejection-gives-zero-acceptance"
]

(* The sampler refuses honestly when every shot was thrown away, instead of returning
   a rate computed from nothing. *)
VerificationTest[
    qecSamp[<|toy, "Probabilities" -> {0., 0., 1.}|>, 1000, toyTable],
    <|"Rate" -> Indeterminate, "Acceptance" -> 0., "Failure" -> 0., "Accepted" -> 0, "Shots" -> 1000|>,
    {QECLogicalErrorRate::allrejected},
    TestID -> "QEC-Herald-all-rejected-is-reported"
]

(* Heralds join the exact route's state space, since conditioning needs the joint
   distribution -- so a post-selected model hits the limit sooner, and the message
   counts them. *)
VerificationTest[
    FailureQ[Block[{$QECLimits = <|"Results" -> 4|>},
        qecExact[toy, toyTable]
    ]],
    True,
    {QECLogicalErrorRate::detbig},
    TestID -> "QEC-Herald-heralds-count-toward-the-exact-limit"
]

(* The decoder reads detectors only.  Here the herald is tripped by a fault of its own, which
   says nothing about the observable, so the best table is the same with and without it. *)
VerificationTest[
    With[{table = First[Symbol[qecScope <> "demMaximumLikelihoodTable"][#]] &},
        {table[toy], table[<|toy, "HeraldMatrix" -> {{}, {}, {}}, "Heralds" -> 0|>]}
    ],
    {{0, 0}, {0, 0}},
    TestID -> "QEC-Herald-decoder-does-not-see-heralds"
]

(* A sampled request past the limit makes no table of all records; where the calculation
   run by run is too large as well, it is refused. *)
VerificationTest[
    Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];
    With[{ml = Symbol[qecScope <> "demMaximumLikelihoodData"]},
        With[{before = Length[DownValues[Evaluate[ml]]]},
            {FailureQ[Block[{$QECLimits = <|"Results" -> 4|>},
                QECLogicalErrorRate[QECCode["BitFlipCode"], "Circuit"[1/1000], 10, "Rounds" -> 1, "Decoder" -> "MaximumLikelihood"]]],
             Length[DownValues[Evaluate[ml]]] - before}]],
    {True, 0},
    {QECLogicalErrorRate::carried},
    TestID -> "QEC-14-sampled-likelihood-refused-before-table"
]


(* The joint law of detectors and observables sums over what the verification checks read:
   one fault that fires the detector and the check, one that flips the observable alone. *)
VerificationTest[
    Expand[Symbol["Wolfram`QuantumFramework`QEC`PackageScope`demJointLaw"][<|
        "DetectorMatrix" -> {{1}, {0}}, "ObservableMatrix" -> {{0}, {1}}, "HeraldMatrix" -> {{1}, {0}},
        "Detectors" -> 1, "Observables" -> 1, "Heralds" -> 1,
        "Locations" -> {1, 2}, "Probabilities" -> {\[FormalP], \[FormalQ]}|>, {}]],
    Expand[{(1 - \[FormalP]) (1 - \[FormalQ]), (1 - \[FormalP]) \[FormalQ], \[FormalP] (1 - \[FormalQ]), \[FormalP] \[FormalQ]}],
    TestID -> "QEC-Herald-joint-law-sums-over-the-checks"
]

(* A fault that no detector sees but that a verification check rejects does no harm to the runs
   that are kept: only the fault that neither of them sees is undetectable. *)
VerificationTest[
    QECDetectorModel[<|
        "DetectorMatrix" -> {{0}, {0}, {1}}, "ObservableMatrix" -> {{1}, {1}, {1}}, "HeraldMatrix" -> {{1}, {0}, {0}},
        "Detectors" -> 1, "Observables" -> 1, "Heralds" -> 1,
        "Locations" -> {1, 2, 3}, "Probabilities" -> {1/10, 1/10, 1/10}|>]["UndetectableFaults"],
    {2},
    TestID -> "QEC-Herald-a-rejected-fault-is-not-undetectable"
]
