(* ::Package:: *)

(* ============================================================================
   Tests/QEC/Pseudothreshold.wlt

   The pseudothreshold (Got26 sec. 14.7.6) as an exact root, and as an object
   that will not be read as a bare threshold.

   The load-bearing checks: the repetition code under bit flips crosses at
   exactly 1/2 (its rate is the binomial tail 3p^2 - 2p^3); below a crossing the
   encoded rate is lower and above it higher; and a code that does not help at
   low noise -- a phase flip on the bit-flip repetition code, or the bare-ancilla
   circuit whose rate starts at 32p/15 -- reports that, instead of handing back
   the crossing where encoding starts to help as if it were where it stops.
   ============================================================================ *)

Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

Needs["Wolfram`QuantumFramework`QEC`"];

Wolfram`QuantumFramework`QEC`PackageScope`QECClearCache[];

steane = QECCode["SteaneCode"];
rep3 = QECCode["Repetition"[3]];

steanePs = steane["Pseudothreshold", "Depolarizing"[qecP], All];


VerificationTest[
    rep3["Pseudothreshold", "BitFlip"[qecP]],
    1/2,
    TestID -> "QEC-Pseudothreshold-repetition-code-crosses-at-one-half"
]

VerificationTest[
    {Head[steanePs["Value"]], 0.08 < N[steanePs["Value"]] < 0.082},
    {Root, True},
    TestID -> "QEC-Pseudothreshold-Steane-is-an-exact-root"
]

VerificationTest[
    With[{v = N[steanePs["Value"]], rate = steanePs["LogicalErrorRate"]},
        {(rate /. qecP -> v / 2) < v / 2, (rate /. qecP -> 2 v) > 2 v, Abs[(rate /. qecP -> v) - v] < 10^-12}
    ],
    {True, True, True},
    TestID -> "QEC-Pseudothreshold-encoding-helps-below-and-hurts-above"
]

VerificationTest[
    Simplify[steanePs["LogicalErrorRate"] - QECLogicalErrorRate[steane, "Depolarizing"[qecP]]],
    0,
    TestID -> "QEC-Pseudothreshold-carries-the-rate-it-came-from"
]

VerificationTest[
    rep3["Pseudothreshold", "PhaseFlip"[qecP]],
    Missing["EncodingDoesNotHelp"],
    TestID -> "QEC-Pseudothreshold-no-value-when-encoding-does-not-help"
]

(* The bare-ancilla circuit: the rate starts at 32p/15, so encoding hurts at low
   noise.  The polynomial does cross p, further up -- that is reported as a
   crossing, not as the pseudothreshold. *)
VerificationTest[
    With[{ps = QECCode["BitFlipCode"]["Pseudothreshold", "Circuit"[qecP], All, "Rounds" -> 1]},
        {ps["Value"], ps["LowNoiseRatio"], Length[ps["Crossings"]], ps["Rounds"], ps["Extraction"]}
    ],
    {Missing["EncodingDoesNotHelp"], 32/15, 1, 1, "BareAncilla"},
    TestID -> "QEC-Pseudothreshold-the-hook-error-has-no-pseudothreshold"
]

VerificationTest[
    {Length[steanePs["Caveats"]] >= 2, StringContainsQ[First[steanePs["Caveats"]], "not a threshold"]},
    {True, True},
    TestID -> "QEC-Pseudothreshold-says-it-is-not-a-threshold"
]

VerificationTest[
    {steanePs["Level"], steanePs["Rounds"], steanePs["Parameter"], Head[steanePs["Code"]], Head[steanePs["Noise"]]},
    {"CodeCapacity", None, qecP, QECCode, "Depolarizing"},
    TestID -> "QEC-Pseudothreshold-carries-its-context"
]

VerificationTest[
    rep3["Pseudothreshold", QuantumChannel["BitFlip"[qecQ]]],
    1/2,
    TestID -> "QEC-Pseudothreshold-accepts-a-QuantumChannel"
]

VerificationTest[
    FailureQ[steane["Pseudothreshold", "Depolarizing"[1/10]]],
    True,
    {QECCode::pseudoparams},
    TestID -> "QEC-Pseudothreshold-needs-a-symbolic-rate"
]


(* ============================================================================
   QEC-06.  The reference is the unencoded error probability, on the physical domain
   ============================================================================ *)

(* Biased Pauli noise on the Steane code with the likelihood decoder.  The total
   unencoded error is 6p/5, not p, and the channel is physical only for p <= 5/6.
   Comparing with p put the crossing at 0.0495 and added a root at 0.948 where the
   identity probability is negative; comparing with 6p/5 on the physical domain gives
   0.0640, where encoding stops helping, and 0.4654, where it starts again. *)
qecBias = <|"X" -> qecP/10, "Y" -> qecP/10, "Z" -> qecP|>;
qecBiasPs = steane["Pseudothreshold", qecBias, All, "Decoder" -> "MaximumLikelihood"];

VerificationTest[
    {qecBiasPs["Reference"], qecBiasPs["ReferenceKind"], qecBiasPs["CrossingDirections"]},
    {6 qecP / 5, "UnencodedErrorProbability", {"LossOfAdvantage", "GainOfAdvantage"}},
    TestID -> "QEC-Pseudothreshold-biased-noise-uses-total-error-probability"
]

VerificationTest[
    With[{rate = qecBiasPs["LogicalErrorRate"]},
        {N[qecBiasPs["Value"], 10], N[qecBiasPs["PhysicalErrorRate"], 10],
         RootReduce[(rate - 6 qecP / 5) /. qecP -> qecBiasPs["Value"]],
         RootReduce[(rate - 6 qecP / 5) /. qecP -> Last[qecBiasPs["Crossings"]]]}
    ],
    {0.06402437056, 0.07682924467, 0, 0},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-9 &),
    TestID -> "QEC-Pseudothreshold-biased-roots-checked-by-substitution"
]

(* the root of rate == p at 0.948 lies where p_I = 1 - 6p/5 < 0, and is excluded *)
VerificationTest[
    {AllTrue[qecBiasPs["Crossings"], 0 < # <= 5/6 &], Length[qecBiasPs["Crossings"]],
     AnyTrue[N[qecBiasPs["Crossings"]], Abs[# - 0.0494873032] < 10^-6 &]},
    {True, 2, False},
    TestID -> "QEC-Pseudothreshold-unphysical-root-excluded"
]

(* encoding helps below the value and hurts just above it, against 6p/5 *)
VerificationTest[
    With[{v = N[qecBiasPs["Value"], 30], rate = qecBiasPs["LogicalErrorRate"]},
        {(rate - 6 qecP / 5 /. qecP -> v / 2) < 0, (rate - 6 qecP / 5 /. qecP -> 101 v / 100) > 0,
         (rate - 6 qecP / 5 /. qecP -> 2 v) > 0, qecBiasPs["LowNoiseRatio"] < 1}
    ],
    {True, True, True, True},
    TestID -> "QEC-Pseudothreshold-biased-advantage-lost-at-the-value"
]

(* for channels whose total error is the parameter itself, nothing changes *)
VerificationTest[
    {rep3["Pseudothreshold", "BitFlip"[qecP], All]["Reference"], steanePs["Reference"],
     rep3["Pseudothreshold", "BitFlip"[qecP], All]["CrossingDirections"]},
    {qecP, qecP, {"Tangency"}},
    TestID -> "QEC-Pseudothreshold-reference-is-p-when-total-error-is-p"
]

(* a circuit has no single unencoded error probability: the parameter comparison is
   kept, and labelled *)
VerificationTest[
    With[{ps = QECCode["BitFlipCode"]["Pseudothreshold", "Circuit"[qecP], All, "Rounds" -> 1]},
        {ps["ReferenceKind"], ps["Reference"], AnyTrue[ps["Caveats"], StringContainsQ[#, "noise parameter"] &]}
    ],
    {"Parameter", qecP, True},
    TestID -> "QEC-Pseudothreshold-circuit-compares-with-the-labelled-parameter"
]

(* equal rates end the range in which encoding is better, also where they only touch: on
   (p - 1/4)^2 (p - 1/2) that is at 1/4, before the sign changes at 1/2 *)
VerificationTest[
    With[{dirs = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`crossingDirections"][(qecP - 1/4)^2 (qecP - 1/2), qecP, {1/4, 1/2}, 0, 1]},
        {dirs, Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pseudothresholdValue"][1/2, {1/4, 1/2}, dirs]}
    ],
    {{"Tangency", "LossOfAdvantage"}, 1/4},
    TestID -> "QEC-Pseudothreshold-range-ends-where-the-curves-touch"
]

(* a logical rate of lower order than the reference makes the ratio diverge: encoding
   hurts, and that is what the value says *)
VerificationTest[
    Symbol["Wolfram`QuantumFramework`QEC`PackageScope`pseudothresholdValue"][
        Symbol["Wolfram`QuantumFramework`QEC`PackageScope`lowNoiseRatio"][Sqrt[qecP], qecP, qecP], {}, {}],
    Missing["EncodingDoesNotHelp"],
    TestID -> "QEC-Pseudothreshold-diverging-ratio-means-no-advantage"
]


(* ---- the path from zero noise ----

   A pseudothreshold follows the noise up from where it vanishes.  "BitFlip"[(p - 2)^2]
   vanishes at p = 2, in the middle of its physical range [1, 3], so increasing p
   from the low end of the range lowers the noise first: there is no single
   direction of increasing noise, and the result says so instead of reporting the
   end of the range as a crossing, a negative ratio of probabilities, or the same
   root twice. *)
VerificationTest[
    With[{ps = QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[(qecP - 2)^2], All]},
        {MissingQ[ps["Value"]], MissingQ[ps["LowNoiseRatio"]], ps["Crossings"]}],
    {True, True, {}},
    {QECCode::pseudozeronoise},
    TestID -> "QEC-12-zero-noise-inside-the-range-is-unsupported"
]

(* Noise that vanishes at the low end of its range keeps its answer.
   Majority decoding of the bit-flip code stops helping at p = 1/2, and at
   "BitFlip"[p^2] at p = 1/Sqrt[2], the same physical point. *)
VerificationTest[
    {QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[qecP]],
     QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[qecP^2], "Decoder" -> "MinimumWeight"]},
    {1/2, 1/Sqrt[2]},
    TestID -> "QEC-12-zero-noise-at-the-low-end-kept"
]

(* A root of higher multiplicity is one crossing: (p - 1/4)^2 (p - 1/2) has the
   double root 1/4, which Solve lists twice. *)
VerificationTest[
    Symbol["Wolfram`QuantumFramework`QEC`PackageScope`crossings"][
        qecP + (qecP - 1/4)^2 (qecP - 1/2), qecP, qecP, 0 <= qecP <= 1, 0, 1],
    {1/4, 1/2},
    TestID -> "QEC-12-crossings-are-distinct"
]

(* A periodic rate has a physical range whose low end is not found in closed form;
   it is reported as unresolved, not as noise that fails to vanish. *)
VerificationTest[
    QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Sin[qecP]]] // Head,
    Missing,
    {QECCode::pseudodomain},
    TestID -> "QEC-12-unresolved-range-reported"
]

VerificationTest[
    MatchQ[QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Sin[qecP]]], Missing["UnresolvedDomain", _]],
    True,
    {QECCode::pseudodomain},
    TestID -> "QEC-12-unresolved-range-tag"
]

(* A periodic rate that starts at zero noise is followed up to its first maximum.
   "BitFlip"[Sin[p]^2] reaches the physical rate 1/2, where majority decoding stops
   helping, at p = Pi/4, and "BitFlip"[(1 - Cos[p])/2] at p = Pi/2. *)
VerificationTest[
    {QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Sin[qecP]^2]],
     QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[(1 - Cos[qecP])/2]]},
    {Pi/4, Pi/2},
    TestID -> "QEC-12-periodic-rate-followed-to-its-maximum"
]

(* Past its maximum the noise falls, and a crossing there is not on the way up:
   "BitFlip"[p - p^2] peaks at 1/4, below the physical rate 1/2 at which the
   bit-flip code stops helping, so encoding helps on the whole rising piece. *)
VerificationTest[
    QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[qecP - qecP^2]],
    Missing["NoCrossing"],
    TestID -> "QEC-12-no-crossing-past-the-maximum"
]

(* Noise that dips and rises again is not followed from one maximum:
   2 p^3 - 9/5 p^2 + 12/25 p peaks at p = 1/5, dips, and later passes 1/2. *)
VerificationTest[
    QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[2 qecP^3 - 9/5 qecP^2 + 12/25 qecP]],
    Missing["NonMonotoneNoise", 1/5],
    {QECCode::pseudononmonotone},
    TestID -> "QEC-12-noise-that-rises-again-refused"
]

(* A periodic rate whose range is all p > 0 has its low end at 0: Sin[p]^2/3 never
   reaches the physical rate 1/2, so encoding helps on the whole rising piece. *)
VerificationTest[
    QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Sin[qecP]^2/3]],
    Missing["NoCrossing"],
    TestID -> "QEC-12-periodic-range-low-end-found"
]

(* Crossings that cannot be found in closed form on a range without end are
   reported with the pseudothreshold's own message alone: Sin[p]^2 Exp[-p] mixes a
   periodic and a decaying factor, and neither the crossings nor the decoder's
   probe point are put to the solver. *)
VerificationTest[
    QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[Sin[qecP]^2 Exp[-qecP]]],
    Missing["UnresolvedCrossings"],
    {QECCode::pseudoroots},
    TestID -> "QEC-12-unresolved-crossings-report-only-their-own-message"
]

(* A model that is a channel at no value of p has no physical range. *)
VerificationTest[
    QECCode["BitFlipCode"]["Pseudothreshold", "BitFlip"[-qecP]],
    Missing["NoPhysicalRange"],
    {QECCode::pseudonochannel},
    TestID -> "QEC-12-no-physical-range"
]


(* ============================================================================
   One readout against the same readout without the code
   ============================================================================ *)

(* Under depolarizing noise a bare Z readout is wrong with probability q = 2p/3, an X or
   a Y.  Majority vote on the bit-flip code gives 3 q^2 - 2 q^3, which meets q at q = 1/2. *)
VerificationTest[
    With[{ps = QECCode["BitFlipCode"]["Pseudothreshold", "Depolarizing"[pstP], All, "Basis" -> "Z"]},
        {ps["Value"], ps["PhysicalErrorRate"], ps["Reference"], ps["Basis"],
         Simplify[ps["LogicalErrorRate"] - (3 q^2 - 2 q^3 /. q -> 2 pstP/3), 0 < pstP < 3/4]}],
    {3/4, 1/2, 2 pstP/3, "Z", 0},
    TestID -> "QEC-Pseudothreshold-Z-readout-reference"
]

(* The X readout of that code is worse than a bare one: any of three phase flips breaks it. *)
VerificationTest[
    With[{ps = QECCode["BitFlipCode"]["Pseudothreshold", <|"X" -> 2 pstP, "Y" -> pstP, "Z" -> 3 pstP|>, All, "Basis" -> "X"]},
        {ps["Value"], Expand[ps["Reference"]], ps["LowNoiseRatio"]}],
    {Missing["EncodingDoesNotHelp"], 4 pstP, 3},
    TestID -> "QEC-Pseudothreshold-X-readout-reference"
]

(* Two logical qubits: either of two bare Z readouts wrong, 1 - (1 - 2p/3)^2. *)
VerificationTest[
    Expand[QECCode[{"XXXX", "ZZZZ"}]["Pseudothreshold", "Depolarizing"[pstP], All, "Basis" -> "Z"]["Reference"] - (1 - (1 - 2 pstP/3)^2)],
    0,
    TestID -> "QEC-Pseudothreshold-readout-reference-two-logical-qubits"
]

(* Scoring every logical class keeps the total error probability. *)
VerificationTest[
    With[{ps = QECCode["SteaneCode"]["Pseudothreshold", "Depolarizing"[pstP], All]}, {ps["Reference"], ps["Basis"]}],
    {pstP, All},
    TestID -> "QEC-Pseudothreshold-all-classes-reference"
]

(* EQUAL AT LOWEST ORDER.  The two-qubit code of the one check ZX under X errors of rate p
   and Y errors of rate 2 p - 8 p^3, with only the X readout scored: the code fails with
   probability 2 p (1 - p) and a bare qubit with 2 p - 8 p^3.  Both start as 2 p, and their
   difference 2 p^2 (4 p - 1) is negative up to p = 1/4, so the code helps up to there. *)
pstEqual = QECCode[{"ZX"}]["Pseudothreshold", <|"X" -> pstP, "Y" -> 2 pstP - 8 pstP^3|>, All, "Basis" -> "X"];

VerificationTest[
    {pstEqual["Value"], pstEqual["LowNoiseRatio"], pstEqual["PhysicalErrorRate"],
     Expand[Refine[{pstEqual["LogicalErrorRate"], pstEqual["Reference"]}, 0 < pstP < 1/4]]},
    {1/4, 1, 3/8, {2 pstP - 2 pstP^2, 2 pstP - 8 pstP^3}},
    TestID -> "QEC-Pseudothreshold-equal-slopes-decided-by-the-next-order"
]

(* The same equal start with the next order the other way.  Against a bare 2 p the code,
   at 2 p (1 - p), helps at every p; against 2 p - 8 p^2 it is worse at every p. *)
VerificationTest[
    With[{ps = QECCode[{"ZX"}]["Pseudothreshold", <|"X" -> pstP, "Y" -> #|>, All, "Basis" -> "X"]},
        {ps["Value"], ps["LowNoiseRatio"], ps["Crossings"]}] & /@ {2 pstP, 2 pstP - 8 pstP^2},
    {{Missing["NoCrossing"], 1, {}}, {Missing["EncodingDoesNotHelp"], 1, {}}},
    TestID -> "QEC-Pseudothreshold-equal-slopes-without-a-crossing"
]

(* The plot covers the rates at which the noise is a physical channel, whether or not
   there is a crossing to mark, and evaluates without a message. *)
VerificationTest[
    With[{plot = #["Plot"]}, {Head[plot], FreeQ[plot, _Wolfram`QuantumFramework`QEC`PackageScope`QECPseudothresholdReport], Length[Cases[plot, _Line, Infinity]] >= 2}] & /@ {steanePs, pstEqual,
        rep3["Pseudothreshold", "PhaseFlip"[qecP], All], rep3["Pseudothreshold", "BitFlip"[10^5 qecP], All]},
    ConstantArray[{Legended, True, True}, 4],
    TestID -> "QEC-Pseudothreshold-plot-draws-both-curves"
]


(* A bare qubit read in Z fails when X or Y happens, however rare it is beside Z.  The
   majority vote fails at second order in it, and the physical range of p ends before the
   crossing. *)
VerificationTest[
    With[{t = QECCode["BitFlipCode"]["Pseudothreshold", <|"X" -> 10^-20 qecP, "Z" -> 0.1 qecP|>, All, "Basis" -> "Z"]},
        {t["Reference"], t["LowNoiseRatio"], t["Value"]}],
    {qecP/10^20, 0, Missing["NoCrossing"]},
    SameTest -> (#1 == #2 &),
    TestID -> "QEC-Pseudothreshold-a-rare-harmful-error-beside-a-harmless-one"
]

(* A refused decision is reported as it is, with its own message alone. *)
VerificationTest[
    First /@ (QECCode["BitFlipCode"]["Pseudothreshold", "Circuit"[p], "Decoder" -> #] & /@ {"MinimumWeight", QECDecoder[QECCode["BitFlipCode"]]}),
    {"lightest", "level"},
    {QECLogicalErrorRate::lightest, QECDecoder::level},
    TestID -> "QEC-Pseudothreshold-a-refused-decision-is-reported"
]

(* A rate written with a complex amplitude: Abs[1 - Sqrt[1 - 4 p]]^2/4 is ((1 - Sqrt[1 - 4 p])/2)^2 up to p = 1/4 and p
   from there on, so the physical range is 0 < p <= 1 and the majority vote loses its advantage at p = 1/2. *)
VerificationTest[
    With[{noise = "BitFlip"[Abs[1 - Sqrt[1 - 4 p]]^2/4]}, With[{s = rep3["Pseudothreshold", noise, All]},
        {s["Value"], s["Domain"] /. {{p -> 1/2}, {p -> 1/10}, {p -> 2}}, s["PhysicalErrorRate"], Simplify[s["LogicalErrorRate"] /. p -> 1/3],
         rep3["Pseudothreshold", noise]}]],
    {1/2, {True, True, False}, 1/2, 7/27, 1/2},
    TestID -> "QEC-Pseudothreshold-from-a-complex-amplitude"
]
VerificationTest[
    {rep3["Pseudothreshold", "BitFlip"[Abs[1 - Exp[I a]]^2/4]], rep3["Pseudothreshold", "BitFlip"[(1 - Exp[I a]) Conjugate[1 - Exp[I a]]/4]],
     Simplify[steane["Pseudothreshold", "Depolarizing"[Abs[Exp[I b] - 1]^2/4], All]["PhysicalErrorRate"] - steanePs["Value"]]},
    {Pi/2, Pi/2, 0},
    SameTest -> (Simplify[#1 - #2] === {0, 0, 0} &),
    TestID -> "QEC-Pseudothreshold-from-a-rotation-angle"
]
