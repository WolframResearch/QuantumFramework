
Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`PackageScope`"];

$qecProject = FileNameJoin[{
    ParentDirectory[DirectoryName[FindFile["Wolfram`QuantumFramework`"], 2]],
    "OngoingProjects", "QEC"
}];

Get[FileNameJoin[{$qecProject, "QECCore", "QECCore.wl"}]];

(* With one readout scored, maximum likelihood weighs the classes that agree on that
   readout together.  The Steane code is symmetric under exchange of X and Z, so
   under depolarizing noise both readouts fail equally often, and less often than
   the readout of the most probable whole class would. *)

(* the noise a description stands for, as the calculations read it *)
qecNoise = Symbol["Wolfram`QuantumFramework`QEC`PackageScope`noiseRecord"];
VerificationTest[
    With[{x = QECLogicalErrorRate[QECCode["SteaneCode"], "Depolarizing"[qecP], "Basis" -> "X"],
          z = QECLogicalErrorRate[QECCode["SteaneCode"], "Depolarizing"[qecP], "Basis" -> "Z"]},
        {Expand[x - z], Coefficient[Refine[z, 0 < qecP < 1/2], qecP, 2]}],
    {0, 28/3},
    TestID -> "QEC-11-single-readout-likelihood-is-symmetric"
]


(* The decoder flips the second qubit whenever the check is quiet, so the readout fails
   exactly when nothing happened: the rate is the probability of no error as it was given. *)
VerificationTest[
    With[{c = QECCode[{"ZI"}]}, {d = QECDecoder[c, "BitFlip"[9/10]]},
        QECLogicalErrorRate[c, #, "Decoder" -> d, "Basis" -> "Z"] & /@
            {{0, 0.999999 - qecP, 1 - 0.999999 + qecP, 0}, {1.*^-30, 1 - 1.*^-30 - qecP, qecP, 0}}],
    {0, 1.*^-30},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-40 &),
    TestID -> "QEC-ErrorRate-a-rare-outcome-given-beside-a-symbol"
]

(* A symbol with an index stays the same symbol beside a decimal: majority vote at half of
   p[1] fails at 3 r^2 - 2 r^3 with r = p[1]/2, which equals r at p[1] = 1. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], n = qecNoise["BitFlip"[0.5 p[1]]]},
        {QECLogicalErrorRate[c, n] /. p[1] -> 1, QECPseudothreshold[c, n], QECThreshold["Repetition"[{3, 5}], n]}],
    {0.5, 1., 1.},
    SameTest -> (Max[Abs[#1 - #2]] < 10^-10 &),
    TestID -> "QEC-ErrorRate-an-indexed-rate-beside-a-decimal"
]

(* A decoder built at its own reported reference point is the same decoder: the physical rate
   is the sum of the three error probabilities, to the last digit. *)
VerificationTest[
    With[{c = QECCode[{"ZX"}], n = qecNoise[<|"X" -> 1/2000, "Y" -> 1.*^-20, "Z" -> qecP|>]}, {d = QECDecoder[c, n]},
        {(qecP /. d["ReferenceRates"]) - (1/2000 - 10^-20), d[{1}] === QECDecoder[c, n /. d["ReferenceRates"]][{1}]}],
    {0, True},
    TestID -> "QEC-ErrorRate-the-reported-reference-gives-the-same-decoder"
]

(* Noise with numeric rates has its decoder fixed at them, with or without readout errors:
   another reference is refused.  The symbolic model read at 1/10 and scored at 9/10 fails
   when at least two qubits flip. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], spec = {"MaximumLikelihood", 1/10}},
        Append[
            QECLogicalErrorRate[c, #, "Rounds" -> 1, "Decoder" -> spec][[1]] & /@
                {qecNoise["BitFlip"[9/10]], qecNoise[{"BitFlip"[9/10], "MeasurementError" -> 1/20}]},
            QECLogicalErrorRate[c, "BitFlip"[qecP], "Decoder" -> spec] /. qecP -> 9/10]],
    {"decoderref", "decoderref", 243/250},
    {QECLogicalErrorRate::decoderref, QECLogicalErrorRate::decoderref},
    TestID -> "QEC-ErrorRate-numeric-noise-takes-no-other-reference"
]

(* One check and twelve bare qubits: the Z readout fails unless none of the twelve flips.
   One readout has 2^13 patterns, where the logical class would have 2^25. *)
VerificationTest[
    QECLogicalErrorRate[QECCode[{"ZIIIIIIIIIIII"}], "BitFlip"[1/10], "Basis" -> "Z", "Decoder" -> "MaximumLikelihood"],
    1 - (9/10)^12,
    TestID -> "QEC-ErrorRate-one-readout-is-sized-by-itself"
]


(* The same with a decimal that is not a short one: at p = 1/1000 - 1/2250 - 1/9000 the errors
   X and Z are equally likely, and both decoders answer the tie the same way. *)
VerificationTest[
    With[{c = QECCode[{"ZX"}], n = qecNoise[<|"X" -> 1/2250, "Y" -> N[1/9000], "Z" -> qecP|>]}, {d = QECDecoder[c, n]},
        {(qecP /. d["ReferenceRates"]) - 1/2250, d[{1}], QECDecoder[c, n /. d["ReferenceRates"]][{1}]}],
    {0, "IZ", "IZ"},
    TestID -> "QEC-ErrorRate-a-decimal-is-read-one-way-at-the-reference"
]

(* An index that is a decimal is part of the name of the rate. *)
VerificationTest[
    With[{c = QECCode["BitFlipCode"], n = qecNoise["BitFlip"[p[0.1]]]},
        {QECLogicalErrorRate[c, n] /. p[0.1] -> 1/4, QECPseudothreshold[c, n]}],
    {5/32, 1/2},
    {Reduce::ratnz, Reduce::ratnz},
    TestID -> "QEC-ErrorRate-a-decimal-index-is-part-of-the-name"
]
