(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECLimits]

PackageScope[qecLimit]
PackageScope[qecLimits]
PackageScope[QECClearCache]
PackageScope[$QECMemoisedFunctions]
PackageScope[qecMemoKey]


(* THE LIMITS on the size of a calculation, all in one association.  The code reads a limit with qecLimit,
   which gives the default where $QECLimits does not name it, so Block with one entry changes one limit. *)
$QECLimits::usage = "$QECLimits gives the limits on the size of a calculation, as an association. What needs more is refused, or done in another way that the function describes; the message names the limit.\n\"ErrorList\" is the most Pauli errors, 4^n for a code of n qubits, that are listed to make a table of corrections for perfect checks. Above it, the table of the most probable classes is refused, and \"MinimumWeight\" looks only at errors on one qubit unless \"DecoderReach\" gives another number.\n\"Results\" is the most numbers that one table or matrix may have, among them the probabilities of all results and logical classes that an exact failure rate sums over.\n\"SampledRun\" is the most numbers that are carried at once when the most probable class is calculated for one random run. The parity that is being finished is counted with those that are carried.\n\"SymbolicTerms\" limits the size of tables and formulas in calculations with symbolic rates.\n\"StabilizerGroup\" is the most elements of a stabilizer group that are listed, for the weight enumerators and the probability that a state stays in the code space.\n\"DenseQubits\" is the most physical qubits for which a code gives \"Encoder\", \"Codewords\", \"Codespace\", \"SyndromeMeasurement\" and \"Recovery\", which are matrices with 2^n rows.\nBlock[{$QECLimits = <|\"Results\" -> 2^26|>}, expr] changes one limit for one calculation; a limit that is not named has its default value.";

$defaultLimits = <|"ErrorList" -> 4^10, "Results" -> 2^24, "SampledRun" -> 2^16, "SymbolicTerms" -> 2^24, "StabilizerGroup" -> 2^20, "DenseQubits" -> 10|>;
$QECLimits = $defaultLimits;

qecLimit[name_String] := Lookup[$QECLimits, name, $defaultLimits[name]]

(* All limits in force.  A stored answer that depends on them has them among its arguments, so it is
   never given under limits for which it was not calculated. *)
qecLimits[] := qecLimit /@ Keys[$defaultLimits]


(* MEMOISATION.  Derived properties of a code (standard form, logical operators, distance,
   decoder table, encoder) are each computed once and kept in the DownValues of the internal
   functions, keyed by the code's association.  A reload of a file leaves these answers in place,
   and they outrank its new general rules: QECClearCache[] drops them and keeps the definitions. *)

(* The store every memoised function goes through:  f[a_] := qecMemoKey[f[a]] = rhs.
   It keeps the answer only while the framework's property cache is on, so
   Block[{$QuantumFrameworkPropCache = False}, ...] turns off the QEC layer's caching
   together with the framework's, as QuantumState and QuantumOperator do.  Set holds
   its left side, so the key reaches the upvalue as written, with the arguments
   already substituted. *)
qecMemoKey /: Set[qecMemoKey[key_], value_] :=
    If[ TrueQ[Wolfram`QuantumFramework`PackageScope`$QuantumFrameworkPropCache], key = value, value]


(* Every function that caches its result on the code's data association. *)
$QECMemoisedFunctions := {
    codeBasis, codeSpanData, codeStandardForm, cssForm,
    codeLogicalVectors, codeMinimumLogical, codeSwapped, codeSyndromeTable,
    codeDecoderToWeight, codeEncodingGates, codeCircuitInstructions,
    codeLabelMatrix, codeDetectorModel, tableOfForm, parsedText, demRowKeys, demGroups,
    classRepresentatives, codeCosetRepresentatives,
    codeMinimumWeightDecoder, codeLogicalWires,
    gateTable, blockCode, blockLogicals,
    transversalCliffordWords, transversalGateNames, catFaultTolerantQ,
    ftGateWord, codeExtraction, magicWire, magicGate,
    codeEncoderMatrix, codeSyndromeProjectors, codeLogicalClassPaulis, demExactReport,
    codeStabilizerGroup, hierarchyPaulis, demMatchingGraph,
    exRecMalignantCounts, exRecMalignantSingles, blockTables, cssCorrectionTable, correctionResidualWeights, hadamardIsLogicalQ,
    demRestrictBasis, oneTypeRead, demMaximumLikelihoodData, demRunDecision, frameSensitivities, heraldOperator,
    bosonicElement, bosonicNorm,
    matchingEdgePairs, matchingGraph, genericNumber, realForRealsQ, solvableRatesQ, whtHadamardBlock
};

(* A cached answer is a rule whose left-hand side holds no pattern: its arguments
   are literal.  Every defining rule carries one, so this keeps them all. *)
cachedRuleQ[rule_] := FreeQ[First[rule], Pattern | Blank | BlankSequence | BlankNullSequence]

QECClearCache[] := Total[
    Function[f,
        With[
            {kept = DeleteCases[DownValues[Evaluate[f]], _ ? cachedRuleQ]},
            {dropped = Length[DownValues[Evaluate[f]]] - Length[kept]},
            DownValues[Evaluate[f]] = kept;
            dropped
        ]
    ] /@ $QECMemoisedFunctions
]
