(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageExport[$QECRunLimit]

PackageScope[demRunDecision]
PackageScope[posteriorPlan]
PackageScope[posteriorTolerance]
PackageScope[observedValues]
PackageScope[classPosterior]
PackageScope[mostProbableOf]


(* ============================================================================ *)
(* The class probabilities of one run.                                          *)
(*                                                                              *)
(* The table of the most probable class needs the probabilities of all records.  *)
(* A sampled rate needs the decision only for the records that were drawn, and    *)
(* for one record r the probabilities w(r, c) of its classes are a much smaller   *)
(* sum, because the values of all parities are known.                             *)
(*                                                                              *)
(* A location has outcomes that exclude each other, each with an effect on some   *)
(* parities (detectors and heralds) and on the class.  The parities are finished   *)
(* one after the other.  To finish one, the locations that touch it and are not    *)
(* counted yet are added.  Then nothing else can flip it, and only the part that   *)
(* agrees with its observed value is kept; a herald is observed as 0.  What is     *)
(* carried on is the joint probability of the class and of the parities that are   *)
(* touched and not finished.  At the end that is w(r, c), up to a common factor.   *)
(*                                                                              *)
(* The next parity is the carried one that adds the fewest new ones, so nothing     *)
(* here refers to rounds.  The cost is set by the number of bits that are carried   *)
(* together: for a memory experiment about the checks of one round, however many    *)
(* rounds there are.                                                               *)
(*                                                                              *)
(* Only non-negative numbers are added and multiplied, so a rare record keeps its   *)
(* digits, as in the full table (Transform.wl).  What a number can lose by being     *)
(* too small for the machine is bounded on the way, and a record that machine       *)
(* numbers cannot decide is calculated again in whole numbers.  Records with the    *)
(* same beginning share the work up to where they differ.                           *)
(* ============================================================================ *)

$QECRunLimit::usage = "$QECRunLimit is the most numbers that are carried at once when the most probable class is calculated for one sampled run. The parity that is being finished is counted with those that are carried.";
$QECRunLimit = 2^16;

QECLogicalErrorRate::carried = "The most probable class of a run needs `1` numbers at once, above the limit `2` = `3`. Name another decision, such as \"Decoder\" -> \"Matching\", or raise the limit. For one readout of a CSS code with noisy checks the decision can also use fewer checks: \"Basis\" -> \"Z\", \"Results\" -> \"ReadoutChecks\".";


(* ---- the order ---- *)

(* {parity, bits carried before, bits touched, locations added} for every step, given the
   bits that each location touches.  A last step, with no parity, adds the locations that
   touch the class alone.  Bits are those of demSignatures. *)
finishingOrder[supports_List, parities_List, class_List] := With[
    {last = Fold[finishNext[supports], {parities, class, Range[Length[supports]], {}}, parities]},
    Append[last[[4]], {None, last[[2]], class, last[[3]]}]
]

finishNext[supports_List][{parities_, carried_, left_, steps_}, _] := With[
    {open = Replace[Intersection[parities, carried], {} :> Take[parities, 1]], masks = supports[[left]], mask = Total[2^carried]},
    {next = First[MinimalBy[open, Function[b, DigitCount[BitOr @@ Prepend[Pick[masks, BitGet[masks, b], 1], mask], 2, 1]]]]},
    {added = Pick[left, BitGet[masks, next], 1]},
    {touched = Union[{next}, demBitPositions[BitOr @@ Prepend[supports[[added]], 0]]]},
    {DeleteCases[parities, next], DeleteCases[Union[carried, touched], next], Complement[left, added], Append[steps, {next, carried, touched, added}]}
]


(* ---- the steps as matrices ---- *)

(* The steps for a model at the rates that rules give, in "Real" arithmetic, machine numbers, or
   in "Exact" arithmetic, whole numbers.  "Matrix" takes the bits "Old", those of the carried
   ones that the step touches, to {finished parity, "New"}.  Or the refusal, when the numbers
   carried or one matrix are too many. *)
posteriorPlan[a_Association, rules_, arithmetic_] := With[
    {no = a["Observables"], nh = Lookup[a, "Heralds", 0], laws = DeleteCases[DeleteCases[#, 0 | 0.] & /@ locationLaws[a, rules], <||>]},
    {order = finishingOrder[BitOr @@ Keys[#] & /@ laws, Join[Reverse[Range[a["Detectors"]]] + no + nh - 1, Reverse[Range[nh]] - 1], Range[no] + nh - 1]},
    {carried = Max[Length[Union[#[[2]], #[[3]]]] & /@ order], matrix = Max[Length[Intersection[#[[2]], #[[3]]]] + Length[#[[3]]] & /@ order]},
    Which[
        2^carried > $QECRunLimit, qecMessageFailure[QECLogicalErrorRate::carried, 2^carried, "$QECRunLimit", $QECRunLimit],
        2^matrix > $QECExactDetectorLimit, qecMessageFailure[QECLogicalErrorRate::carried, 2^matrix, "$QECExactDetectorLimit", $QECExactDetectorLimit],
        True, <|
            "Steps" -> (posteriorStep[laws, arithmetic] @@@ order),
            "Carried" -> carried,
            "Arithmetic" -> arithmetic,
            "Class" -> Reverse[Range[no] + nh - 1],
            "FirstDetector" -> no + nh
        |>
    ]
]

posteriorStep[laws_List, arithmetic_][parity_, carried_, touched_, added_] := With[
    {old = Intersection[carried, touched], new = DeleteCases[touched, parity]},
    {bits = If[parity === None, new, Prepend[new, parity]]},
    {law = Fold[demMixVector[#1, {demLocalKeys[Keys[#2], Reverse[bits]], Values[#2]}, posteriorWeight[arithmetic], Identity] &, UnitVector[2^Length[bits], 1], laws[[added]]],
     positions = Total[MapThread[#1 2^(Length[bits] - #2) &, {demTupleBits[Length[old]], Lookup[First /@ PositionIndex[bits], old]}]] + ConstantArray[0, 2^Length[old]]},
    <|"Parity" -> parity, "Arithmetic" -> arithmetic, "Other" -> Complement[carried, touched], "Old" -> old, "New" -> new,
        "Matrix" -> Partition[posteriorScaled[arithmetic, law][[1 + Flatten[Outer[BitXor, positions, Range[0, 2^Length[bits] - 1]]]]], 2^Length[bits]],
        "Rational" -> MatchQ[laws[[added]], {<|(_ -> _Integer | _Rational) ...|> ...}],
        (* carried numbers above this one lose nothing in the step *)
        "Floor" -> N[Min[1, 10^-290 / Times @@ (leastWeight /@ laws[[added]])]],
        "Roundings" -> 2^Length[old] + Total[Length[#] + 3 & /@ laws[[added]]]|>
]

(* The number used for a probability, and the factor that makes the numbers of a step whole.  It
   is the same for all classes, so the decision does not see it.  An irrational probability is
   replaced by a fraction that agrees with it to $runDigits digits. *)
$runDigits = 100;
posteriorWeight["Real"] = First[demMixArithmetic["Real"]];
posteriorWeight["Exact"] = nearFraction;
SetAttributes[nearFraction, Listable]
nearFraction[x : _Integer | _Rational] := x
nearFraction[x_] := With[{long = exactDigits[x, $runDigits + 10]}, Rationalize[long, long 10^-$runDigits]]
posteriorScaled["Real", law_] := law
posteriorScaled["Exact", law_] := law (LCM @@ Union[Denominator[law]])

(* the smallest positive probability of the outcomes of a location, no outcome included *)
leastWeight[law_Association] := Min[Select[exactDigits[Append[Values[law], idleWeight[Values[law]]], 20], Positive]]

(* bit 1, 2, ... n of the numbers 0 to 2^n - 1, the first one the most significant *)
demTupleBits[0] := {}
demTupleBits[n_Integer] := Transpose[IntegerDigits[Range[0, 2^n - 1], 2, n]]


(* ---- the runs ---- *)

(* The observed values of the parities, one row for each step, for records given as integers. *)
observedValues[plan_Association, records_List] := Function[b,
    If[b < plan["FirstDetector"], ConstantArray[0, Length[records]], BitGet[records, b - plan["FirstDetector"]]]] /@ Most[plan["Steps"][[All, "Parity"]]]

(* THE CLASS PROBABILITIES of records, one row for each of them, given the kept run and the
   record; zeros for a record that cannot occur. *)
classPosterior[plan_Association, values_List, count_Integer] := With[
    {numbers = First[classPosteriorBounds[plan, values, count]]},
    {total = Total[numbers, {2}]},
    numbers / (total + (1 - Unitize[total]))
]

(* The same up to a factor for each record, and for each record a bound on what a class can have
   lost because numbers became too small for the machine.  The steps carry {numbers, bits, row,
   lost}: the carried numbers of every different beginning, the bits they are indexed by, the
   beginning that each record has, and the bound for each beginning. *)
classPosteriorBounds[plan_Association, values_List, count_Integer] := With[
    {end = Fold[posteriorAdvance, {{UnitVector[2^Length[plan["Class"]], 1]}, plan["Class"], ConstantArray[1, count], {0}},
        Transpose[{plan["Steps"], Append[values, ConstantArray[0, count]]}]]},
    {carriedAs[end[[1]], end[[2]], plan["Class"]][[end[[3]]]], end[[4]][[end[[3]]]]}
]

posteriorAdvance[{numbers_, bits_, row_, lost_}, {step_, value_}] := With[
    {n = Length[numbers], others = 2^Length[step["Other"]], columns = 2^Length[step["New"]]},
    {table = ArrayReshape[carriedAs[numbers, bits, Join[step["Other"], step["Old"]]], {n, others, 2^Length[step["Old"]]}],
     code = row + n value},
    {different = Union[code]},
    {next = Join @@ (Function[v, With[{from = Pick[different, UnitStep[different - n v - 1] UnitStep[n v + n - different], 1] - n v},
        If[from === {}, Nothing,
            ArrayReshape[ArrayReshape[table[[from]], {Length[from] others, 2^Length[step["Old"]]}] . step["Matrix"][[All, v columns + 1 ;; (v + 1) columns]], {Length[from], others columns}]]
    ]] /@ {0, 1})},
    {rows = posteriorRows[step["Arithmetic"]][next, lost[[1 + Mod[different - 1, n]]], numbers, step]},
    {First[rows], Join[step["Other"], step["New"]], Lookup[AssociationThread[different, Range[Length[different]]], code], Last[rows]}
]

(* The carried numbers after a step, and the bounds on what they lost.  Whole numbers lose
   nothing and grow.  Machine numbers are divided by the sum of their row.  If some are too small,
   one number can lose $leastWeight at each term: a weight below it is used as 0. *)
posteriorRows["Exact"][next_, lost_, _, _] := {next, lost}
posteriorRows["Real"][next_, before_, numbers_, step_] := With[
    {lost = before + If[Min[numbers + (1 - Unitize[numbers])] > step["Floor"], 0, step["Roundings"] $leastWeight], total = Total[next, {2}]},
    (* 0 for a record that cannot occur, or that only has numbers too small to divide by *)
    {occurs = UnitStep[total - $leastWeight]},
    {divisor = occurs total + (1 - occurs)},
    {occurs next / divisor, If[Max[lost] == 0, lost, occurs Clip[lost / divisor, {0, 1}] + (1 - occurs) Unitize[lost]]}
]

(* The numbers with their bits in another order. *)
carriedAs[numbers_, bits_, bits_] := numbers
carriedAs[numbers_, from_, to_] := ArrayReshape[
    Transpose[ArrayReshape[numbers, Join[{Length[numbers]}, ConstantArray[2, Length[from]]]],
        Prepend[1 + Lookup[First /@ PositionIndex[to], from], 1]],
    Dimensions[numbers]
]


(* ---- the decision ---- *)

(* The most probable class as a rule that is asked about records, for a model whose full table is
   too large, at its own rates or at the reference point; or the refusal, which is not
   remembered.  What is remembered belongs to the limits under which it was asked for. *)
demRunDecision[a_Association, ref_] := demRunDecision[a, ref, {$QECRunLimit, $QECExactDetectorLimit}]
demRunDecision[a_Association, ref_, limits_List] := With[{exact = exactModel[a]},
    {rules = decoderReference[exact, exactRates[ref]]},
    Replace[posteriorPlan[exact, rules, "Real"],
        plan_Association :> (qecMemoKey[demRunDecision[a, ref, limits]] = mostProbableOf[plan, {exact, rules}])]
]

(* The most probable class of each record.  Where machine numbers leave more than one class, the
   record is calculated again in whole numbers, and the lowest class is taken in a tie. *)
decoderLookup[_mostProbableOf, {}] := <||>
decoderLookup[mostProbableOf[plan_Association, {a_Association, rules_}], results_List] := With[
    {quick = largestClasses[plan, DeleteDuplicates[results]]},
    {open = Keys[Select[quick, Last[#] > 1 &]]},
    Join[First /@ quick, If[open === {}, <||>, First /@ largestClasses[
        (* the size was accepted when the plan was made *)
        Block[{$QECRunLimit = Infinity, $QECExactDetectorLimit = Infinity}, posteriorPlan[a, rules, "Exact"]], open]]]
]

(* record -> {the lowest class that can be the largest, how many can}; one that cannot occur has
   the lowest class *)
largestClasses[plan_Association, records_List] := With[
    {values = observedValues[plan, records], tolerance = posteriorTolerance[plan["Arithmetic"]][plan["Steps"]],
     (* long whole numbers go in smaller portions *)
     portion = Max[1, Quotient[$QECTransformChunk, If[plan["Arithmetic"] === "Exact", 64, 1] 2^plan["Carried"]]]},
    (* neighbours in this order share their beginning *)
    {order = If[values === {}, Range[Length[records]], Ordering[Transpose[values]]]},
    AssociationThread[records[[order]], Join @@ (Function[part,
        possibleClasses[classPosteriorBounds[plan, values[[All, part]], Length[part]], tolerance]] /@
            Partition[order, UpTo[portion]])]
]

possibleClasses[{numbers_, lost_}, tolerance_] := With[{top = Max /@ numbers},
    {possible = UnitStep[numbers - ((1 - tolerance) top - 2 lost)]},
    Transpose[{First[Ordering[-#, 1]] - 1 & /@ possible, 1 + (Total[possible, {2}] - 1) Unitize[top + lost]}]
]

(* The relative difference up to which two classes cannot be told apart: a sum of m machine
   numbers carries at most m roundings; whole numbers carry none, except for the fractions that
   stand for irrational probabilities. *)
posteriorTolerance["Real"][steps_] := 2 $MachineEpsilon Total[#["Roundings"] + 2^Length[#["New"]] + 8 & /@ steps]
posteriorTolerance["Exact"][steps_] := If[AllTrue[steps, #["Rational"] &], 0, 10^-(9 $runDigits / 10)]
