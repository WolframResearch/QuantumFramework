(* ::Package:: *)

Package["Wolfram`QuantumFramework`QEC`"]

PackageScope[catGadget]
PackageScope[catRefusal]
PackageScope[catFaultTolerantQ]
PackageScope[catPrepInstructions]
PackageScope[catCheckInstructions]
PackageScope[catInstructions]
PackageScope[catXPatterns]
PackageScope[catCheckPairs]
PackageScope[catChecksCoverQ]
PackageScope[catCanonicalPattern]
PackageScope[buildCatState]


(* CAT STATES, AND CHECKING THEM (Got26 sec. 12.1.2).  A check measured with one bare ancilla
   lets a single fault reach several data qubits.  With one ancilla qubit for each letter of P it
   cannot, and these m = wt(P) qubits have to be in the state |0...0> + |1...1>.  This file
   prepares and checks it; Measurement.wl uses it.

   Z errors: two of them on different qubits cancel on a cat state, so there is only ever one.
   It flips the measured eigenvalue, which repetition repairs.  X errors: several of them become
   several errors of the data, from one fault, and this is what the checks are for.

   Which pairs to check.  catXPatterns carries every single fault of the preparation to the X
   pattern it leaves, and catChecksCoverQ tests that the chosen pairs detect all dangerous ones.
   X on all qubits stabilizes the state, so a pattern and its complement are one error, and
   weight one is a single data error that the code corrects.  In the chain preparation a fault at
   qubit j leaves a suffix of L = m - j + 1 flips, of weight Min[L, m - L].  The dangerous ones
   have 2 <= L <= m - 2, and each is caught by exactly one chain pair, so the default checks are
   the pairs from 2 to m - 2.

   The check circuit is safe: the cat qubits are the controls, so an X goes into the check qubit
   and not back out.  A fault in the first CNOT can leave an X on one cat qubit and a Z on a
   second one, but a Z may be moved to any qubit of a cat state, so X Z is -i Y on one qubit.

   A check that fires rejects the run, hence the instruction "MH".  A wrong check outcome can
   keep a bad state, so for codes that correct more than one error the checks are repeated
   ("Repetitions"). *)

QECCircuit::catsize = "A cat state needs at least two qubits; got `1`.";
QECCircuit::catqubits = "The qubits of a cat state and its check qubit must be different positive integers; got `1` and `2`.";
QECCircuit::catpairs = "\"Pairs\" must be a list of pairs of different positions in 1..`1`; got `2`.";
QECCircuit::catreps = "\"Repetitions\" must be a positive integer; got `1`.";


(* ---- preparation ---- *)

(* Book figure 12.3a: one qubit in |+>, the rest in |0>, then CNOTs to entangle.
   The chain is the arrangement the book's own error example belongs to -- figure
   12.3b's |0011> + |1100> is a suffix of two, which is what a fault mid-chain
   leaves.  A star (all CNOTs from the first qubit) is equally valid and gives the
   same set of canonical patterns; the chain is used so the figure matches. *)
catPrepInstructions[qubits_List] := Join[
    {"R", #} & /@ qubits,
    {{"H", First[qubits]}},
    Prepend["CNOT"] /@ Partition[qubits, 2, 1]
]


(* ---- the dangerous X patterns, derived ---- *)

(* X^(tensor m) stabilises the cat state, so v and its complement are one error. *)
catCanonicalPattern[v_List] := First[SortBy[{v, 1 - v}, Total]]

(* Every X pattern a single fault in the preparation can leave on the cat, reduced
   and filtered to the ones that matter.  "Weight" -> k keeps patterns of canonical
   weight at least k; the default 2 is the dangerous set, since weight one is a
   single data error and the code corrects that. *)
Options[catXPatterns] = {"Weight" -> 2};

catXPatterns[qubits_List, nq_Integer, OptionsPattern[]] := With[
    {instr = catPrepInstructions[qubits]},
    (* every single fault -- after each instruction (0 is before the first), on each
       cat qubit, each Pauli -- carried through the circuit in one batch; the X part
       of the frame on the cat qubits is the pattern it leaves *)
    {raw = framePropagateBatch[instr, nq, List /@ Tuples[{Range[0, Length[instr]], qubits, $oneQubitPaulis}]]["Frame"][[1, All, qubits]]},
    Select[DeleteDuplicates[catCanonicalPattern /@ raw], Total[#] >= OptionValue["Weight"] &]
]


(* ---- the checks ---- *)

(* A check on the pair {i, j} of cat positions measures Z_i Z_j: the cat qubits are
   the controls, the check qubit the target, and the outcome is a herald. *)
catCheckInstructions[qubits_List, check_Integer, {i_Integer, j_Integer}] := {
    {"R", check},
    {"CNOT", qubits[[i]], check},
    {"CNOT", qubits[[j]], check},
    {"MH", check}
}

(* The chain pairs that suffice for the chain preparation, derived above: a suffix of
   length L is caught only by the pair (m-L, m-L+1), and the dangerous L run from 2
   to m-2.  For m = 2 and m = 3 no single fault leaves a dangerous pattern at all, so
   the set is empty and nothing needs checking. *)
catCheckPairs[m_Integer] := Table[{k, k + 1}, {k, 2, m - 2}]

(* A pair detects a pattern when the pattern has odd weight on it.  This is the proof
   obligation: the chosen pairs must detect every dangerous pattern. *)
catChecksCoverQ[pairs_List, patterns_List] := AllTrue[
    patterns,
    Function[v, AnyTrue[pairs, OddQ[v[[#[[1]]]] + v[[#[[2]]]]] &]]
]

(* THE CONDITION FOR SEVERAL FAULTS.  A code correcting t errors needs a cat state on which any
   s <= t faults, wherever they are in its preparation and its checks, leave at most s
   errors in a run that is accepted.  Covering every pattern of one fault is not enough:
   one fault can spread over the cat while a second one, on the check that would have
   caught it, hides it.  So the faults of all locations, waits included, are combined up to
   t at a time.  Only the X pattern on the cat and the outcomes of the checks matter, and
   both add mod 2, so a set of faults is one integer: the pattern in the low m bits, the
   checks above them.  Missing when there are more combinations than $QECLimits["Results"]. *)
catFaultTolerantQ[m_Integer, pairs_List, reps_Integer, t_Integer] := catFaultTolerantQ[m, pairs, reps, t, qecLimits[]]
catFaultTolerantQ[m_Integer, pairs_List, reps_Integer, t_Integer, limits_List] := qecMemoKey[catFaultTolerantQ[m, pairs, reps, t, limits]] = Catch[
    With[
        {instr = catInstructions[Range[m], m + 1, pairs, reps]},
        {run = framePropagateBatch[instr, m + 1, Catenate[Values[gadgetLocationFaults[instr, m + 1]]]]},
        {single = DeleteCases[Union[bitRowsToIntegers[Join[run["Heralds"], run["Frame"][[1, All, ;; m]], 2]]], 0]},
        Fold[
            Function[{sets, s},
                If[Length[sets] Length[single] > qecLimit["Results"], Throw[Missing["TooLarge"], catFaultTolerantQ]];
                With[{more = Union[sets, Flatten[Outer[BitXor, sets, single]]]},
                    {weights = DigitCount[Select[more, # < 2^m &], 2, 1]},
                    If[Max[MapThread[Min, {weights, m - weights}]] > s, Throw[False, catFaultTolerantQ]];
                    more]],
            {0},
            Range[t]
        ];
        True
    ],
    catFaultTolerantQ
]


(* ---- the whole gadget ---- *)

(* The preparation, then one round of checks -- every pair once -- repeated reps times. *)
catInstructions[qubits_List, check_Integer, pairs_List, reps_Integer] := Join[
    catPrepInstructions[qubits],
    Catenate @ ConstantArray[Catenate[catCheckInstructions[qubits, check, #] & /@ pairs], reps]
]


(* ---- construction ---- *)

Options[buildCatState] = {"Pairs" -> Automatic, "Repetitions" -> 1};

(* The record of QECCircuit["CatState"[...]], or the refusal. *)
buildCatState[m_Integer, opts : OptionsPattern[buildCatState]] :=
    buildCatState[Range[m], m + 1, opts]

buildCatState[qubits_List, check_Integer, opts : OptionsPattern[buildCatState]] := With[
    {m = Length[qubits], reps = OptionValue["Repetitions"]},
    {pairs = Replace[OptionValue["Pairs"], Automatic :> catCheckPairs[m]]},
    Which[
        m < 2, qecMessageFailure[QECCircuit::catsize, m],
        (* the check qubit is reset after the cat is made, so it cannot be one of its qubits *)
        ! (MatchQ[qubits, {__Integer ? Positive}] && Positive[check] && DuplicateFreeQ[Append[qubits, check]]),
            qecMessageFailure[QECCircuit::catqubits, qubits, check],
        True, catGadget[qubits, check, pairs, reps]
    ]
]

(* The gadget on given qubits, or the refusal.  One qubit is allowed here: a Pauli
   measurement of weight one reads its data qubit through a single |+>, which has no
   pairs to check. *)
catGadget[qubits_List, check_Integer, pairs_, reps_] := Replace[catRefusal[Length[qubits], pairs, reps],
    None :> <|
        "CatQubits" -> qubits,
        "CheckQubit" -> check,
        "Pairs" -> pairs,
        "Repetitions" -> reps,
        "Qubits" -> Max[Append[qubits, check]],
        "Instructions" -> catInstructions[qubits, check, pairs, reps]
    |>
]

(* Why m cat qubits cannot be verified this way, or None: used wherever a cat state is
   built, on its own or inside a Pauli measurement. *)
catRefusal[m_Integer, pairs_, reps_] := Which[
    ! (IntegerQ[reps] && reps > 0),
        qecMessageFailure[QECCircuit::catreps, reps],
    ! MatchQ[pairs, {{_Integer, _Integer} ...}] ||
        ! AllTrue[pairs, 1 <= #[[1]] <= m && 1 <= #[[2]] <= m && #[[1]] =!= #[[2]] &],
        qecMessageFailure[QECCircuit::catpairs, m, pairs],
    True, None
]


(* ---- properties ---- *)

gadgetPropertyNames["CatState"] = {
    "CatQubits", "CheckQubit", "Pairs", "Repetitions", "Size", "PrepInstructions", "DangerousPatterns",
    "ChecksCoverQ"
};


gadgetProperty["CatState", a_Association, prop : ("CatQubits" | "CheckQubit" |
    "Pairs" | "Repetitions")] := a[prop]

gadgetProperty["CatState", a_Association, "Size"] := Length[a["CatQubits"]]
gadgetProperty["CatState", a_Association, "PrepInstructions"] := instructionRules[catPrepInstructions[a["CatQubits"]]]

(* The X patterns a single fault in the preparation can leave, and whether the checks
   catch them.  A False here means the gadget is not fault tolerant and says so. *)
gadgetProperty["CatState", a_Association, "DangerousPatterns"] := catXPatterns[a["CatQubits"], a["Qubits"]]
gadgetProperty["CatState", a_Association, "ChecksCoverQ"] :=
    catChecksCoverQ[a["Pairs"], catXPatterns[a["CatQubits"], a["Qubits"]]]
