---
Template: TechNote
Name: FaultTolerantGadgets
Title: Fault-Tolerant Circuits
Context: Wolfram`QuantumFramework`
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/tutorial/FaultTolerantGadgets
Keywords: [quantum error correction, fault tolerance, cat state, verified ancilla, Steane error correction, transversal gate, logical gate, Clifford group, magic state, extended rectangle, malignant pair, concatenation, threshold theorem]
RelatedGuides: [WolframQuantumComputationFramework]
RelatedTutorials: [StabilizerCodes]
---

This tech note shows how to build circuits in which a single fault does little harm. It covers circuits that measure checks, correct errors, and compute on encoded qubits, and it ends with a lower bound on the error rate that such circuits tolerate, and with the assumptions behind it.

It continues the tech note [Quantum Error Correction](StabilizerCodes.md), which explains codes, checks, syndromes, noise and logical error rates.

A circuit that looks for errors is made of gates that can fail. One faulty gate can spread an error to several qubits, more than the code can correct. A circuit is called fault tolerant if a small number of faults leaves only a small number of errors. For a code of distance 3 this means that one fault leaves at most one error in each block of qubits.

`QECCircuit` builds the following circuits:

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| `QECCircuit["CatState"[m]]` | prepares *m* entangled qubits that help to measure a check, and tests them |
| `QECCircuit[code, "PauliMeasurement"[pauli]]` | measures one Pauli operator with these qubits |
| `QECCircuit[code, "SteaneCorrection"]` | measures all checks of a CSS code with encoded extra qubits |
| `QECCircuit[code, "TransversalGate"[gate]]` | applies a gate to every qubit of a block |
| `QECCircuit[code, "FaultTolerant"[gates]]` | translates a whole circuit into one on encoded qubits |
| `QECCircuit[code, "ExtendedRectangle"[location]]` | one encoded operation with the corrections before and after it, used to prove a threshold |

Load the package as in the first tech note:

```wl
repo = "/path/to/QuantumFramework";
PacletDirectoryLoad[FileNameJoin[{repo, "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Get[FileNameJoin[{repo, "OngoingProjects", "QEC", "QECCore", "QECCore.wl"}]];
```

Two codes serve as examples. Both have distance 3. Only the Steane code is a CSS code, that is, its checks contain only $X$ or only $Z$:

```wl
steane = QECCode["SteaneCode"];
five = QECCode["5QubitCode"];
{steane["CSSQ"], five["CSSQ"]}
```

```text
{True, False}
```

## Measuring one check

### Entangled extra qubits

To measure a check on $m$ qubits, one extra qubit can visit them one after the other. A $Z$ or $Y$ error on the extra qubit halfway through then spreads to all qubits it visits later.

The remedy is to use $m$ extra qubits, one for each qubit of the check, in the state $(|0\cdots0\rangle+|1\cdots1\rangle)/\sqrt2$. This is called a cat state. No extra qubit then touches more than one qubit of the code.

Each qubit of the cat state controls one factor of the check on its partner in the code. If the check has the value $+1$, the cat state does not change. If it has the value $-1$, the plus sign in the cat state becomes a minus sign. To read this sign, measure $X$ on every qubit of the cat state and multiply the results. The product is the value of the check, and nothing else about the code is learned.

The circuit that prepares a cat state for a check on four qubits:

```wl
cat = QECCircuit["CatState"[4]];
cat["Diagram"]
```

![Four qubits are brought into a cat state. A fifth qubit compares qubits 2 and 3.](img/FaultTolerantGadgets-cat.png)

The first four qubits form the cat state. Preparing it is itself a circuit that can fail, and one faulty CNOT can flip two of its qubits at once. The fifth qubit tests this by comparing two qubits. If they differ, the cat state is not used. In a laboratory one would prepare it again. The package throws the whole run away and tells you which part of the runs is kept. A measurement whose result decides this is called a herald.

These are the patterns of two or more flips that a single fault can leave, and the pair of qubits that is compared:

```wl
{cat["DangerousPatterns"], cat["Pairs"], cat["ChecksCoverQ"]}
```

```text
{{{0, 0, 1, 1}}, {{2, 3}}, True}
```

The only dangerous pattern flips qubits 3 and 4. Flipping all four qubits does not change the cat state, so a flip of qubits 1 and 2 is the same error. Comparing qubits 2 and 3 finds it. `True` says that every dangerous pattern is found.

How many comparisons does a cat state of $m$ qubits need?

```wl
Table[{m, Length[QECCircuit["CatState"[m]]["Pairs"]], QECCircuit["CatState"[m]]["ChecksCoverQ"]}, {m, 2, 7}]
```

```text
{{2, 0, True}, {3, 0, True}, {4, 1, True}, {5, 2, True}, {6, 3, True}, {7, 4, True}}
```

From $m=3$ on, $m-3$ comparisons are enough.

### One fault, at most one error

The circuit that measures the first check of the five-qubit code with cat states:

```wl
measurement = QECCircuit[five, "PauliMeasurement"["XZZXI"]];
{measurement["Repetitions"], measurement["Qubits"], measurement["Measurements"], measurement["Heralds"]}
```

```text
{3, 10, 12, 3}
```

The check is measured three times, because a single result can be wrong. Each time the four qubits of the cat state give four bits, and their parity is one vote. The majority of the three votes is the answer. The circuit uses 10 qubits: five for the code, four for the cat state and one for the comparison. Each repetition has four measurements of cat qubits and one herald.

Now put each Pauli error on one qubit into each step of the circuit in turn, and count the errors on the code in the runs that are kept. An error is counted up to the check itself, which does nothing to the code:

```wl
measurement["DataWeights"]
```

```text
{0, 1}
```

None of them leaves more than one error.

A second question arises when the same circuit measures a logical operator. The result is then a result of the computation, and one error on the code must not change it. `"MeasurementCorrectQ"` asks whether the majority still gives the value for the state without errors, after one fault in the circuit or one error that was already on the code:

```wl
measurement["MeasurementCorrectQ"]
```

```text
False
```

It does not. The majority protects against faults of the extra qubits. An error that was already on the code can reverse all three results alike, and then the majority is reversed too.

The remedy is to correct the code after each repetition. For a CSS code, the correction described in the next section can be put in:

```wl
corrected = QECCircuit[steane, "PauliMeasurement"["IIIXXXX"], "ErrorCorrection" -> "Steane"];
{corrected["MeasurementCorrectQ"], corrected["Qubits"], corrected["Depth"]}
```

```text
{True, 19, 77}
```

Now it is. The circuit takes 77 time steps and 19 qubits: seven for the code, five for the cat state and its test, and seven for the correction. The answer `True` takes for granted that the seven qubits of the correction are prepared without error. The next section shows how a test makes them reliable.

### The effect on the failure rate

`QECLogicalErrorRate` uses cat states for all checks if you set `"Extraction" -> "Transversal"`. Each check is then measured once in every round. The decision uses all rounds together. One wrong result does no harm here, because a last round without errors follows, as in the first tech note. Runs in which a herald reports a failed cat state are thrown away. For the five-qubit code, with every gate, reset and measurement failing with probability 1/1000:

```wl
KeyTake[N[QECLogicalErrorRate[five, "Circuit"[1/1000], All, "Rounds" -> 1, "Extraction" -> #]], {"Rate", "Acceptance"}] & /@ {"BareAncilla", "Transversal"}
```

```text
{<|"Rate" -> 0.002925201967599146, "Acceptance" -> 1.|>, <|"Rate" -> 0.0007214537158508886,
  "Acceptance" -> 0.9797115213492601|>}
```

The first line belongs to one extra qubit for each check. With cat states the failure rate is about four times lower, and about 2% of the runs are thrown away. More important is how the rate falls when the noise gets weaker:

```wl
noise = 10^Range[-4, -2, 1/2];
rates = Table[{p, N[QECLogicalErrorRate[five, "Circuit"[Rationalize[N[p], 10^-7]], "Rounds" -> 1, "Extraction" -> e]]},
  {e, {"BareAncilla", "Transversal"}}, {p, noise}];
ListLogLogPlot[rates, Joined -> True, PlotMarkers -> Automatic, PlotLegends -> {"one extra qubit", "cat states"}, AxesLabel -> {"p", "failure rate"}, ImageSize -> 380]
```

![Failure rate of the five-qubit code with noisy gates. With cat states it falls with the second power of p. Near p = 1/100 the simpler circuit is better.](img/FaultTolerantGadgets-rates.png)

With one extra qubit the rate falls in proportion to $p$, because some single faults cannot be corrected. With cat states it falls as $p^2$, because every single fault can be. The larger circuit also has more places that can fail. At $p=1/100$ it is therefore the worse choice.

## Correcting a whole block

### Encoded extra qubits

For a CSS code there is a way to measure all checks at once, found by Steane. Prepare a second block of qubits in the logical state $|+\rangle$. Apply a CNOT from each qubit of the code to its partner in the second block, and measure the second block. Bit flips are copied to the partners and show up in the result. The value of each $Z$ check is the parity of the measured bits on its qubits, so the seven bits give all $Z$ checks together. The logical state is not revealed, because a CNOT does nothing to a target in the state $|+\rangle$. A second step does the same for phase flips, with the second block in the logical state $|0\rangle$, the CNOT gates in the other direction, and a measurement of $X$ on every qubit.

```wl
correction = QECCircuit[steane, "SteaneCorrection"];
{correction["Qubits"], correction["Measurements"], correction["RepetitionsNeeded"]}
```

```text
{14, 14, 1}
```

There are seven qubits for the code and seven for the second block, which is prepared again for the second step. Each step measures seven qubits. One pass is enough, because a faulty CNOT or a wrong result misleads the correction on one qubit only. This holds if the second block was prepared without error.

The code needs separate $X$ and $Z$ checks for this. For the five-qubit code the package refuses:

```wl
QECCircuit[five, "SteaneCorrection"]
```

```text
QECCircuit::steanecss: Steane error correction needs a CSS code, whose stabilizer is generated by products of X alone and products of Z alone; this one is not CSS.
Failure["steanecss", ...]
```

### Testing the encoded qubits

The encoded state of the second block is prepared by a circuit that is not fault tolerant. How many errors can one fault leave on the code after the correction? The answer for each part of the circuit:

```wl
correction["ResidualWeights"]
```

```text
<|"Preparation" -> {0, 1, 2, 3}, "Interaction" -> {0, 1}, "Waits" -> {0, 1, 2, 3}|>
```

A fault in the preparation, or an error on a qubit that waits meanwhile, can leave three errors. The Steane code cannot correct so many. The remedy is as for the cat state: prepare two copies, compare them, and keep one only if no difference is found:

```wl
verified = QECCircuit[steane, "SteaneCorrection", "Ancilla" -> "Verified"];
{verified["Qubits"], verified["ResidualWeights"]}
```

```text
{35, <|"Preparation" -> {0, 1}, "Verification" -> {0, 1}, "Interaction" -> {0, 1}, "Waits" -> {0, 1}|>}
```

Now no single fault leaves more than one error. The price is a circuit on 35 qubits: seven for the code and, for each of the two steps, two copies of seven qubits. All copies are prepared at the same time, so the code does not have to wait.

## Computing on encoded qubits

### Gates applied to every qubit

The simplest fault-tolerant gate acts on each qubit of a block separately. An error then stays on its qubit. Such a gate is called transversal. It is useful only if it maps the code to itself, and then it acts on the logical qubit in a definite way. The package describes this action by what happens to the logical operators. `{"X", 1} -> "Z"` means that the logical $X$ of logical qubit 1 becomes the logical $Z$. The Hadamard gate on all seven qubits of the Steane code:

```wl
steane["LogicalAction", "H"]
```

```text
<|{"X", 1} -> "Z", {"Z", 1} -> "X"|>
```

The logical $X$ and $Z$ are exchanged, so this is the logical Hadamard gate. For the phase gate $S$, with $SXS^\dagger=Y$, the result is less obvious:

```wl
{steane["LogicalAction", "S"], steane["TransversalGate", "S"]["LogicalGate"]}
```

```text
{<|{"X", 1} -> "-Y", {"Z", 1} -> "Z"|>, "Sdg"}
```

The logical $X$ becomes $-Y$ and not $Y$. So $S$ on every qubit gives the logical gate $S^\dagger$, which is written `"Sdg"`.

The sign comes from the seven factors. The logical operators of this code can be written as $\bar X=X^{\otimes7}$ and $\bar Z=Z^{\otimes7}$, and $S$ on every qubit turns $X^{\otimes7}$ into $Y^{\otimes7}$. For one qubit $XZ=-iY$, and the logical $\bar Y$ is defined by the same rule, $\bar X\bar Z=-i\bar Y$. The seven factors together give $\bar X\bar Z=(-iY)^{\otimes7}=i\,Y^{\otimes7}$. Comparing the two gives $Y^{\otimes7}=-\bar Y$.

A Hadamard gate on every qubit of the five-qubit code does not keep the code:

```wl
five["LogicalAction", "H"]
```

```text
Missing["NotTransversal"]
```

How many of the 24 one-qubit gates that map Pauli operators to Pauli operators (the Clifford gates) can be applied in this way?

```wl
{Length[steane["LogicalAction", All]], Length[five["LogicalAction", All]]}
```

```text
{24, 12}
```

The Steane code allows all of them, the five-qubit code half. One that works for the five-qubit code is $S$ followed by $H$, which exchanges $X$, $Y$ and $Z$ in a cycle, up to signs:

```wl
five["LogicalAction", {"S", "H"}]
```

```text
<|{"X", 1} -> "-Y", {"Z", 1} -> "-X"|>
```

Two blocks are connected by a CNOT from each qubit of the first block to its partner in the second. There are now two logical qubits, and `"XX"` is the logical $X$ on both:

```wl
steane["LogicalAction", "CNOT"]
```

```text
<|{"X", 1} -> "XX", {"X", 2} -> "IX", {"Z", 1} -> "ZI", {"Z", 2} -> "ZZ"|>
```

This is the logical CNOT: $X$ on the first logical qubit spreads to both, and $Z$ on the second does.

### A whole circuit

To protect a circuit, replace each qubit by a block, each gate by its encoded version, and correct errors after every step. By default the package prepares the encoded qubits without a test. The circuit is then smaller, but one fault can still leave several errors. For a circuit that is safe against single faults, add the option `"Ancilla" -> "Verified"`. A circuit that prepares two qubits, entangles them and measures them, with the default:

```wl
bell = {"Reset" -> 1, "Reset" -> 2, "H" -> 1, "CNOT" -> {1, 2}, "Measurement" -> 1, "Measurement" -> 2};
protected = QECCircuit[steane, "FaultTolerant"[bell]];
protected["GadgetCounts"]
```

```text
<|"Preparation" -> 2, "ErrorCorrection" -> 6, "Gate" -> 2, "Storage" -> 1, "Measurement" -> 2|>
```

There is one correction for each block after each of the three steps before the measurements. `"Storage"` is the second block waiting while the first undergoes its Hadamard gate. Waiting qubits can suffer errors too, so this counts as a step.

The price is given by three ratios between the new circuit and the original, for the number of places that can fail, the number of qubits, and the number of time steps:

```wl
protected["Overheads"]
```

```text
<|"Size" -> 263, "Qubits" -> 14, "Depth" -> 77/4|>
```

If a logical $S$ is asked for, the circuit applies $S^\dagger$ to every qubit, because that is what gives the logical $S$:

```wl
Union[First /@ QECCircuit[steane, "FaultTolerant"[{"Reset" -> 1, "S" -> 1}]]["GadgetInstructions", "Gate"]]
```

```text
{SuperDagger["S"]}
```

Corrections are not applied as gates in this circuit. They are recorded, and the measurement results are reinterpreted accordingly. This record is called the Pauli frame. `protected["OpenAssumptions"]` lists what the construction takes for granted.

### The gate that is missing

Clifford gates alone are not enough for every quantum computation. One more gate is needed, usually $T=\mathrm{diag}(1,e^{i\pi/4})$. The Steane code does not allow it qubit by qubit, so the package refuses:

```wl
QECCircuit[steane, "FaultTolerant"[{"Reset" -> 1, "T" -> 1}]]
```

```text
QECCircuit::ftgate: The code has no transversal gadget for a logical T. Transversal gates are limited to the Clifford group, and to the Cliffords this code's symmetry admits; code["TransversalGate", All] lists them.
Failure["ftgate", ...]
```

Some other codes do allow $T$ on every qubit, for example the 15-qubit Reed-Muller code. The package does not build such circuits.

`QECCliffordHierarchyLevel` tells how far a gate is from the easy ones. Level 1 are the Pauli gates and level 2 the Clifford gates. A gate of level 3 maps Pauli operators to Clifford gates:

```wl
QECCliffordHierarchyLevel /@ {"X", "H", "T", "Toffoli"}
```

```text
{1, 2, 3, 3}
```

A gate of level 3 such as $T$ can be done with a prepared state. A second block is brought into the logical state $T|+\rangle$ or $T^\dagger|+\rangle$, called a magic state, and tested. A logical CNOT connects it to the block that holds the computation. That block is then measured, and the second block takes over the computation. A Clifford gate that depends on the result completes the gate, $T$ for the first state and $T^\dagger$ for the second. `"FaultTolerant"` does not build this. `QECCircuit[steane, "ExtendedRectangle"["T"]]` does, for the calculation at the end of the next section. The test measures an operator that contains $S$ on every qubit, and on the Steane code this acts as the logical $S^\dagger$, as shown above. So the test always accepts $T^\dagger|+\rangle$, but $T|+\rangle$ only half of the time, and the circuit performs the logical $T^\dagger$:

```wl
QECCircuit[steane, "ExtendedRectangle"["T"]]["LogicalGate"]
```

```text
SuperDagger["T"]
```

A logical $S$ after it gives $T$, because $S\,T^\dagger=T$.

## A lower bound on the threshold

### Why a threshold exists

Encode every qubit of a code again with the same code, and repeat this. The construction is called concatenation. If one level fails with probability at most $Cp^2$, two levels fail with probability at most $C(Cp^2)^2$, and so on. The failure rate falls very fast if $p<1/C$. So $1/C$ is a lower bound on the threshold.

To find $C$, count the pairs of faults that can do harm. The count is made for one encoded operation together with the corrections before and after it. The correction before belongs to it, because one fault there and one in the operation can together leave two errors, more than the code corrects. This piece of circuit is called an extended rectangle. For the CNOT gate of the Steane code, with `EC` for error correction:

```wl
rectangle = QECCircuit[steane, "ExtendedRectangle"["CNOT"]];
{rectangle["Parts"], rectangle["Locations"], rectangle["LocationCounts"]}
```

```text
{<|"LeadingEC" -> 292, "Gate" -> 7, "TrailingEC" -> 292|>, 779,
 <|"Measurement" -> 112, "OneQubitGate" -> 104, "Preparation" -> 112, "TwoQubitGate" -> 263, "Wait" -> 188|>}
```

The piece has 779 places that can fail. The first list counts the gates, preparations and measurements in each part, 591 together. The other 188 places are qubits that wait. All encoded extra qubits in it are tested, as above.

### Counting harmful faults

Try every single place and every pair of places, with every Pauli error on each. A place or pair is called malignant if some of these errors make the logical operation wrong in a run that is kept:

```wl
{rectangle["MalignantSingles"], rectangle["MalignantPairs"], Binomial[779, 2]}
```

```text
{0, 79043, 303031}
```

No single fault does harm, so the circuit is fault tolerant. Of about 300,000 pairs, about a quarter can.

Without the test of the encoded extra qubits, which is the option `"Ancilla" -> "Encoder"`, this is different. Here for the Hadamard gate:

```wl
QECCircuit[steane, "ExtendedRectangle"["H"], "Ancilla" -> "Encoder"]["FaultToleranceCheck"]
```

```text
<|"Status" -> "Violated", "MalignantSingles" -> 42, "Witness" -> <|"Index" -> 114, "Type" -> "Preparation"|>,
 "Obligations" -> {}|>
```

There are 42 places at which one fault alone does harm. `"Witness"` names one of them, number 114 in the list of places, where a qubit is prepared. `"Obligations"` would list conditions that could not be checked. The failure rate is then proportional to $p$, and no threshold follows.

### The bound

If each place fails with probability $p$, a given pair fails with probability $p^2$. So the harmful pairs together contribute at most $79043\,p^2$ to the failure of the logical CNOT. Taking this number as the $C$ of the argument above gives a first estimate, $1/C\approx1.27\times10^{-5}$.

`QECThreshold` with a code and no noise model makes this count for every operation and takes the worst. It uses no random runs. It also counts every set of three places as harmful. Only runs that pass all tests are kept, so the probability of harm is divided by the probability of passing. A test is surely passed if nothing fails in its preparation. With 58 places this has a probability of at least $1-58p$, and the CNOT rectangle has 8 such tests:

```wl
{rectangle["Verifications"], rectangle["PreparationLocations"]}
```

```text
{8, 58}
```

So the logical CNOT fails with probability at most

$$\epsilon(p)=\frac{79043\,p^2+\binom{779}{3}\,p^3}{(1-58\,p)^8}.$$

The bound is the value at which $\epsilon(p)=p$. `QECThreshold` calculates it:

```wl
threshold = QECThreshold[steane, All];
{N[threshold["Value"]], threshold["Worst"]}
```

```text
{0.000012425288228328193, "CNOT"}
```

The CNOT gate sets the value. For each operation, the same calculation gives the error rate at which the upper limit $\epsilon(p)$ equals $p$. Below this rate the encoded operation fails less often than the bare one:

```wl
N[#FixedPoint] & /@ threshold["ExtendedRectangles"]
```

```text
<|"Preparation" -> 0.0002536682936765879, "Measurement" -> 0.0007254583453076729,
 "Wait" -> 0.000043596612293595065, "H" -> 0.00003757356582429146, "S" -> 0.00002676789098673081,
 "CNOT" -> 0.000012425288228328193|>
```

This is a lower bound from counting, under an assumption given below, not an estimate from simulated runs. The errors at the failed places may be the worst possible ones. The bound belongs to this protocol and this circuit, and other protocols can tolerate far more. Simulations of the surface code give thresholds between about 0.5% and 1%, several hundred times higher. For a circuit of the same kind with further optimizations, Gottesman's book gives $2.7\times10^{-5}$.

The proof needs one more step, which the package takes for granted:

```wl
Column[threshold["OpenAssumptions"]]
```

```text
No single fault is malignant in any Clifford exRec of this circuit (checked), which is necessary for the concatenation theorem but not all of it: level reduction (Got26 sec. 14.6) is assumed for this circuit, not checked.
```

"exRec" is short for extended rectangle. That no single fault does harm was checked by trying all cases. Not checked is what the book calls level reduction: an encoded operation whose extended rectangle works correctly can be treated as one gate of the next level, so that the same count can be used again. The book proves this for protocols that meet certain conditions. That this circuit meets them is assumed.

### With all gates, and the cost

With the $T$ gate included, the protocol can perform every quantum computation, and the bound is lower:

```wl
universal = QECThreshold[steane, All, "GateSet" -> "Universal"];
{N[universal["Value"]], universal["Worst"]}
```

```text
{1.907069263920677*^-6, "T"}
```

Here every pair of faults in the circuit of the $T$ gate is counted as harmful, because a Pauli error does not remain one after a $T$ gate, and the count above relies on that. For the same reason it is not checked that single faults in this circuit are harmless. `universal["OpenAssumptions"]` says so.

What does it cost to compute at a tenth of this rate, if the whole computation may fail with probability 1/100? The arguments are the error rate, this probability, and the largest number of levels:

```wl
Normal[Values /@ universal["Resources", N[universal["Value"]]/10, 0.01, 3]]
```

```text
{{0, 52436.48035856521, 1}, {1, 524364.803585652, 852}, {2, 5.243648035856519*^7, 725904},
 {3, 5.243648035856517*^11, 618470208}}
```

Each line gives the number of levels, the number of places in the largest circuit that can be run, and an upper limit for the number of places that replace each original one, 852 for each level. For a million places, one level does not guarantee the 1/100. Two levels do, and each of its places becomes up to about 726,000.

The cost is high, but it answers a question of principle. At a fixed error rate below the threshold, more levels allow longer computations, without limit. With the $T$ gate this rests on two assumptions, level reduction and a $T$ circuit in which no single fault does harm.

## Details and options

### Options of the circuits

| Circuit | Option | Default | Meaning |
|---|---|---|---|
| `"CatState"` | `"Pairs"` | [Automatic]() | the pairs of qubits that are compared |
| | `"Repetitions"` | 1 | how often each pair is compared |
| `"PauliMeasurement"` | `"Pairs"`, `"CatRepetitions"` | [Automatic](), 1 | the same for each cat state |
| | `"ErrorCorrection"` | [None]() | the correction between repetitions; or `"Steane"` |
| `"SteaneCorrection"` | `"Order"` | `"BitFlipFirst"` | which errors are corrected first; or `"PhaseFirst"` |
| | `"Ancilla"` | `"Encoder"` | encoded extra qubits without a test; or `"Verified"` |
| `"TransversalGate"` | `"Blocks"` | [Automatic]() | the total number of blocks |
| `"FaultTolerant"` | `"Order"`, `"Ancilla"` | as for `"SteaneCorrection"` | the same for all corrections |
| `"ExtendedRectangle"` | `"Order"`, `"Ancilla"` | `"BitFlipFirst"`, `"Verified"` | the same for both corrections |

`"PauliMeasurement"[pauli, r]` measures *r* times. The default is $2t+1$ times for a code that corrects *t* errors.

### Gates and places

In `"FaultTolerant"[gates]` the gates are written as for [QuantumCircuitOperator](): `"H" -> 1`, `"CNOT" -> {1, 2}`, with `"Reset" -> j` to prepare qubit *j* and `"Measurement" -> j` to measure it. Each qubit has to be prepared before it is used.

An extended rectangle can be built for `"Preparation"`, `"Measurement"`, `"Wait"`, a one-qubit Clifford gate that the code allows, `"CNOT"` and `"T"`.

### Useful properties

<!-- #| style: DefinitionBox -->
|   |   |
|---|---|
| `"Diagram"`, `"Instructions"`, `"Qubits"`, `"Depth"`, `"GateCounts"` | the circuit and its size |
| `"Heralds"`, `"Measurements"` | the number of measurements that decide whether a run is kept, and of the others |
| `"DataWeights"` | the numbers of errors on the code that a single fault can leave |
| `"MeasurementCorrectQ"` | for `"PauliMeasurement"`, whether the majority is right in spite of the errors that the code can correct |
| `"ResidualWeights"` | the numbers of errors that a single fault can leave on the code after the correction, for each part of `"SteaneCorrection"` |
| `"Readouts"` | for `"FaultTolerant"`, the measurements that together give each logical result |
| `"MalignantSingles"`, `"MalignantPairs"`, `"MalignantPairsByType"` | the harmful faults of an extended rectangle |
| `"FaultToleranceCheck"` | for an extended rectangle, whether a single fault can do harm |
| `"OpenAssumptions"` | what is taken for granted and not checked |

### Limits

- `"SteaneCorrection"`, `"FaultTolerant"` and `"ExtendedRectangle"` need a CSS code. The last two also need exactly one logical qubit in each block.
- The threshold bound is made for codes that correct one error. For a code that corrects more, two faults can defeat the comparison of two copies, and the bound is refused.
- A gate set has a threshold only if the code allows all its gates. Shor's code and the surface code do not allow $H$ and $S$ on every qubit, so they are refused.

## Sources

Most of this follows D. Gottesman, *Surviving as a Quantum Computer in a Classical World* (2026):

| Subject | Place in the book |
|---|---|
| cat states and their test, repeated measurement | sections 12.1.2 to 12.1.5, Theorem 12.1 |
| Steane's correction | section 12.3, Theorem 12.5 |
| transversal gates, and the gates of the 7-qubit code | sections 11.2 to 11.4 |
| circuits on encoded qubits and their price | Definitions 10.4 to 10.6 |
| comparing two copies of an encoded state | section 13.1 |
| the $T$ gate with a prepared state | sections 13.3 and 13.4 |
| extended rectangles and harmful pairs of faults | Definitions 14.2 to 14.7, Theorem 14.1, section 14.5.3 |
| the bound on the threshold, and its cost | sections 14.7.4 and 14.7.5 |

Transversal gates of stabilizer codes are also treated in D. Gottesman, [arXiv:quant-ph/9705052](https://arxiv.org/abs/quant-ph/9705052).