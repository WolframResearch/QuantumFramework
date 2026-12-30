# QEC object design: four objects in place of fourteen

*Design note, 2026-12-21. A proposal only; no code has changed.*

## The proposal, and the decisions taken

The QEC layer would keep four objects, matching what an error-correction experiment is made of:

- the code, which is the stabilizer group and its logical operators;
- the circuit, which is a noisy Clifford circuit together with its detectors and observables;
- the detector model, which is the exact joint law of the detector and observable bits that the circuit produces;
- the decoder, which is a rule from detector bits to a guessed logical outcome.

Every other public object becomes either a property of one of these or a function that returns a number from them. The calculations already exist and are already shared. The work is moving them under fewer types. Four choices were settled before any code moves.

1. **What to call the circuit object.** I propose `QECCircuit`, which matches `QuantumCircuitOperator` and Stim's `Circuit`. The development roadmap uses "experiment" for the same object. One name has to be chosen.
2. **Whether the noise model stops being an object.** Today `QECNoiseModel` is a separate type. Under this proposal, noise is given as a short description when a circuit is built. `"Depolarizing"[p]` would mean depolarizing noise at rate p on each data qubit with perfect check measurements. `"Circuit"[p]` would mean depolarizing noise at rate p on every gate, reset and measurement. After that, the noise is part of the circuit, as it is in a Stim file. A QF `QuantumChannel` is still accepted wherever it is accepted now.
3. **Whether `QECPauli` stops being public.** Every function already accepts Pauli strings such as `"XZZX"`, and QF already has `QuantumOperator["XZZX"]` and `PauliStabilizer`. `QECPauli` was made public earlier so that the layer would have a Pauli object of its own, like Stim's `PauliString`. Making it internal undoes that choice.
4. **Whether code constructions become forms of `QECCode`.** `QECConcatenate[outer, inner]` would become `QECCode["Concatenated"[outer, inner]]`, in the same way `QECCode["CSS"[hx, hz]]` already works. These were kept as separate functions because concatenation takes two codes equally. Writing it as a property of one code, `code["Concatenate", other]`, makes one code the owner for no physical reason. The proposed form names both codes as arguments, so neither one is the owner.

**Decided 2026-12-21:** the circuit object is `QECCircuit`; the noise model becomes a description; `QECPauli` becomes internal; the code constructions become forms of `QECCode`.

## The physics the objects follow

A QEC experiment is a noisy Clifford circuit. Some sets of its measurement outcomes have a fixed parity when nothing goes wrong. Each such parity is a **detector**. Another set of outcomes gives the logical result, the **observable**. Noise sits at independent **fault locations**. At each location, one of several mutually exclusive Pauli faults may happen. Because the circuit is Clifford, each fault flips a fixed set of detectors and observables. That set is found by pushing the Pauli through the circuit.

Everything the field computes is a function of one object: the joint probability law of the detector and observable bits, written as an exact polynomial in the fault rate p. This law is the **detector model**. A decoder is a rule from detector bits to a guessed observable. Its logical error rate is the probability, under the law, that the guess is wrong. For each detector pattern, the maximum-likelihood decoder guesses the observable value that the law makes more probable, so no decoder does better. Thresholds and pseudothresholds describe how these rates change with p and with code size.

Code-capacity noise is the simplest case. The circuit has no gates, the faults sit on the data qubits, and the checks are measured once without error. Phenomenological noise adds a misread outcome at each check measurement. Circuit-level noise puts faults on every gate, reset and measurement. The standard circuit-level experiment is the **memory experiment**: r noisy rounds of syndrome measurement followed by one noiseless readout.

The circuit and its detector model are related like a `QuantumCircuitOperator` and the `QuantumOperator` it multiplies out to. One is what you run; the other is what it does.

## What the layer has today

There are 47 public symbols: 24 functions, 15 tests of the form `QECCodeQ`, and 8 global limits. Fourteen of the 24 functions are separate object types, each with its own list of properties.

The calculations are already close to what the physics calls for. A single routine pushes faults through a Clifford circuit, and every gadget, the memory experiment and the Stim reader use it. Every detector model is stored the same way: as a list of faults, each with the detectors and observables it flips, its probability and its location. Three routes build that list:

- memory experiments under circuit-level or phenomenological noise;
- code-capacity noise on codes too large to enumerate;
- Stim files.

The exact rate calculations read the list without knowing which route built it.

What is fragmented is the public face.

- **No public object holds "the circuit".** Seven types each hold a circuit: `QECSyndromeCircuit`, `QECCatState`, `QECPauliMeasurement`, `QECErrorCorrection`, `QECExtendedRectangle`, `QECFaultTolerantCircuit` and `QECTransversalGate`. They share their drawing and gate-count properties, but they are seven types.
- **A detector model can be built only for the memory experiment, or from a Stim file.** `QECDetectorModel[code, noise, r]` builds the memory circuit again inside itself, and `QECStimDetectorModel` reads a file. None of the seven circuit types can be passed to either one. That includes `QECSyndromeCircuit`, even though it holds the same memory circuit. So a user who builds a Steane error-correction gadget cannot ask for its detector model or for its logical error rate under a decoder.

## Where every current symbol goes

In the table, `circ` stands for any `QECCircuit`. A Stim file carries numerical noise rates. The reader requires every noise rate in the file to equal one value, the marker, and replaces it with the symbol p. Passing `All` as the last argument of a rate or threshold function returns a report in place of the bare number. For a rate, the report gives the rate, the acceptance probability and the failure probability when heralds post-select. For a threshold, it gives the crossings, the caveats that apply and a plot.

| Now | Becomes | Why |
|---|---|---|
| `QECCode` | `QECCode`, kept | The stabilizer group and its logical operators. |
| `QECConcatenate`, `QECPasteCodes`, `QECRemoveQubit` | `QECCode["Concatenated"[outer, inner]]`, `QECCode["Pasted"[c1, c2, s1, s2]]`, `QECCode["QubitRemoved"[code, q]]` | Each builds a new code from existing codes (decision 4). |
| `QECTransversalGate` | `code["TransversalGate", g]` gives the circuit; `code["LogicalAction", g]` gives what it does to the logical operators | A transversal gate is a property of the code. |
| `QECRegister` | internal; `circ["Blocks"]` on circuits with several code blocks | It only records which qubits belong to which block. |
| `QECPauli` | internal; Pauli operators are passed as strings | Decision 3. |
| `QECSyndromeCircuit` | `QECCircuit[code, noise, r]` | The memory experiment. |
| `QECCatState`, `QECPauliMeasurement`, `QECErrorCorrection`, `QECExtendedRectangle`, `QECFaultTolerantCircuit` | `QECCircuit` built from a named gadget: `QECCircuit["CatState"[m]]` (or `"CatState"[qubits, check]`), `QECCircuit[code, "PauliMeasurement"[P]]` (or `[P, r]`), `QECCircuit[code, "SteaneCorrection"]` (or `"SteaneCorrection"[offset]`), `QECCircuit[code, "ExtendedRectangle"[location]]` and `QECCircuit[code, "FaultTolerant"[gates]]`, each with the options the old function took | Each is a Clifford circuit. A cat state belongs to no code, so its form takes none. Properties that belong to one kind of gadget, such as `"MalignantPairs"`, `"BadProbabilityBound"`, `"Overheads"` and `"OpenAssumptions"`, exist only on circuits built that way, and give `Missing["NotApplicable"]` on other kinds. |
| `QECStimDetectorModel` | `QECCircuit[File[path], marker -> p]`, then `circ["DetectorModel"]` | A Stim file is a circuit, so it is read as one. |
| `QECStim` | `circ["Stim"]` | Writing Stim text is a property of a circuit. |
| `QECNoiseModel` | a description used to build a circuit, such as `"Circuit"[p]` | Decision 2. |
| `QECDetectorModel` | `QECDetectorModel`, kept, made by `circ["DetectorModel"]` | The joint law. Its properties stay. |
| `QECDecoder` | `QECDecoder`, kept, made from a detector model or a code | A rule from detector bits to a guess. |
| `QECLogicalErrorRate` | kept as a function: `QECLogicalErrorRate[circ, dec]`, plus the existing `[code, noise]` shorthand | A number computed from the objects, like `QuantumDistance`. |
| `QECPseudothreshold`, `QECThreshold` | kept as functions that return a number, with `All` for the report | Each is a number about how the rate depends on p, not a thing with behaviour of its own. |
| `QECBosonicCode` | unchanged | Different physics, computed in Fock space, with its own plan. |
| `QECCliffordHierarchyLevel` | unchanged for now | A property of a gate rather than of a code. It belongs in QF eventually. |
| `QECClearCache` and the 8 global limits | unchanged | |
| the 15 tests such as `QECCodeQ` | 4: `QECCodeQ`, `QECCircuitQ`, `QECDetectorModelQ`, `QECDecoderQ` | One per object. |

That leaves 23 public symbols in place of 47, and 4 object types in place of 14.

## How each quantity is computed

Every property comes from one of four calculations, and all four exist today. Three of them serve the detector model:

- GF(2) algebra on the code, which gives distances, logical operators, weight enumerators and correctability;
- pushing faults through the Clifford circuit, which gives what each fault flips;
- combining independent fault locations into the joint law, either exactly as polynomials in p or by sampling.

The fourth is malignant-pair counting for extended rectangles. It judges a gadget correct when an ideal decoder, applied after the gadget, returns the right logical state. This is the Aliferis, Gottesman and Preskill test, and it uses no detectors. It runs on the same fault pushing and is a property only of circuits built as extended rectangles.

QF supplies the rest. `PauliStabilizer` checks noiseless states. For small codes, the dense `QuantumOperator`, `QuantumChannel` and `QuantumMeasurementOperator` give the code's encoder, codespace, syndrome measurement and logical channel.

## What this costs

Most of the work is moving existing code under fewer types and deleting types. It adds no calculations. Two pieces are new.

- **The `QECCircuit` type itself.** It holds the gate list, the detectors and observables as parities of measurement outcomes, and the fault locations. The Stim reader already builds exactly this record internally, so the type gives that record a public name.
- **Detectors for the gadget circuits.** The memory circuit already states which outcome parities are its detectors. The error-correction, cat-state, measurement and fault-tolerant circuits do not. Until each one does, asking for their detector model returns `Missing["NotAvailable"]`. Adding detectors to them is the step that answers a question the layer cannot answer today: the logical error rate of a gadget. It is new work, so it is left out of this restructuring and can be scheduled separately.

Old names keep working for one release. Each gives the same value as its replacement and warns once on first use.

## Order of work, and what must not change

1. Settle the four decisions (done).
2. Add `QECCircuit` over the record the Stim reader builds. Make `QECCircuit[File[...], marker -> p]` and `QECCircuit[code, noise, r]` produce it, and make `circ["DetectorModel"]` call the existing routes. (done: `QECCore/QECCircuit.wl`, tests in `Tests/QECCircuit.wlt`. Both kinds give back exactly the detector model `QECDetectorModel` and `QECStimDetectorModel` give. The memory circuit still states its detectors through the code, not as parities of its own measurement outcomes; a Stim circuit states them itself.)
3. Move the five gadget types under `QECCircuit`, with their properties. (done: `QECCircuit` now has the kinds "CatState", "PauliMeasurement", "SteaneCorrection", "ExtendedRectangle" and "FaultTolerant", each answering every property of its old type with the same value, tested in `Tests/GadgetCircuit.wlt`; the old names return their old objects and warn once per session.)
4. Make `QECTransversalGate` and `QECRegister` into properties, make `QECPauli` internal, and make `QECNoiseModel` a description.
5. Turn `QECPseudothreshold` and `QECThreshold` into functions that return values, and turn the three constructions into `QECCode` forms.
6. Rewrite the three tutorials in `docs/Tutorials/` with the new names.

After every step, the full QEC suite must pass with only names changed in the tests:

```
wolframscript -file ../../Tests/RunTests.wls < /dev/null
```

Run it from `OngoingProjects/QEC`. These results must stay identical:

- for the Steane code under code-capacity depolarizing noise, with maximum-likelihood decoding and only the logical Z readout scored, the logical error rate is `28p²/3` at lowest order;
- the verified Steane measurement extended rectangle has 583 malignant pairs;
- the detector model matches Stim's exactly for the rotated distance-3 surface-code memory at one, two and three rounds;
- for that memory at two rounds and p = 0.003, the best logical error rate any decoder can reach from the detector bits is `0.003989776346887`.

A step that changes any of them is wrong.
