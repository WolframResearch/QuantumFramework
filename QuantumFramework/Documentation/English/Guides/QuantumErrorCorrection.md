---
Template: Guide
Name: QuantumErrorCorrection
Title: Quantum Error Correction
Context: Wolfram`QuantumFramework`
ContextPath: [Wolfram`QuantumFramework`QEC`]
Paclet: Wolfram/QuantumFramework
URI: Wolfram/QuantumFramework/guide/QuantumErrorCorrection
Keywords: [quantum error correction, stabilizer code, syndrome, decoder, logical error rate, fault tolerance, threshold]
RelatedGuides: [WolframQuantumComputationFramework]
RelatedTutorials: [LawsOfErrorCorrection]
---

## Abstract

Encoding, gates, noise, measurement and recovery are maps. Read backwards, each map carries an observable at its output to an observable at its input. Maps in sequence multiply, and maps side by side form a tensor product.

In a fixed circuit of Clifford gates, resets and Pauli measurements, every Pauli observable follows one path back, or becomes zero. With independent Pauli faults its average is the value without noise times one factor for each place where a fault can happen. These averages give the probability of every set of check results together with every logical effect. A decision then chooses the correction for each set of results. The failure rate is the probability that a logical error is left. The tech note [The Laws of Quantum Error Correction](paclet:Wolfram/QuantumFramework/tutorial/LawsOfErrorCorrection) states these laws, with an example for each.

Four objects describe one experiment:

**code → circuit with noise → table of faults → decoder**

If only the data suffers noise and the checks are perfect, the code and the noise are enough, and the two in the middle are not needed. The other functions answer questions about the experiment. Error rates can be symbols, and exact answers are then formulas in them. Load the functions with ``Needs["Wolfram`QuantumFramework`QEC`"]``.

## Functions

### The four objects

- `QECCode` a stabilizer code: the encoding, its checks and its logical operators
- `QECCircuit` the circuit that measures the checks, with its noise, or a circuit whose faults are tested one by one
- `QECDetectorModel` what each fault flips and how probable it is, and from this the probability of every set of results
- `QECDecoder` the decision: the correction for each set of results

### Questions about an experiment

- `QECLogicalErrorRate` the probability that a logical error remains after the correction
- `QECPseudothreshold` the error rate below which a code fails less often than its unprotected reference
- `QECThreshold` an estimate of the threshold from the error rate at which codes of different size fail equally often, or, under stated assumptions, a lower bound from the number of harmful sets of faults

### Beyond stabilizer codes and Clifford gates

- `QECBosonicCode` a code in the states of an oscillator, with its conditions for correcting photon loss and other errors
- `QECCliffordHierarchyLevel` how a gate acts on Pauli operators: level 1 for a Pauli, 2 for any other Clifford gate, 3 for the T gate

### Names, tests and limits

- `$QECCodeNames` ▪ `$QECNoiseNames`
- `QECCodeQ` ▪ `QECCircuitQ` ▪ `QECDetectorModelQ` ▪ `QECDecoderQ`
- `$QECExactDetectorLimit` ▪ `$QECExactEnumerationLimit` ▪ `$QECSymbolicLimit` ▪ `$QECRunLimit` ▪ `$QECStabilizerGroupLimit` ▪ `$QECDenseQubitLimit`
- `QECClearCache` frees the memory of stored results
