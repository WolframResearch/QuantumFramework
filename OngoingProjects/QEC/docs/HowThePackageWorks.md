# How the package works

This page is for readers who want to check the package or change it. It says which rules of physics and mathematics it is built on, and which file holds each rule. The functions themselves are explained in [Quantum Error Correction](Tutorials/StabilizerCodes.md).

All files are in the folder `QuantumFramework/Kernel/QEC` of this repository.

## Paulis as bits

A Pauli operator on $n$ qubits is stored as $n$ bits $x$, $n$ bits $z$ and a phase: $i^e\prod_q i^{x_qz_q}X^{x_q}Z^{z_q}$. The product of two Paulis adds their bits modulo 2, and bringing the factors into order can change the phase, as in $XZ=-iY$. Two Paulis commute exactly when $x\cdot z'+z\cdot x'$ is even. Most questions about codes therefore become linear algebra over the numbers 0 and 1.

| Question | Calculation | File |
|---|---|---|
| product of Paulis, with its phase | bits add modulo 2; the phase, modulo 4, also counts the exchanges of $X$ and $Z$ | `Pauli.wl` |
| rank, independent generators, membership | row reduction modulo 2 | `GF2.wl` |
| syndrome of an error $(x,z)$ for the check matrix $(H_X,H_Z)$ | $H_Xz+H_Zx$ modulo 2 | `Syndrome.wl` |
| logical operators, distance | operators that commute with all generators and are not products of them | `Structure.wl` |
| number of such operators of each weight | the MacWilliams identity | `WeightEnumerator.wl` |
| what a gate does to a Pauli | one table for each gate, calculated from its matrix | `Gate.wl` |

The code object is in `Code.wl`, the named codes in `Families.wl` and codes made from others in `Constructions.wl`. The generators you type decide which checks are measured. Whether a code is a CSS code depends on the group they generate and not on their form.

## The three steps

Every failure rate comes from the same calculation. It has three steps.

### 1. Carry back

Choose the parities of measurement results that matter: the detectors, the logical operators, and the tests that reject a run. Start with them at the end of the circuit and move back through it. A gate changes a Pauli by its table. A measurement adds the parities that contain its result. A reset removes everything from its qubit. One pass gives, for every place in the circuit and every Pauli error there, the parities that this error flips.

`Circuit.wl` holds this pass and the circuits that measure checks. `Noise.wl` says which errors can occur at each place and with what probability. `DetectorModel.wl` joins the two in the table of faults, the `QECDetectorModel`. Circuits read from Stim's format take the same way (`StimImport.wl`).

### 2. Combine

Let $k$ be a choice of parities. A fault flips the sign $(-1)^{k\cdot v}$ if its flips $v$ contain an odd number of the chosen ones. The errors possible at one place exclude each other, and different places are independent. So the mean value of the sign is a product over places $\ell$:

$$\hat\mu(k)=\prod_\ell\Big(1-2\sum_{v:\,k\cdot v\ \text{odd}}p_\ell(v)\Big).$$

The probability of every record $v$ of $N$ parities follows by a Walsh-Hadamard transform, a sum with signs:

$$\mu(v)=2^{-N}\sum_k(-1)^{k\cdot v}\,\hat\mu(k).$$

Nothing is left out, and the rates may be symbols. This is in `Transform.wl`. With perfect checks the same calculation runs over the errors of the qubits.

Sampled rates need the probabilities for the drawn records only. `Posterior.wl` calculates them one record at a time, and `Memory.wl` runs the experiment.

### 3. Decide

Two errors with the same syndrome have the same effect on the code if their product is in the group of the generators. Errors with the same effect form a class. For each record, the best correction undoes the class with the largest total probability, and the failure rate among kept runs is

$$p_L=1-\frac{\sum_s\max_c\mu(s,c)}{\sum_{s,c}\mu(s,c)},$$

where $s$ runs over the detector records of kept runs and $c$ over the classes. With symbols, the largest term can change with their values. The result is then a formula with one line for each range, or one that contains `Min`.

`ErrorRate.wl` puts the steps together. `Decoder.wl` holds the decisions. `Matching.wl` holds the pairing of detectors, for faults that flip at most two of them. Faults with the same effect are first joined into one, with the probability that an odd number of them occurs. The pairing then finds a most likely set of these.

## What is built on the three steps

| Result | File |
|---|---|
| the rate where a code stops helping | `Pseudothreshold.wl` |
| the rate where the curves of two sizes cross, and the lower bound for concatenated codes | `Threshold.wl` |
| encoded states, recovery, the logical channel and the Knill-Laflamme condition | `Operational.wl` |
| cat states, measurement with them, and Steane's correction | `Cat.wl`, `Measurement.wl`, `ErrorCorrection.wl` |
| gates on encoded qubits, whole circuits, and the $T$ gate | `Transversal.wl`, `Register.wl`, `FaultTolerant.wl`, `Magic.wl` |
| extended rectangles and their harmful faults | `ExRec.wl`, `Malignant.wl` |
| circuits as objects, their size and their drawing | `QECCircuit.wl`, `Gadget.wl` |

`Encoder.wl` finds encoding circuits, `Stim.wl` writes the format of Stim, `CliffordHierarchy.wl` finds the level of a gate, `Cache.wl` keeps finished results, and `Objects.wl` holds what all objects have in common.

Codes for oscillators, `QECBosonicCode`, are separate (`Bosonic.wl`). Their errors, such as the loss of a photon, are not Pauli operators, so the calculation uses the Knill-Laflamme condition directly.

## Rules that every change has to keep

- The same experiment and the same question give the same answer, whichever generators, gate names or order of input describe them.
- A rate is exact or it is an estimate from a stated number of runs. If an exact answer is too large, the function refuses and says what else can be asked.
- The default decision is the best one at the rates of the experiment. Any other is used only when it is named.
- A result that depends on an assumption says so, in `"Caveats"` or `"OpenAssumptions"`.

The tests in the folder `Tests` compare the results with matrix calculations, sums over all errors, and values from the literature. The folder `StimCrossCheck` compares them with the simulator Stim.
