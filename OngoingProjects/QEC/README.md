# Quantum error correction

The QuantumFramework includes quantum error correction. You choose a code, the noise and how errors are looked for. You get the probability that the correction fails. The error rates can be symbols, and then the answer is an exact formula.

## Try it

Put the location of this repository in the first line:

```wl
repo = "/path/to/QuantumFramework";
PacletDirectoryLoad[FileNameJoin[{repo, "QuantumFramework"}]];
Needs["Wolfram`QuantumFramework`"];
Needs["Wolfram`QuantumFramework`QEC`"];
```

The probability that the five-qubit code fails when each qubit suffers an $X$, $Y$ or $Z$ error with probability $p/3$ each:

```wl
five = QECCode["5QubitCode"];
QECLogicalErrorRate[five, "Depolarizing"[p]]
```

```text
Piecewise[{{10*p^2 - (200*p^3)/9 + (160*p^4)/9 - (128*p^5)/27, p <= 3/4}},
 1 - (10*p^2)/3 + (200*p^3)/27 - (160*p^4)/27 + (128*p^5)/81]
```

The error rate below which this code is better than one unprotected qubit:

```wl
QECPseudothreshold[five, "Depolarizing"[p]]
```

```text
(3 - Sqrt[6])/4
```

The probability of failure when every gate, reset and measurement can fail, for the Steane code and one round of checks:

```wl
N[QECLogicalErrorRate[QECCode["SteaneCode"], "Circuit"[1/1000], "Rounds" -> 1]]
```

```text
0.0014843028161131465
```

Codes for oscillators are included too. Here a qubit is stored in superpositions of 0, 2 and 4 photons. Can the loss of one photon be corrected?

```wl
QECBosonicCode["Binomial"[1, 1]]["CorrectableQ", "Loss"[1]]
```

```text
True
```

## Read more

- [Quantum Error Correction](docs/Tutorials/StabilizerCodes.md): the main tutorial. Start here.
- [Fault-Tolerant Circuits](docs/Tutorials/FaultTolerantGadgets.md): circuits in which one fault does little harm, and a lower bound on their threshold.
- [How the package works](docs/HowThePackageWorks.md): the rules it is built on, and the file that holds each.

## Where things are

The package is in [`QuantumFramework/Kernel/QEC`](../../QuantumFramework/Kernel/QEC) and its tests are in [`Tests/QEC`](../../Tests/QEC). This folder holds the rest:

| Folder | Content |
|---|---|
| `QECCore/` | one file that loads the package, for code that still reads it from here |
| `docs/` | the pages above, and `validate.wls`, which runs their examples and compares the results |
| `StimCrossCheck/` | a comparison with the simulator [Stim](https://github.com/quantumlib/Stim) |
| `verification-artifact/` | a study of the stabilizer simulator of the QuantumFramework against Stim |
| `examples/` | two longer studies as notebooks: the surface code with noisy gates, and a proposal for a toric code |
| `References/` | a list of the sources |

The files `QEC-*.md` are plans and reviews from the development.

## Run the tests

The tests compare the results with matrix calculations, with sums over all errors, and with values from the literature.

They run with the tests of the QuantumFramework. In this folder:

```bash
wolframscript -file ../../Tests/RunTests.wls
```

With a word after it, such as `Noise`, only the test files with this word in their names run. To check a page:

```bash
wolframscript -file docs/validate.wls docs/Tutorials/StabilizerCodes.md
```

## Not included

The noise consists of Pauli errors, independent at different places. Rotations by a small angle and loss of energy are not Pauli errors, so the failure rates of qubit codes do not cover them. The package is not yet part of the installed QuantumFramework, so its functions can still change.