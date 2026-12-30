# Stim's own surface-code memory, read into the package

`check.py` compares `QECCircuit[File[...], 3/1000 -> p]["DetectorModel"]` with Stim on Stim's generated distance-3 rotated surface-code Z memory over one, two and three rounds, every noise channel at the same rate p. Run it from the repository root with a Python that has Stim:

```
python3 OngoingProjects/QEC/StimCrossCheck/import/check.py
```

It writes the circuits (`generate.py`), computes Stim's side, runs `package_side.wls` for the package's side, and exits with status 1 on any mismatch. What it compares:

1. Every Pauli outcome of every noise location, injected alone into the noiseless circuit: the detectors Stim's simulator fires and whether the observable flips, against the package's propagation of the same fault.
2. The exact joint probability of every pattern of detectors and observable, built on Stim's side from those single-fault responses in integer arithmetic: as polynomials in p for one round, as exact rationals at p = 1/1000 and 3/1000 for one and two rounds.
3. The joint law at p = 0.0005, 0.001, 0.003 and 0.01 against Stim's detector error model convolved in floating point, for one, two and three rounds.
4. Logical failure rates: the optimum at 1/1000 and 3/1000, the decision for one detector pattern, the optimum with the X-check detectors discarded, and the p² coefficients of the frozen and limiting decoders, each against an independent count of single faults and fault pairs.

`out/` holds the intermediate files; the numerical laws are deleted after they are compared.

## Result of the run on 2026-12-21 (Stim 1.15.0)

No mismatches. 453, 880 and 1307 single-fault outcomes (r = 1, 2, 3) agree with Stim one by one; the joint law agrees exactly in all 512 entries as polynomials (r = 1) and in all 512 and 131072 entries as rationals (r = 1, 2); the numerical law agrees with Stim's detector error model to a total variation distance below 2 × 10⁻¹⁴ at every rate for r = 1, 2, 3. The full account is `Physics-work/step1-report.md`.
