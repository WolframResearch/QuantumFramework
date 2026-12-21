#!/usr/bin/env python3
"""Compare the exported circuits against Stim.

For every case emitted by emit.wls this reads the .stim source and the .json of
exact rates, samples the circuit with Stim, and checks that each detector's
firing rate and the observable's flip rate agree.

The comparison is exact-versus-sampled: the rates in the JSON are closed-form
values computed by QECDetectorModel, not estimates, so any real disagreement
shows up as a large sigma rather than as noise.

Also runs PyMatching on each exported circuit, which is a second check: a
malformed circuit will not produce a decomposable detector error model.  A case
whose JSON says "decode": "Unsupported" (a code matching cannot decode) skips
that step and says so; any other case requires it, and a decode that cannot run
fails the case.

With the noise removed, every detector and the observable must never fire: the
circuit starts in an eigenstate of every check and of the logical operator it
reads out.  A case's "basis" (default Z) picks the observable column compared:
the products with the logical X operators come first, then those with Z.

The run fails when it finds no case, when a case listed in manifest.json has no
.stim or .json file, or when any case fails.  Marginal rates are a necessary
check, not a sufficient one: they cannot see a wrong joint law of detectors and
observables.

    pip install stim pymatching
    wolframscript -file emit.wls
    python3 check.py [outputDirectory] [shots]
"""
import glob
import json
import os
import sys

import numpy as np
import stim

try:
    import pymatching
except ImportError:                                # a required decode then fails
    pymatching = None

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "out")
SHOTS = int(sys.argv[2]) if len(sys.argv) > 2 else 2_000_000
TOLERANCE_SIGMA = 5.0

failures = 0
cases = sorted(glob.glob(os.path.join(OUT, "*.json")))
cases = [c for c in cases if os.path.basename(c) != "manifest.json"]

manifest_path = os.path.join(OUT, "manifest.json")
if os.path.exists(manifest_path):
    for name in json.load(open(manifest_path)):
        for ext in (".stim", ".json"):
            if not os.path.exists(os.path.join(OUT, name + ext)):
                print(f"missing fixture: {name}{ext}")
                failures += 1

if not cases:
    print(f"no cases in {OUT}")
    failures += 1

print(f"{'case':14s} {'dets':>5s} {'max sigma':>10s} {'obs ours':>10s} {'obs stim':>10s} "
      f"{'obs sigma':>10s} {'MWPM':>10s}")
print("-" * 78)

for path in cases:
    meta = json.load(open(path))
    name = meta["name"]
    circuit = stim.Circuit(open(os.path.join(OUT, name + ".stim")).read())

    assert circuit.num_detectors == meta["detectors"], (
        name, circuit.num_detectors, meta["detectors"])

    dets, obs = circuit.compile_detector_sampler().sample(
        SHOTS, separate_observables=True)

    ours = np.asarray(meta["detectorRates"], dtype=float)
    theirs = dets.mean(axis=0)
    # the standard error of the rate we predict, never below that of one event in
    # the run, so a rate far below 1/SHOTS that Stim never sees is not a failure
    se = np.sqrt(np.maximum(ours * (1 - ours), 1 / SHOTS) / SHOTS)
    sigma = np.abs(ours - theirs) / se

    # The Stim circuit is a single-basis memory experiment, so its one observable is
    # the first column of the half that belongs to its basis.
    our_obs = np.asarray(meta["observableRates"], dtype=float)
    k = len(our_obs) // 2
    our_z = our_obs[0 if meta.get("basis", "Z") == "X" else k]

    ideal = circuit.without_noise().compile_detector_sampler().sample(256, append_observables=True)
    if ideal.any():
        failures += 1
        print(f"    {name}: fires without noise, so it does not start in the code's eigenstate")
    their_obs = obs.mean(axis=0)[0]
    obs_se = np.sqrt(max(our_z * (1 - our_z), 1 / SHOTS) / SHOTS)
    obs_sigma = abs(our_z - their_obs) / obs_se

    decode_failed = False
    if meta.get("decode", "Required") == "Unsupported":
        mwpm_text = f"{'unsupp.':>10s}"
    elif pymatching is None:
        mwpm_text = f"{'no module':>10s}"
        decode_failed = True
    else:
        try:
            matcher = pymatching.Matching.from_detector_error_model(
                circuit.detector_error_model(decompose_errors=True))
            mwpm = (matcher.decode_batch(dets)[:, 0] != obs[:, 0]).mean()
            mwpm_text = f"{mwpm:10.5f}"
        except Exception as exc:                   # noqa: BLE001
            mwpm_text = f"{type(exc).__name__[:10]:>10s}"
            decode_failed = True

    print(f"{name:14s} {circuit.num_detectors:5d} {sigma.max():10.2f} {our_z:10.5f} "
          f"{their_obs:10.5f} {obs_sigma:10.2f} {mwpm_text}")

    if decode_failed:
        failures += 1
        print(f"    required decode failed: {mwpm_text.strip()}")
    if sigma.max() > TOLERANCE_SIGMA or obs_sigma > TOLERANCE_SIGMA:
        failures += 1
        for i, (a, b, s) in enumerate(zip(ours, theirs, sigma)):
            if s > TOLERANCE_SIGMA:
                print(f"    detector {i:3d}: ours {a:.6f}  stim {b:.6f}  sigma {s:.2f}")

print()
print("STATUS", "RED" if failures else "GREEN")
sys.exit(1 if failures else 0)
