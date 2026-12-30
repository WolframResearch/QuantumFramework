# Matching on Stim's surface-code memory

This checks the package's approximate matching decoder, `{"Matching", "Approximate" -> True}`, on Stim's distance-three rotated Z memory, one and two rounds, with every noise rate at p = 0.003. Run from the repository root, after `../import/check.py` has written its response files:

    wolframscript -file OngoingProjects/QEC/StimCrossCheck/matching/package_side.wls < /dev/null
    python3 OngoingProjects/QEC/StimCrossCheck/matching/check.py

The second command needs Stim and NumPy, not PyMatching, and exits 1 on a mismatch. It checks that the package's matching graph has the same edges, each flipping the same observable, as the graph Stim builds with `decompose_errors=True`. It checks that the package's decision on every detector pattern is a minimum-weight pairing on its own graph, using an exact search over all pairings of the fired detectors, except where two pairings with different observable flips have the same weight. Running the same search on Stim's graph gives the decoder ordinary PyMatching builds, and its exact failure rate is printed beside the PyMatching figure in `Reaudit/experiment.md`.

The edge probabilities of the two graphs differ. The package splits each fault into its X letters and its Z letters, and keeps each part whole. Stim breaks some faults that fire two detectors into two pieces that each run to the boundary, so its graph has less weight on some detector pairs and more on the boundary.
