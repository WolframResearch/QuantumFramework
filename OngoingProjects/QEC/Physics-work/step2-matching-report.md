# Matching on a circuit read from Stim

The question and the checks planned before the code are in [step2-matching-question.md](step2-matching-question.md).

`dem["LogicalErrorRate", "Matching"]` now works on a model read with `QECStimDetectorModel`. The model keeps, for every outcome, the response of its X letters alone and of its Z letters alone. Matching uses these as the two parts of the fault, as it uses the code's check types for a model built from a code. Each pair of parts adds up to the outcome's own response on one, two and three rounds.

## Against Stim

On one and two rounds the package's graph has the same 23 and 46 edges as Stim's `decompose_errors=True` graph, and each edge flips the same observable. On every detector pattern, the package's decision is a minimum-weight pairing on its own graph, checked by an exact search over all pairings in Python. The exceptions are patterns where two pairings with different observable flips have equal weight: 1 such pattern on one round and 257 on two rounds.

The edge probabilities are not the same as Stim's, and that was not expected. The package keeps the X part of a fault whole. Stim breaks some faults that fire two detectors into two pieces that each run to the boundary. For example, eight two-qubit outcomes fire detectors 2 and 4 on one round. The package puts all eight on that edge, at 8p/15. Stim puts four of them there and the other four on the boundary edges of 2 and of 4.

The same search, run on Stim's graph, reproduces the ordinary-PyMatching rates in Reaudit/experiment.md exactly: 0.002546016492 on one round and 0.004558579545 on two rounds. That table, built without PyMatching, stands for ordinary PyMatching below.

## Failure, exact

Each decoder is frozen, and its failure is a polynomial in the common rate p.

| Decoder | One round: p² | at 0.003 | Two rounds: p² | at 0.003 |
|---|---:|---:|---:|---:|
| Package matching, weights at 1/1000 | 66898/225 | 0.002505877869 | 24146/45 | 0.004463462888 |
| Package matching, weights at 3/1000 | 66898/225 | 0.002505877869 | 13422/25 | 0.004465669838 |
| Ordinary PyMatching (Stim's graph, 3/1000) | 2720/9 | 0.002546016492 | 123476/225 | 0.004558579545 |
| Maximum likelihood at 3/1000 | 65836/225 | 0.002464834274 | 34916/75 | 0.003989776347 |

On two rounds the optimum's p² limit is 11628/25. Package matching exceeds it by 16078/225 in the p² coefficient, and ordinary PyMatching by 18824/225. The package's graph keeps more of each fault's correlation, so its matching fails less than PyMatching's: about 2 % less at 0.003 on two rounds.

The two weight choices for the package's matching differ only in how ties fall.

## Checks run

- The full suite passes 1122 of 1122, including 45 tests in StimImport.wlt.
- `../StimCrossCheck/import/check.py` and `../StimCrossCheck/matching/check.py` both end with no mismatches.
- The audit scripts give 22 and 12 passes and 583 measurement pairs.

The numbers in this report come from [step2b_matching.wls](step2b_matching.wls) and are logged in [step2b_matching.log](step2b_matching.log).

## Open

- The package's matching graph is remembered under the model alone. If the decoder reference rate is changed after a first call, the old graph is still used, so the weights at 3/1000 were taken from the model built at that rate instead. This holds for models built from a code too.
- `QECDecoder[dem]` on an imported model is not yet supported.
