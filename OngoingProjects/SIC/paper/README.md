# Exact Weyl–Heisenberg SICs, magic and negativity

[Main paper (PDF)](ghost-to-sic.pdf) · [LaTeX source](ghost-to-sic.tex) · [Integer witness](../frames58.json.gz) · [Wolfram Language checker](../verify58.wls)

The paper works through dimension 58 in detail and compares ten exact computations. Each section starts on the corresponding page.

| Sections | Results |
|---|---|
| 1–8 | Dimension 58 projector, interpolation, physical branch and norm proof |
| 9–12 | General verification criterion, all ten witnesses, the product grid at 54 and ray class fields |
| 13 | Maximal stabilizer entropy for every positive finite order and the exact order-two gap |
| 14 | Strict Wigner negativity bound for odd-dimensional fiducials, with examples at 3, 69 and 75 |
| 15 | Purities for coprime cuts and exact entanglement negativities at 54, 58, 66 and 70 |
| 16–17 | Replay instructions, smaller examples and scope of the Lean proofs |

[All ten witnesses and standalone checkers](../README.md#larger-dimensions) are available here, together with the [TypeTheory replay](../README.md#typetheory-proofs). The paper makes no claim of publication priority or orbit inequivalence.

[From a ghost to a quantum measurement](companion54.tex) retains the dimension-four example, quadratic reconstruction and the separate dimension-54 proof. Its appendix supplies the equation numbers used in the [field calculation](../classfield/README.md).

Build both documents from this directory using TeX Live with newpx, sourcesanspro and TikZ.

```sh
mkdir -p output/pdf
memcap --cap-gb 1.15 --timeout 90 -- latexmk -pdf -halt-on-error -outdir=output/pdf ghost-to-sic.tex companion54.tex
```

[Check the dimension-58 certificate](../README.md#dimension-58) or [replay the dimension-54 calculation](../README.md#start-with-the-exact-certificate) independently of the typeset documents.
