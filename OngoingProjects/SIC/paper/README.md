# An exact Weyl–Heisenberg SIC in dimension 58

[Main paper (PDF)](ghost-to-sic.pdf) · [LaTeX source](ghost-to-sic.tex) · [Integer witness](../frames58.json.gz) · [Wolfram Language checker](../verify58.wls)

The paper constructs a fiducial projector in dimension 58, specifies the physical branch by rational intervals and gives the full lifting argument. Section 9 derives its cyclic stabilizer entropy and its qubit–29 entanglement negativity. Section 10 lists the expected verification results. The claim is specific to the supplied witness. Publication priority and orbit inequivalence are open.

[From a ghost to a quantum measurement](companion54.tex) retains the dimension-four example, quadratic reconstruction and the separate dimension-54 proof. Its appendix supplies the equation numbers used in the [field calculation](../classfield/README.md).

Build both documents from this directory using TeX Live with newpx, sourcesanspro and TikZ.

```sh
mkdir -p output/pdf
memcap --cap-gb 1.15 --timeout 90 -- latexmk -pdf -halt-on-error -outdir=output/pdf ghost-to-sic.tex companion54.tex
```

[Check the dimension-58 certificate](../README.md#dimension-58) or [replay the dimension-54 calculation](../README.md#start-with-the-exact-certificate) independently of the typeset documents.
