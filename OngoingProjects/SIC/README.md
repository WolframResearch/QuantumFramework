# Exact Weyl–Heisenberg SIC experiments

[Exact Weyl–Heisenberg SICs, magic and negativity (PDF)](paper/ghost-to-sic.pdf) · [LaTeX source](paper/ghost-to-sic.tex) · [Reading guide](paper/README.md) · [Dimension 54](#dimension-54)

The direct search takes a dimension and uses no downloadable vectors. The output describes one orbit, which may differ from the orbit chosen in a numerical catalog. These experiments test a construction in individual dimensions. They do not prove that the algorithm works in every dimension.

## Larger dimensions

All ten witnesses from [Section 10](paper/ghost-to-sic.pdf#page=10) are available here. Each link downloads one gzip-compressed JSON array. Use arbitrary-precision integers when decoding it. The data specify one exact SIC per dimension through modular reconstruction. They are not lists of decimal amplitudes.

| Dimension | Integer witness | Frames | Label representatives | Modulus |
|---:|---|---:|---:|---:|
| 54 | [frames54.json.gz](frames54.json.gz) | 8 | 487 | 5191129^64 |
| 58 | [frames58.json.gz](frames58.json.gz) | 8 | 561 | 119178401^134 |
| 60 | [frames60.json.gz](frames60.json.gz) | 8 | 601 | 133831921^119 |
| 64 | [frames64.json.gz](frames64.json.gz) | 8 | 683 | 122645249^119 |
| 66 | [frames66.json.gz](frames66.json.gz) | 12 | 727 | 173225977^127 |
| 68 | [frames68.json.gz](frames68.json.gz) | 8 | 771 | 120992401^123 |
| 69 | [frames69.json.gz](frames69.json.gz) | 16 | 794 | 106078669^120 |
| 70 | [frames70.json.gz](frames70.json.gz) | 10 | 817 | 102790801^128 |
| 72 | [frames72.json.gz](frames72.json.gz) | 8 | 865 | 102941569^134 |
| 75 | [frames75.json.gz](frames75.json.gz) | 16 | 938 | 116866801^143 |

### Replay from this directory

Check the [SHA-256 manifest](SHA256SUMS) for file integrity. For an exact mathematical check, run the Wolfram Language scripts. No paclet or external algebra library is required. For example, run `wolframscript -f verify58.wls 60` for dimension 60. To check the entire set sequentially in a POSIX shell, run

```sh
shasum -a 256 -c SHA256SUMS || exit 1
wolframscript -f verify54.wls || exit 1
for d in 58 60 64 66 68 69 70 72 75; do
    wolframscript -f verify58.wls "$d" || exit 1
done
```

Require exit code zero and a final `PASS verify` followed by the dimension for each run. The nine cyclotomic cases use [verify58.wls](verify58.wls), which defaults to 58. An optional path after the dimension checks a different gzip file against the selected case. Dimension 54 uses [verify54.wls](verify54.wls) and [frames54.wl](frames54.wl). These replays can take several minutes per witness.

### Implementing an independent reader

For the nine cyclotomic cases the array is `[d, p, M, lambda, Q, C, frames]`. Here `M` is the full power of `p`, and `lambda` has order `d` for odd dimensions or `2d` for even dimensions. Coefficients are in ascending order. Each pair `[a,b]` in `Q` encodes $(a+b r)/2$, where $r^2$ is the squarefree part of $(d-3)(d+1)$. Each frame is `[r, u, residues]` at a modular root of the class polynomial. For each nonzero orbit under rotation $(a,b) \mapsto ((d-1)a-b,a)$ and negation, take the lexicographically least pair modulo $d$. Sort these representatives lexicographically to obtain the residue order. Preserve the displacement signs when reducing even-dimensional labels. Sections 2–10 give the reconstruction and the exact lifting bound.

Dimension 54 instead stores `[M, lambda, frames]`. Each frame contains a place, a phase exponent and all 2,916 residues in row-major order, starting with the identity. Section 11 and the [companion appendix](paper/companion54.tex) describe its product grid.

### TypeTheory proofs

The [Lean source](formal/SIC.lean) proves the 81 squared Gram entries of the unnormalized Hesse vectors, the one-row reduction under covariance and separation, and the final norm contradiction under the stated divisibility, faithfulness and height hypotheses. The ten large replays are exact computer-assisted checks. The formal proofs do not establish all their input hypotheses.

With Lean 4.37.0, Wolfram/LeanLink 1.4.0 and WolframInstitute/TypeTheory 0.99.0, run

```sh
cd formal
lake build
wolframscript -f check.wls
```

The [audit](formal/check.wls) imports the proofs, checks for holes and verifies the axiom dependencies. Only the norm lemma uses `propext`. Append an output path ending in `.wxf` to export the environment and recheck it with `"Check" -> True`.

## Dimension 58

The [integer witness](frames58.json.gz) and [standalone checker](verify58.wls) specify one fiducial projector. The calculation uses no external paclet or numerical seed. From the repository root, run

```sh
memcap --cap-gb 1.65 --timeout 1500 -- wolframscript -f OngoingProjects/SIC/verify58.wls
```

Check for a zero exit code, the final line `PASS verify58` and SHA-256 `2262f4ae63958f46c2e6fe21abc7ef7770672e1fcf1eca21efe7f6fb180571c2` for the supplied archive. The checker accepts an alternate gzip witness as its only argument. It checks all 561 label representatives over 112 groups of 30 roots, verifies the physical branch and compares a 711-digit upper bound with a 1,083-digit modulus. Incrementing the first overlap in the first frame by one fails the modular projector check.

The [paper](paper/ghost-to-sic.pdf) gives the reconstruction in Sections 1–8 and compares all ten witnesses in Section 10. Sections 13–15 derive the stabilizer entropies, a strict Wigner negativity bound in odd dimensions and the entanglement negativity across qubit cuts. [Other verified dimensions](#larger-dimensions) use the same standalone cyclotomic checker.

## Reproduce the direct search

From the repository root, use one guarded kernel at a time. On the shared Mac, check memory pressure first. These examples use the local footprint watchdog and a wall-clock timeout.

```sh
sysctl -n kern.memorystatus_vm_pressure_level
memcap --cap-gb 0.85 --timeout 120 -- wolframscript -f OngoingProjects/SIC/benchmark.wls certificate 16 665
memcap --cap-gb 0.85 --timeout 60 -- wolframscript -f OngoingProjects/SIC/benchmark.wls quadratic 9 210
memcap --cap-gb 0.85 --timeout 60 -- wolframscript -f OngoingProjects/SIC/benchmark.wls ghost 151 105
```

For a locally generated WXF certificate, skip the search by passing `verify 17 /path/to/d17.wxf` in place of `certificate 16 665`. Each file stores the exact list `{f, R, T}` as integers and rationals. The dimension is supplied separately. The verifier derives the prime, bound, lift and physical embedding again from the coefficients.

For search runs the last argument sets the precision in decimal digits. Both `certificate` and `quadratic` search, verify the algebraic identities, select a physical embedding and check all nonidentity Weyl overlaps of a numerical projector to an absolute tolerance of 10^-40. A failed stage returns a nonzero exit code. The ghost command only measures the residual of the numerical reciprocal equations. Its output concerns a non-Hermitian rank-one matrix.

The production constructor expands an exact projector into all the measurement operators. For these experiments the benchmark keeps the polynomials and evaluates a single projector. This avoids allocating a tensor with d^4 entries. See [the implementation](../../QuantumFramework/Kernel/SIC.m) and [the certificate tests](../../Tests/SICPOVMCertificates.wlt).

## Direct quadratic reconstruction

The experimental `quadratic` mode accepts dimensions from 4 upward. It fixes the base field to $K=\mathbb Q(\sqrt{(d+1)(d-3)})$ from the outset. The calculation uses one analytic ghost for each wide ideal class of the order of discriminant $(d+1)(d-3)$. It does not read a previous certificate or use the degree-eight recognition step. The motivation for combining the classes comes from the Artin action and the result on unitary conjugates in [Radchenko and Wheeler, Theorem 9 and Proposition 7](https://hexagonmath.org/pdf/2610.00186v1). The certificate checks are independent of the preprint.

1. Enumerate primitive Hirzebruch–Jung periods whose matrix $L$ has trace $d-1$. The digit $k$ denotes the matrix with rows $(k,-1)$ and $(1,0)$. Encode that digit as $k-2$ zeros followed by a one. Cyclic rotations give equivalent periods. Complementation exchanges the two generators by a determinant $-1$ conjugation. Keep a shortest representative per class.
2. Evaluate the double-sine cocycle along three repetitions of the period using [Appleby, Flammia and Kopp, §8.2](https://arxiv.org/abs/2501.03970). Refine each vector. To align each class with the principal labels, take the columns of $B$ to be $u$ and $(L-(d-1)I)u$, choosing $u$ so the determinant is invertible modulo the Weyl period. Then $B L_0=L B$ for the principal matrix $L_0$. Transform the Weyl phases using the same determinant.
3. Pool the labelled trace samples from every class. For class polynomials $R_i$ and interpolation numerators $T_i$, the combined polynomial and numerators are

$$
F = \prod_i R_i, \qquad U = \sum_i T_i\prod_{j\ne i}R_j .
$$

At a simple root of $R_i$ this preserves $U/F'=T_i/R_i'$. Compute the coefficients directly by interpolation in the pooled samples. Duplicate samples are merged only when the accompanying coordinates also agree at search precision. A collision of distinct rows fails the search. Exact verification remains mandatory.

4. Recover each candidate coefficient $\alpha$ by rounding two traces. Let $r$ be the squarefree radicand, $\epsilon=(d-1+\sqrt{(d+1)(d-3)})/2$, and $u=\epsilon^m$. For a conjugate bound $|\alpha'|\le B$, take $u>2\sqrt r B$. The norm of $u$ is one, so the omitted terms $\alpha'/u$ and $-\sqrt r\,\alpha'/u$ have magnitude below one half. For integral $\alpha$, rounding $u\alpha$ and $\sqrt r\,u\alpha$ gives the two integer traces. Solving this two-by-two system recovers the coefficient without lattice reduction. The bound used for $n$ unfolded samples is $4(d+1)n(1+2\lceil\sqrt{d+1}\rceil)^n$. The independent verifier catches incorrect proposals.

5. Evaluate the coefficients at the other real place before rounding them for numerical root selection. The two values of a coefficient can differ by hundreds of orders of magnitude. Use the same split-prime and exact interval checks as the original method.

In dimension 9 the original degrees are 4 and 9. The direct calculation gives degrees 2 and 18. The regression test eliminates the quartic generator independently and compares all 19 polynomial coefficients and 576 numerator coefficients exactly. The lower base degree comes at a cost. Larger combined polynomials can require more precision and substantially longer verification. Limited precision, a poor choice of primitive trace, and the finite prime search can still cause failure.

### Direct results and scope

The direct method passed exact verification at d = 4 through 16, 21 and 25. The package regenerated all 15 coefficient arrays exactly in a separate run. The two largest tests also passed a numerical check of Hermiticity, trace, idempotence and every nonidentity Weyl overlap below 10^-40. Times below are wall-clock seconds on one shared Mac. Search and verification were measured separately before replacing lattice reduction with unit trace rounding. The latter reproduced every coefficient in all 15 archived certificates.

| d | Classes | Search digits | Degree of F | Branches | Split prime | Search (s) | Verify (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 2 | 210 | 18 | 36 | 2521 | 0.28 | 0.13 |
| 21 | 4 | 1070 | 144 | 288 | 39733 | 15.5 | 128 |
| 25 | 2 | 1540 | 200 | 400 | 56501 | 59.1 | 760 |

Dimension 25 uses the field $\mathbb Q(\sqrt{143})$. Its modulus has 3645 decimal digits. Allow a generous timeout for replication, for example

```sh
memcap --cap-gb 0.85 --timeout 1800 -- wolframscript -f OngoingProjects/SIC/benchmark.wls quadratic 25 1540
```

The [QBism catalog summary, p. 94](https://www.physics.umb.edu/Research/QBism/QBism-Picture-Book.pdf#page=94) already lists exact SICs through dimension 28. No claim of a new orbit follows from these checks. [Kopp, §6](https://arxiv.org/abs/1807.05877) uses conjugate polynomials. [Appleby, Flammia and Kopp, §8.4](https://arxiv.org/abs/2501.03970) recover invariants over a ring class field. [Varadarajan, §5](https://arxiv.org/abs/2612.04533) uses one form per wide ideal class and recognizes coefficients over a Hilbert class field. The question for further study is when combining the labelled classes before recognition gives the complete relative norm and all the interpolants over $K$. Exact verification certifies the resulting SIC, but does not establish that identification for arbitrary dimensions.

## Fields of single overlaps

The [quadratic order calculation](classfield/QuadraticOrders.md) gives a degree formula for both parities and includes nonmaximal orders. The squared shift overlap reaches the target degree for the direct certificates in every dimension from 4 through 16. The conductor and Artin kernel checks identify the field for 4 through 10 and 12. The note includes replay commands and describes which conclusions require more than a degree check.

## Dimension 54

The [ray class field calculation](classfield/README.md) gives exact maps from six field generators to the certified grid. In this basis a single off-diagonal projector entry generates the full ray class field of $\mathbb Q(\sqrt{2805})$ at level 108 with both real places. The note includes separate checks for the overlap and its complex square. This is an unreviewed computer-assisted result for this witness.

### Start with the exact certificate

The [companion paper](paper/companion54.tex) includes the proof in its appendix. The exact replay uses Wolfram Language and the integer arrays in [frames54.json.gz](frames54.json.gz). It needs neither a paclet nor the numerical discovery calculation.

The SHA-256 digest of the witness is `a3a5c7b764a601ac1d326cbf9301cbfe482dc88f0a880c75dca2abc71a812bd0`. It encodes eight modular Weyl arrays and the phase and sign choices. The proof uses the prime $5\,191\,129$ to the 64th power, a 430-digit modulus. Under all 72 base embeddings the transported arrays form grids of nine by three points. Bivariate interpolation and integer trace lifting specify an exact projector. After reduction, the common coefficient bound is less than $1.024\times10^{274}$. The appendix explains why this strict inequality proves the required identities.

```sh
memcap --cap-gb 1.4 --timeout 720 -- wolframscript -f OngoingProjects/SIC/verify54.wls
```

The checker reads the compressed witness by default. To check another file, supply its path as the only argument. Both gzip and uncompressed JSON are accepted. Require the final message `PASS verify54`. The [shared frame checks](frames54.wl) also supply the grid for the [field maps](classfield/grid54.wls).

### Analytic starting values

The four periods are $(53),(11,5),(19,2,2),(5,5,2,2)$. The script [seeds54.wls](seeds54.wls) takes an output path and uses the local QuantumFramework sources to compute the four starting vectors and their aligned label matrices. These are inputs to a search. The earlier degree-972 discovery calculation and the product grid may select different physical vectors. Only the product grid is certified here.

## Original single-class results on the shared Mac

The exact verifier passed for every dimension from 5 through 24. This confirms these individual computations. The general construction is experimental and the program can fail at a search or verification step. The default fully expanded measurement range remains 2 through 15 and 19.

| Dimension | Search digits used | Split branches | Prime | Digits in modulus |
|---:|---:|---:|---:|---:|
| 16 | 665 | 256 | 21089 | 775 |
| 17 | 665 | 192 | 15913 | 702 |
| 18 | 665 | 216 | 9829 | 731 |
| 19 | 970 | 216 | 13681 | 848 |
| 20 | 1390 | 384 | 18481 | 1327 |
| 21 | 970 | 288 | 9241 | 706 |
| 22 | 1390 | 240 | 34673 | 1676 |
| 23 | 2400 | 704 | 71209 | 1670 |
| 24 | 1390 | 384 | 24049 | 1512 |

At d = 16 the full benchmark took about 1.1 s to search and 11.2 s to verify. At d = 23 it took 38.4 s to search and 299.5 s to verify. Allow longer timeouts for larger inputs. These times exclude kernel startup. They measure the compact calculation, with no d^4 tensor expansion. For d = 151 the direct ghost calculation at 105 requested digits gave a maximum absolute residual of about 1.4 × 10^-90 in the scaled reciprocal and trace equations. There is no physical d = 151 certificate here.

## Algorithm

1. Use the principal quadratic form and the double-sine formula of [Appleby, Flammia and Kopp, §§1.4 and 8](https://arxiv.org/abs/2501.03970). Two rows of Weyl overlaps determine the diagonal and an adjacent diagonal of the ghost. Successive ratios give the vector. A shared quadrature rule evaluates the sequences of double sines by geometric progression.
2. Follow the parity reduction in [Varadarajan, §§5–6](https://arxiv.org/abs/2612.04533). A real first coordinate leaves 2d−1 real variables. Fit four rows by Gauss–Newton, then check every reciprocal pair. In even dimensions the phases are reduced modulo 2d. Reducing the negative labels modulo d prematurely changes their signs.
3. Interpolate the paired traces, antisymmetric parts and cyclotomic cosines over the orbit of a primitive trace s. With h a symmetric sum of the orbit, write f(h) = 0 and R(h,s) = 0. For an algebraic integer v in Q(h), trace duality gives f′(h)v in Z[h]. This allows a single lattice reduction followed by batched rounding of all coefficient candidates. The current base-field search tries degrees up to eight. Increasing the precision can help with large coefficients. It cannot resolve a repeated primitive trace or a field outside the search.
4. Verify the proposed coefficients exactly, either in the quotient ring for expanded results or modulo a split prime power for the benchmark. The latter requires a monic integral f, algebraic-integral R coefficients, and distinct roots on every fibre modulo p. Check integrality using the characteristic polynomials of multiplication by the coefficients. Lift every pair of roots by Newton iteration. The verifier checks the cyclotomic recurrence, reciprocal norms, self-inverse labels and all independent Weyl coefficients of P²−P after clearing denominators.
5. The proof uses a strict bound B on every complex conjugate of each cleared residual, derived from polynomial root bounds. The residual is integral. If nonzero, its field norm has absolute value at most B^m for field degree m. Since all embeddings split and the residual vanishes modulo p^k at every lift, its norm would be divisible by p^(km). Choosing p^k > B excludes that possibility. A single prime residue or a small numerical error alone would be insufficient.
6. Select a physical embedding by rational root isolation and an interval sign change with nonvanishing derivative. Check the phase and the sign of each antisymmetric part. The resulting exact projector has trace one, is Hermitian and idempotent, and has the required displacement overlaps. The decimal preview is a separate consistency check.

The special constructions for [prime dimensions of the form n²+3](https://arxiv.org/abs/2112.05552) and [dimensions n²+3 = 4p](https://arxiv.org/abs/2403.02872) exploit additional arithmetic structure. Their largest dimensions are poor runtime predictors for the general reconstruction here.
