# Exact Weyl–Heisenberg SIC experiments

The input is a dimension. The search uses no downloadable vectors. Its output describes one orbit, which may differ from the orbit chosen in a numerical catalog. These experiments test a construction in individual dimensions. They do not prove that the algorithm works in every dimension.

## Reproduce the checks

From the repository root, use one guarded kernel at a time. On the shared Mac, check memory pressure first. These examples use the local footprint watchdog and a wall-clock timeout.

```sh
sysctl -n kern.memorystatus_vm_pressure_level
../qf-networks/memguard.sh 0.75 timeout -k 5 120 wolframscript -f OngoingProjects/SIC/benchmark.wls certificate 16 665
../qf-networks/memguard.sh 0.75 timeout -k 5 60 wolframscript -f OngoingProjects/SIC/benchmark.wls ghost 151 105
```

For a locally generated WXF certificate, skip the search by passing `verify 17 /path/to/d17.wxf` in place of `certificate 16 665`. Each file stores the exact list `{f, R, T}` as integers and rationals. The dimension is supplied separately. The verifier derives the prime, bound, lift and physical embedding again from the coefficients.

For certificate and ghost runs the last argument sets the search precision. The certificate command searches, verifies the algebraic identities, selects a physical embedding and checks all nonidentity Weyl overlaps of a numerical projector to an absolute tolerance of 10^-40. A failed stage returns a nonzero exit code. The ghost command only measures the residual of the numerical reciprocal equations. Its output concerns a non-Hermitian rank-one matrix.

The production constructor expands an exact projector into all the measurement operators. For these experiments the benchmark keeps the polynomials and evaluates a single projector. This avoids allocating a tensor with d^4 entries. See [the implementation](../../QuantumFramework/Kernel/SIC.m) and [the certificate tests](../../Tests/SICPOVMCertificates.wlt).

## Results on the shared Mac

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
