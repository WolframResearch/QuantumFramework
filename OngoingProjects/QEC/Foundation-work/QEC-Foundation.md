# The foundation of quantum error correction in QuantumFramework

## One object

Encoding, gates, noise, measurement and recovery are all physical maps between quantum systems and classical records. We write each one in the Pauli basis, by what it does to observables:

$$\Phi^\dagger(P_b)=\sum_a M_{ba}\,P_a .$$

The $P_a$ are the Hermitian Paulis. A classical bit is a wire on which only $I$ and $Z$ occur, so the parity of a set $a$ of record bits $r$ is the observable $(-1)^{a\cdot r}$. The entries of $M$ may contain symbolic error rates. This is a QuantumFramework channel in the Pauli basis.

## One rule

Maps in sequence multiply as matrices. Maps side by side multiply as Kronecker products. The elementary maps, read backwards on a Pauli $Q$, are:

| Map | What happens to $Q$ |
|---|---|
| Clifford gate | becomes another Pauli, with a sign |
| Reset to $\lvert 0\rangle$ | $I$ and $Z$ become $I$; $X$ and $Y$ become 0 |
| Measurement of $Z$ with result $r$ | $(-1)^{ar}Q$ becomes $Z^aQ$ if $Q$ commutes with $Z$, otherwise 0 |
| Pauli noise, exclusive errors $v$ with probabilities $p_v$ | multiplied by $1-2\sum p_v$, summed over the $v$ that anticommute with $Q$ |
| Stabilizer encoding $V$ with a Clifford logical frame | $V^\dagger QV$: a logical Pauli with a sign, or 0 |

## The central formula

Take a fixed circuit of Clifford gates, resets and Pauli measurements, with Pauli faults sampled without feedback from measurement results: a fault may change a result, but no result changes the probability of a fault. The faults may be correlated with each other. No step above turns one Pauli into a sum, so each Pauli follows a single path backwards. For record parity $a$ and output Pauli $Q$, let $K(a,Q)$ be the observable on the input that they come from. Then, when faults at different locations are independent,

$$K(a,Q)=\hat\nu(a,Q)\;K_0(a,Q),\qquad \hat\nu(a,Q)=\prod_{\text{locations}}\Big(1-2\sum_{v\ \text{flips the path}}p_v\Big).$$

- $K_0$ is the noiseless result: 0, or a Pauli with a sign. It says whether the circuit does what it should, signs included.
- $\hat\nu$ is the effect of independent faults. It is the Fourier transform, over bits, of their probability law. For correlated Pauli faults the transform remains and the product is lost.

Both factors are needed. The noise factor alone cannot certify that the gates and signs are right.

## Example: the three-qubit bit-flip code

Each qubit independently flips with probability $p$, and we write $u=1-2p$. The stabilizer $ZZI$ acquires the factor $u^2$, and so do $IZZ$ and $ZIZ$. The probability that no syndrome fires is therefore $(1+3u^2)/4=1-3p+3p^2$.

Majority vote is the combination $\tfrac12(z_1+z_2+z_3-z_1z_2z_3)$ of the signs $z_i=\pm1$ found by measuring $Z$ on the three qubits. On an encoded state each $Z_i$, and also $Z_1Z_2Z_3$, acts as the logical $Z_L$. The noise multiplies $Z_i$ by $u$ and $Z_1Z_2Z_3$ by $u^3$, so for any encoded input
$$\langle Z_L\rangle_{\rm out}=\tfrac12(3u-u^3)\,\langle Z_L\rangle_{\rm in}.$$
Under ideal recovery, zero or one physical flip leaves no residual error, while two or three flips produce the logical operator $X_L=X_1X_2X_3$. A logical flip with probability $p_L$ multiplies $\langle Z_L\rangle$ by $1-2p_L$. The logical error probability is therefore the same for every input:
$$p_L=\tfrac12\Big(1-\tfrac12(3u-u^3)\Big)=3p^2-2p^3 .$$

## What stands on it

**Code.** For a stabilizer code, the elements of the physical Pauli group that $V$ compresses to $+I$ form the signed stabilizer group $S$. Those with nonzero compression form the normalizer $N(S)$, and $N(S)/S$ acts as the logical Pauli group. The syndrome of a Pauli error lists the generators it anticommutes with. For any code, stabilizer or bosonic, errors $E_a$ are correctable exactly when $V^\dagger E_a^\dagger E_bV=\lambda_{ab}I$.

**Detectors.** The record parities with $K_0=\pm1$ are certain when there is no noise. The process and its allowed inputs fix them. The experiment must state the rest: what the decoder sees, which runs are kept, and which logical quantity is scored.

**Law of the detectors.** If faults $f$ flip $m$ chosen parities by $v=Tf$ over bits, then
$$\mu(v)=2^{-m}\sum_k(-1)^{k\cdot v}\,\hat\nu(T^{\mathsf T}k).$$
With perfect syndrome measurement this is the same formula with faults on the data only.

**Decoding.** Any function of finitely many record bits is a finite sum of parities, as the majority vote shows. So lookup tables, votes and syndrome-dependent corrections give sums of terms of the central formula.

**Correctness for given faults.** Fix the faults $f$. Let $H_f$ be the leading error correction, $R_f$ the gate and the trailing error correction, $D$ ideal decoding and $G$ the intended logical operation. The operation is correct for $f$ when
$$D_{\rm out}\,R_f\,H_f=G\,D_{\rm in}\,H_f$$
as maps on all allowed inputs, including inputs entangled with another system. When runs are discarded, the two sides may differ by an acceptance factor, which must be the same for every logical input and outcome. For a Clifford gate with known ideal action and definite Pauli errors at both boundaries, decode the error on each input block just after the leading correction, propagate those errors through the logical gate, and compare with the decoded output error. Each gadget must also be right, signs included, when there are no faults. A set of locations is malignant if some faults on it, in a run that can be kept, break the equality. A malignant set is a logical failure. It contradicts fault tolerance only if it has at most $t$ locations, where $t$ is the number of errors the code corrects.

**Fault tolerance.** The operation with its leading and trailing error correction is fault tolerant when it is correct for every set of at most $t$ faults, so that no set of $t$ or fewer locations is malignant. This follows from conditions on the separate gadgets. For a gate with $r$ incoming errors in total over its blocks and $s$ faults, whenever $r+s\le t$, decoding the output must give the ideal gate on the decoded input, and each output block must have at most $r+s$ errors. Error correction with $s\le t$ faults must leave at most $s$ errors, whatever came in, and must preserve the logical state when $r+s\le t$. For example, the transversal CNOT meets both gate conditions, although one error on each of its two input blocks can cause a logical failure when $t=1$.

## What kind of answer each quantity is

For a finite circuit with independent faults and fixed rules for deciding and discarding:

| Quantity | In the fault probabilities |
|---|---|
| Joint law, acceptance, probability of failing in a kept run | polynomial |
| Failure rate among kept runs | ratio of polynomials |
| Failure of the best decoder at each rate among a finite family of fixed decoders | piecewise ratio of polynomials |
| Crossing of two different failure curves | root of a polynomial equation |

## What needs more than this

- **Distance:** which physical qubit each Pauli factor acts on.
- **Malignant sets and resource counts:** the circuit step by step, not only its product.
- **Matching:** a graph and weights.
- **Thresholds:** a pseudothreshold needs a reference curve. An asymptotic threshold needs a family of codes and a limit, or a theorem.
- **T gates:** the object and the rule hold, but one Pauli can become a sum of several, so the central formula becomes a sum over paths.
- **Bosonic codes:** the same composition of maps, on a different space.
