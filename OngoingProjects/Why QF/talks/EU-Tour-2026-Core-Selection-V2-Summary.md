# EU Tour 2026, Core Selection V2: what each example shows

Literature statements were checked against the papers named (titles, abstracts, and for the key ones the full text); where a statement rests only on memory or on a quick search, it says so.

---

## 1. Fastest relaxation at the Zeno exceptional point

**Problem.** A qubit is driven at Rabi frequency Ω, detuned by Δ, while a detector measures σ_z at strength k. Weak measurement damps the Rabi oscillation, and strong measurement freezes the qubit (the Zeno effect). Which measurement strength makes the qubit relax fastest, and what happens to the dynamics at that crossover?

**Core message.** The qubit relaxes fastest where two decay modes of the Lindblad generator merge, at an exceptional point. That point exists only when the detuning is small, |Δ/Ω| ≤ 1/(2√2). Beyond that, a smooth optimum remains.

**What was obtained and shown.** QuantumFramework builds the Liouvillian from the Hamiltonian and the σ_z jump operator. `Reduce` on the discriminant of its characteristic polynomial gives the exact detuning window. Every decay rate is at least Γ exactly when the shifted characteristic polynomial passes the Routh-Hurwitz test; eliminating k with `Reduce` gives a closed form for the peak relaxation rate Γ_max, with three branches:

- the exceptional point itself;
- a corner where the real rate equals the decay rate of the complex pair;
- at large detuning, a smooth maximum.

The fastest rate of all, √(3/2) Ω, comes at the edge of the window, where the two exceptional points merge into one point at which all three decay rates are equal. Because the three rates always add up to 4k, the slowest one cannot be larger than there.

The figure has four columns, for δ = 0, 1/4, 1/(2√2) and 1. The top row plots the discriminant over complex k, with each exceptional point as a dot. The bottom row plots the relaxation rate and the oscillation frequency against real k. On resonance there is a sharp cusp at k = Ω. At small detuning the point splits in two, and at 1/(2√2) the two merge. Beyond that they leave the real axis, the oscillation never stops, and the cusp becomes a smooth hump. The dashed closed-form line touches the numerical peak in every panel.

**So what.** Averaged over the detector's record, continuous σ_z measurement acts on the qubit exactly like pure dephasing at rate 2k. So the result applies to any driven qubit whose coherence decays much faster than its energy:

- spin locking in nuclear magnetic resonance and electron spin resonance;
- Rabi decay in a noisy superconducting or spin qubit;
- Zeno experiments with superconducting qubits, where k is set by the strength of the readout drive.

The physics is the driven Bloch problem Torrey treated in 1949. Its exceptional points are already mapped and measured. Chen and coworkers in the Murch group (Physical Review Letters, 2022) give this qubit's Liouvillian with both energy decay and dephasing, plot the exceptional lines against drive and detuning, and observe the change from oscillating to overdamped decay on a transmon. In the pure-dephasing limit, their two points where three eigenvalues meet sit exactly at the deck's window edge, |Δ/Ω| = 1/(2√2). The idea that relaxation is fastest at such a point is also published: Zhou and coworkers (Physical Review Research, 2023) show it for a decaying three-level system.

What the slide adds is the full closed form for the optimum with dephasing and detuning, including its three branches, obtained exactly from one `Reduce` call instead of a numerical scan. That is a fair claim for a tool, not a new physical effect. Be clear about what the optimum is not. The qubit settles into the maximally mixed state, so "fastest relaxation" means fastest loss of the initial state, not reset or cooling. Sensing near an exceptional point is also not a selling point: Lau and Clerk, and separately Langbein (both 2018), show the noise grows with the signal.

**Next steps.**

- **Add energy decay.** Chen and coworkers already give where the exceptional points sit, so the open part is the closed form for the optimum. The question is whether the fastest relaxation still occurs where three eigenvalues meet once the steady state is no longer maximally mixed.
- **Make the steady state pure.** Zhou and coworkers show that relaxation into a pure state is fastest at the exceptional point. Combining that with this model would give a reset protocol tuned to its optimum, which is a real application.
- **Read the exceptional point off the measurement record.** The noise spectrum of the detector's current is set by the same Liouvillian eigenvalues. Its peaks should merge into one at the exceptional point, which an experiment could see without any extra hardware. Not checked in the literature.
- **Two qubits under a joint measurement**, such as parity, where the exceptional-point structure is larger and the closed-form route is more useful. Not checked in the literature.

---

## 2. Randomized benchmarking: same decay, different spread

**Problem.** In single-qubit randomized benchmarking, the qubit starts in |0⟩, receives m random Clifford gates and then the one Clifford gate that undoes them, and is measured. The same noise follows every gate. That noise is either amplitude damping or a coherent over-rotation, chosen so that both have the same average gate fidelity. Can the survival curve tell them apart?

**Core message.** Averaging over random Clifford gates keeps only the average fidelity of the noise, so both noises decay at exactly the same rate. What separates them is how far single sequences scatter around the mean: a coherent error keeps each run pure, and the random gates then scatter the runs widely.

**What was obtained and shown.** QuantumFramework reads off each noise's action on the Bloch vector, r ↦ Mr + c. Each noise becomes a 4×4 matrix and is averaged over the 24 Clifford gates. `MatrixPower` then gives the mean survival P(m) in closed form for symbolic m. Both results have the shape A p^m + B with the same p = 2F − 1, where F is the average gate fidelity. An interactive view, with the noise strength γ and the noise as controls, has four panels:

- **Survival plot.** The means of 200 random sequences sit on the exact curves. The band showing single-sequence spread is narrow for damping and wide for the over-rotation.
- **One sequence (left sphere).** Ten gates and their undo are drawn gate by gate, with the noise after each gate in red. Under damping each red step pulls the path a little into the ball; under the over-rotation every step stays on the surface.
- **Where the runs end (small spheres).** All 2000 end points at each length are drawn faint and their mean as one solid point. Damping pulls the runs into the ball and toward |0⟩, so they stay close together. The over-rotation keeps every run on the surface and scatters the runs over the whole sphere, so only their average reaches the centre.
- **Side cuts.** Cuts through the ball, for 2000 runs at each of five lengths, show the same thing as histograms.

The two noises also settle at different floors: (1+γ)/2 for damping and 1/2 for the over-rotation.

**So what.** The error per gate that randomized benchmarking reports is an average over all input states. Fault-tolerance thresholds are stated in terms of the worst-case error, and for a coherent error the two can differ by orders of magnitude (Sanders, Wallman and Sanders 2016; Kueng and coworkers 2016). The reported error alone can therefore make a coherent error look much smaller than it is, and the sphere shows why. The two signs in the figure have different value on hardware:

- **The floor is not usable.** It is set by the noise acting after the last gate, which the standard fit treats as part of readout error, and depolarizing noise also gives 1/2.
- **The spread is usable, and it is established theory.** Wallman and Flammia (2014) show that for short sequences the variance between sequences grows with the square of the length for coherent errors, but only linearly for random Pauli errors; depolarizing noise gives none at all. Helsen and coworkers (2019) write the variance in terms of the unitarity of the noise.

A wide spread can also come from slow drift that is constant during one sequence (Ball and coworkers 2016), so it means "coherent within a sequence", not only "miscalibrated pulse". The dedicated measurement of this property is unitarity benchmarking (Wallman, Granade, Harper and Flammia 2015), which measures how long the Bloch vector stays. The sphere on this slide is the picture behind that method.

The value of the slide is that the mechanism is exact and visible. It is not a new result. The practical message for an experimentalist: a wide spread at fixed fidelity means calibrate the control first (amplitude, detuning, phase) before blaming energy relaxation.

**Next steps.**

- **Compute the exact variance for these two noises,** for symbolic m, by averaging two copies over the 24 Clifford gates. This reproduces known theory rather than finding new physics. Its value is showing how tight the published bounds are for these two concrete noises.
- **Run it on IBM's hardware.** IBM removed pulse-level control in February 2025, so the miscalibration has to be a small deliberate rotation gate after each Clifford gate, with the compiler's gate merging turned off. Comparing the spread from the same data with unitarity benchmarking would show whether the spread alone is a reliable diagnostic.
- **Add gate-dependent noise** as an illustration of when the single decay rate stops meaning the average fidelity (Proctor and coworkers 2017; Wallman 2018). This is settled theory, so it belongs in teaching, not research.
- **Add leakage to a third level, or go to two qubits.** Both are standard extensions, and leakage has its own published method (Wood and Gambetta 2018).

---

## 3. Dephasing: the Greenberger-Horne-Zeilinger state gains nothing, squeezing a bounded factor

**Problem.** n qubits measure a frequency ω by Ramsey runs of length t, repeated over a total time T, and each qubit dephases independently at rate γ. Without noise, the Greenberger-Horne-Zeilinger (GHZ) state collects n² times the Fisher information of one qubit, against n times for n unentangled qubits. Once the run length is chosen as well as possible, does the entangled probe still win?

**Core message.** No. Under independent dephasing, the GHZ state and the unentangled probe reach exactly the same best information per unit time, n/(4eγ). Any entangled state, squeezed states included, gains at most a fixed factor, never a factor that grows with n.

**What was obtained and shown.** QuantumFramework evolves one qubit under the Lindblad equation and the quantum Fisher information is computed from the eigenvectors of the evolved state. Under the phase and the dephasing, the GHZ state stays within |0…0⟩ and |1…1⟩, where it behaves as one qubit whose frequency and dephasing rate are both multiplied by n. So the Fisher information for symbolic n comes from one evolved qubit. A table gives, for both probes, the Fisher information, the best run length (1/(4nγ) for GHZ, 1/(4γ) for the unentangled probe) and the best information per unit time; the code checks that the two maxima are equal.

The plot shows information per qubit per unit time against run length, on a log time axis, for GHZ with n = 2, 10 and 100, the unentangled probe, and a one-axis-twisted squeezed state with n = 10. Every GHZ curve reaches the same peak as the unentangled curve, only at a run n times shorter: the GHZ state picks up phase n times faster and loses coherence n times faster, and at the best run length the two cancel. The squeezed curve rises above the unentangled peak but stays below a dotted curve, the large-n bound for any state, which lies a factor e above the unentangled peak. The squeezed state has no closed form, so its Fisher information is computed exactly at n = 10 from the full dephased state of all ten qubits.

**So what.** This is a classic result, not a new one. Huelga and coworkers (1997) showed that the maximally entangled probe and the unentangled probe give the same optimized precision under independent dephasing, and that partly entangled states do better by a constant factor. Escher, de Matos Filho and Davidovich (2011) and Demkowicz-Dobrzański, Kołodyński and Guţă (2012) proved the general bound the dotted line shows. Ulam-Orgikh and Kitagawa (2001) studied squeezing under this noise.

The value of the slide is the exact symbolic-n result from a single evolved qubit, and a clear message for anyone selling entangled sensors (atomic clocks, magnetometers, interferometers): if the noise acts on each particle independently, along the same axis as the signal, and without memory, entanglement buys at most a factor e in Fisher information (√e in precision). Claims of scaling better than the standard limit need one of those three assumptions to fail.

**Next steps.**

- **Noise with memory.** Chin, Huelga and Plenio (2012) showed that with non-Markovian dephasing, entangled states beat unentangled ones with a better scaling in n, though not the noiseless one. The same one-qubit reduction works with a time-dependent dephasing rate, so this is a direct extension.
- **Noise perpendicular to the signal.** Zhou, Zhang, Preskill and Jiang (2018) give the condition under which error correction restores the noiseless scaling. Dephasing along the signal axis, the case on this slide, fails that condition, so error correction cannot help here. Noise perpendicular to the signal passes it, and showing the contrast would make a strong teaching slide.
- **The best state for finite n.** Searching over all probes at n = 10, not only one-axis-twisted ones, would show how close any state comes to the bound.

---

## 4. The quantum approximate optimization algorithm on maximum cut: the exact landscape on graphs with a thousand vertices

**Problem.** Colour the vertices of a graph with two colours so that as many edges as possible join different colours (maximum cut). The quantum approximate optimization algorithm (QAOA) with p layers prepares a state that depends on 2p parameters, γ_k for the cost unitary and θ_k for the mixer in each layer k, and is judged by ⟨H_C⟩, the mean value of the cost Hamiltonian, which counts the cut edges. Tuning the 2p parameters usually means estimating ⟨H_C⟩ from repeated runs of the circuit. For how large a graph, and how many layers, can ⟨H_C⟩ instead be written exactly as a formula in all 2p parameters?

**Core message.** ⟨H_C⟩, the mean value of the cost Hamiltonian, is a sum of one term per edge. In the Heisenberg picture each layer widens Z_iZ_j by one step along the graph, so each edge term depends only on the edge's light cone, the vertices within p steps of it. The size of the exact expression is therefore set by p and by the graph's connectivity near each edge, not by the number of qubits, and with ⟨H_C⟩ exact, tuning the parameters is the maximization of a known function.

**What was obtained and shown.** A first picture states the problem: `FindMaximumCut` gives the maximum cut of the Petersen graph, 12 of its 15 edges, beside a coloring with one vertex switched that cuts 11. The light cone of an edge (1, 2) of the Tutte 12-cage, a 3-regular graph drawn outward from that edge, grows by one ring per layer; beside it, QuantumFramework draws the full QAOA circuit on all 126 vertices of the cage, with the few gates that reach Z₁Z₂ in purple and the many that cancel in grey. Next, ⟨Z₁Z₂⟩ on the Petersen graph is drawn as one circuit: the preparation, Z₁Z₂ inside H_C, and the preparation run backward, with a switch that marks the gates that reach Z₁Z₂ and those that cancel. Then ⟨H_C⟩ is written out in full, term by term, for a ring of 6, the Petersen graph and two random graphs with 1000 vertices, at one and two layers, each beside a drawing of its graph; edges with the same light cone share one term. Last, one interactive view takes graphs from a triangle to a random 3-regular graph with 1000 vertices, with three layers for the small graphs and two for the Petersen graph and the large one. For each it shows ⟨H_C⟩ per edge over the last layer's (γ, θ), the graph with the cut `FindMaximumCut` finds, and the share of that cut QAOA reaches. At one layer the maximum from `Maximize` is an exact algebraic number, 1/2 + √3/9 of the edges for the 1000-vertex graph. Each small graph reaches the cut at the first p where every edge's light cone holds the whole graph, while the Petersen graph and the 1000-vertex graph stay short at two layers. The full circuit of the 1000-vertex graph is too large to draw, so its panel shows the circuit of one edge's light cone.

**So what.** The one-layer score is known in closed form for any graph (Wang, Hadfield, Jiang and Rieffel 2018), and the ring value (2p+1)/(2p+2) is from Farhi, Goldstone and Gutmann (2014). What the slide adds is the landscape itself as an exact symbolic expression in all the parameters, on graphs far too large for a state vector, from code short enough to show, and set against the classical cut on every graph.

Be careful about the application claim. For large graphs, simple classical algorithms beat low-depth QAOA on some graph families (Marwaha 2021, for two layers on high-girth regular graphs). The honest use is parameter setting and verification: the exact landscape gives the best parameters without circuit runs, and tells you whether an optimizer, or a hardware run, reached the ideal expected cut.

**Next steps.**

- **Three layers on the large graph.** One exact expression covers every edge whose three-step light cone is a tree, 1353 of the 1500 edges of the random graph; the other 147 need terms of their own, and with them ⟨H_C⟩ at three layers would be exact on the whole 1000-vertex graph.
- **Four layers.** The tree light cone grows to 62 vertices. Whether its exact edge term can still be computed is a real test of the approach.
- **Add noise.** Running the same landscape through QuantumFramework channels shows how the optimum moves and flattens under realistic gate errors, which is what a hardware user actually faces.
- **Run the best parameters on hardware** and compare the measured cut with the exact value, as a clean benchmark that needs no classical optimizer.

---

## 5. Ramsey and Hahn echo measured on a superconducting qubit

**Problem.** On a superconducting qubit whose Ramsey coherence time T₂* falls far below its limit 2T₁, what destroys the coherence: a frequency that drifts slowly from shot to shot, or noise within each shot? A Hahn echo separates the two: a π pulse halfway through the wait reverses the phase picked up from any frequency that stays fixed during a shot.

**Core message.** On the measured qubit the Ramsey decay is close to Gaussian, the signature of a frequency that is fixed within each shot and changes between shots. One π pulse lengthens coherence several-fold, but it still falls short of 2T₁, so some faster noise remains.

**What was obtained and shown.** A drawing shows the two pulse sequences on one time axis. The live measurement cell (not run in the deck) holds the full code to repeat the experiment on your own account: it connects to the Arbel processor at the Israeli Quantum Computing Center through QUALink, picks the qubit by the same rule, builds the Ramsey program detuned by 1 MHz, the Hahn echo and two readout references from its calibration, each keeping every shot, runs them, and draws the device map coloured by T₂*. Our runs of 20 November 2026 used qubit qB5, chosen because its calibrated T₂* was far below 2T₁; they are saved at a public address, and the analysis always reads them; one changed name in the data cell switches it to your own run, and the measurement cell does nothing until a token is pasted in.

The mean of the shots at each time, measured along the line between the |0⟩ and |1⟩ reference clouds, is the signal, and the decays are fitted with stretched envelopes e^{−(t/T₂*)^β} and e^{−(T/T₂E)^β}. An exponent β near 2 means a frequency fixed within each shot, and β near 1 means noise much faster than the wait. Coherence is the signal in units of the reference half-distance, so the echo points are seen to settle a little below the equal mixture. Two replays, side by side, built from the fitted values, show what happens to the shots on the Bloch sphere inside a run: the Ramsey fan spreads, and the echo's π pulse closes it again. Two more animations, also side by side, show what the averages hide: in the readout plane, turned so |0⟩ sits above |1⟩, the shots always form the two readout clouds and only their weights change; the Ramsey means swing between them and the echo means drift without oscillating. The last panels show the Ramsey fringe with its fit and envelope, and the echo decay against the Ramsey envelope and the limit e^{−T/(2T₁)}.

**So what.** The physics is textbook: Hahn's spin echo (1950), with the multi-pulse extensions of Carr and Purcell (1954) and Meiboom and Gill (1958). A Gaussian Ramsey decay from slow frequency noise is the standard reading. The value of the slide is that it is a real measurement on a real device, analysed in the same environment that models it.

For the device team this is a useful diagnosis: most of qB5's dephasing is slow, so it can be refocused or tracked, and it points to low-frequency sources such as flux noise, two-level defects or frequency drift during the averaging. A gap to 2T₁ remaining after the echo means part of the noise is faster than the echo can cancel. Do not over-read one fit: a single qubit on a single day says nothing about the device as a whole.

**Next steps.**

- **Carr-Purcell-Meiboom-Gill with N pulses,** which the deck itself names. Each pulse count filters a different band of the noise spectrum, so a series of N maps out the noise spectrum. Bylander and coworkers (2011) did exactly this on a flux qubit, and it is the standard next measurement.
- **Repeat over hours** to see whether the qubit frequency drifts, which would confirm the shot-to-shot reading directly.
- **Model the decays from a noise spectrum** in QuantumFramework (for example 1/f noise plus a white part) and fit the Ramsey and echo curves together, rather than fitting each envelope separately.
- **Compare qubits across the device map,** to see whether the Gaussian decay is a property of qB5 or of the whole chip.

---

## 6. A thousand-qubit GHZ state: entanglement entropy as a rank over the two-element field

**Problem.** A thousand qubits are in a GHZ state or in a one-dimensional cluster state. How much entanglement separates k of them from the rest, when the k qubits form a block and when they are scattered?

**Core message.** For stabilizer states the entanglement entropy is a matrix rank over the two-element field, so it is computed from the stabilizer table without ever forming the 2^{1000} amplitudes. The GHZ state carries exactly one bit across every cut. The cluster state carries one bit across a block boundary but much more across a scattered cut, so its entanglement depends on the shape of the cut, not only its size.

**What was obtained and shown.** For n = 20, an interactive view shades the subset A, draws the graph that generates each state (a star for GHZ, a chain for the cluster state), colours the edges that cross the cut, and prints the entropy. In the star every crossing edge ends on qubit 1, so all crossing edges together count once. In the chain a block is crossed by one edge, while a scattered set is crossed by many separate edges, and most of them add to the entropy.

For n = 1000, both states are held as stabilizer tables and the entropy is evaluated for k = 50, 100, …, 950, for a block and for one random set at each k. On a log plot the GHZ entropy is flat at one bit for both cut types. For the cluster state it is flat at one bit for blocks and grows with k for scattered sets.

**So what.** The formula is known: Fattal and coworkers (2004) gave the entropy of stabilizer states, and Hein, Eisert and Briegel (2004) showed that for graph states it is the rank of the block of the adjacency matrix that joins A to the rest, which is exactly the star-versus-chain picture. Simulating stabilizer states at this size is routine: Aaronson and Gottesman (2004) made it polynomial, and Gidney's Stim (2021) handles millions of qubits. So the thousand qubits are not the point. The point is that the same call that gives the entropy of a small dense state gives it for a stabilizer table of any size.

Applications: entanglement across a cut is what a circuit-cutting or distributed computation must pay for, and the cut-rank of a graph state is a resource measure in measurement-based computing.

**Next steps.**

- **Add a few non-Clifford gates.** The state stops being a stabilizer state, the entropy is no longer a single rank, and how fast it can still be computed is a live question.
- **Mixed stabilizer states and mutual information,** for example after noise or after measuring part of the register, still from ranks.
- **Multi-party measures** for graph states, which Hein, Eisert and Briegel relate to local complementation of the graph, a symbol QuantumFramework already has.

---

## 7. A surface code measured by noisy gates: the exact chance that a round fails

**Problem.** A distance-3 rotated surface code (nine data qubits, eight checks, each with its own ancilla) starts in its code space and is measured by one round of a circuit in which every controlled-NOT fails with probability p_C, every readout with probability p_M, and every qubit that waits through a time step with probability p_I. A round fails when the decoder leaves the logical qubit flipped or refuses the detector pattern. What is the exact probability ε_L that a round fails, and is every single fault still corrected?

**Core message.** The failure probability ε_L is exact in p_C, p_M and p_I, with no linear term, so every single fault is corrected. Expanded in p its coefficients alternate in sign and cancel, so the slide writes it in u = 1 − 16p_C/15, v = 1 − 2p_M and w = 1 − 4p_I/3, one variable per kind of location, where 2^18 ε_L has whole-number coefficients. Waiting dominates the two-fault terms, because the package's circuit measures the checks largely one after another. A decoder that also recognises pairs of faults fails several times less often, and the point where the code starts to help moves to a larger p. Both crossing points are roots of the exact formula, not fits. With the waiting errors switched off both rise more than tenfold, and most of the first decoder's two-fault failures are refused patterns, which the second decoder turns into corrections.

**What was obtained and shown.** The first figure shows the check matrix, the lattice with the logical operators, and the full circuit, which `QECSyndromeCircuit` builds with H on each X check's data qubits and runs in 18 time steps, against about 8 for the four-layer circuit used on hardware. Because the circuit is Clifford, a stabilizer simulation propagates each possible fault through it and records which detectors it fires and whether it flips the logical qubit. The logical operators are not measured, since X̄ and Z̄ anticommute; each fault's effect on them is computed from the circuit. A table counts the faults by the number of detectors they fire. The code confirms that no fault that fires nothing flips the logical qubit, and that no two faults with the same detector pattern flip different logical operators. That is the condition for the circuit to keep distance 3.

Two decoders read the detectors: one knows every single fault, the other also every pair. Because faults at different locations are independent and their effects add bit by bit, a Walsh-Hadamard transform over the 18 bits (16 detectors and the two logical flips) turns the failure probability into a sum of products with one factor per fault location. That gives the exact formula. A log-log plot shows both decoders' failure probabilities against p (with p_C = p_M = p_I = p) and the line ε_L = p. A `Series` expansion gives the leading terms with whole-number coefficients that count the pairs of faults that make each decoder fail. The pair decoder has no p_M² term, because every pattern two wrong readings make is recognised and given no logical correction.

**So what.** Low-distance surface codes under gate-level noise are well studied. Tomita and Svore (2014) report a distance-3 threshold-crossing point near 8×10⁻⁴ per round, from Monte Carlo over several rounds with a different noise model. Kukliansky and Lackey (2024) compute exact error enumerators for the distance-3 code, but with noise placed on whole check measurements rather than on individual gates. A quick search did not find this exact gate-level polynomial, but that is not proof that nobody has done it.

The model is optimistic in one specific way, one noisy round followed by a perfect final measurement, and pessimistic in another: the serial circuit makes its qubits wait more than hardware does, which is why its crossing points sit near 10⁻⁴. Do not compare its crossing point with multi-round numbers. The honest value is exactness: Monte Carlo cannot tell a tiny linear term from zero, and an exact polynomial can. For anyone designing a check-measurement circuit, "no linear term" is the direct test that the gate order did not spoil the distance.

**Next steps.**

- **The standard circuit.** H on the X-check ancillas and all checks in four parallel CNOT layers, as planned in `OngoingProjects/QEC/QEC-Next-Steps.md`, section 2; the same exact route then gives a crossing point comparable with published one-round values.
- **A bad gate order.** Change the order of the controlled-NOTs so that one ancilla fault spreads to two data qubits along a logical operator. The prediction is that a linear term appears for the decoder that refuses unknown patterns. That is a sharp, visual test of the method.
- **The optimal decoder for one round.** The same transform gives the probability of every detector pattern for each logical outcome, so the best possible decoder, and its exact failure probability, follow.
- **More rounds.** The transform runs over 2^{d}, where d is the number of detectors, so each added round multiplies the cost by 2^{8}. Two rounds may be feasible, but distance 5 is not, which is the honest limit of the exact route. Kukliansky and Lackey note the same wall.
- **Biased noise,** with dephasing much stronger than bit flips, which changes which faults dominate.

---

## 8. The toric code in a field: four ground states that split only at order h^L

**Problem.** The toric code on an L×L torus (2L² qubits) has four ground states, the code space of two logical qubits. A uniform field −hΣZ_i on every qubit does not commute with the stars. How strongly does it split the four ground states, for any L?

**Core message.** The four ground energies agree order by order below h^L, and at h^L they split as −a_L J(h/J)^L(Z̄₁ + Z̄₂). The order is the code distance, because an anyon pair has to be carried once around the torus. The coefficient is a_L = L·C(2L−2, L−1)/4^(L−1) for every L, which grows like √(L/π), so the leading term of the splitting falls exponentially with the lattice size.

**What was obtained and shown.** The first figure draws `QECCode["Toric"[4]]`, [[32, 2, 4]], twice. On the left the stars are points and the qubits are numbered edges between them: a Z error on one qubit flips the two stars at its ends, and the ring of four stars through it, whose Z string is a logical operator, is the path the pair must travel. On the right the code sits on the torus, with one plaquette, the two anyons, and the Z̄ and X̄ of one logical qubit, which close into loops around the torus's two circles and anticommute. Each drawn element is checked against the code.

The field commutes with every plaquette and with both Z̄, so these are conserved exactly and each ground state sits in its own sector, labelled by Z̄₁ and Z̄₂. Within a sector the common eigenstates of the stars, the 2^(L²−1) sets of an even number of flipped stars, form a basis, and the field makes a hopping problem for anyon pairs on them, and an anyon going around the torus picks up that loop's Z̄. Rayleigh-Schrödinger perturbation theory in exact rationals gives a_2 = 1, a_3 = 9/8 and a_4 = 5/4, the splitting term coloured like the ring; for L = 2 the four sectors are checked against the full 256-state Hamiltonian built from `QECPauli`. a_L is L times the contribution of one ring of L stars, checked against the full sectors for L = 2, 3, 4. `FindSequenceFunction` turns the exact values up to L = 14 into the closed form, and free fermions prove it: the ring is a transverse-field Ising chain, the two sectors differ only in whether the Jordan-Wigner momenta are integer or half-integer multiples of 2π/L, and at order h^L only the e^{±iLk} Fourier terms of |1 + (h/J)e^{ik}| survive the difference, with coefficient binomial(1/2, L). `Asymptotic` gives √(L/π). A log-log plot shows the splitting from numerical diagonalization of the sector Hamiltonians against its exact leading term 4a_L h^L.

**So what.** That a local field splits the toric code's degeneracy only through processes that wind around the torus goes back to Kitaev (2003); Bravyi, Hastings and Michalakis (2010) proved that the splitting is exponentially small in L for general local perturbations. The toric code in a field along Z maps to a transverse-field Ising model (Zarei 2017).

**Next steps.**

- **A tilted field,** with both X and Z parts, which creates both kinds of anyon and no longer reduces to one sector per ground state.
- **Larger fields,** following the splitting toward the known transition of this model near h ≈ 0.33 J (Trebst et al. 2007; value from memory, not looked up).
- **Beyond leading order:** the same free fermions give each ring's full splitting at any h, but in two dimensions loops interact beyond order h^L, so the next corrections need the sector Hamiltonians.

---

## 9. The Affleck-Kennedy-Lieb-Tasaki ring: from a matrix-product state to an exact ground state

**Problem.** A ring of n spin-1 sites is given as a matrix-product state whose bonds carry only two states: one 2×2×3 tensor, repeated on every site, fixes all 3^n amplitudes. Without ever writing those amplitudes out, is it an exact ground state of the Affleck-Kennedy-Lieb-Tasaki (AKLT) Hamiltonian, and how fast do the spin correlations ⟨S^z₁ S^z₁₊ᵣ⟩ decay with distance r?

**Core message.** The Hamiltonian is a sum of projectors, so its energy is never negative, and contracting the network gives exactly zero: the state is an exact ground state. The correlations fall by a factor of three per site, with alternating sign, (4/3)(−1/3)^r on the infinite chain. On a ring the correlation reaching the other way round adds a second term that bends the curve up near r = n/2.

**What was obtained and shown.** From the transfer matrix built from the tensor, the correlation on a ring of any size is derived in closed form for symbolic r and n, and its limit gives the infinite chain. The TensorNetworks paclet then contracts the actual network for rings of 6, 12 and 24 sites: the ring of tensors joined to its mirror ring gives the norm, a projector on one bond gives the energy, and S^z on two sites gives the correlation. An interactive view chooses n and r, draws the energy network and the correlation network, and plots the contracted values on the ring formula and the infinite-chain line. The energy in the plot label is exactly zero for every ring, and the contracted points sit on the ring formula.

**So what.** The physics is textbook: Affleck, Kennedy, Lieb and Tasaki (1987), with the matrix-product form and these correlations in every review (for example Schollwöck 2011). The value is the workflow: a state given by one small tensor, an exact energy check and an exact correlation formula, with the contraction cost growing only linearly in n, so the same code stays exact for rings of hundreds of sites. Applications are teaching symmetry-protected phases, and checking the output of numerical ground-state searches on spin chains against exact values.

**Next steps.**

- **The string order parameter** of den Nijs and Rommelse (1989), which is nonzero for the AKLT state although every ordinary correlation decays. It is a direct change to the same network and is the classic signature of the Haldane phase.
- **The open chain,** whose two free spin-1/2 edge states give a fourfold-degenerate ground state, and the entanglement spectrum, whose degeneracy Pollmann and coworkers (2010) used to identify the phase.
- **Move away from the exact point** toward the Heisenberg chain and find the ground state numerically with the TensorNetworks paclet, using the exact AKLT values as the check at the starting point.

---

## 10. Entanglement held by a pump on an IBM processor: predicted, then measured

**Problem.** Two qubits are in the cluster state when both stabilizers X₁Z₂ and Z₁X₂ equal +1. A third qubit, the ancilla, can drive them there without anyone reading it: it picks up the value of one stabilizer, flips the pair back into the +1 branch when the value is −1, and is reset unread. Each reset carries entropy out of the pair. How much entanglement does this hold on a real processor, and can a model built from the processor's own calibration predict it before the run?

**Core message.** After three pump cycles on IBM's ibm_fez, the fidelity with the cluster state is well above 1/2, which certifies entanglement. The prediction, recorded before the jobs were submitted, gets the ordering of the three measured stabilizers right but is optimistic by far more than the shot noise, so the device loses something the calibration-based model leaves out.

**What was obtained and shown.** The circuits show one pump cycle (two halves, one per stabilizer, each ending with an unread reset) and the three jobs, which differ only in the final rotation that turns one stabilizer, or their product Y₁Y₂, into a two-bit readout. The fidelity is a quarter of one plus the three parities. The submission cell (not run in the deck) holds the full code to repeat the run on your own account: it reads the day's calibration, sends three cycles on qubits 123, 122 and 121 with 4096 shots each, waits for the jobs and collects the counts. That line of qubits had the highest predicted fidelity among the ten best-calibrated lines in the calibration of 11 November 2026; our counts of that day are saved with their calibration at a public address, and the analysis always reads them; one changed name in the data cell switches it to your own counts, and the submission cell sends nothing until a key and CRN are pasted in.

The prediction runs the circuits as IBM compiles them, gate by gate, with QuantumFramework channels for the calibrated noise: depolarizing noise on each gate, amplitude and phase damping while a qubit waits (the pair waits through every reset), a reset that leaves the ancilla excited with probability equal to its readout error, and readout error on the counts. Two bar charts compare the exact cluster state, the prediction and the measurement, for the three parities and for the fidelity, with the line F = 1/2 drawn in.

**So what.** Pumping into an entangled stabilizer state with an ancilla and an unread reset is established: Barreiro and coworkers (2011) did it with trapped ions, including a four-qubit GHZ state, and Lin and coworkers (2013) and Shankar and coworkers (2013) stabilized entanglement with ions and superconducting qubits. Running it on a cloud processor is not new physics. Others have likely done similar runs on IBM hardware, though I did not check.

The value is the method: a prediction from the published calibration, recorded before the run, then compared honestly. The disagreement is the useful result. It says the calibration numbers miss something that matters for repeated reset circuits: crosstalk between neighbouring qubits during the reset, leakage, an imperfect reset, or correlated readout errors are all candidates. For anyone using mid-circuit reset on these processors (error correction, dynamic circuits), that is the practical warning.

**Next steps.**

- **Find the missing noise.** Add the candidates one at a time (always-on coupling to neighbours, leakage, a worse reset) and see which one closes the gap at the measured size. That turns the disagreement into a diagnosis.
- **Fidelity against cycle number.** Running 1 to 10 cycles would show whether the pair settles to a steady state, which is the real claim of a pump, and how fast.
- **Read the ancilla and correct with feedback,** as Andersen and coworkers (2019) did on superconducting qubits, and compare with the unread reset on the same qubits.
- **Three or four qubits,** pumping a GHZ state as Barreiro and coworkers did with ions.

---

## 11. A parametric amplifier across threshold, with no photon cutoff

**Problem.** A single light mode is pumped at twice its frequency, so in the pump's frame it evolves under H = Δ a†a + (g/2)(a†² + a²), with detuning Δ and pump strength g. Below threshold (|g| < Δ) photon pairs are created and taken back, and the state returns to the vacuum periodically. Above threshold (|g| > Δ) pairs accumulate and the photon number grows without bound, so any truncated Fock space must fail. Starting from the vacuum, what is the exact amplitude of finding 2k photons at time t, below, at and above threshold?

**Core message.** The Hamiltonian lies in the su(1,1) algebra, so the evolution can be brought exactly into normal order. On the vacuum only one factor acts, and every amplitude is a single closed-form term for symbolic Δ, g and t. A Fock-space calculation truncated at 3000 photons agrees below and at threshold but fails above it, and a ten times larger cutoff buys only about one more unit of Δt.

**What was obtained and shown.** `BosonicExpOrder` puts the evolution into normal order and `BosonicMatrixElement` takes the amplitudes ⟨2k|U|0⟩. The code checks the result against the known disentangled formula at random points on both sides of threshold. A table gives the vacuum probability and the ratios ⟨2|U|0⟩/⟨0|U|0⟩ and ⟨4|U|0⟩/⟨0|U|0⟩ in the three regimes, with λ = √(Δ² − g²) below threshold and κ = √(g² − Δ²) above.

Three panels plot the probabilities of 0, 2 and 4 photons against Δt for g/Δ = 1/2, 1 and 3/2, as exact lines with the truncated values as markers:

- **Below threshold,** everything is periodic and the truncated values sit on the lines.
- **At threshold,** the vacuum probability falls only as 1/√(1 + Δ²t²), and the truncation still holds.
- **Above threshold,** the mean photon number grows as (g/κ)² sinh²(κt), and the markers leave the lines after Δt ≈ 5.5.

**So what.** The mathematics is classical: the su(1,1) disentangling formulas are in Truax (1985) and Wódkiewicz and Eberly (1985), and this Hamiltonian is the textbook degenerate parametric amplifier. The value of the slide is that the exact route is automatic and needs no cutoff, and it shows plainly where the standard truncated numerics fails and why. That matters to anyone simulating squeezing sources or Josephson parametric amplifiers near threshold.

One caution for the talk: the unbounded growth above threshold is a property of this lossless, linear model. A real amplifier saturates through pump depletion, loss and Kerr nonlinearity, so the exact solution above threshold describes the early-time instability, not the device's steady state.

**Next steps.**

- **Add loss.** With a damping term the dynamics stays quadratic, so it remains exactly solvable (as a Gaussian state through its covariance matrix), and it gives the real threshold condition, |g| compared with √(Δ² + loss²).
- **Add a Kerr term.** The algebra no longer closes, the exact route ends, and truncation becomes necessary. Showing exactly where the closed form stops is honest and instructive.
- **The two-mode amplifier,** which uses the same su(1,1) algebra and produces two-mode squeezed light.
- **A time-dependent pump,** where normal ordering still works but the coefficients satisfy differential equations instead of closed forms.

---

## 12. A heralded two-photon phase gate: its best success for every phase

**Problem.** The goal is a nonlinear phase gate on one light mode that multiplies only the two-photon term by a phase, c₀|0⟩ + c₁|1⟩ + c₂|2⟩ → c₀|0⟩ + c₁|1⟩ + e^{iφ}c₂|2⟩. Photons do not interact, but one auxiliary photon and a detector that must count it again can fake the interaction (Knill, Laflamme and Milburn, KLM). With the signal in mode 1, one auxiliary photon in mode 2 and an empty mode 3, keeping only runs where modes 2 and 3 read 1 and 0 again: what is the largest success probability for each phase φ?

**Core message.** The best success with one auxiliary photon reaches the KLM value 1/4 only for the sign flip φ = π, and is lower for every other phase. Small phases are not easier: as φ → 0 the best success stays well below 1, even though the known upper bound for any number of auxiliary photons rises to 1 there.

**What was obtained and shown.** `QuantumInterferometer` gives, with every angle and phase symbolic, the three heralded amplitudes of a network of three beam splitters and a phase shifter. The code proves that only the difference of two beam-splitter phases enters and that each amplitude has the form "signal stays on its path" plus "one signal photon swaps with the auxiliary one". The requirements then reduce to two equations, one fixing the signal's path and one tying the two outer splitters together. Their solution gives the success probability, which is largest for equal outer splitters. KLM's published network, run through the same function, gives exactly 1/4 at φ = π. The plot shows the best success against φ, with the KLM point marked.

**So what.** At φ = π this agrees with the literature, and the literature makes it stronger. Knill (2003) proved an upper bound of 1/2, and Eisert (2005) proved (3 + cos φ)²/16 for any number of auxiliary photons and modes. That bound equals 1/4 at φ = π, so KLM's network is optimal among all schemes without feedforward, not only among one-photon ones. With one round of feedforward, Scheel and coworkers (2005) reach about 0.272. For other phases, the papers checked (Eisert 2005, Knill 2002 and 2003, Scheel and coworkers 2003) give no curve for one auxiliary photon. Neither did your 17 November literature search on optimal heralded gates. So this curve may be new. Before claiming that, check Uskov and coworkers (2009), which optimizes gates numerically, and a few later numerical-design papers.

Why the network is general: any three-mode interferometer is three beam splitters plus phases, and the omitted phases either act on the auxiliary modes, where they only change a global phase, or merge into the one phase shifter on the signal mode. That is my argument, not a statement from the deck, so state it carefully if challenged.

Applications: photonic quantum computing and photonic simulation need phase gates other than the sign flip, and this curve tells you what one auxiliary photon can buy.

**Next steps.**

- **Two auxiliary photons.** Does the best success at small φ climb toward Eisert's bound? That either closes the gap or shows the bound is loose, which is the open question the deck itself raises.
- **Feedforward,** to see how much of Scheel and coworkers' gain at φ = π carries over to other phases.
- **Confirm novelty** against Uskov and coworkers (2009) and the recent numerical design work before putting "new" on a slide.

---

## 13. Continuous syndrome tracking: four numbers are the whole quantum answer

**Problem.** Three qubits carry the bit-flip code, and each qubit flips at rate γ. The stabilizers Z₁Z₂ and Z₂Z₃ are measured weakly and continuously at rate κ, by detectors of efficiency η. Do four numbers, the probabilities of the four syndromes, follow the two noisy records exactly, whatever coherences the three-qubit state carries?

**Core message.** Yes. Every term of the stochastic master equation maps the four syndrome projectors onto combinations of themselves, so the four probabilities obey a closed equation for any flip rate, measurement rate and detector efficiency. The simple classical filter is the full quantum answer to which syndrome the code is in.

**What was obtained and shown.** The code applies the adjoint of each term (flips, measurement back-action and the record-driven kicks) to the four projectors, checks that nothing is left over, and reads off the closed equation: each probability relaxes toward 1/4 at rate 4γ, plus noise terms driven by the two records. Stepped over a short time, that equation is a filter: relax toward 1/4, weight each syndrome by how likely the new readings are under it, renormalize.

An interactive view, with η and γ/κ as controls, simulates random flips and noisy records. The top panel shades the true syndrome and draws the probability the filter gives it. The middle panel draws all four filter probabilities. The bottom panel draws the largest gap between the filter and the populations of the full 8×8 state driven by the same records, for two time steps. With a perfect detector and rare flips the filter tracks almost perfectly; with a poor detector and frequent flips it rarely settles. The gap to the full state shrinks in proportion to the time step, so it is integration error, not approximation.

**So what.** The closure is known. Mabuchi (2009), building on van Handel and Mabuchi (2005), showed for this code that the syndrome probabilities form a closed set, a classical Wonham filter. Mohseninia and coworkers (2020) used a related filter for always-on parity tracking. The deck adds an explicit detector efficiency, a mechanical closure check that applies to any code and any noise, and the comparison with the full state. Present it as a reproduction with a general test, not as a discovery.

Applications: real-time decoding for continuous parity measurement in superconducting qubits, where a four-number filter is cheap enough to run in the control hardware.

**Next steps.**

- **Codes with non-commuting checks.** For the Bacon-Shor code measured continuously, the checks do not commute (Atalaya, Bahrami, Pryadko and Korotkov 2017, your own paper). Whether the sector probabilities still close is exactly what the same adjoint check answers. My guess is that it fails, which would make a strong contrast slide.
- **Phase errors on the bit-flip code,** which the checks cannot see: test whether closure survives and what the filter misses.
- **Close the loop with feedback** that corrects the flip once the filter is confident, as Ahn, Doherty and Landahl (2002) proposed, and measure the logical lifetime.
- **Detectors with finite bandwidth,** where the record is filtered noise and the simple filter must be extended.

---

## References with DOIs (all looked up)

- Torrey 1949, 10.1103/PHYSREV.76.1059
- Chen et al. 2022, 10.1103/PhysRevLett.128.110402
- Abbasi et al. 2022, 10.1103/PhysRevLett.128.160401
- Zhou et al. 2023, Phys. Rev. Research (DOI not looked up)
- Lau and Clerk 2018, 10.1038/s41467-018-06477-7
- Langbein 2018, 10.1103/PhysRevA.98.023805
- Wallman and Flammia 2014, 10.1088/1367-2630/16/10/103032
- Wallman, Granade, Harper, Flammia 2015, 10.1088/1367-2630/17/11/113020
- Sanders, Wallman, Sanders 2016, 10.1088/1367-2630/18/1/012002
- Kueng et al. 2016, 10.1103/PhysRevLett.117.170502
- Ball et al. 2016, 10.1103/PhysRevA.93.022303
- Helsen et al. 2019, 10.1103/PhysRevA.100.032304
- Proctor et al. 2017, 10.1103/PhysRevLett.119.130502
- Wallman 2018, 10.22331/q-2018-01-29-47
- Wood and Gambetta 2018, 10.1103/PhysRevA.97.032306
- Huelga et al. 1997, 10.1103/PhysRevLett.79.3865
- Escher et al. 2011, 10.1038/nphys1958
- Demkowicz-Dobrzański et al. 2012, 10.1038/ncomms2067
- Ulam-Orgikh and Kitagawa 2001, 10.1007/0-306-47114-0_72
- Chin, Huelga, Plenio 2012, 10.1103/PhysRevLett.109.233601
- Zhou, Zhang, Preskill, Jiang 2018, 10.1038/s41467-017-02510-3
- Farhi, Goldstone, Gutmann 2014, arXiv:1411.4028
- Wang et al. 2018, 10.1103/PhysRevA.97.022304
- Marwaha 2021, 10.22331/Q-2021-04-20-437
- Basso et al. 2022, 10.4230/LIPIcs.TQC.2022.7
- Carr and Purcell 1954, 10.1103/PHYSREV.94.630
- Bylander et al. 2011, 10.1038/NPHYS1994
- Fattal et al. 2004, arXiv:quant-ph/0406168
- Hein, Eisert, Briegel 2004, 10.1103/PhysRevA.69.062311
- Aaronson and Gottesman 2004, 10.1103/PhysRevA.70.052328
- Gidney 2021, 10.22331/q-2021-07-06-497
- Tomita and Svore 2014, 10.1103/PhysRevA.90.062320
- Kukliansky and Lackey 2024, IEEE Trans. Inf. Theory (DOI not looked up)
- Affleck, Kennedy, Lieb, Tasaki 1987, 10.1103/PHYSREVLETT.59.799
- Schollwöck 2011, 10.1016/j.aop.2010.09.012
- den Nijs and Rommelse 1989, 10.1103/PHYSREVB.40.4709
- Pollmann et al. 2010, 10.1103/PhysRevB.81.064439
- Barreiro et al. 2011, 10.1038/nature09801
- Lin et al. 2013, 10.1038/nature12801
- Shankar et al. 2013, 10.1038/nature12802
- Andersen et al. 2019, npj Quantum Information (DOI not looked up)
- Truax 1985, 10.1103/PHYSREVD.31.1988
- Wódkiewicz and Eberly 1985, 10.1364/JOSAB.2.000458
- Knill, Laflamme, Milburn 2001, 10.1038/35051009
- Knill 2003, 10.1103/PhysRevA.68.064303
- Eisert 2005, 10.1103/PhysRevLett.95.040502
- Scheel, Nemoto, Munro, Knight 2003, 10.1103/PhysRevA.68.032310
- Scheel, Munro, Eisert, Nemoto, Kok 2005, 10.1103/PhysRevA.73.034301
- Uskov et al. 2009, 10.1103/PhysRevA.79.042326
- Mabuchi 2009, 10.1088/1367-2630/11/10/105044
- van Handel and Mabuchi 2005, arXiv:quant-ph/0511221
- Mohseninia et al. 2020, 10.22331/Q-2020-11-04-358
- Atalaya, Bahrami, Pryadko, Korotkov 2017, 10.1103/PhysRevA.95.032317
- Ahn, Doherty, Landahl 2002, 10.1103/PhysRevA.65.042301

Not checked against a paper, used from general knowledge: Hahn 1950 and Meiboom-Gill 1958 (spin echo and its multi-pulse form).
