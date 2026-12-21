# Writes Stim's generated distance-3 rotated surface-code Z memory for r = 1, 2, 3,
# every noise channel at the marker rate 0.003, and lists the instructions each uses.
import pathlib, stim
here = pathlib.Path(__file__).parent
for r in (1, 2, 3):
    c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=r,
        after_clifford_depolarization=0.003, before_round_data_depolarization=0.003,
        before_measure_flip_probability=0.003, after_reset_flip_probability=0.003)
    (here / f"memory-d3-r{r}.stim").write_text(str(c) + "\n")
    names = set()
    def walk(block):
        for inst in block:
            if isinstance(inst, stim.CircuitRepeatBlock):
                names.add("REPEAT"); walk(inst.body_copy())
            else:
                names.add(inst.name)
    walk(c)
    print(r, c.num_detectors, c.num_observables, c.num_measurements, sorted(names))
print("stim", stim.__version__)
