"""Step 2 on Stim's d=3 rotated Z memory, one and two rounds: the excess failure of
two matching decoders over the optimum, split into lost information (detectors the
decoder does not use) and lost decoding (the rest), exactly, and the fault pairs
behind each part at order p^2.  Stim and Python only; the decoder tables come from
StimCrossCheck/matching.  Writes step2_split.json and prints a summary."""
import importlib.util, json, pathlib
from collections import defaultdict
from fractions import Fraction
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1] / "StimCrossCheck"
spec = importlib.util.spec_from_file_location("imp", ROOT / "import" / "check.py")
imp = importlib.util.module_from_spec(spec); spec.loader.exec_module(imp)

DATA = {1, 3, 5, 8, 10, 12, 15, 17, 19}
XANC = {2, 11, 16, 25}          # the ancillas that get Hadamards
ZANC = {9, 13, 14, 18}
XDET = {1: [], 2: [4, 6, 9, 11]}
RATES = (Fraction(1, 1000), Fraction(3, 1000))


def role(q):
    return "data" if q in DATA else "X-check ancilla" if q in XANC else "Z-check ancilla"


def kind(loc, pauli):
    """A fault described by where it sits and which letters land on which qubit."""
    if loc["channel"] == "X_ERROR":
        return f"flip on {role(loc['qubits'][0])} (reset or measurement)"
    if loc["channel"] == "DEPOLARIZE1":
        return f"{pauli} on {role(loc['qubits'][0])} (single-qubit step)"
    parts = [f"{l} on {role(q)}" for l, q in zip(pauli, loc["qubits"]) if l != "I"]
    return "CX fault: " + ", ".join(parts)


def main():
    out = {}
    for r, nd in ((1, 8), (2, 16)):
        resp = json.loads((ROOT / "import" / "out" / f"stim-responses-r{r}.json").read_text())
        terms = imp.location_terms(resp, nd)
        keep = [d for d in range(nd) if d not in XDET[r]]
        tables = {
            "package matching": json.loads((ROOT / "matching" / "out" / f"package-r{r}.json").read_text())["decisions"],
            "ordinary PyMatching": json.loads((ROOT / "matching" / "out" / f"python-r{r}.json").read_text())["stim_decisions"],
        }
        # how many decisions change when an X-check detector alone is changed
        flips = [1 << (nd - 1 - d) for d in XDET[r]]
        xdep = {name: sum(1 for s in range(2**nd) if any(t[s] != t[s ^ f] for f in flips)) for name, t in tables.items()}

        res = {"rates": {}, "p2": {}, "patterns that depend on X-check detectors": xdep}
        for p in RATES:
            v, den = imp.law_at(terms, nd + 1, p)
            A = v.reshape(-1, 2)
            row = {"optimum": Fraction(int(np.minimum(A[:, 0], A[:, 1]).sum()), den)}
            Z = imp.marginal(v, nd, keep).reshape(-1, 2)
            row["optimum, Z-check detectors only"] = Fraction(int(np.minimum(Z[:, 0], Z[:, 1]).sum()), den)
            for name, t in tables.items():
                row[name] = Fraction(int(sum(A[s, 1 - t[s]] for s in range(2**nd))), den)
            res["rates"][str(p)] = row

        c1, c2 = imp.order_two(terms, nd)
        z1, z2 = imp.order_two(terms, nd, keep)
        nz = len(keep)
        res["p2"]["optimum"] = imp.optimal_limit(c1, c2, 2**nd)
        res["p2"]["optimum, Z-check detectors only"] = imp.optimal_limit(z1, z2, 2**nz)
        for name, t in tables.items():
            res["p2"][name] = imp.p2_coefficient(c1, c2, 2**nd, lambda s: t[s])

        # ---- which fault pairs, at order p^2 ----
        def full_of(z):            # a full pattern with these Z-check bits and X-check bits 0
            s = 0
            for i, d in enumerate(keep):
                if z >> (nz - 1 - i) & 1:
                    s |= 1 << (nd - 1 - d)
            return s

        def limit_decide(a1, a2, s):
            a, b = s << 1, (s << 1) | 1
            if a1.get(a, 0) or a1.get(b, 0):
                return 0 if a1.get(a, 0) >= a1.get(b, 0) else 1
            return 0 if a2.get(a, 0) >= a2.get(b, 0) else 1

        def pairs_at(targets, project):
            """For each target signature, the fault pairs (distinct locations) that produce it."""
            singles = []
            for k, loc in enumerate(resp):
                w = imp.WEIGHT[loc["channel"]]
                for pauli, (dets, obs) in loc["responses"].items():
                    sig = project(imp.signature(dets, obs, nd))
                    if sig:
                        singles.append((k, sig, w, kind(loc, pauli)))
            found = defaultdict(list)
            bysig = defaultdict(list)
            for x in singles:
                bysig[x[1]].append(x)
            for a in singles:
                for t in targets:
                    for b in bysig.get(a[1] ^ t, []):
                        if a[0] < b[0]:
                            found[t].append((a, b))
            return found

        def proj(s):
            o = s & 1
            bits = [(s >> (nd - d)) & 1 for d in range(nd)]
            return sum(bb << (nz - i) for i, bb in enumerate(bits[d] for d in keep)) | o

        def net_pairs(choices):
            """Per kind of fault pair, at order p^2: the mass a decoder loses by choosing
            first over second on each pattern (pairs that give the wrong flip under its
            choice, minus those that would under the other)."""
            groups = defaultdict(Fraction)
            targets = {}
            for s_, (mine, other) in choices.items():
                targets[(s_ << 1) | (1 - mine)] = 1
                targets[(s_ << 1) | (1 - other)] = -1
            for t, prs in pairs_at(list(targets), lambda x: x).items():
                for a, b in prs:
                    groups[" + ".join(sorted((a[3], b[3])))] += targets[t] * a[2] * b[2]
            return {k: v for k, v in groups.items() if v}

        breakdown = {}
        # lost information: full patterns where the full optimum and the Z-only optimum disagree
        info = {}
        for s in range(2**nd):
            o_full = limit_decide(c1, c2, s)
            o_z = limit_decide(z1, z2, proj(s << 1) >> 1)
            if o_full != o_z:
                info[s] = (o_full, o_z)
        groups = net_pairs({s: (oz, of) for s, (of, oz) in info.items()})
        lost = sum(c2.get((s << 1) | (1 - oz), 0) - c2.get((s << 1) | (1 - of), 0) for s, (of, oz) in info.items())
        breakdown["lost information"] = {"patterns": len(info), "excess p2": lost,
                                         "net by fault pair": sorted(groups.items(), key=lambda kv: -kv[1])}
        # lost decoding: Z-check patterns where a matching and the Z-only optimum disagree
        for name, t in tables.items():
            bad = {}
            for s_ in range(2**nd):
                m = t[s_]
                o = limit_decide(z1, z2, proj(s_ << 1) >> 1)
                if m != o:
                    bad[s_] = (m, o)
            groups = net_pairs(bad)
            excess = sum(c2.get((s_ << 1) | (1 - m), 0) - c2.get((s_ << 1) | (1 - o), 0) for s_, (m, o) in bad.items())
            breakdown[f"lost decoding, {name}"] = {"patterns": len(bad), "excess p2": excess,
                                                   "net by fault pair": sorted(groups.items(), key=lambda kv: -kv[1])}
        res["breakdown"] = breakdown
        out[r] = res

        print(f"== {r} round{'s' if r > 1 else ''}")
        for p, row in res["rates"].items():
            print("  at", p, {k: f"{float(x):.12f}" for k, x in row.items()})
        print("  p^2", {k: str(x) for k, x in res["p2"].items()})
        print("  decisions that change with an X-check detector:", xdep)
        for k, b in breakdown.items():
            print(f"  {k}: {b['patterns']} patterns, excess p^2 {b['excess p2']}")
            assert sum(w for _, w in b["net by fault pair"]) == b["excess p2"]
            for g, w in b["net by fault pair"][:8]:
                print(f"      {str(w):>10}  {g}")

    def enc(x):
        if isinstance(x, Fraction):
            return str(x)
        if isinstance(x, dict):
            return {str(k): enc(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [enc(v) for v in x]
        return x
    (pathlib.Path(__file__).parent / "step2_split.json").write_text(json.dumps(enc(out), indent=1))


if __name__ == "__main__":
    main()
