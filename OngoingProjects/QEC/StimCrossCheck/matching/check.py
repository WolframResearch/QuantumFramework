"""Matching on Stim's d=3 rotated surface-code Z memory, one and two rounds, p = 0.003.

Needs out/package-r{1,2}.json from package_side.wls and ../import/out/stim-responses-r{1,2}.json
from ../import/check.py.  Checks, with Stim and Python only:

  1. the package's matching graph has the same edges, each with the same observable flip,
     as the graph read from Stim's detector_error_model(decompose_errors=True); the edge
     probabilities are reported, and differ because the two split some faults differently;
  2. the decision of the package's {"Matching", "Approximate" -> True} on every detector pattern is a minimum-weight one: an exact
     minimum-weight pairing in Python (a search over all pairings of the fired detectors,
     with the boundary) on the package's own edge weights gives the same observable flip,
     except on patterns where both flips reach the same minimum weight;
  3. the same pairing on Stim's edge weights gives the decoder ordinary PyMatching builds
     from that graph, again up to ties, and its exact failure rate is compared with the
     ordinary-PyMatching figure in Reaudit/experiment.md.

Exits 1 on a mismatch in 1 or 2.
"""
import importlib.util, json, math, pathlib, sys
from fractions import Fraction
import numpy as np
import stim

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("imp", HERE.parent / "import" / "check.py")
imp = importlib.util.module_from_spec(spec); spec.loader.exec_module(imp)
P = Fraction(3, 1000)
PYMATCHING = {1: 0.002546016492, 2: 0.004558579545}   # Reaudit/experiment.md, ordinary PyMatching
failures = []


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what, flush=True)
    if not ok:
        failures.append(what)


def stim_edges(r):
    """{(u, v): [observable flips seen, independent probability]}; v = -1 is the boundary."""
    dem = imp.circuit(r, float(P)).detector_error_model(decompose_errors=True)
    edges = {}
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        q = inst.args_copy()[0]
        comps, cur = [], []
        for t in inst.targets_copy():
            if t.is_separator():
                comps.append(cur); cur = []
            else:
                cur.append(t)
        comps.append(cur)
        for comp in comps:
            dets = sorted(t.val for t in comp if t.is_relative_detector_id())
            obs = sum(1 for t in comp if t.is_logical_observable_id()) % 2
            if not dets:
                continue
            assert len(dets) <= 2, inst
            key = (dets[0], dets[1] if len(dets) == 2 else -1)
            e = edges.setdefault(key, [set(), 0.0])
            e[0].add(obs)
            e[1] = e[1] + q - 2 * e[1] * q
    return edges


def walks(nd, edges):
    """dist[u][v][b]: least total weight of a walk from u to v whose observable flips add to b.
    Node nd is the boundary."""
    n = nd + 1
    INF = math.inf
    d = np.full((n, n, 2), INF)
    for u in range(n):
        d[u, u, 0] = 0.0
    for (u, v), (obs, w) in edges.items():
        v = nd if v == -1 else v
        d[u, v, obs] = min(d[u, v, obs], w); d[v, u, obs] = min(d[v, u, obs], w)
    for k in range(n):
        for b in (0, 1):
            for c in (0, 1):
                d[:, :, b ^ c] = np.minimum(d[:, :, b ^ c], d[:, k, b][:, None] + d[k, :, c][None, :])
    return d


def decide_all(nd, edges, tol=1e-9):
    """For every pattern: (decision, tie), from the least weight of a pairing of the fired
    detectors (each with another or with the boundary) for each total observable flip."""
    d = walks(nd, edges)
    g = np.full((2**nd, 2), math.inf); g[0, 0] = 0.0
    for mask in range(1, 2**nd):
        i = (mask & -mask).bit_length() - 1
        rest = mask & ~(1 << i)
        best = [d[i, nd, b] + 0 for b in (0, 1)]
        best = [min(d[i, nd, b] + g[rest, c] for b in (0, 1) for c in (0, 1) if b ^ c == t) for t in (0, 1)]
        j_bits = rest
        while j_bits:
            j = (j_bits & -j_bits).bit_length() - 1
            j_bits &= j_bits - 1
            r2 = rest & ~(1 << j)
            for t in (0, 1):
                best[t] = min(best[t], min(d[i, j, b] + g[r2, b ^ t] for b in (0, 1)))
        g[mask] = best
    out = []
    for mask in range(2**nd):
        key = sum(1 << (nd - 1 - k) for k in range(nd) if mask >> k & 1)
        a, b = g[mask]
        out.append((key, 0 if a <= b else 1, abs(a - b) <= tol * max(1.0, abs(a), abs(b)) or (a == b == math.inf)))
    dec = [None] * 2**nd; tie = [None] * 2**nd
    for key, x, t in out:
        dec[key], tie[key] = x, t
    return dec, tie


def failure(law, den, nd, dec):
    return Fraction(int(sum(law[(s << 1) | (1 - dec[s])] for s in range(2**nd))), den)


def weight(p):
    return math.log((1 - p) / p)


def main():
    for r in (1, 2):
        print(f"== {r} round{'s' if r > 1 else ''}", flush=True)
        pk = json.loads((HERE / "out" / f"package-r{r}.json").read_text())
        nd = len(pk["decisions"]).bit_length() - 1
        se = stim_edges(r)
        pe = {(u, v): (o, p) for u, v, o, p in pk["edges"]}
        check(set(pe) == set(se), f"same {len(se)} edges as Stim's decomposed model")
        check(all(se[k][0] == {pe[k][0]} for k in se if k in pe), "each edge flips the same observable, and Stim gives it only one")
        rel = max(abs(pe[k][1] - se[k][1]) / se[k][1] for k in se if k in pe)
        print(f"  info  edge probabilities differ from Stim's by up to {rel:.0%}: Stim breaks some faults that fire"
              " two detectors into two boundary pieces, the package keeps each letter of a fault whole", flush=True)

        resp = json.loads((HERE.parent / "import" / "out" / f"stim-responses-r{r}.json").read_text())
        law, den = imp.law_at(imp.location_terms(resp, nd), nd + 1, P)

        dec, tie = decide_all(nd, {k: (o, weight(p)) for k, (o, p) in pe.items()})
        bad = [s for s in range(2**nd) if not tie[s] and dec[s] != pk["decisions"][s]]
        check(not bad, f"package decisions are minimum weight on its own graph ({sum(tie)} tied patterns, {len(bad)} disagreements)")
        f_pkg = failure(law, den, nd, pk["decisions"])
        check(abs(float(f_pkg) - pk["rate"]) < 1e-12, f"package matching rate {float(f_pkg):.12f} recomputed from the exact law")

        dec2, tie2 = decide_all(nd, {k: (min(o), weight(p)) for k, (o, p) in se.items()})
        f_stim = failure(law, den, nd, dec2)
        diff = [s for s in range(2**nd) if dec2[s] != pk["decisions"][s]]
        print(f"  info  on Stim's weights: {sum(tie2)} tied patterns, {len(diff)} decisions differ from the package's;"
              f" exact failure {float(f_stim):.12f}; experiment.md ordinary PyMatching {PYMATCHING[r]:.12f}", flush=True)
        (HERE / "out" / f"python-r{r}.json").write_text(json.dumps({
            "package_rate": float(f_pkg), "stim_weight_rate": float(f_stim), "stim_ties": int(sum(tie2)),
            "package_ties": int(sum(tie)), "differ": len(diff), "stim_decisions": dec2}, indent=1))
    print(f"MISMATCHES: {len(failures)}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
