"""Stim against QECCircuit[File[...], 3/1000 -> p]["DetectorModel"] on Stim's own d = 3 rotated surface-code Z memory.

Run from the repository root:

    python3 OngoingProjects/QEC/StimCrossCheck/import/check.py

It writes the circuits (generate.py), computes Stim's side, runs package_side.wls for
the package's side, and compares:

  1. one fault at a time: every Pauli outcome of every noise location, injected alone
     into the noiseless circuit and simulated by Stim, against the package's
     propagation of the same fault (r = 1, 2, 3);
  2. the exact joint law of detectors and observable, built here from Stim's
     one-fault responses in integer arithmetic: as polynomials in p for r = 1, as exact
     rationals at p = 1/1000 and 3/1000 for r = 1, 2;
  3. the numerical joint law against Stim's own detector error model convolved in
     floating point, at several rates (r = 1, 2, 3);
  4. logical failure rates against the values of step 6 of QEC-Physics-Brief.md.

Exits with status 1 on any mismatch.
"""
import hashlib, json, math, os, pathlib, subprocess, sys
from fractions import Fraction
from itertools import product
import numpy as np
import stim

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "out"
OUT.mkdir(exist_ok=True)
REPO = HERE.parents[3]
MARK = 0.003
Q = 2**61 - 1
NOISE = {"DEPOLARIZE1", "DEPOLARIZE2", "X_ERROR"}
P1 = ["X", "Y", "Z"]
P2 = [a + b for a, b in product("IXYZ", repeat=2) if a + b != "II"]
WEIGHT = {"X_ERROR": Fraction(1), "DEPOLARIZE1": Fraction(1, 3), "DEPOLARIZE2": Fraction(1, 15)}
failures = []


def say(*a):
    print(*a, flush=True)


def check(ok, what):
    say(("  ok    " if ok else "  FAIL  ") + what)
    if not ok:
        failures.append(what)


def circuit(r, p=MARK):
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=r,
        after_clifford_depolarization=p, before_round_data_depolarization=p,
        before_measure_flip_probability=p, after_reset_flip_probability=p)


# ---- 1. one fault at a time, through Stim ----

def locations(c):
    """Noise locations in the order they appear in the unrolled circuit."""
    locs = []
    for i, inst in enumerate(c.flattened()):
        if inst.name in NOISE:
            ts = [t.value for t in inst.targets_copy()]
            step = 2 if inst.name == "DEPOLARIZE2" else 1
            for j in range(0, len(ts), step):
                locs.append((i, j // step, inst.name, ts[j:j + step]))
    return locs


def responses(r):
    c = circuit(r)
    flat = list(c.flattened())
    nd = c.num_detectors
    out = []
    for k, (i, j, name, qs) in enumerate(locations(c), start=1):
        paulis = ["X"] if name == "X_ERROR" else P1 if name == "DEPOLARIZE1" else P2
        res = {}
        for pauli in paulis:
            inj = stim.Circuit()
            for m, inst in enumerate(flat):
                if m == i:
                    tgt = [getattr(stim, "target_" + l.lower())(q) for l, q in zip(pauli, qs) if l != "I"]
                    inj.append("CORRELATED_ERROR", tgt, 1.0)
                elif inst.name not in NOISE:
                    inj.append(inst)
            s = inj.compile_detector_sampler().sample(1, append_observables=True)[0]
            res[pauli] = [[d for d in range(nd) if s[d]], int(s[nd])]
        out.append({"loc": k, "channel": name, "qubits": qs, "responses": res})
    return out


# ---- 2. exact law from the responses, integers only ----

def signature(dets, obs, nd):
    return sum(1 << (nd - d) for d in dets) | obs        # detector 0 most significant, observable lowest


def location_terms(resp, nd):
    """Per location: {signature: weight} with probability = weight * p, signature 0 dropped."""
    terms = []
    for loc in resp:
        w = WEIGHT[loc["channel"]]
        t = {}
        for pauli, (dets, obs) in loc["responses"].items():
            s = signature(dets, obs, nd)
            if s:
                t[s] = t.get(s, 0) + w
        terms.append(t)
    return terms


def law_at(terms, n, p):
    """Exact law at rational p as (integer numerators, common denominator)."""
    idx = np.arange(2**n)
    v = np.zeros(2**n, dtype=object); v[:] = 0; v[0] = 1
    den = 1
    for t in terms:
        probs = {s: w * p for s, w in t.items()}
        d = 1
        for x in probs.values():
            d = d * x.denominator // math.gcd(d, x.denominator)
        new = v * int(d - d * sum(probs.values()))
        for s, x in probs.items():
            new = new + v[idx ^ s] * int(x * d)
        v, den = new, den * d
    return v, den


def law_poly(terms, n):
    """Exact law as polynomials in p: array [state, degree] of Fractions."""
    L = len(terms)
    v = np.zeros((2**n, L + 1), dtype=object); v[:] = Fraction(0); v[0, 0] = Fraction(1)
    idx = np.arange(2**n)
    for t in terms:
        tot = sum(t.values(), Fraction(0))
        new = v.copy()
        new[:, 1:] = new[:, 1:] - tot * v[:, :-1]
        for s, w in t.items():
            new[:, 1:] = new[:, 1:] + w * v[idx ^ s, :-1]
        v = new
    return v


def canonical(v, den):
    h = hashlib.sha256()
    res = []
    for x in v:
        f = Fraction(int(x), den)
        h.update(f"{f.numerator}/{f.denominator}\n".encode())
        res.append(f.numerator % Q * pow(f.denominator, -1, Q) % Q)
    return h.hexdigest(), res


# ---- 3. Stim's detector error model, convolved in floating point ----

def stim_law(r, p):
    c = circuit(r, p)
    dem = c.detector_error_model(decompose_errors=False)
    nd = dem.num_detectors; n = nd + 1
    P = np.zeros(2**n); P[0] = 1.0
    idx = np.arange(2**n)
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        q = inst.args_copy()[0]; m = 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                m ^= 1 << (n - 1 - t.val)
            elif t.is_logical_observable_id():
                m ^= 1
        P = (1 - q) * P + q * P[idx ^ m]
    return P


# ---- 4. order-p^2 coefficients by enumerating single faults and pairs ----

def order_two(terms, nd, keep=None):
    """c1[x], c2[x]: the p and p^2 coefficients of P(x) for patterns no single fault
    reaches (c2 is exact only there), optionally projected onto the detectors in keep."""
    def proj(s):
        if keep is None:
            return s
        o = s & 1
        bits = [(s >> (nd - d)) & 1 for d in range(nd)]
        return sum(b << (len(keep) - i) for i, b in enumerate(bits[d] for d in keep)) | o
    T = [{} for _ in terms]
    for k, t in enumerate(terms):
        for s, w in t.items():
            ps = proj(s)
            if ps:
                T[k][ps] = T[k].get(ps, 0) + w
    c1, c2 = {}, {}
    for t in T:
        for s, w in t.items():
            c1[s] = c1.get(s, 0) + w
    for a in range(len(T)):
        for b in range(a + 1, len(T)):
            for s1, w1 in T[a].items():
                for s2, w2 in T[b].items():
                    x = s1 ^ s2
                    c2[x] = c2.get(x, 0) + w1 * w2
    return c1, c2


def p2_coefficient(c1, c2, nsyn, decide):
    """p^2 coefficient of the failure of the decoder decide(syndrome) -> observable."""
    total = Fraction(0)
    for s in range(nsyn):
        o = decide(s)
        wrong = (s << 1) | (1 - o)
        if c1.get(wrong, 0):
            return None                                      # the decoder fails at order p
        total += c2.get(wrong, 0)
    return total


def optimal_limit(c1, c2, nsyn):
    def decide(s):
        a, b = (s << 1), (s << 1) | 1
        if c1.get(a, 0) or c1.get(b, 0):
            return 0 if c1.get(a, 0) >= c1.get(b, 0) else 1
        return 0 if c2.get(a, 0) >= c2.get(b, 0) else 1
    return p2_coefficient(c1, c2, nsyn, decide)


def marginal(v, nd, keep):
    """Sum the law over the detectors not in keep."""
    T = v.reshape([2] * (nd + 1))
    drop = tuple(d for d in range(nd) if d not in keep)
    return T.sum(axis=drop).reshape(-1)


def main():
    say("Stim", stim.__version__)
    subprocess.run([sys.executable, "-I", str(HERE / "generate.py")], check=True)
    ref = {}
    for r in (1, 2, 3):
        say(f"Stim one-fault responses, r = {r}")
        ref[r] = responses(r)
        (OUT / f"stim-responses-r{r}.json").write_text(json.dumps(ref[r]))

    say("Package side (package_side.wls)")
    proc = subprocess.run(["wolframscript", "-file", str(HERE / "package_side.wls")],
                          stdin=subprocess.DEVNULL, cwd=REPO, capture_output=True, text=True)
    say(proc.stdout)
    if proc.returncode != 0:
        say(proc.stderr); sys.exit(1)

    # 1
    say("1. One fault at a time")
    for r in (1, 2, 3):
        pkg = json.loads((OUT / f"package-responses-r{r}.json").read_text())
        same_locs = [(a["loc"], a["channel"], a["qubits"]) for a in ref[r]] == \
                    [(b["loc"], b["channel"], b["qubits"]) for b in pkg]
        n = sum(len(a["responses"]) for a in ref[r])
        diff = [(a["loc"], k) for a, b in zip(ref[r], pkg) for k in a["responses"]
                if a["responses"][k] != b["responses"].get(k)]
        check(same_locs and not diff,
              f"r = {r}: {len(ref[r])} locations, {n} Pauli outcomes, {len(diff)} differ" + (f" {diff[:5]}" if diff else ""))

    # 2
    say("2. Exact joint law")
    nd1 = 8
    terms1 = location_terms(ref[1], nd1)
    poly = law_poly(terms1, nd1 + 1)
    pkg_poly = json.loads((OUT / "package-law-r1-poly.json").read_text())
    def strip(cs):
        cs = list(cs)
        while cs and cs[-1] == 0:
            cs.pop()
        return cs
    ours = [strip(row) for row in poly]
    theirs = [strip(Fraction(c) for c in row) for row in pkg_poly]
    check(ours == theirs, f"r = 1: all 512 entries equal as polynomials in p (degree up to {max(len(x) for x in ours) - 1})")
    check(strip(poly.sum(axis=0)) == [1], "r = 1: the Stim-side polynomial law sums to 1 identically")
    laws = {}
    for r, nd in ((1, 8), (2, 16)):
        terms = location_terms(ref[r], nd)
        for p in (Fraction(1, 1000), Fraction(3, 1000)):
            v, den = law_at(terms, nd + 1, p)
            laws[(r, p)] = (v, den)
            h, res = canonical(v, den)
            pk = json.loads((OUT / f"package-law-r{r}-{p.numerator}.json").read_text())
            bad = sum(1 for a, b in zip(res, pk["residues"]) if a != int(b))
            check(int(sum(v)) == den, f"r = {r}, p = {p}: Stim-side law sums to 1 exactly")
            check(h == pk["sha256"] and bad == 0,
                  f"r = {r}, p = {p}: all {2**(nd+1)} entries equal as exact rationals (SHA-256 of the reduced fractions, and residues mod 2^61-1: {bad} differ)")

    # 3
    say("3. Numerical joint law against Stim's detector error model")
    for r in (1, 2, 3):
        for p in (0.0005, 0.001, 0.003, 0.01):
            name = OUT / f"package-law-r{r}-{p}.f64"
            a = np.fromfile(name, dtype="<f8")
            b = stim_law(r, p)
            tv = 0.5 * np.abs(a - b).sum(); mx = np.abs(a - b).max()
            rel = np.max(np.abs(a - b)[b > 0] / b[b > 0])
            say(f"    r = {r}, p = {p}: sums {a.sum():.16f} {b.sum():.16f}, TVD {tv:.2e}, max abs {mx:.2e}, max rel {rel:.2e}")
            check(abs(a.sum() - 1) < 1e-12 and abs(b.sum() - 1) < 1e-12 and tv < 1e-12, f"r = {r}, p = {p}: TVD below 1e-12")
            os.remove(name)

    # 4
    say("4. Logical failure (Stim-side reference, exact)")
    xdet = [4, 6, 9, 11]
    pkg6 = json.loads((OUT / "package-logical.json").read_text())
    table = {}
    for r, nd in ((1, 8), (2, 16)):
        terms = location_terms(ref[r], nd)
        c1, c2 = order_two(terms, nd)
        for p in (Fraction(1, 1000), Fraction(3, 1000)):
            v, den = laws[(r, p)]
            A = v.reshape(-1, 2)
            opt = Fraction(int(np.minimum(A[:, 0], A[:, 1]).sum()), den)
            table[(r, "opt", p)] = opt
            dec = (A[:, 1] > A[:, 0]).astype(int)
            table[(r, "frozen-p2", p)] = p2_coefficient(c1, c2, 2**nd, lambda s: int(dec[s]))
            if r == 2:
                s = int("0110100001000000", 2)
                table[(r, "pattern", p)] = int(dec[s])
                keep = [d for d in range(nd) if d not in xdet]
                Z = marginal(v, nd, keep).reshape(-1, 2)
                table[(r, "optZ", p)] = Fraction(int(np.minimum(Z[:, 0], Z[:, 1]).sum()), den)
        table[(r, "opt-p2")] = optimal_limit(c1, c2, 2**nd)
        if r == 2:
            keep = [d for d in range(nd) if d not in xdet]
            z1, z2 = order_two(terms, nd, keep)
            table[(r, "optZ-p2")] = optimal_limit(z1, z2, 2**len(keep))
    out = {}
    for k, x in table.items():
        out["|".join(map(str, k))] = str(x)
    (OUT / "stim-logical.json").write_text(json.dumps(out, indent=1))
    for k, x in table.items():
        key = "|".join(map(str, k))
        theirs = pkg6.get(key)
        same = theirs is not None and Fraction(theirs) == Fraction(x)
        say(f"    {key}: Stim side {x} ({float(x):.15g}), package {theirs}")
        check(same, f"{key} agrees exactly")
    say("")
    say("MISMATCHES: " + str(len(failures)))
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
