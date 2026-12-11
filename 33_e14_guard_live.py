"""E14: E13 again with a do-no-harm guard, on 6 chains (the 3 best and the next 3).
Guard (fixed before the run): a pair gets theta-Aware corrections only if its largest measured |alpha|, |beta| or |delta|
over the calibrated angles exceeds TAU = 0.03 rad; other pairs run as plain fractional gates (Qiskit default).

Based on E13:

Circuits (6-qubit lines, logical):
  qaoa_p{1,2,3}   LR-QAOA for MaxCut on the 6-node line: H, then p layers of RZZ(gamma_l) on all edges + RX(-2 beta_l);
                  gamma_l in {pi/12, pi/6, pi/4} (linear ramp), beta ramps down. (+gamma with -beta gives the complex
                  conjugate of the textbook circuit: the same output probabilities.)
  trot_s{1..6}    Trotterized transverse-field Ising evolution from |000000>: s steps of RZZ(pi/6) on all edges + RX(pi/5).
Device: ibm_marrakesh, 3 disjoint 6-qubit paths run in parallel in every circuit; the paths are the ones with the lowest
IBM-reported two-qubit error (what a default layout would pick).
Job 1 (calibration, E4/E11/E12 method, thetaaware.recalibrate): alpha, beta, delta of every edge at the 3 angles used.
Job 2 (test): every circuit compiled 3 ways: frac (Qiskit, fractional gates on), cz (Qiskit, fractional gates off),
theta (theta-Aware per-gate choice from job 1 + IBM's reported errors).
Metrics, against the noiseless statevector of the same logical circuit:
  qaoa: |<cut>_hw - <cut>_ideal| (approximation-ratio error); trotter: mean |<Z_i>_hw - <Z_i>_ideal| and |<Z_iZ_i+1>| errors;
  all: total variation distance (TVD) of the 6-bit output distribution.
Default dry run; --submit sends both jobs back to back.
"""
import argparse, itertools, json, time
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from qiskit.quantum_info import Statevector
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
from scipy import stats
from ibm_account import KEY_FILE, CRN
from thetaaware import calibration as C
from thetaaware import compiler as T
from thetaaware import recalibrate as R
from thetaaware import drift as D

HERE = Path(__file__).parent
BACKEND = "ibm_marrakesh"
N, CHAINS = 6, 6
TAU = 0.03
ANGLES = [np.pi / 12, np.pi / 6, np.pi / 4]
NS_CAL = (1, 2, 4, 8)
SHOTS_CAL, SHOTS_TEST = 1000, 4000
POLICIES = ("frac", "cz", "theta", "guard")

ap = argparse.ArgumentParser(); ap.add_argument("--submit", action="store_true"); args = ap.parse_args()
service = QiskitRuntimeService(channel="ibm_quantum_platform", token=(HERE / KEY_FILE).read_text().strip(), instance=CRN)
backend = service.backend(BACKEND, use_fractional_gates=True)
tg = backend.target

def err(g, a, b):
    x = tg[g].get((a, b)) or tg[g].get((b, a))
    return None if x is None or x.error is None else float(x.error)

# ---- pick 3 disjoint 6-qubit paths with the lowest reported rzz+cz error
adj = {}
for (a, b) in tg["rzz"]:
    if err("rzz", a, b) is not None and err("cz", a, b) is not None and err("rzz", a, b) < 0.05:
        adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a)
paths = []
def dfs(p):
    if len(p) == N:
        if p[0] < p[-1]: paths.append(tuple(p))
        return
    for q in adj.get(p[-1], ()):
        if q not in p: dfs(p + [q])
for s in adj: dfs([s])
score = lambda p: sum(err("rzz", a, b) + err("cz", a, b) for a, b in zip(p, p[1:]))
chains, used = [], set()
for p in sorted(paths, key=score):
    if used.isdisjoint(p):
        chains.append(p); used |= set(p)
    if len(chains) == CHAINS: break
edges = [(a, b) for p in chains for a, b in zip(p, p[1:])]
print("chains:", chains, " mean reported rzz err:", round(np.mean([err("rzz", *e) for e in edges]), 5))

# ---- logical circuits
def qaoa(p):
    qc = QuantumCircuit(N); qc.h(range(N))
    gam = [ANGLES[int(round(i * 2 / max(p - 1, 1)))] if p > 1 else ANGLES[1] for i in range(p)]
    for l in range(p):
        for par in (0, 1):
            for a in range(par, N - 1, 2): qc.rzz(gam[l], a, a + 1)
        qc.rx(-2 * (1 - (l + 0.5) / p) * np.pi / 4, range(N))
    return qc
def trot(s):
    qc = QuantumCircuit(N)
    for _ in range(s):
        for par in (0, 1):
            for a in range(par, N - 1, 2): qc.rzz(np.pi / 6, a, a + 1)
        qc.rx(np.pi / 5, range(N))
    return qc
LOGICAL = {f"qaoa_p{p}": qaoa(p) for p in (1, 2, 3)} | {f"trot_s{s}": trot(s) for s in range(1, 7)}

def ideal_probs(qc):
    return Statevector(qc).probabilities_dict()

def parallel(qc):
    """3 copies of the logical circuit on 3*N qubits, one per chain, measured into one register."""
    big = QuantumCircuit(QuantumRegister(N * CHAINS), ClassicalRegister(N * CHAINS, "c"))
    for k in range(CHAINS):
        big.compose(qc, qubits=range(k * N, (k + 1) * N), inplace=True)
    big.barrier(); big.measure(range(N * CHAINS), range(N * CHAINS))
    return big
LAYOUT = [q for p in chains for q in p]

# ---- job 1: calibration circuits
ccircs, cmeta, clays = R.build(edges, ANGLES, ns=NS_CAL)
R.run(backend, ccircs, cmeta, clays, shots=SHOTS_CAL, submit=False)   # transpile check only
t_cal = R.seconds(len(ccircs), SHOTS_CAL)
t_test = R.SEC_PER_KSHOT * len(LOGICAL) * len(POLICIES) * SHOTS_TEST / 1000
left = service.usage().get("usage_remaining_seconds")
print(f"calibration: {len(ccircs)} circuits ~{t_cal:.0f} s; test: {len(LOGICAL) * len(POLICIES)} circuits ~{t_test:.0f} s; quota left {left} s")
if not args.submit:
    print("dry run: nothing sent"); raise SystemExit
if left is not None and left < 1.5 * (t_cal + t_test) + 60:
    raise SystemExit("not enough quota")

snap = D.ibm_snapshot(backend, edges)
t0 = time.time()
jid1, counts1 = R.run(backend, ccircs, cmeta, clays, shots=SHOTS_CAL, submit=True, service=service)
fresh = R.analyze(counts1, cmeta, ns=NS_CAL)
cal = R.merge(C.Calibration(), fresh, snap, source=f"E14 calibration {jid1}")
big = {k for k, pc in cal.items() if max(np.max(np.abs(pc.alpha)), np.max(np.abs(pc.beta)), np.max(np.abs(pc.delta))) > TAU}
cal_guard = C.Calibration({k: cal[k] for k in big})
print(f"guard: {len(big)}/{len(cal)} pairs above {TAU} rad:", sorted(big))
print("calibration job", jid1, f"{time.time() - t0:.0f} s wall")

# ---- job 2: test
circs, tmeta, reps = [], [], {}
for name, qc in LOGICAL.items():
    phys = transpile(parallel(qc), backend, initial_layout=LAYOUT, optimization_level=0)
    for pol in POLICIES:
        out, rep = T.apply(phys, cal_guard, policy="theta", fallback="frac") if pol == "guard" else T.apply(phys, cal, policy=pol)
        isa = transpile(out, backend, optimization_level=0)
        circs.append(isa); tmeta.append({"circuit": name, "policy": pol, "n2q": int(sum(isa.count_ops().get(g, 0) for g in ("rzz", "cz"))),
                                         "choices": dict(__import__("collections").Counter(c.option for c in rep.choices))})
job = SamplerV2(backend).run(circs, shots=SHOTS_TEST)
res = job.result(); jid2 = job.job_id()
print("test job", jid2)

# ---- analysis
def chain_probs(counts, k):
    tot = sum(counts.values()); out = {}
    for bits, c in counts.items():
        b = bits[::-1][k * N:(k + 1) * N][::-1]          # qiskit bitstrings are little-endian
        out[b] = out.get(b, 0) + c / tot
    return out
def ev_z(p, i): return sum(v * (1 - 2 * int(b[::-1][i])) for b, v in p.items())
def ev_zz(p, i): return sum(v * (1 - 2 * int(b[::-1][i])) * (1 - 2 * int(b[::-1][i + 1])) for b, v in p.items())
def cut(p): return sum(v * sum(b[::-1][i] != b[::-1][i + 1] for i in range(N - 1)) for b, v in p.items())
def tvd(p, q): return 0.5 * sum(abs(p.get(k, 0) - q.get(k, 0)) for k in set(p) | set(q))

rows = []
for m, r in zip(tmeta, res):
    cnt = r.data.c.get_counts(); ideal = ideal_probs(LOGICAL[m["circuit"]])
    for k in range(CHAINS):
        p = chain_probs(cnt, k)
        row = dict(m, chain=k, tvd=tvd(p, ideal))
        if m["circuit"].startswith("qaoa"):
            row["err"] = abs(cut(p) - cut(ideal)) / (N - 1); row["ratio_hw"] = cut(p) / (N - 1); row["ratio_ideal"] = cut(ideal) / (N - 1)
        else:
            row["err"] = float(np.mean([abs(ev_z(p, i) - ev_z(ideal, i)) for i in range(N)] + [abs(ev_zz(p, i) - ev_zz(ideal, i)) for i in range(N - 1)]))
        rows.append(row)

def summary(metric):
    out = {}
    for pol in POLICIES:
        out[pol] = float(np.mean([r[metric] for r in rows if r["policy"] == pol]))
    key = lambda r: (r["circuit"], r["chain"])
    by = {pol: {key(r): r[metric] for r in rows if r["policy"] == pol} for pol in POLICIES}
    for new in ("theta", "guard"):
        for base in ("frac", "cz"):
            d = [by[base][k] - by[new][k] for k in by[new]]
            out[f"{new}_better_than_{base}"] = float(np.mean([x > 0 for x in d]))
            out[f"{new}_p_vs_{base}"] = float(stats.wilcoxon(d, alternative="greater").pvalue) if any(d) else 1.0
            out[f"{new}_reduction_vs_{base}_pct"] = float(100 * (out[base] - out[new]) / out[base])
    return out

result = {"experiment": "E14", "tau": TAU, "guarded_pairs": [list(k) for k in sorted(big)], "backend": BACKEND, "chains": chains, "jobs": [jid1, jid2], "angles": ANGLES,
          "calibration": {f"{p}": {k: list(map(float, v)) for k, v in f.items()} for p, f in fresh.items()},
          "rows": rows, "summary": {"err": summary("err"), "tvd": summary("tvd")},
          "summary_by_family": {fam: {m: {pol: float(np.mean([r[m] for r in rows if r["policy"] == pol and r["circuit"].startswith(fam)]))
                                         for pol in POLICIES} for m in ("err", "tvd")} for fam in ("qaoa", "trot")},
          "summary_by_chain": {k: {pol: float(np.mean([r["err"] for r in rows if r["policy"] == pol and r["chain"] == k])) for pol in POLICIES} for k in range(CHAINS)},
          "n2q": {pol: float(np.mean([m["n2q"] for m in tmeta if m["policy"] == pol])) for pol in POLICIES},
          "when": time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime())}
(HERE / "e14_guard_live.json").write_text(json.dumps(result, indent=1))
print(json.dumps({k: result[k] for k in ("summary", "summary_by_family", "n2q", "jobs")}, indent=1))
