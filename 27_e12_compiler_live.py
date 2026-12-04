"""E12: first live hardware run of the theta-Aware compiler against Qiskit, from a calibration taken minutes earlier.

Job 1 (calibration, E4/E11 method): alpha, beta, delta for the 7 E4 marrakesh pairs at theta = pi/12, pi/8, pi/4.
The compiler's model = that fresh coherent calibration + IBM's currently reported errors (eps(theta) is set to the
reported RZZ error, flat in theta, because a mirror sweep would cost ~80 s; the CZ option is costed at 2 x reported CZ).
Job 2 (test): known-answer circuits with MIXED angles from {pi/12, pi/8, pi/4} in random order, total rotation
pi ('11') or 2pi ('00'), between |++> and HH; barriers keep every gate (no merging). Each circuit is compiled 3 ways:
  frac   Qiskit with fractional gates on (every RZZ -> fractional gate, no correction)
  cz     Qiskit with fractional gates off (every RZZ -> 2 CZ)
  theta  theta-Aware (per-gate choice among frac, frac+rz, frac+rz+pre, cz from the model)
The 7 pairs run in parallel, each its own 2-qubit circuit. Default dry run; --sim validates on a simulator;
--submit sends both jobs back to back.
"""
import argparse, json, sys, time
from pathlib import Path
from collections import Counter
import numpy as np
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
from scipy import stats
from ibm_account import KEY_FILE, CRN
from thetaaware import calibration as C
from thetaaware import compiler as T

HERE = Path(__file__).parent
BACKEND = "ibm_marrakesh"
PAIRS = [(10, 11), (2, 3), (91, 98), (12, 13), (21, 36), (32, 33), (14, 15)]
JS = (2, 6, 3)                                   # theta = j*pi/24 -> pi/12, pi/4, pi/8 (sorted below)
JS = tuple(sorted(JS))
NS = [1, 2, 4, 8, 16]
SHOTS_CAL, SHOTS_TEST = 1000, 2000
SEED = 20261205
N_SEQ = 8                                        # 4 with total pi, 4 with total 2pi
POLICIES = ("frac", "cz", "theta")
MIN_QUOTA = 100
P = len(PAIRS)

ap = argparse.ArgumentParser(); ap.add_argument("--submit", action="store_true"); ap.add_argument("--sim", action="store_true")
args = ap.parse_args()
service = QiskitRuntimeService(channel="ibm_quantum_platform", token=(HERE / KEY_FILE).read_text().strip(), instance=CRN)
backend = service.backend(BACKEND, use_fractional_gates=True)
layout = [q for p in PAIRS for q in p]
wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
regs = lambda: QuantumCircuit(QuantumRegister(2 * P), ClassicalRegister(2 * P, "c"))

def rep_err(g, pr):
    x = backend.target[g].get(pr) or backend.target[g].get(pr[::-1]); return float(x.error)
REPORTED = {pr: {"rzz": rep_err("rzz", pr), "cz": rep_err("cz", pr)} for pr in PAIRS}

# ---------- job 1: calibration ----------
def cal_circ(theta, n, orient, ctrl, basis):
    qc = regs()
    for i in range(P):
        c, t = (2 * i, 2 * i + 1) if orient == 0 else (2 * i + 1, 2 * i)
        if ctrl: qc.x(c)
        qc.h(t)
    qc.barrier()
    for _ in range(n):
        for i in range(P): qc.rzz(theta, 2 * i, 2 * i + 1)
        qc.barrier()
    for i in range(P):
        t = 2 * i + 1 if orient == 0 else 2 * i
        if basis == "Y": qc.sdg(t)
        qc.h(t)
    qc.measure(range(2 * P), range(2 * P))
    return qc

cmeta, ccirc = [], []
for j in JS:
    for n in NS:
        for o in (0, 1):
            for c in (0, 1):
                for b in ("X", "Y"):
                    ccirc.append(cal_circ(j * np.pi / 24, n, o, c, b)); cmeta.append({"j": j, "n": n, "orient": o, "ctrl": c, "basis": b})
perm = np.random.default_rng(SEED).permutation(len(ccirc))
ccirc = [ccirc[k] for k in perm]; cmeta = [cmeta[k] for k in perm]
for qc, m in zip(transpile(ccirc, backend, initial_layout=layout, optimization_level=0), cmeta):
    ops = qc.count_ops()
    if ops.get("rzz", 0) != P * m["n"] or any(g in ops for g in ("cz", "ecr", "cx")):
        sys.exit(f"ABORT calib: {m} {dict(ops)}")
print(f"Calibration: {len(ccirc)} circuits x {SHOTS_CAL} shots, transpile check OK")

# ---------- test sequences (fixed by the seed, independent of the calibration) ----------
rng = np.random.default_rng(SEED + 7)
SEQS = []
for k in range(N_SEQ):
    total = 24 if k < N_SEQ // 2 else 48          # in units of pi/24
    while True:
        s, seq = 0, []
        while s < total:
            j = int(rng.choice(JS)); seq.append(j); s += j
        if s == total and len(set(seq)) >= 2:
            break
    SEQS.append({"seq": seq, "ideal": "11" if total == 24 else "00"})

def logical(seq):
    """One 2P-qubit circuit: every pair runs the same sequence, barriers after every layer."""
    qc = QuantumCircuit(2 * P); qc.h(range(2 * P)); qc.barrier()
    for j in seq:
        for i in range(P): qc.rzz(j * np.pi / 24, 2 * i, 2 * i + 1)
        qc.barrier()
    qc.h(range(2 * P))
    return qc

def compile_policy(seq, cal, policy):
    phys = transpile(logical(seq), backend, initial_layout=layout, optimization_level=0)
    out, rep = T.apply(phys, cal, policy=policy)
    cr = ClassicalRegister(2 * P, "c"); out.add_register(cr)
    for i, q in enumerate(layout): out.measure(q, cr[i])
    return transpile(out, backend, optimization_level=0), rep

def build_tests(cal):
    circs, meta = [], []
    for k, s in enumerate(SEQS):
        for pol in POLICIES:
            isa, rep = compile_policy(s["seq"], cal, pol)
            ops = isa.count_ops(); n = len(s["seq"]) * P
            if ops.get("rzz", 0) + ops.get("cz", 0) / 2 != n or "ecr" in ops:
                sys.exit(f"ABORT test: seq {k} {pol} {dict(ops)}")
            choices = Counter((tuple(ch.pair), ch.option) for ch in rep.choices)
            circs.append(isa)
            meta.append({"seq": k, "policy": pol, "rzz": ops.get("rzz", 0), "cz": ops.get("cz", 0),
                         "choices": {f"{a}|{o}": v for (a, o), v in choices.items()}})
    p2 = np.random.default_rng(SEED + 1).permutation(len(circs))
    return [circs[k] for k in p2], [meta[k] for k in p2]

def make_cal(fresh):
    out = C.Calibration()
    for pr in PAIRS:
        f = fresh[str(pr)]; th = np.array(f["th"]); r = REPORTED[pr]
        out[pr] = C.PairCal(pr, th, np.array(f["delta"]), np.array(f["alpha"]), np.array(f["beta"]),
                            th.copy(), np.full(len(th), r["rzz"]), r["cz"], "E12 job 1 + IBM reported")
    return out

dummy = {str(pr): {"th": [j * np.pi / 24 for j in JS], "delta": [0.0] * 3, "alpha": [0.01] * 3, "beta": [0.01] * 3} for pr in PAIRS}
tc, tm = build_tests(make_cal(dummy))
print(f"Test: {len(tc)} circuits x {SHOTS_TEST} shots ({N_SEQ} sequences x {len(POLICIES)} policies), transpile check OK")
for k, s in enumerate(SEQS):
    print(f"  seq {k}: {[f'{j}pi/24' for j in s['seq']]} -> ideal {s['ideal']}")
est = 0.27 * len(ccirc) + 0.27 * len(tc) * SHOTS_TEST / 1000
quota = service.usage()["usage_remaining_seconds"]
print(f"Estimated QPU: ~{est:.0f} s | quota left {quota} s | queue on {backend.name}: {backend.status().pending_jobs}")
if not args.submit and not args.sim:
    sys.exit("DRY RUN only.")
if args.submit and quota < MIN_QUOTA:
    sys.exit(f"ABORT: only {quota} s left")

def distort(qc):
    """Simulation only: a known error on every fractional rzz (CZ is ideal here)."""
    out = qc.copy_empty_like()
    for ins in qc.data:
        if ins.operation.name == "rzz":
            th = float(ins.operation.params[0]); a, b = ins.qubits
            out.rzz(th + 0.03 * np.sin(2 * th), a, b); out.rz(0.12 * th - 0.05, a); out.rz(-0.08 * th + 0.02, b)
        else:
            out.append(ins)
    return out

def run(circs, shots):
    if args.sim:
        from qiskit_aer import AerSimulator
        res = AerSimulator(seed_simulator=3).run([distort(c) for c in circs], shots=shots).result()
        return "SIM", [res.get_counts(k) for k in range(len(circs))], 0
    job = SamplerV2(backend).run(circs if circs is not ccirc else transpile(circs, backend, initial_layout=layout, optimization_level=0), shots=shots)
    print("JOB ID:", job.job_id(), flush=True)
    r = job.result()
    return job.job_id(), [x.data.c.get_counts() for x in r], job.usage()

jid1, counts1, use1 = run(ccirc, SHOTS_CAL)
print("Calibration QPU seconds:", use1, flush=True)

def ev(cnt, q):
    t = sum(cnt.values()); z = sum(v for k, v in cnt.items() if k[::-1][q] == "0"); return (2 * z - t) / t
def ix(**kw):
    return next(k for k, m in enumerate(cmeta) if all(m[a] == b for a, b in kw.items()))
def unwrap(meas, prior):
    est = prior
    for n, mv in zip(NS, meas):
        pred = 2 * n * est; est = (pred + wrap(mv - pred)) / (2 * n)
    return est

fresh = {}
for i, pr in enumerate(PAIRS):
    th = [j * np.pi / 24 for j in JS]; loc = {0: [], 1: []}; tot = {0: [], 1: []}
    for j in JS:
        for o in (0, 1):
            q = 2 * i + 1 if o == 0 else 2 * i
            s_m, d_m = [], []
            for n in NS:
                ph = [np.arctan2(ev(counts1[ix(j=j, n=n, orient=o, ctrl=c, basis="Y")], q),
                                 ev(counts1[ix(j=j, n=n, orient=o, ctrl=c, basis="X")], q)) for c in (0, 1)]
                s_m.append(wrap(ph[0] + ph[1])); d_m.append(wrap(ph[0] - ph[1]))
            loc[o].append(unwrap(s_m, 0.0)); tot[o].append(unwrap(d_m, j * np.pi / 24))
    eff = (np.array(tot[0]) + np.array(tot[1])) / 2
    fresh[str(pr)] = {"th": th, "alpha": loc[1], "beta": loc[0], "delta": (eff - np.array(th)).tolist()}
    print(f"  {str(pr):9s} alpha {np.round(loc[1], 3).tolist()} beta {np.round(loc[0], 3).tolist()} "
          f"delta {np.round(eff - np.array(th), 3).tolist()}", flush=True)

cal = make_cal(fresh)
tc, tm = build_tests(cal)
print("theta-Aware choices (all sequences):", dict(sum((Counter({k.split('|')[1]: v for k, v in m["choices"].items()})
                                                         for m in tm if m["policy"] == "theta"), Counter())), flush=True)
jid2, counts2, use2 = run(tc, SHOTS_TEST)
print("Test QPU seconds:", use2, flush=True)

def pid(cnt, i, ideal):
    t = sum(cnt.values()); return sum(v for k, v in cnt.items() if k[::-1][2 * i] + k[::-1][2 * i + 1] == ideal) / t
S = {pol: np.zeros((P, N_SEQ)) for pol in POLICIES}
for m, cnt in zip(tm, counts2):
    for i in range(P):
        S[m["policy"]][i, m["seq"]] = pid(cnt, i, SEQS[m["seq"]]["ideal"])
boot = np.random.default_rng(SEED + 2).integers(0, P, size=(10000, P))
summary = {}
print("\nP(success) per pair (mean over 8 sequences):   Qiskit-frac  Qiskit-CZ  theta-Aware")
for i, pr in enumerate(PAIRS):
    print(f"  {str(pr):10s}                                 {S['frac'][i].mean():.3f}        {S['cz'][i].mean():.3f}      {S['theta'][i].mean():.3f}")
for base in ("frac", "cz"):
    d = S["theta"] - S[base]; dp = d.mean(1)
    e_b, e_t = 1 - S[base].mean(), 1 - S["theta"].mean()
    summary[base] = {"mean_base": float(S[base].mean()), "mean_theta": float(S["theta"].mean()),
                     "err_base": e_b, "err_theta": e_t, "err_cut": 1 - e_t / e_b, "mean_gain": float(d.mean()),
                     "ci": np.percentile(dp[boot].mean(1), [2.5, 97.5]).tolist(),
                     "p": float(stats.wilcoxon(S["theta"].ravel(), S[base].ravel(), alternative="greater").pvalue),
                     "better": int((d > 0).sum()), "worse": int((d < 0).sum()), "n": int(d.size)}
    s = summary[base]
    print(f"theta-Aware vs Qiskit-{base}: success {s['mean_base']:.3f} -> {s['mean_theta']:.3f} | error {100*e_b:.1f}% -> {100*e_t:.1f}% "
          f"({100*s['err_cut']:+.0f}% fewer errors) | gain {s['mean_gain']:+.3f} CI [{s['ci'][0]:+.3f}, {s['ci'][1]:+.3f}] | "
          f"p={s['p']:.2e} | better {s['better']}/{s['n']}, worse {s['worse']}")
g2 = {pol: float(np.mean([m["rzz"] + m["cz"] for m in tm if m["policy"] == pol])) for pol in POLICIES}
print("two-qubit gates per circuit (all 7 pairs):", g2)
out = {"experiment": "E12", "backend": backend.name, "pairs": PAIRS, "calib_job": jid1, "test_job": jid2,
       "reported": {str(k): v for k, v in REPORTED.items()}, "sequences": SEQS, "cal_meta": cmeta, "cal_counts": counts1,
       "calibration": fresh, "test_meta": tm, "test_counts": counts2, "success": {k: v.tolist() for k, v in S.items()},
       "summary": summary, "two_qubit_gates": g2, "usage": [use1, use2], "finished": time.strftime("%Y-%m-%dT%H:%M:%S")}
fname = f"e12_{jid2}.json"; (HERE / fname).write_text(json.dumps(out, indent=1, default=str))
print("Saved", fname)
