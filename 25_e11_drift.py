"""E11: long-term drift (14 Oct -> Dec 2026) of the coherent fractional-gate errors on ibm_marrakesh,
and whether an OLD calibration still corrects them. Same 7 pairs as E4, angles j=2,3 (theta = pi/12, pi/8).

Job 1 (calibration, E4 method, 80 circuits x 1000): alpha, beta (local Z phases) and delta per pair and angle.
Job 2 (test, built from job 1, 16 circuits x 2000): |++> -> K x gate -> HH, K*theta = pi ('11') or 2pi ('00').
  raw        fractional gate, no correction
  local_old  virtual RZ(-alpha), RZ(-beta) from the E4 calibration (14 Oct)
  local_new  the same with the fresh calibration from job 1
  cz         standard RZZ = CX.RZ.CX (2 CZ per gate, no fractional gate)
All 7 pairs run in parallel inside each circuit (as in E4). Default dry run; --sim validates the
pipeline on a simulator with an injected error model; --submit sends both jobs back to back.
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit, QuantumRegister, ClassicalRegister, transpile
from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
from scipy import stats
from ibm_account import KEY_FILE, CRN

HERE = Path(__file__).parent
BACKEND = "ibm_marrakesh"
PAIRS = [(10, 11), (2, 3), (91, 98), (12, 13), (21, 36), (32, 33), (14, 15)]
TARGETS = {2: 12, 3: 8}                 # theta = j*pi/24, K = 24/j
NS = [1, 2, 4, 8, 16]
SHOTS_CAL, SHOTS_TEST = 1000, 2000
SEED = 20261204
MIN_QUOTA = 60                          # seconds that must remain before submitting
P = len(PAIRS)
VARIANTS = ("raw", "local_old", "local_new", "cz")
OLD = json.load(open(HERE / "round2_db7t6ier6oqs738898ig.json"))["calibration"]

ap = argparse.ArgumentParser(); ap.add_argument("--submit", action="store_true"); ap.add_argument("--sim", action="store_true")
args = ap.parse_args()
service = QiskitRuntimeService(channel="ibm_quantum_platform", token=(HERE / KEY_FILE).read_text().strip(), instance=CRN)
backend = service.backend(BACKEND, use_fractional_gates=True)
layout = [q for p in PAIRS for q in p]
wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
regs = lambda: QuantumCircuit(QuantumRegister(2 * P), ClassicalRegister(2 * P, "c"))

# ---------- job 1: calibration (identical method to E4) ----------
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
for j in TARGETS:
    for n in NS:
        for o in (0, 1):
            for c in (0, 1):
                for b in ("X", "Y"):
                    ccirc.append(cal_circ(j * np.pi / 24, n, o, c, b)); cmeta.append({"j": j, "n": n, "orient": o, "ctrl": c, "basis": b})
perm = np.random.default_rng(SEED).permutation(len(ccirc))
ccirc = [ccirc[k] for k in perm]; cmeta = [cmeta[k] for k in perm]
cisa = transpile(ccirc, backend, initial_layout=layout, optimization_level=0)
for qc, m in zip(cisa, cmeta):
    ops = qc.count_ops()
    if ops.get("rzz", 0) != P * m["n"] or any(g in ops for g in ("cz", "ecr", "cx")):
        sys.exit(f"ABORT calib: {m} {dict(ops)}")
print(f"Calibration: {len(cisa)} circuits x {SHOTS_CAL} shots, transpile check OK")

# ---------- job 2: test ----------
def local(cal, pr, j):
    c = cal[str(pr)]; th = j * np.pi / 24
    k = int(np.argmin(abs(np.array(c["th"]) - th))); assert abs(c["th"][k] - th) < 1e-9
    return c["alpha"][k], c["beta"][k]

def test_circ(j, mult, variant, new):
    K, theta = TARGETS[j] * mult, j * np.pi / 24
    qc = regs(); qc.h(range(2 * P)); qc.barrier()
    for _ in range(K):
        for i, pr in enumerate(PAIRS):
            a, b = 2 * i, 2 * i + 1
            if variant == "cz":
                qc.cx(a, b); qc.rz(theta, b); qc.cx(a, b)
                continue
            qc.rzz(theta, a, b)
            if variant != "raw":
                al, be = local(OLD if variant == "local_old" else new, pr, j)
                qc.rz(-al, a); qc.rz(-be, b)
        qc.barrier()
    qc.h(range(2 * P)); qc.measure(range(2 * P), range(2 * P))
    return qc

def build_tests(new):
    meta, circs = [], []
    for j in TARGETS:
        for mult in (1, 2):
            for v in VARIANTS:
                circs.append(test_circ(j, mult, v, new)); meta.append({"j": j, "mult": mult, "variant": v})
    p2 = np.random.default_rng(SEED + 1).permutation(len(circs))
    return [circs[k] for k in p2], [meta[k] for k in p2]

def check_tests(circs, meta):
    for qc, m in zip(transpile(circs, backend, initial_layout=layout, optimization_level=0), meta):
        ops = qc.count_ops(); K = TARGETS[m["j"]] * m["mult"]
        want = (0, 2 * P * K) if m["variant"] == "cz" else (P * K, 0)
        if (ops.get("rzz", 0), ops.get("cz", 0)) != want or "ecr" in ops:
            sys.exit(f"ABORT test: {m} {dict(ops)}")

dummy = {str(pr): {"th": [j * np.pi / 24 for j in TARGETS], "alpha": [0.01] * 2, "beta": [0.01] * 2} for pr in PAIRS}
tc, tm = build_tests(dummy); check_tests(tc, tm)
print(f"Test: {len(tc)} circuits x {SHOTS_TEST} shots, transpile check OK (rz virtual, cz variant = 2 CZ/gate)")
est = 0.27 * len(ccirc) + 0.27 * len(tc) * SHOTS_TEST / 1000
quota = service.usage()["usage_remaining_seconds"]
print(f"Estimated QPU: ~{est:.0f} s (cost model 0.27 s per 1000-shot circuit) | quota left {quota} s | "
      f"queue on {backend.name}: {backend.status().pending_jobs}")
if not args.submit and not args.sim:
    sys.exit("DRY RUN only.")
if args.submit and quota < MIN_QUOTA:
    sys.exit(f"ABORT: only {quota} s of quota left")

def distort(qc):
    """Simulation only: known gate error model (fractional rzz only) to validate the pipeline."""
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
    job = SamplerV2(backend).run(transpile(circs, backend, initial_layout=layout, optimization_level=0), shots=shots)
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

new = {}
print("\nDrift since 14 Oct (rad per gate): new - old")
for i, pr in enumerate(PAIRS):
    th = [j * np.pi / 24 for j in TARGETS]; loc = {0: [], 1: []}; tot = {0: [], 1: []}
    for j in TARGETS:
        for o in (0, 1):
            q = 2 * i + 1 if o == 0 else 2 * i
            s_m, d_m = [], []
            for n in NS:
                ph = [np.arctan2(ev(counts1[ix(j=j, n=n, orient=o, ctrl=c, basis="Y")], q),
                                 ev(counts1[ix(j=j, n=n, orient=o, ctrl=c, basis="X")], q)) for c in (0, 1)]
                s_m.append(wrap(ph[0] + ph[1])); d_m.append(wrap(ph[0] - ph[1]))
            loc[o].append(unwrap(s_m, 0.0)); tot[o].append(unwrap(d_m, j * np.pi / 24))
    eff = (np.array(tot[0]) + np.array(tot[1])) / 2
    new[str(pr)] = {"th": th, "alpha": loc[1], "beta": loc[0], "delta": (eff - np.array(th)).tolist()}
    for k, j in enumerate(TARGETS):
        oa, ob = local(OLD, pr, j); od = OLD[str(pr)]["eff"][list(OLD[str(pr)]["th"]).index(th[k])] - th[k] \
            if th[k] in OLD[str(pr)]["th"] else float("nan")
        n_ = new[str(pr)]
        print(f"  {str(pr):9s} {j}pi/24  alpha {oa:+.3f}->{n_['alpha'][k]:+.3f}  beta {ob:+.3f}->{n_['beta'][k]:+.3f}  "
              f"delta {od:+.3f}->{n_['delta'][k]:+.3f}", flush=True)

tc, tm = build_tests(new)
jid2, counts2, use2 = run(tc, SHOTS_TEST)
print("Test QPU seconds:", use2, flush=True)
out = {"experiment": "E11", "backend": backend.name, "pairs": PAIRS, "calib_job": jid1, "test_job": jid2,
       "old_calibration_job": "db7t1liraffc73fb843g", "cal_meta": cmeta, "cal_counts": counts1, "calibration": new,
       "test_meta": tm, "test_counts": counts2, "usage": [use1, use2], "finished": time.strftime("%Y-%m-%dT%H:%M:%S")}
fname = f"e11_{jid2}.json"; (HERE / fname).write_text(json.dumps(out, indent=1, default=str))

def pid(cnt, i, ideal):
    t = sum(cnt.values()); return sum(v for k, v in cnt.items() if k[::-1][2 * i] + k[::-1][2 * i + 1] == ideal) / t
def tget(j, mult, v):
    return counts2[next(k for k, m in enumerate(tm) if m["j"] == j and m["mult"] == mult and m["variant"] == v)]
pairs_p = {v: [] for v in VARIANTS}
print("\nP(success)      angle  total   raw    old    new    2-CZ")
for i, pr in enumerate(PAIRS):
    for j in TARGETS:
        for mult in (1, 2):
            p = {v: pid(tget(j, mult, v), i, "11" if mult == 1 else "00") for v in VARIANTS}
            for v in VARIANTS: pairs_p[v].append(p[v])
            print(f"  {str(pr):12s} {j}pi/24 {mult}pi   " + "  ".join(f"{p[v]:.3f}" for v in VARIANTS))
raw = np.array(pairs_p["raw"])
for v in VARIANTS[1:]:
    b = np.array(pairs_p[v]); w = stats.wilcoxon(b, raw, alternative="greater")
    print(f"{v:9s} vs raw: mean {np.mean(b):.3f} vs {np.mean(raw):.3f} | mean gain {np.mean(b - raw):+.3f} | "
          f"Wilcoxon one-sided p={w.pvalue:.2e} | n={len(b)}")
print("Saved", fname)
