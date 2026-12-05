"""How often IBM recalibrates the gates we use, and how much its reported errors move (no QPU, free).

Asks IBM for past BackendProperties snapshots (backend.properties(datetime=...)) every STEP hours over
the last DAYS days and records, per pair, the date stamped on the rzz and cz gate_error and the value.
Distinct dates = distinct calibrations. Writes ibm_cal_history_<backend>.json.
"""
import argparse, json, sys
from datetime import datetime, timedelta, timezone
from pathlib import Path
import numpy as np
from qiskit_ibm_runtime import QiskitRuntimeService
from ibm_account import KEY_FILE, CRN

HERE = Path(__file__).parent
PAIRS = [(10, 11), (2, 3), (91, 98), (12, 13), (21, 36), (32, 33), (14, 15)]
ap = argparse.ArgumentParser(); ap.add_argument("--backend", default="ibm_marrakesh")
ap.add_argument("--days", type=int, default=14); ap.add_argument("--step", type=float, default=2.0)
args = ap.parse_args()
service = QiskitRuntimeService(channel="ibm_quantum_platform", token=(HERE / KEY_FILE).read_text().strip(), instance=CRN)
backend = service.backend(args.backend, use_fractional_gates=True)

def snap(props):
    out = {"last_update": str(props.last_update_date), "gates": {}, "qubits": {}}
    for gp in props.gates:
        if gp.gate in ("rzz", "cz") and len(gp.qubits) == 2 and tuple(sorted(gp.qubits)) in {tuple(sorted(p)) for p in PAIRS}:
            k = f"{gp.gate}{tuple(sorted(gp.qubits))}"
            for x in gp.parameters:
                if x.name == "gate_error":
                    out["gates"][k] = {"err": x.value, "date": str(x.date)}
    for q in sorted({q for p in PAIRS for q in p}):
        d = {}
        for x in props.qubits[q]:
            if x.name in ("T1", "T2", "frequency", "readout_error"):
                d[x.name] = {"v": x.value, "date": str(x.date)}
        out["qubits"][q] = d
    return out

now = datetime.now(timezone.utc)
rows = []
t = now - timedelta(days=args.days)
while t <= now:
    try:
        p = backend.properties(datetime=t)
        if p is not None:
            rows.append({"asked": t.isoformat(), **snap(p)})
    except Exception as e:
        print("skip", t, e, file=sys.stderr)
    t += timedelta(hours=args.step)
print(f"{len(rows)} snapshots")
f = HERE / f"ibm_cal_history_{args.backend}.json"; f.write_text(json.dumps(rows, indent=1))

def iv(dates):
    d = sorted({datetime.fromisoformat(x) for x in dates})
    return d, np.diff([x.timestamp() for x in d]) / 3600

print("\nPer gate: distinct calibrations, median / min / max hours between them, error range")
for g in ("rzz", "cz"):
    allint = []
    for p in PAIRS:
        k = f"{g}{tuple(sorted(p))}"
        vals = [(r["gates"][k]["date"], r["gates"][k]["err"]) for r in rows if k in r["gates"]]
        if not vals: continue
        d, h = iv([v[0] for v in vals]); allint += list(h)
        errs = sorted({v for _, v in vals})
        print(f"  {k:14s} n={len(d):3d}  gap med {np.median(h) if len(h) else float('nan'):5.1f} h "
              f"min {h.min() if len(h) else 0:5.1f} max {h.max() if len(h) else 0:5.1f} | err {min(errs):.4f}..{max(errs):.4f} "
              f"(x{max(errs)/min(errs):.1f})")
    if allint:
        print(f"  ALL {g}: median gap {np.median(allint):.1f} h, mean {np.mean(allint):.1f} h")
lu = sorted({r["last_update"] for r in rows})
print(f"\nDevice-wide last_update stamps: {len(lu)} distinct over {args.days} days")
print("Qubit T1 range (us) over the window:")
for q in sorted({q for p in PAIRS for q in p}):
    v = [r["qubits"][str(q)]["T1"]["v"] for r in rows if "T1" in r["qubits"].get(str(q), {})] or \
        [r["qubits"][q]["T1"]["v"] for r in rows if "T1" in r["qubits"].get(q, {})]
    if v: print(f"  q{q:3d}: {min(v):6.1f} .. {max(v):6.1f}  (x{max(v)/max(min(v),1e-9):.1f})")
