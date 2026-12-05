"""Keep the compiler's calibration current: check drift for free, recalibrate only stale pairs (asks first).

  python 28_auto_recal.py                 # check + plan (DRY RUN, no QPU): which pairs are stale and why, cost
  python 28_auto_recal.py --sim           # same plan, run on a simulator with an injected error model
  python 28_auto_recal.py --submit        # really recalibrate the stale pairs (spends QPU seconds)

The store is calibration_store.json. If it does not exist it is seeded from E12 (fresh coherent
calibration of 4 Dec 21:24 UTC + IBM's numbers at that time), the newest real measurement we have.
"""
import argparse, json, sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from qiskit_ibm_runtime import QiskitRuntimeService

from ibm_account import KEY_FILE, CRN
from thetaaware import calibration as C
from thetaaware import drift as Dr
from thetaaware import recalibrate as R

HERE = Path(__file__).parent
STORE = HERE / "calibration_store.json"
ap = argparse.ArgumentParser()
ap.add_argument("--backend", default="ibm_marrakesh")
ap.add_argument("--submit", action="store_true"); ap.add_argument("--sim", action="store_true")
ap.add_argument("--max-age-h", type=float, default=Dr.MAX_AGE_H)
ap.add_argument("--rel-change", type=float, default=Dr.REL_CHANGE)
ap.add_argument("--shots", type=int, default=1000)
args = ap.parse_args()

service = QiskitRuntimeService(channel="ibm_quantum_platform", token=(HERE / KEY_FILE).read_text().strip(), instance=CRN)
backend = service.backend(args.backend, use_fractional_gates=True)


def seed_from_e12() -> C.Calibration:
    e = json.loads((HERE / "e12_dc9iur86hquc73a651ug.json").read_text())
    at = datetime.fromisoformat(e["finished"]).replace(tzinfo=timezone.utc).isoformat()  # calib job ended ~1 min before
    out = C.Calibration()
    for k, f in e["calibration"].items():
        p = C.parse_pair(k); r = e["reported"][k]; th = np.array(f["th"])
        out[p] = C.PairCal(p, th, np.array(f["delta"]), np.array(f["alpha"]), np.array(f["beta"]), th.copy(),
                           np.full(len(th), r["rzz"]), r["cz"], f"E12 {e['calib_job']}", at,
                           {"rzz": r["rzz"], "cz": r["cz"]})   # IBM dates were not stored in E12
    return out


cal = C.Calibration.from_json(json.loads(STORE.read_text())) if STORE.exists() else seed_from_e12()
snap = Dr.ibm_snapshot(backend, list(cal))
st = Dr.check(cal, snap, max_age_h=args.max_age_h, rel_change=args.rel_change)
print(f"Drift check on {backend.name} (free, no QPU):\n" + Dr.report(st))
todo = Dr.stale(st)
if not todo:
    sys.exit("All pairs fresh: compile with the stored calibration, nothing to measure.")

angles = sorted({float(t) for p in todo for t in cal[p].th})
circs, meta, lays = R.build(todo, angles)
est = R.seconds(len(circs), args.shots)
left = service.usage().get("usage_remaining_seconds")
print(f"\nPlan: recalibrate {len(todo)} pair(s) in {len(R.groups(todo))} parallel group(s) at "
      f"{len(angles)} angle(s) -> {len(circs)} circuits x {args.shots} shots, ~{est:.0f} s QPU | quota left {left} s")
R.run(backend, circs, meta, lays, args.shots, submit=False)
print("Transpile check OK (only rzz, right counts).")

if args.sim:
    from qiskit_aer import AerSimulator
    def distort(qc):
        out = qc.copy_empty_like()
        for ins in qc.data:
            if ins.operation.name == "rzz":
                th = float(ins.operation.params[0]); a, b = ins.qubits
                out.rzz(th + 0.03 * np.sin(2 * th), a, b); out.rz(0.12 * th - 0.05, a); out.rz(-0.08 * th + 0.02, b)
            else:
                out.append(ins)
        return out
    res = AerSimulator(seed_simulator=3).run([distort(c) for c in circs], shots=args.shots).result()
    jid, counts = "SIM", [res.get_counts(k) for k in range(len(circs))]
elif args.submit:
    jid, counts = R.run(backend, circs, meta, lays, args.shots, submit=True, service=service)
    print("JOB ID:", jid)
else:
    sys.exit("DRY RUN only (add --submit to spend the QPU seconds above).")

fresh = R.analyze(counts, meta)
for p, f in fresh.items():
    old = cal[p]
    for k, th in enumerate(f["th"]):
        o = old.at(th)
        print(f"  {str(p):10s} {th:.3f}  alpha {o['alpha']:+.3f}->{f['alpha'][k]:+.3f}  beta {o['beta']:+.3f}->"
              f"{f['beta'][k]:+.3f}  delta {o['delta']:+.3f}->{f['delta'][k]:+.3f}")
new = R.merge(cal, fresh, snap, measured_at=datetime.now(timezone.utc), source=f"auto recalibration {jid}")
if args.sim:
    print("SIM: store not written.")
else:
    STORE.write_text(json.dumps(new.to_json(), indent=1))
    (HERE / f"recal_{jid}.json").write_text(json.dumps({"job": jid, "meta": meta, "counts": counts,
                                                        "fresh": {str(k): v for k, v in fresh.items()}}, default=str))
    print("Store updated:", STORE.name)
