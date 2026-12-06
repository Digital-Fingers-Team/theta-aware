"""No QPU. Summarises IBM calibration history (29_*.json) and the echo benchmark (30_*.json) into drift_summary.json for the paper and site."""
import json
from datetime import datetime
from pathlib import Path
import numpy as np

H = Path(__file__).parent
out = {"history": {}, "echo": {}}
for b in ("ibm_marrakesh", "ibm_kingston", "ibm_fez"):
    rows = json.load(open(H / f"ibm_cal_history_{b}.json"))
    keys = sorted({k for r in rows for k in r["gates"]})
    gaps, ratio, disabled = [], {}, []
    for k in keys:
        vals = {(r["gates"][k]["date"], r["gates"][k]["err"]) for r in rows if k in r["gates"]}
        d = sorted({datetime.fromisoformat(x) for x, _ in vals})
        e = [v for _, v in vals if v < 1.0]
        if any(v >= 1.0 for _, v in vals):
            disabled.append(k); continue   # IBM marks a disabled pair with error 1.0 and re-stamps it often
        gaps += list(np.diff([x.timestamp() for x in d]) / 3600)
        if k.startswith("rzz") and e and min(e) > 0: ratio[k] = max(e) / min(e)
    t1 = {}
    for q in {q for r in rows for q in r["qubits"]}:
        v = [r["qubits"][q]["T1"]["v"] for r in rows if q in r["qubits"] and "T1" in r["qubits"][q]]
        if v: t1[q] = max(v) / min(v)
    out["history"][b] = {"snapshots": len(rows), "first": rows[0]["asked"][:10], "last": rows[-1]["asked"][:10],
        "gap_median_h": float(np.median(gaps)), "gap_min_h": float(min(gaps)), "gap_max_h": float(max(gaps)),
        "rzz_err_ratio_max": max(ratio.values()), "rzz_err_ratio_pair": max(ratio, key=ratio.get),
        "t1_ratio_max": max(t1.values()), "disabled": disabled}
for t in ("dec", "oct"):
    d = json.load(open(H / f"echo_benchmark_{t}.json"))
    out["echo"][t] = {"all": d["summary"]["all"], "fresh_echo_choices": d["fresh_echo_choices"]}
(H / "drift_summary.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out["history"], indent=1)); print({t: {k: round(v["vs_frac"], 3) for k, v in out["echo"][t]["all"].items()} for t in out["echo"]})
