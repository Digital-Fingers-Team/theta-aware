"""Writes site/data/e11_e12.json for the presentation site (slides E11, E12). No QPU."""
import json
from pathlib import Path
import numpy as np
H = Path(__file__).parent
s11 = json.load(open(H / "e11_summary.json")); e12 = json.load(open(H / "e12_dc9iur86hquc73a651ug.json"))
pairs = [f"({a}, {b})" for a, b in s11["pairs"]]
mo = [max(d["max_old"] for d in s11["drift"] if d["pair"] == p) for p in s11["pairs"]]
mn = [max(d["max_new"] for d in s11["drift"] if d["pair"] == p) for p in s11["pairs"]]
S = {k: np.array(v) for k, v in e12["success"].items()}
out = {"e11": {"pairs": pairs, "max_old": mo, "max_new": mn,
               "per_pair": {k: v["per_pair"] for k, v in s11["variants"].items()},
               "stats": {k: {x: v[x] for x in v if x != "per_pair"} for k, v in s11["variants"].items()},
               "qpu_s": s11["qpu_s"]},
       "e12": {"pairs": [f"({a}, {b})" for a, b in e12["pairs"]], "per_pair": {k: v.mean(1).tolist() for k, v in S.items()},
               "err": {k: float(1 - v.mean()) for k, v in S.items()}, "g2": e12["two_qubit_gates"],
               "summary": e12["summary"], "qpu_s": e12["usage"]}}
(H / "site" / "data" / "e11_e12.json").write_text(json.dumps(out, indent=1))
print("site/data/e11_e12.json written")
